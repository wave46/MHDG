#!/usr/bin/env python3
"""Explore fixed-puff steady states with Slurm or a local launcher."""

import argparse
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
import time

import h5py


FEKETE = "positionFeketeNodesTri2D.h5"
PUFF = "simulation_parameters/physics/puff"


def scan(args, root, launcher):
    """Advance the two restart chains and record each completed attempt."""
    seed_puff, elements = checkpoint(args.seed)
    render_param, cap, embedded_mesh = prepare_param(args.param.read_text())
    if not 0 <= args.lower <= seed_puff <= args.upper or args.lower == args.upper:
        raise ValueError(f"Require 0 <= lower <= seed puff ({seed_puff:g}) <= upper and lower < upper")
    if cap > 0 and elements > cap:
        raise ValueError(f"Seed has {elements} elements, above max_elements={cap}")
    if not embedded_mesh and args.mesh is None:
        raise ValueError("Supply the original mesh with --mesh when readMeshFromSol is false")

    mesh = args.mesh or args.seed
    signature = dict(exe=str(args.exe), seed=str(args.seed), mesh=str(mesh),
                     fekete=str(args.fekete), lower=args.lower, upper=args.upper, step=args.step,
                     min_step=args.min_step, max_step=args.max_step,
                     template_sha256=hashlib.sha256(render_param("@PUFF@").encode()).hexdigest())
    if args.min_relative_step is not None:
        signature["min_relative_step"] = args.min_relative_step
    state_path = root / "scan.json"
    if state_path.exists():
        state = json.loads(state_path.read_text())
        if state["config"] != signature:
            raise ValueError("Scan settings changed. Use the original settings or a new --output directory.")
    else:
        state = start_state(args, signature, seed_puff)
        if not args.dry_run:
            save_state(state_path, state)
    if args.dry_run:
        print(f"Seed puff {seed_puff:g}, {elements} elements")
        print(f"Output {root}")
        if args.fekete is not None:
            print(f"Fekete nodes {args.fekete}")
        for direction, branch in state["branches"].items():
            if branch["status"] == "pending":
                puff, _, _ = next_puff(branch, args.min_relative_step)
                print(f"{direction}: would try {puff:g} from {branch['checkpoint']}")
            else:
                print(f"{direction}: {branch['status']}")
        return

    attempts = state["attempts"]
    first_attempt = len(attempts)
    command = [*launcher, str(args.exe), str(mesh)]
    while True:
        direction = state["next_direction"]
        other = "up" if direction == "down" else "down"
        if state["branches"][direction]["status"] != "pending":
            direction, other = other, direction
        branch = state["branches"][direction]
        if branch["status"] != "pending":
            print("Both scan directions finished.")
            break
        if args.max_attempts is not None and len(attempts) - first_attempt >= args.max_attempts:
            print("Attempt limit reached for this invocation.")
            break
        puff, distance, minimum = next_puff(branch, args.min_relative_step)
        restart = branch["checkpoint"]
        if not Path(restart).is_file():
            raise ValueError(f"Missing accepted restart {restart}")
        work = Path(tempfile.mkdtemp(prefix=f"{direction}-{puff:.8g}-", dir=root))
        log = work / "hdg.log"
        print(f"{direction} {puff:.10g} from {branch['puff']:.10g}  {work.name}", flush=True)
        started = time.monotonic()
        returncode = run_hdg([*command, restart], work, render_param(f"{puff:.17g}"), args.fekete)
        status, reason, solution, count = assess(log, returncode, work / "res", puff, cap)
        attempts.append(dict(direction=direction, puff=puff, restart=restart,
                             directory=work.name, status=status, reason=reason,
                             solution=solution, elements=count, exit_code=returncode,
                             seconds=round(time.monotonic() - started, 1),
                             job_id=os.environ.get("SLURM_JOB_ID")))
        if status == "accepted":
            branch.update(puff=puff, checkpoint=solution, step=min(branch["maximum"], 1.5 * distance),
                          status="bound reached" if puff == branch["bound"] else "pending")
        elif status == "rejected" and distance <= minimum:
            branch["status"] = "minimum step rejected"
        elif status == "rejected":
            branch["step"] = max(minimum, distance / 2)
        if status != "error":
            state["next_direction"] = other
        save_state(state_path, state)
        print(f"  {status} — {reason}", flush=True)
        if status == "error":
            raise ValueError(f"Scan paused at {log}")
    for direction, branch in state["branches"].items():
        print(f"{direction}: {branch['puff']:.10g} ({branch['status']})")


def run_hdg(command, work, parameters, fekete):
    (work / "res").mkdir()
    (work / "param.txt").write_text(parameters)
    if fekete:
        (work / FEKETE).symlink_to(fekete)
    with (work / "hdg.log").open("w") as stream:
        return subprocess.run(command, cwd=work, stdout=stream, stderr=subprocess.STDOUT).returncode


LOG_MARKER = re.compile(
    r"(?P<runtime>elapsed run-time =)|(?P<checkpoint>solution saved as checkpoint\.)|"
    r"(?P<limit>warning: newton iteration limit reached)|"
    r"(?P<mesh>adaptive mesh exceeds max_elements:)|"
    r"(?P<retry>nan detected\. stopping\.|failure outcome, backend code:\s*1\s)|"
    r"(?P<fatal>failure outcome, backend code:\s*2\s)|(?P<hdf5>hdf5-diag:)|"
    r"(?P<launcher>due to time limit|oom_kill|out of memory|node_fail|unable to create step)",
    re.IGNORECASE,
)


def assess(log, returncode, output, puff, cap):
    with log.open(errors="replace") as stream:
        markers = {match.lastgroup for line in stream for match in LOG_MARKER.finditer(line)}
    for marker, status, reason in (
        ("launcher", "error", "launcher or allocation failure"),
        ("hdf5", "error", "HDF5 error"),
        ("fatal", "error", "fatal solver failure"),
        ("mesh", "rejected", "adaptive mesh exceeded max_elements"),
        ("retry", "rejected", "Newton solve failed"),
    ):
        if marker in markers:
            return status, reason, None, None
    if returncode < 0 or returncode >= 128:
        return "error", "launcher or allocation failure", None, None
    if returncode or "runtime" not in markers or not markers & {"checkpoint", "limit"}:
        return "error", f"missing successful steady completion (exit {returncode})", None, None

    finals = [
        path for path in output.glob("Sol2D_*.h5")
        if not re.search(r"_(?:NR)?\d{4,}$", path.stem)
    ]
    if len(finals) != 1:
        return "error", "expected one final steady HDF5 output", None, None
    try:
        saved_puff, elements = checkpoint(finals[0])
    except (OSError, KeyError, ValueError) as error:
        return "error", str(error), None, None
    if saved_puff != puff:
        return "error", f"saved puff {saved_puff:.17g} differs from requested puff {puff:.17g}", None, elements
    if cap > 0 and elements > cap:
        return "rejected", "final mesh exceeded max_elements", None, elements
    reason = "Newton iteration limit" if "limit" in markers else "converged"
    return "accepted", reason, str(finals[0]), elements


def checkpoint(path):
    with h5py.File(path, "r") as file:
        if any(file[key].size == 0 for key in ("mesh/T", "solution/u", "solution/q", "solution/u_tilde")):
            raise ValueError(f"Incomplete HDG checkpoint {path}")
        elements = int(file["mesh/Nelems"][()].item())
        if elements <= 0 or int(file["mesh/Ndim"][()].item()) != 2:
            raise ValueError(f"Expected a nonempty 2D checkpoint in {path}")
        return float(file[PUFF][()].item()), elements


def start_state(args, signature, seed_puff):
    branches = {}
    for name, bound in (("down", args.lower), ("up", args.upper)):
        span = abs(bound - seed_puff)
        step = args.step
        if step is None:
            step = max(span / 8, args.min_step or 0)
            if args.max_step is not None:
                step = min(step, args.max_step)
        minimum = args.min_step if args.min_step is not None else step / 16
        maximum = args.max_step if args.max_step is not None else step * 4
        if span and not 0 < minimum <= step <= maximum < math.inf:
            raise ValueError(f"{name}: require 0 < min-step <= step <= max-step")
        branches[name] = dict(puff=seed_puff, checkpoint=str(args.seed), bound=bound,
                              step=step, minimum=minimum, maximum=maximum,
                              status="pending" if span else "bound reached")
    return dict(config=signature, next_direction="down", branches=branches, attempts=[])


def next_puff(branch, min_relative_step):
    current, bound = branch["puff"], branch["bound"]
    minimum = branch["minimum"]
    if min_relative_step is not None:
        minimum = min_relative_step * (current or bound)
    step = min(branch["maximum"], max(branch["step"], minimum))
    change = bound - current
    if abs(change) <= step:
        return bound, abs(change), minimum
    puff = current + math.copysign(step, change)
    if puff == current:
        raise ValueError(f"Puff increment is below solver precision at {puff:g}")
    return puff, step, minimum


def save_state(path, state):
    temporary = path.with_suffix(".tmp")
    with temporary.open("w") as stream:
        json.dump(state, stream, indent=2, allow_nan=False)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


QUOTED = r"'(?:[^'\n]|'')*'" r'|"(?:[^"\n]|"")*"'
NAMELIST_TOKEN = re.compile(
    rf"![^\n]*|(?P<group>&\w+|/)|"
    rf"(?P<key>\b[a-z]\w*)\s*=\s*(?P<value>{QUOTED}|[^\s,/*!&]+)|{QUOTED}",
    re.IGNORECASE,
)


def prepare_param(template):
    """Find the few namelist values used by the wrapper and prepare the two edits."""
    groups = dict(steady="&switch_lst", psdtime="&switch_lst", readmeshfromsol="&switch_lst",
                  max_elements="&adapt_lst", puff="&phys_lst", save_folder="&input_lst")
    fields = {}
    group = ""
    for token in NAMELIST_TOKEN.finditer(template):
        if token["group"]:
            group = token["group"].lower()
        elif token["key"]:
            name = token["key"].lower()
            if groups.get(name) == group:
                if name in fields:
                    raise ValueError(f"{group[1:].upper()}/{name} must appear once at most")
                fields[name] = token

    values = {name: token["value"].lower() for name, token in fields.items()}
    if (values.get("steady", "").strip(".") not in ("t", "true")
            or values.get("psdtime", "").strip(".") not in ("f", "false")):
        raise ValueError("Use a steady template with steady=.true. and psdtime=.false.")
    if not {"puff", "save_folder"} <= fields.keys():
        raise ValueError("Include PHYS_LST/puff and INPUT_LST/save_folder in the template")
    cap = int(values.get("max_elements", "0"))
    embedded_mesh = values.get("readmeshfromsol", "").strip(".") in ("t", "true")
    puff_span, save_span = (fields[name].span("value") for name in ("puff", "save_folder"))

    def render(puff):
        edited = template
        edits = [(puff_span, puff), (save_span, "'./res/'")]
        for (start, end), replacement in sorted(edits, reverse=True):
            edited = edited[:start] + replacement + edited[end:]
        return edited

    return render, cap, embedded_mesh


def mpi_command(override):
    if override is None:
        tasks = os.environ.get("SLURM_NTASKS")
        cpus = os.environ.get("SLURM_CPUS_PER_TASK") or "1"
        if not tasks or int(tasks) < 1:
            raise ValueError("Set the task count in sbatch or supply --launcher")
        if int(cpus) < 1:
            raise ValueError("SLURM_CPUS_PER_TASK must be positive")
        return ["mpirun", "-np", tasks, "--map-by", f"slot:PE={cpus}", "--bind-to", "core"]
    launcher = shlex.split(override)
    if not launcher:
        raise ValueError("Specify an MPI launcher")
    if "/" in launcher[0]:
        launcher[0] = str(Path(launcher[0]).resolve(strict=True))
    return launcher


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--param", type=Path, required=True, help="steady namelist template")
    parser.add_argument("--seed", type=Path, required=True, help="completed 2D HDF5 restart")
    parser.add_argument("--output", type=Path, required=True, help="scan directory, reused to resume")
    parser.add_argument("--lower", type=float, required=True, help="lower puff bound in particles/s")
    parser.add_argument("--upper", type=float, required=True, help="upper puff bound in particles/s")
    parser.add_argument("--step", type=float, help="initial step, default one eighth of each branch span")
    minimum = parser.add_mutually_exclusive_group()
    minimum.add_argument("--min-step", type=float, help="absolute minimum step, default initial step / 16")
    minimum.add_argument("--min-relative-step", type=float, help="minimum step as a fraction of the last accepted puff")
    parser.add_argument("--max-step", type=float, help="maximum step, default initial step * 4")
    parser.add_argument("--max-attempts", type=int, help="maximum launches this invocation (default unlimited)")
    parser.add_argument("--mesh", type=Path, help="mesh argument, defaults to seed when using its embedded mesh")
    parser.add_argument("--fekete", type=Path, help=f"{FEKETE} path, detected automatically if omitted")
    parser.add_argument("--launcher", help="override Slurm mpirun or specify a local launcher")
    parser.add_argument("--dry-run", action="store_true", help="preview the next points without a Slurm job")
    args = parser.parse_args()
    try:
        if not args.dry_run and args.launcher is None and not os.environ.get("SLURM_JOB_ID"):
            raise ValueError("Run this wrapper inside an sbatch allocation or pass --launcher for a local run")
        numbers = (args.lower, args.upper, args.step, args.min_step, args.min_relative_step, args.max_step)
        if any(number is not None and not math.isfinite(number) for number in numbers):
            raise ValueError("Scan bounds and step sizes must be finite")
        if args.min_relative_step is not None and args.min_relative_step <= 0:
            raise ValueError("--min-relative-step must be positive")
        if args.max_attempts is not None and args.max_attempts < 1:
            raise ValueError("--max-attempts must be positive")
        for name in ("exe", "param", "seed", "mesh", "fekete"):
            path = getattr(args, name)
            if path is not None:
                setattr(args, name, path.resolve(strict=True))
        if args.fekete is None:
            folders = (Path.cwd(), args.param.parent, args.exe.parent)
            args.fekete = next((p / FEKETE for p in folders if (p / FEKETE).is_file()), None)
        elif not args.fekete.is_file():
            raise ValueError(f"Expected a Fekete node file: {args.fekete}")
        root = args.output.resolve()
        if args.dry_run:
            return scan(args, root, ())
        launcher = mpi_command(args.launcher)
        root.mkdir(parents=True, exist_ok=True)
        with (root / ".lock").open("a") as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as error:
                raise ValueError(f"Another scan is running in {root}") from error
            scan(args, root, launcher)
    except (OSError, ValueError, KeyError) as error:
        sys.exit(f"puff_scan: {error}")


if __name__ == "__main__":
    main()
