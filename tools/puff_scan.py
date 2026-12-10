#!/usr/bin/env python3
"""Explore fixed-puff steady states with Slurm or a local launcher."""

import argparse
import configparser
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
TIME = "simulation_parameters/time"
DEFAULT_RELATIVE_STEP = 0.30


def scan(args, root, launcher):
    """Advance the two restart chains and record each completed attempt."""
    seed_puff, elements = checkpoint(args.seed)
    template = args.param.read_text()
    render_param, cap, embedded_mesh = prepare_param(template)
    render_transient = prepare_transient(template, args.fallback, embedded_mesh) if args.fallback else None
    if args.fallback:
        with h5py.File(args.seed, "r") as file:
            if physical_checkpoint(file):
                raise ValueError("The fallback needs a steady or pseudo-time seed to start at t_start=0")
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
    state_path = root / "scan.json"
    state = json.loads(state_path.read_text()) if state_path.exists() else None
    relative_step = args.relative_step
    absolute_options = (args.step, args.min_step, args.max_step)
    # Older manifests store their step in particles/s, including when it was implicit.
    resume_absolute = state is not None and "relative_step" not in state["config"]
    if relative_step is None and all(option is None for option in absolute_options) and (
        args.max_relative_step is not None or (seed_puff > 0 and not resume_absolute)
    ):
        maximum = args.max_relative_step if args.max_relative_step is not None else 1
        relative_step = min(maximum, max(DEFAULT_RELATIVE_STEP, args.min_relative_step or 0))
    relative = relative_step is not None
    if relative:
        if seed_puff == 0:
            raise ValueError("Use an absolute step when the seed puff is zero")
        signature["relative_step"] = relative_step
        if args.max_relative_step is not None:
            signature["max_relative_step"] = args.max_relative_step
    if args.min_relative_step is not None:
        signature["min_relative_step"] = args.min_relative_step
    if args.fallback:
        signature["fallback"] = args.fallback
    if state is not None:
        if state["config"] != signature:
            raise ValueError("Scan settings changed. Use the original settings or a new --output directory.")
    else:
        state = start_state(args, signature, seed_puff)
        if not args.dry_run:
            save_state(state_path, state)
    if args.dry_run:
        print(f"Seed puff {seed_puff:g}, {elements} elements")
        print(f"Output {root}")
        if args.config:
            effective = dict(signature, launcher=args.launcher, max_attempts=args.max_attempts)
            print(f"Scan settings {json.dumps(effective, sort_keys=True)}")
        if args.fekete is not None:
            print(f"Fekete nodes {args.fekete}")
        for direction, branch in state["branches"].items():
            recovery = pending_fallback(branch)
            if recovery:
                saved = (latest_transient(root, recovery, args.fallback["t_final"], cap)
                         if recovery["status"] == "transient_pending" else recovery["checkpoint"])
                restart = saved["solution"] if saved else recovery["seed"]
                seconds = saved["time_seconds"] if saved else 0
                action = "would retry steady" if at_final_time(seconds, args.fallback["t_final"]) else "would evolve"
                print(f"{direction}: {action} at puff {recovery['puff']:g} from {restart} ({seconds:g} s)")
                if action == "would evolve":
                    dt = saved["proposed_dt_seconds"] if saved else args.fallback["dt0"]
                    print(f"  Timestep proposal {dt:g} s, horizon {args.fallback['t_final']:g} s")
            elif branch["status"] == "pending":
                puff, _, _ = next_puff(branch, relative, args.min_relative_step)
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
        recovery = pending_fallback(branch)
        if recovery and recovery["status"] == "transient_pending":
            result = advance_transient(root, command, direction, recovery, render_transient,
                                       args.fallback["t_final"], cap, args.fekete,
                                       lambda: save_state(state_path, state))
            if result is not None:
                attempts.append(result)
                if result["status"] == "error":
                    save_state(state_path, state)
                    raise ValueError(f"Scan paused at {root / result['directory'] / 'hdg.log'}")
            if recovery["status"] == "transient_failed":
                branch["status"] = recovery["status"]
            state["next_direction"] = other
            save_state(state_path, state)
            continue

        if recovery:
            puff, increment = recovery["puff"], recovery["distance"]
            if relative:
                increment /= branch["puff"]
            restart = recovery["checkpoint"]["solution"]
        else:
            puff, increment, minimum = next_puff(branch, relative, args.min_relative_step)
            restart = branch["checkpoint"]
        if not Path(restart).is_file():
            raise ValueError(f"Missing accepted restart {restart}")
        work = Path(tempfile.mkdtemp(prefix=f"{direction}-{puff:.8g}-", dir=root))
        log = work / "hdg.log"
        print(f"{direction} {puff:.10g} from {branch['puff']:.10g}  {work.name}", flush=True)
        started = time.monotonic()
        returncode = run_hdg([*command, restart], work, render_param(f"{puff:.17g}"), args.fekete)
        status, reason, solution, count = assess(log, returncode, work / "res", puff, cap)
        if recovery and status != "error":
            if status == "rejected":
                status = outcome = "steady_retry_failed"
            elif reason == "converged":
                reason = outcome = "steady_reconverged"
            else:
                outcome = "steady_iteration_limit"
            recovery.update(status=outcome, steady_retry=work.name)
        attempt = attempt_record(direction, puff, restart, work.name, status, reason,
                                 solution, count, returncode, started)
        attempts.append(attempt)
        if recovery:
            attempt["stage"] = "steady_retry"
        if status == "accepted":
            step = increment if recovery else 1.5 * increment
            branch.update(puff=puff, checkpoint=solution, step=min(branch["maximum"], step),
                          status="bound reached" if puff == branch["bound"] else "pending")
        elif status == "steady_retry_failed":
            branch["status"] = status
        elif status == "rejected" and increment <= minimum:
            if args.fallback:
                distance = increment * branch["puff"] if relative else increment
                branch.setdefault("fallbacks", []).append(dict(
                    status="transient_pending", puff=puff, distance=distance, seed=restart,
                    failed_attempt=work.name, launches=[]))
            else:
                branch["status"] = "minimum step rejected"
        elif status == "rejected":
            branch["step"] = max(minimum, increment / 2)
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


def attempt_record(direction, puff, restart, directory, status, reason, solution, count, returncode, started):
    return dict(direction=direction, puff=puff, restart=restart, directory=directory, status=status,
                reason=reason, solution=solution, elements=count, exit_code=returncode,
                seconds=round(time.monotonic() - started, 1), job_id=os.environ.get("SLURM_JOB_ID"))


LOG_MARKER = re.compile(
    r"(?P<runtime>elapsed run-time =)|(?P<checkpoint>solution saved as checkpoint\.)|"
    r"(?P<limit>warning: newton iteration limit reached)|"
    r"(?P<mesh>adaptive mesh exceeds max_elements:)|"
    r"(?P<retry>nan detected\. stopping\.|failure outcome, backend code:\s*1\s)|"
    r"(?P<fatal>failure outcome, backend code:\s*2\s)|(?P<hdf5>hdf5-diag:)|"
    r"(?P<launcher>due to time limit|oom_kill|out of memory|node_fail|unable to create step)",
    re.IGNORECASE,
)


def log_markers(log):
    with log.open(errors="replace") as stream:
        return {match.lastgroup for line in stream for match in LOG_MARKER.finditer(line)}


def solver_error(markers):
    for marker, reason in (
        ("launcher", "launcher or allocation failure"),
        ("hdf5", "HDF5 error"),
        ("fatal", "fatal solver failure"),
    ):
        if marker in markers:
            return reason
    return None


def assess(log, returncode, output, puff, cap):
    markers = log_markers(log)
    if error := solver_error(markers):
        return "error", error, None, None
    for marker, reason in (
        ("mesh", "adaptive mesh exceeded max_elements"),
        ("retry", "Newton solve failed"),
    ):
        if marker in markers:
            return "rejected", reason, None, None
    if returncode < 0 or returncode >= 128:
        return "error", "launcher or allocation failure", None, None
    if returncode or "runtime" not in markers or not markers & {"checkpoint", "limit"}:
        return "error", f"missing successful steady completion (exit {returncode})", None, None

    finals = [
        path for path in output.glob("Sol2D_*.h5")
        if not re.search(r"_(?:NR)?\d{4,}(?:_repeat\d+)?$", path.stem)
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
        return checkpoint_values(file, path)


def checkpoint_values(file, path):
    if any(file[key].size == 0 for key in ("mesh/T", "solution/u", "solution/q", "solution/u_tilde")):
        raise ValueError(f"Incomplete HDG checkpoint {path}")
    elements = int(file["mesh/Nelems"][()].item())
    if elements <= 0 or int(file["mesh/Ndim"][()].item()) != 2:
        raise ValueError(f"Expected a nonempty 2D checkpoint in {path}")
    return float(file[PUFF][()].item()), elements


def physical_checkpoint(file):
    if flag := file.get(f"{TIME}/Physical_time_evolution"):
        return bool(flag[()].item())
    switches = file.get("simulation_parameters/switches")
    if switches is None:
        return False
    flags = [switches[key][()].item() for key in ("steady", "psdtime") if key in switches]
    return not any(flags) and (len(flags) == 2 or ("ME" in switches and bool(switches["ME"][()].item())))


def pending_fallback(branch):
    history = branch.get("fallbacks")
    if history and history[-1]["status"] in ("transient_pending", "transient_complete"):
        return history[-1]
    return None


def at_final_time(seconds, t_final):
    return math.isclose(seconds, t_final, rel_tol=64 * sys.float_info.epsilon, abs_tol=0.0)


def latest_transient(root, recovery, t_final, cap):
    candidates = []
    for launch in recovery["launches"]:
        for path in (root / launch / "res").glob("Sol2D_*.h5"):
            label = re.search(r"_(\d{4,})$", path.stem)
            if label and int(label[1]) > 0:
                candidates.append((int(label[1]), path))
    for index, path in sorted(candidates, reverse=True):
        try:
            with h5py.File(path, "r") as file:
                if not file[f"{TIME}/Physical_time_evolution"][()].item():
                    continue
                if file[f"{TIME}/Time_mode"][()].item().strip() != b"adaptive":
                    continue
                moving = file["simulation_parameters/switches/ME"][()].item()
                step = file[f"{TIME}/Current_time_step_number"][()].item()
                seconds = file[f"{TIME}/Current_time_seconds"][()].item()
                next_dt = file[f"{TIME}/Proposed_time_step_seconds"][()].item()
                puff, elements = checkpoint_values(file, path)
                valid = (file["mesh/X"].size > 0 and step == index and math.isfinite(seconds) and seconds > 0
                        and (seconds <= t_final or at_final_time(seconds, t_final))
                        and math.isfinite(next_dt) and next_dt > 0 and puff == recovery["puff"]
                        and (cap <= 0 or elements <= cap))
        except (OSError, KeyError, ValueError):
            continue
        if valid:
            if moving:
                raise ValueError(f"Fallback requires a stationary equilibrium, found moving input in {path}")
            return dict(solution=str(path), elements=elements, step=step, time_seconds=seconds,
                        proposed_dt_seconds=next_dt)
    return None


def advance_transient(root, command, direction, recovery, render, t_final, cap, fekete, persist):
    previous = latest_transient(root, recovery, t_final, cap)
    if previous and at_final_time(previous["time_seconds"], t_final):
        recovery.update(status="transient_complete", checkpoint=previous)
        return None

    parent = root / "fallback" / recovery["failed_attempt"]
    parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="transient-", dir=parent))
    relative = str(work.relative_to(root))
    recovery["launches"].append(relative)
    persist()
    restart = previous["solution"] if previous else recovery["seed"]
    if not Path(restart).is_file():
        raise ValueError(f"Missing fallback restart {restart}")
    puff = recovery["puff"]
    print(f"{direction} transient at puff {puff:.10g} from {restart}", flush=True)
    started = time.monotonic()
    returncode = run_hdg([*command, restart], work, render(f"{puff:.17g}"), fekete)
    markers = log_markers(work / "hdg.log")
    current = latest_transient(root, recovery, t_final, cap)
    if current:
        recovery["checkpoint"] = current
    error = solver_error(markers)
    if error:
        status, reason = "error", error
    elif returncode == 0 and "runtime" in markers and current and at_final_time(current["time_seconds"], t_final):
        status, reason = "transient_complete", "reached t_final"
    elif 0 <= returncode < 128 and markers & {"retry", "mesh"}:
        status, reason = "transient_failed", "adaptive evolution stopped before t_final"
    else:
        status, reason = "error", f"missing successful physical completion (exit {returncode})"
    if status != "error":
        recovery["status"] = status
    print(f"  {status} — {reason}", flush=True)
    record = attempt_record(direction, puff, restart, relative, status, reason,
                            current["solution"] if current else None, current["elements"] if current else None,
                            returncode, started)
    record["stage"] = "transient"
    if current:
        record["time_seconds"] = current["time_seconds"]
    return record


def start_state(args, signature, seed_puff):
    relative_step = signature.get("relative_step")
    if relative_step is not None:
        minimum = args.min_relative_step if args.min_relative_step is not None else relative_step / 16
        maximum = args.max_relative_step if args.max_relative_step is not None else min(4 * relative_step, 1)
        if not 0 < minimum <= relative_step <= maximum <= 1:
            raise ValueError("Require 0 < min-relative-step <= relative-step <= max-relative-step <= 1")
        if args.lower == 0 and maximum < 1:
            raise ValueError("To reach zero puff, use max-relative-step=1 or an absolute step")
    branches = {}
    for name, bound in (("down", args.lower), ("up", args.upper)):
        span = abs(bound - seed_puff)
        if relative_step is not None:
            step = relative_step
        else:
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


def next_puff(branch, relative, min_relative_step):
    current, bound = branch["puff"], branch["bound"]
    scale = current if relative else 1
    minimum = branch["minimum"]
    if not relative and min_relative_step is not None:
        minimum = min_relative_step * (current or bound)
    step = min(branch["maximum"], max(branch["step"], minimum))
    change = bound - current
    distance = abs(change) / scale
    if distance <= step:
        return bound, distance, minimum
    puff = current + math.copysign(step * scale, change)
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


def namelist_fields(template, groups):
    fields = {}
    blocks = {}
    group = ""
    for token in NAMELIST_TOKEN.finditer(template):
        if token["group"]:
            name = token["group"].lower()
            if name in ("/", "&end"):
                if group:
                    blocks[group] = (start, token.start(), token.end())
                group = ""
            else:
                group, start = name, token.start()
        elif token["key"]:
            name = token["key"].lower()
            if groups.get(name) == group:
                if name in fields:
                    raise ValueError(f"{group[1:].upper()}/{name} must appear once at most")
                fields[name] = token
    return fields, blocks


def apply_edits(template, edits):
    for (start, end), value in sorted(edits, reverse=True):
        template = template[:start] + value + template[end:]
    return template


def prepare_param(template, *, require_steady=True):
    """Find the few namelist values used by the wrapper and prepare the two edits."""
    groups = dict(steady="&switch_lst", psdtime="&switch_lst", readmeshfromsol="&switch_lst",
                  max_elements="&adapt_lst", puff="&phys_lst", save_folder="&input_lst")
    fields, _ = namelist_fields(template, groups)
    values = {name: token["value"].lower() for name, token in fields.items()}
    if require_steady and (values.get("steady", "").strip(".") not in ("t", "true")
                           or values.get("psdtime", "").strip(".") not in ("f", "false")):
        raise ValueError("Use a steady template with steady=.true. and psdtime=.false.")
    if not {"puff", "save_folder"} <= fields.keys():
        raise ValueError("Include PHYS_LST/puff and INPUT_LST/save_folder in the template")
    cap = int(values.get("max_elements", "0"))
    embedded_mesh = values.get("readmeshfromsol", "").strip(".") in ("t", "true")
    puff_span, save_span = (fields[name].span("value") for name in ("puff", "save_folder"))

    def render(puff):
        return apply_edits(template, [(puff_span, puff), (save_span, "'./res/'")])

    return render, cap, embedded_mesh


def require_static_hdf5(value):
    if not value:
        return
    path = Path(value)
    if not path.is_absolute():
        raise ValueError(f"Use an absolute input path for the fallback: {path}")
    candidates = [path] if path.name.endswith(".h5") else [path, Path(f"{path}.h5"), Path(f"{path}_0000.h5")]
    filename = next((candidate for candidate in candidates if candidate.is_file()), None)
    if filename is None:
        raise ValueError(f"Cannot find fallback input: {path}")
    with h5py.File(filename, "r") as file:
        series = file.get("time")
        if isinstance(series, h5py.Dataset) and series.size > 1:
            raise ValueError(f"Fallback requires a single input frame: {filename}")
    if filename.name.endswith("_0000.h5") and filename.with_name(filename.name[:-8] + "_0001.h5").is_file():
        raise ValueError(f"Fallback requires a single input frame: {filename}")


def prepare_transient(template, settings, embedded_mesh):
    replacements = {
        "&switch_lst": dict(steady=".false.", psdtime=".false.", readmeshfromsol=".true.",
                            target_variable="0", savenr=".false.", savenr_debug=".false."),
        "&input_lst": dict(puff_path="''", zeff_path="''"),
        "&utils_lst": dict(freqsave=str(settings["freqsave"])),
    }
    groups = {name: group for group, values in replacements.items() for name in values}
    groups.update(me="&switch_lst", pertini="&switch_lst", time_mode="&time_lst", adaptivity="&adapt_lst",
                  field_from_grid="&input_lst", field_path="&input_lst", external_heating="&switch_lst",
                  external_heating_path="&input_lst", impurity_radiation="&switch_lst",
                  impurity_model_path="&input_lst")
    fields, blocks = namelist_fields(template, groups)

    def value(name, default=""):
        return fields[name]["value"].strip("\"'") if name in fields else default

    def enabled(name):
        return value(name).lower().strip(".") in ("t", "true")

    if enabled("me") or value("time_mode", "legacy").lower() != "legacy":
        raise ValueError("Fallback requires a stationary steady template with legacy time settings")
    if int(value("pertini", "0")) != 0:
        raise ValueError("Set pertini=0 so fallback restarts retain their saved state")
    if enabled("adaptivity") and not embedded_mesh:
        raise ValueError("Fallback with mesh adaptivity requires readMeshFromSol=.true.")
    if enabled("field_from_grid"):
        require_static_hdf5(value("field_path"))
    if enabled("external_heating"):
        require_static_hdf5(value("external_heating_path"))
    if enabled("impurity_radiation"):
        model = Path(value("impurity_model_path", "impurity_model.nml"))
        if not model.is_absolute():
            raise ValueError("Use an absolute impurity_model_path for the fallback")
        impurity, _ = namelist_fields(model.read_text(), {"impurity_concentration_path": "&impurity_radiation_lst"})
        schedule = impurity.get("impurity_concentration_path")
        if schedule and schedule["value"].strip("\"'").strip():
            raise ValueError("Fallback requires constant impurity concentrations")

    edits = []
    for group, values in replacements.items():
        if group not in blocks:
            raise ValueError(f"Missing {group.upper()} in the fallback template")
        for name, replacement in values.items():
            if name in fields:
                edits.append((fields[name].span("value"), replacement))
        missing = [f"  {name} = {replacement}\n" for name, replacement in values.items() if name not in fields]
        if missing:
            _, end, _ = blocks[group]
            edits.append(((end, end), "\n" + "".join(missing)))
    if "&time_lst" not in blocks:
        raise ValueError("Missing &TIME_LST in the fallback template")
    start, _, end = blocks["&time_lst"]
    # Replace the whole block so a legacy tfi or normalized dt cannot carry over.
    clock = ["&TIME_LST", "  time_mode = 'adaptive'", "  time_units = 'seconds'", "  tis = 1", "  t_start = 0"]
    for key in ("t_final", "dt0", "dt_min", "dt_max"):
        clock.append(f"  {key} = {settings[key]:.17g}")
    for key in ("dt_reduce_on_failure", "dt_grow_on_easy", "newton_predictor"):
        clock.append(f"  {key} = {'.true.' if settings[key] else '.false.'}")
    edits.append(((start, end), "\n".join([*clock, "/"])))
    return prepare_param(apply_edits(template, edits), require_steady=False)[0]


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


def read_config(path):
    config = configparser.ConfigParser(interpolation=None, inline_comment_prefixes=("#", ";"))
    with path.open() as stream:
        config.read_file(stream)
    if config.defaults() or set(config.sections()) - {"scan", "fallback"}:
        raise ValueError("The scan configuration supports only [scan] and [fallback]")
    scan_settings = dict(config["scan"]) if "scan" in config else {}
    paths = {"exe", "param", "seed", "output", "mesh", "fekete"}
    allowed = paths | {"lower", "upper", "step", "min_step", "max_step", "relative_step",
                       "min_relative_step", "max_relative_step", "max_attempts", "launcher"}
    if unknown := scan_settings.keys() - allowed:
        raise ValueError(f"Unknown [scan] options: {', '.join(sorted(unknown))}")
    for key in paths & scan_settings.keys():
        value = Path(os.path.expandvars(scan_settings[key])).expanduser()
        scan_settings[key] = str(path.parent / value)

    if "fallback" not in config:
        return scan_settings, None
    fallback = config["fallback"]
    times = ("t_final", "dt0", "dt_min", "dt_max")
    switches = ("dt_reduce_on_failure", "dt_grow_on_easy", "newton_predictor")
    if unknown := fallback.keys() - {*times, *switches, "enabled", "freqsave"}:
        raise ValueError(f"Unknown [fallback] options: {', '.join(sorted(unknown))}")
    if not fallback.getboolean("enabled", fallback=False):
        return scan_settings, None
    if missing := set(times) - fallback.keys():
        raise ValueError(f"Missing [fallback] times in seconds: {', '.join(sorted(missing))}")
    settings = {key: fallback.getfloat(key) for key in times}
    settings.update({key: fallback.getboolean(key, fallback=True) for key in switches})
    settings["freqsave"] = fallback.getint("freqsave", fallback=1)
    if (not all(math.isfinite(settings[key]) for key in times)
            or not 0 < settings["dt_min"] <= settings["dt0"] <= settings["dt_max"]
            or settings["t_final"] <= 0):
        raise ValueError("[fallback] requires t_final > 0 and 0 < dt_min <= dt0 <= dt_max in seconds")
    if settings["freqsave"] <= 0:
        raise ValueError("[fallback] freqsave must be positive")
    return scan_settings, settings


def main():
    config_parser = argparse.ArgumentParser(add_help=False)
    config_parser.add_argument("--config", type=Path, help="INI file with [scan] and optional [fallback]")
    parser = argparse.ArgumentParser(description=__doc__, parents=[config_parser])
    parser.add_argument("--exe", type=Path)
    parser.add_argument("--param", type=Path, help="steady namelist template")
    parser.add_argument("--seed", type=Path, help="completed 2D HDF5 restart")
    parser.add_argument("--output", type=Path, help="scan directory, reused to resume")
    parser.add_argument("--lower", type=float, help="lower puff bound in particles/s")
    parser.add_argument("--upper", type=float, help="upper puff bound in particles/s")
    parser.add_argument("--step", type=float, help="initial absolute step in particles/s")
    parser.add_argument("--relative-step", type=float, help="initial step as a fraction of the last accepted puff (default 0.30)")
    minimum = parser.add_mutually_exclusive_group()
    minimum.add_argument("--min-step", type=float, help="absolute minimum step, default initial step / 16")
    minimum.add_argument("--min-relative-step", type=float, help="minimum step as a fraction of the last accepted puff")
    parser.add_argument("--max-step", type=float, help="maximum step, default initial step * 4")
    parser.add_argument("--max-relative-step", type=float, help="maximum step as a fraction of puff (default min(4 * relative-step, 1))")
    parser.add_argument("--max-attempts", type=int, help="maximum launches this invocation (default unlimited)")
    parser.add_argument("--mesh", type=Path, help="mesh argument, defaults to seed when using its embedded mesh")
    parser.add_argument("--fekete", type=Path, help=f"{FEKETE} path, detected automatically if omitted")
    parser.add_argument("--launcher", help="override Slurm mpirun or specify a local launcher")
    parser.add_argument("--dry-run", action="store_true", help="preview the next points without a Slurm job")
    try:
        preliminary, _ = config_parser.parse_known_args()
        fallback = None
        if preliminary.config is not None:
            defaults, fallback = read_config(preliminary.config.absolute())
            parser.set_defaults(**defaults)
        args = parser.parse_args()
        args.fallback = fallback
        required = ("exe", "param", "seed", "output", "lower", "upper")
        if missing := [key for key in required if getattr(args, key) is None]:
            parser.error("supply " + ", ".join(f"--{key}" for key in missing) + " or set them in [scan]")
        if args.min_step is not None and args.min_relative_step is not None:
            parser.error("choose either --min-step or --min-relative-step, including [scan] settings")
        absolute = (args.step, args.min_step, args.max_step)
        relative = (args.relative_step, args.max_relative_step)
        if any(value is not None for value in absolute) and any(value is not None for value in relative):
            parser.error("choose either absolute step settings or --relative-step and --max-relative-step")
        if not args.dry_run and args.launcher is None and not os.environ.get("SLURM_JOB_ID"):
            raise ValueError("Run this wrapper inside an sbatch allocation or pass --launcher for a local run")
        numbers = (args.lower, args.upper, args.min_relative_step, *absolute, *relative)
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
    except (OSError, ValueError, KeyError, configparser.Error) as error:
        sys.exit(f"puff_scan: {error}")


if __name__ == "__main__":
    main()
