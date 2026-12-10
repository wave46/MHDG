#!/usr/bin/env python3
"""Exercise fallback transitions and restart selection with a mock HDG launch."""

import csv
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

import h5py


TOOLS = Path(__file__).resolve().parents[1] / "tools"
MOCK_HDG = """\
import os
import re
import signal
import sys
from pathlib import Path

import h5py

TIME = "simulation_parameters/time"
PUFF = "simulation_parameters/physics/puff"
params = re.sub(r"[ \t]*=[ \t]*", " = ", Path("param.txt").read_text().lower())
puff = float(re.search(r"\\bpuff\\s*=\\s*([^ \\n/]+)", params)[1])

with h5py.File(sys.argv[2]) as restart:
    physical_restart = TIME in restart and restart[f"{TIME}/Physical_time_evolution"][()].item()
    restart_step = restart[f"{TIME}/Current_time_step_number"][()].item() if physical_restart else 0

def save(path, step=0, seconds=0):
    with h5py.File(path, "w") as file:
        for key in ("mesh/T", "mesh/X", "solution/u", "solution/q", "solution/u_tilde"):
            file[key] = [1]
        file["mesh/Ndim"] = [2]
        file["mesh/Nelems"] = [20]
        file[PUFF] = [puff]
        file["simulation_parameters/switches/ME"] = [0]
        file[f"{TIME}/Physical_time_evolution"] = [int(step > 0)]
        if step:
            file[f"{TIME}/Time_mode"] = [b"adaptive"]
            file[f"{TIME}/Current_time_step_number"] = [step]
            file[f"{TIME}/Current_time_seconds"] = [seconds]
            file[f"{TIME}/Proposed_time_step_seconds"] = [0.02]

if "time_mode = 'adaptive'" in params:
    for name in ("dt_reduce_on_failure", "dt_grow_on_easy", "newton_predictor"):
        assert f"{name} = .true." in params
    assert "tfi =" not in params
    assert "target_variable = 0" in params and "puff_path = ''" in params and "zeff_path = ''" in params
    if os.getenv("INTERRUPT"):
        save("res/Sol2D_test_0001.h5", 1, 0.02)
        Path("res/Sol2D_test_0002.h5").write_text("interrupted write")
        save("res/Sol2D_test_0003_NR0001.h5", 3, 0.04)
        os.kill(os.getppid(), signal.SIGKILL)
        sys.exit(0)
    if os.getenv("REQUIRE_RESUME"):
        assert restart_step == 1
    if os.getenv("FAIL_TRANSIENT"):
        save("res/Sol2D_test_0000.h5")
        save("res/Sol2D_test_0001.h5", 1, 0.02)
        print("Failure outcome, backend code: 1 0")
        sys.exit(1)
    save("res/Sol2D_test_0002.h5", 2, 0.04)
    if os.getenv("FINISH_AND_INTERRUPT"):
        os.kill(os.getppid(), signal.SIGKILL)
else:
    reject_puff = os.getenv("REJECT_PUFF")
    if (os.getenv("FAIL_STEADY") or (not physical_restart and not os.getenv("CAP_DIRECT"))
            or (reject_puff and puff == float(reject_puff))):
        print("Failure outcome, backend code: 1 0")
        sys.exit(1)
    if physical_restart:
        assert restart_step == 2
    save("res/Sol2D_test.h5")
    if os.getenv("CAP_STEADY") or os.getenv("CAP_DIRECT"):
        print("Warning: Newton iteration limit reached")
    else:
        print("Solution saved as checkpoint.")
print("Elapsed run-time = 1 seconds")
"""


def main():
    with tempfile.TemporaryDirectory(prefix="puff-fallback-") as name:
        root = Path(name)
        seed = root / "seed.h5"
        with h5py.File(seed, "w") as file:
            for key in ("mesh/T", "solution/u", "solution/q", "solution/u_tilde"):
                file[key] = [1]
            file["mesh/Ndim"] = [2]
            file["mesh/Nelems"] = [20]
            file["simulation_parameters/physics/puff"] = [100.0]
        (root / "mock.py").write_text(MOCK_HDG)
        (root / "param.txt").write_text(
            "&SWITCH_LST steady=.true., psdtime=.false., readMeshFromSol=.true., target_variable=2 /\n"
            "&INPUT_LST save_folder='old/', puff_path='inactive.h5', zeff_path='inactive.h5' /\n"
            "&ADAPT_LST max_elements=30 /\n"
            "&TIME_LST dt0=1e9, tfi=1e9 /\n"
            "&UTILS_LST freqsave=2 /\n"
            "&PHYS_LST puff=100 /\n"
        )
        ini = root / "scan.ini"
        ini.write_text(
            f"[scan]\nexe = mock.py\nparam = param.txt\nseed = seed.h5\n"
            f"output = output\nlower = 100\nupper = 110\nrelative_step = 0.1\n"
            f"min_relative_step = 0.1\nmax_relative_step = 0.1\n"
            f"launcher = {shlex.quote(sys.executable)}\n"
            "[fallback]\nenabled = true\nt_final = 0.04\ndt0 = 0.02\ndt_min = 0.001\ndt_max = 0.02\n"
        )
        output = root / "output"
        command = [sys.executable, str(TOOLS / "puff_scan.py"), "--config", str(ini)]

        def run(*options, check=True, **environment):
            return subprocess.run([*command, *options], env=dict(os.environ, **environment),
                                  check=check, capture_output=True, text=True)

        def read_state(where=output):
            return json.loads((where / "scan.json").read_text())

        preview = run("--dry-run")
        assert "would try 110" in preview.stdout and '"newton_predictor": true' in preview.stdout
        assert not output.exists()
        invalid = run("--step", "10", "--dry-run", check=False)
        assert invalid.returncode and "choose either absolute step settings" in invalid.stderr
        run("--max-attempts", "1")
        interrupted = run(check=False, INTERRUPT="1")
        assert interrupted.returncode == -9, interrupted.stderr
        intent = read_state()["branches"]["up"]["fallbacks"][0]
        assert intent["status"] == "transient_pending" and intent["puff"] == 110
        assert intent["seed"] == str(seed) and len(intent["launches"]) == 1
        preview = run("--dry-run").stdout
        assert "Sol2D_test_0001.h5 (0.02 s)" in preview and "Timestep proposal 0.02 s, horizon 0.04 s" in preview

        run("--max-attempts", "1", REQUIRE_RESUME="1")
        state = read_state()
        transient = state["attempts"][-1]
        assert transient["status"] == "transient_complete" and transient["time_seconds"] == .04
        assert transient["restart"] == str(output / intent["launches"][0] / "res" / "Sol2D_test_0001.h5")
        assert state["branches"]["up"]["puff"] == 100
        summary = [sys.executable, str(TOOLS / "summarize_puff_scan.py"), str(output), "--prune"]
        subprocess.run(summary, check=True)
        intermediate = Path(transient["restart"])
        endpoint = Path(transient["solution"])
        assert intermediate.is_file() and endpoint.is_file()
        run()
        state = read_state()
        assert [a["status"] for a in state["attempts"]] == ["rejected", "transient_complete", "accepted"]
        assert state["attempts"][-1]["reason"] == "steady_reconverged"
        assert state["attempts"][-1]["restart"] == transient["solution"]
        assert state["branches"]["up"]["puff"] == 110
        preview = subprocess.run([*summary, "--dry-run"], check=True, capture_output=True, text=True)
        assert f"Would remove {intermediate.relative_to(output)}" in preview.stdout
        assert f"Would remove {endpoint.relative_to(output)}" not in preview.stdout
        assert intermediate.is_file()
        for _ in range(2):
            subprocess.run(summary, check=True)
        with (output / "accepted" / "summary.csv").open() as stream:
            assert [row["reason"] for row in csv.DictReader(stream)] == ["initial checkpoint", "steady_reconverged"]
        assert endpoint.is_file() and not intermediate.exists()
        for launch in (endpoint.parent.parent, intermediate.parent.parent):
            assert (launch / "hdg.log").is_file() and (launch / "param.txt").is_file()

        alternate = root / "steady_iteration_limit"
        options = ["--output", str(alternate), "--upper", "120"]
        run(*options, "--max-attempts", "3", CAP_STEADY="1")
        state = read_state(alternate)
        steady = state["attempts"][-1]
        assert steady["status"] == "accepted" and steady["reason"] == "Newton iteration limit"
        branch = state["branches"]["up"]
        assert branch["fallbacks"][0]["status"] == "steady_iteration_limit"
        assert branch["puff"] == 110 and branch["checkpoint"] == steady["solution"]
        assert f"would try 120 from {steady['solution']}" in run(*options, "--dry-run").stdout
        subprocess.run([sys.executable, str(TOOLS / "summarize_puff_scan.py"), str(alternate)], check=True)
        with (alternate / "accepted" / "summary.csv").open() as stream:
            assert [row["reason"] for row in csv.DictReader(stream)] == ["initial checkpoint", "Newton iteration limit"]

        for outcome, variable in (("steady_retry_failed", "FAIL_STEADY"), ("transient_failed", "FAIL_TRANSIENT")):
            alternate = root / outcome
            run("--output", str(alternate), **{variable: "1"})
            state = read_state(alternate)
            assert state["branches"]["up"]["status"] == outcome and state["branches"]["up"]["puff"] == 100
            assert not any(a["status"] == "accepted" for a in state["attempts"])
            recovery = state["branches"]["up"]["fallbacks"][0]
            endpoint = Path(recovery["checkpoint"]["solution"])
            subprocess.run([sys.executable, str(TOOLS / "summarize_puff_scan.py"),
                            str(alternate), "--prune"], check=True)
            assert list(endpoint.parent.glob("*.h5")) == [endpoint]

        alternate = root / "finished_before_interruption"
        options = ["--output", str(alternate)]
        interrupted = run(*options, check=False, FINISH_AND_INTERRUPT="1")
        assert interrupted.returncode == -9
        assert "would retry steady at puff 110" in run(*options, "--dry-run").stdout
        run(*options, REQUIRE_RESUME="1")
        state = read_state(alternate)
        assert state["attempts"][-1]["reason"] == "steady_reconverged"
        assert len(state["branches"]["up"]["fallbacks"][0]["launches"]) == 1

        alternate = root / "legacy_steady"
        cli = [sys.executable, str(TOOLS / "puff_scan.py"), "--exe", str(root / "mock.py"),
               "--param", str(root / "param.txt"), "--seed", str(seed), "--launcher", shlex.quote(sys.executable)]
        legacy = [*cli, "--output", str(alternate), "--lower", "100", "--upper", "110"]
        environment = dict(os.environ, CAP_DIRECT="1")
        subprocess.run([*legacy, "--step", "1.25", "--max-attempts", "1"], env=environment,
                       check=True, capture_output=True)
        # An older scan could derive the same absolute step from its span.
        state = read_state(alternate)
        state["config"]["step"] = None
        (alternate / "scan.json").write_text(json.dumps(state))
        subprocess.run(legacy, env=environment, check=True, capture_output=True)
        state = read_state(alternate)
        assert "fallback" not in state["config"] and "relative_step" not in state["config"]
        assert all(attempt["reason"] == "Newton iteration limit" for attempt in state["attempts"])

        alternate = root / "relative_default"
        relative = [*cli, "--output", str(alternate), "--lower", "10", "--upper", "300", "--max-attempts", "3"]
        preview = subprocess.check_output([*relative, "--max-relative-step", "0.2", "--dry-run"], text=True)
        assert "would try 80" in preview and "would try 120" in preview
        for _ in range(2):
            subprocess.run(relative, env=dict(environment, REJECT_PUFF="130"), check=True, capture_output=True)
        state = read_state(alternate)
        assert state["config"]["relative_step"] == 0.30
        assert [attempt["status"] for attempt in state["attempts"]] == ["accepted", "rejected"] + ["accepted"] * 4
        assert all(math.isclose(attempt["puff"], puff) for attempt, puff in zip(
            state["attempts"], (70, 130, 38.5, 115, 12.5125, 140.875)))
    print("Puff scan config, fallback and resume passed")


if __name__ == "__main__":
    main()
