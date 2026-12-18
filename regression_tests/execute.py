"""Execute prepared workflows, recording outputs, provenance and stage failures."""

from __future__ import annotations

import os
import re
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .compare_common import OUTPUT_RE, select_candidate
from .compare_fixed import check_output_contract
from .documents import load_json, write_json_atomic
from .config import source_environment, verify_executable, solver_dimension
from .support import BundleError, ComparisonError, HarnessError, utc_now
from .files import file_identity
from .prepare import PreparedExecution, PreparedRun, PreparedStagedRun, openmp_environment, restart_path


@dataclass(frozen=True)
class RunResult:
    path: Path
    status: str
    exit_code: int | None
    duration_seconds: float
    hdf5_outputs: list[str]
    selected_output: Path | None


def execute_prepared(prepared: PreparedExecution, settings: dict[str, Any]) -> RunResult:
    """Run one warm command or a sequential cold workflow."""
    if isinstance(prepared, PreparedStagedRun):
        return _execute_staged(prepared, settings)
    return _execute_run(prepared, settings)


def _execute_run(prepared: PreparedRun, settings: dict[str, Any]) -> RunResult:
    plan = load_json(prepared.path / "run_plan.json", "run plan")
    identity = verify_executable(settings, plan["model"], plan["layout"]["execution"], prepared.executable)
    script = None
    environment = dict(os.environ)
    if configured := settings.get("MHDG_ENVIRONMENT_SCRIPT"):
        script = Path(configured).expanduser()
        if not script.is_absolute():
            raise BundleError("MHDG_ENVIRONMENT_SCRIPT must be an absolute path")
        script, environment = source_environment(script)
    openmp = openmp_environment(prepared.omp_threads)
    environment.update(openmp)

    # Capture input identities before the process can change any files.
    provenance = {
        "environment": {
            **openmp,
            "setup_script": _file_record(script, str(script)) if script else None,
        },
        "executable": _file_record(prepared.executable, str(prepared.executable)),
        "runtime_files": {
            name: _file_record(path, str(path))
            for name, path in sorted(prepared.runtime_files.items())
        },
        "solver": {
            "build_manifest": _optional_file_record(settings, "MHDG_BUILD_MANIFEST"),
        },
    }
    started_utc = utc_now()
    started_clock = time.monotonic()
    exit_code = None
    launch_error = None
    try:
        with (prepared.path / "stdout.log").open("w", encoding="utf-8") as stdout, (
            prepared.path / "stderr.log"
        ).open("w", encoding="utf-8") as stderr:
            process = subprocess.run(
                prepared.command, cwd=prepared.path, env=environment,
                stdout=stdout, stderr=stderr, check=False,
            )
        exit_code = process.returncode
    except OSError as exc:
        launch_error = str(exc)
    duration = time.monotonic() - started_clock

    outputs = [
        _file_record(path, path.relative_to(prepared.path).as_posix())
        for path in sorted((prepared.path / "outputs").rglob("*"))
        if path.is_file()
    ]
    hdf5_outputs = [record["path"] for record in outputs if record["path"].endswith(".h5")]
    fatal_messages = _fatal_log_messages(prepared.path, missing_ok=launch_error is not None)
    if launch_error is not None:
        status = "launch_failed"
    elif exit_code != 0:
        status = "solver_failed"
    elif fatal_messages:
        status = "solver_reported_error"
    elif not hdf5_outputs:
        status = "missing_hdf5_output"
    else:
        status = "completed"
    metadata = {
        "schema_version": 2,
        "status": status,
        "started_utc": started_utc,
        "finished_utc": utc_now(),
        "duration_seconds": duration,
        "exit_code": exit_code,
        "launch_error": launch_error,
        "fatal_log_messages": fatal_messages,
        "working_directory": str(prepared.path),
        "command": prepared.command,
        "logs": {"stdout": "stdout.log", "stderr": "stderr.log"},
        **provenance,
        "output_files": outputs,
        "hdf5_outputs": hdf5_outputs,
    }
    candidate = None
    if status == "completed":
        try:
            candidate = select_candidate(prepared.path, metadata)
            contract = check_output_contract(candidate, prepared.path, plan["model"], identity, plan.get("parameter_overrides", {}))
            metadata["output_contract"] = contract
            if contract["status"] != "passed":
                status = "output_contract_failed"
        except ComparisonError as exc:
            status = "output_selection_failed"
            metadata["output_contract"] = {"status": "failed", "failures": [str(exc)]}
        except BundleError as exc:
            status = "output_contract_failed"
            metadata["output_contract"] = {"status": "failed", "failures": [str(exc)]}
        metadata["status"] = status
    write_json_atomic(prepared.path / "run_metadata.json", metadata, "run metadata")
    return RunResult(prepared.path, status, exit_code, duration, hdf5_outputs, candidate)


def _execute_staged(prepared: PreparedStagedRun, settings: dict[str, Any]) -> RunResult:
    started_utc = utc_now()
    started_clock = time.monotonic()
    records = [
        {
            "stage_id": stage.stage_id,
            "restart_from": stage.restart_from,
            "run_directory": str(stage.run.path),
            "status": "not_run",
            "exit_code": None,
            "duration_seconds": None,
            "selected_hdf5": None,
        }
        for stage in prepared.stages
    ]
    selected_output = None
    last_result = None
    status = "completed"
    for index, (stage, record) in enumerate(zip(prepared.stages, records), start=1):
        if stage.restart_from == "previous_stage":
            if selected_output is None:
                raise BundleError(f"stage {stage.stage_id} has no restart source")
            try:
                plan = load_json(stage.run.path / "run_plan.json", "run plan")
                (stage.run.path / restart_path(solver_dimension(plan["model"]))).symlink_to(selected_output)
            except OSError as exc:
                raise BundleError(f"cannot link restart for {stage.run.path.name}: {exc}") from exc
        print(f"stage {index}/{len(prepared.stages)}: {stage.stage_id}", flush=True)
        last_result = _execute_run(stage.run, settings)
        status = last_result.status
        record.update(
            status=status, exit_code=last_result.exit_code,
            duration_seconds=last_result.duration_seconds,
        )
        if status != "completed":
            break
        selected_output = last_result.selected_output
        record["selected_hdf5"] = str(selected_output)

    if last_result is not None:
        for filename in ("stdout.log", "stderr.log"):
            link = prepared.path / filename
            try:
                link.symlink_to((last_result.path / filename).relative_to(prepared.path))
            except OSError as exc:
                raise BundleError(f"cannot link workflow log {link}: {exc}") from exc
    hdf5_outputs = (
        [selected_output.relative_to(prepared.path).as_posix()]
        if status == "completed" and selected_output is not None else []
    )
    duration = time.monotonic() - started_clock
    exit_code = last_result.exit_code if last_result else None
    metadata = {
        "schema_version": 2,
        "status": status,
        "started_utc": started_utc,
        "finished_utc": utc_now(),
        "duration_seconds": duration,
        "exit_code": exit_code,
        "working_directory": str(prepared.path),
        "logs": {"stdout": "stdout.log", "stderr": "stderr.log"},
        "stages": records,
        "hdf5_outputs": hdf5_outputs,
    }
    write_json_atomic(prepared.path / "run_metadata.json", metadata, "run metadata")
    return RunResult(prepared.path, status, exit_code, duration, hdf5_outputs,
                     selected_output if status == "completed" else None)


def final_execution(directory: Path, metadata: dict[str, Any]) -> tuple[Path, dict[str, Any]]:
    """Read final-stage observations from their owner, without copying them upward."""
    if not metadata.get("stages"):
        return directory, metadata
    directory = Path(metadata["stages"][-1]["run_directory"])
    return directory, load_json(directory / "run_metadata.json", "final stage metadata")


def _file_record(path: Path, display_path: str) -> dict[str, Any]:
    return {"path": display_path, **file_identity(path)}


def _optional_file_record(settings: dict[str, Any], key: str) -> dict[str, Any] | None:
    if not (value := settings.get(key)):
        return None
    path = Path(value).expanduser()
    if not path.is_absolute() or not path.is_file():
        raise BundleError(f"{key} must be an absolute path to a file")
    return _file_record(path, str(path))


def _fatal_log_messages(run_directory: Path, *, missing_ok: bool = False) -> list[str]:
    """Catch solver input/numerical stops even on zero exit; bound the report."""
    messages = []
    for filename in ("stdout.log", "stderr.log"):
        path = run_directory / filename
        if missing_ok and not path.is_file():
            continue  # Opening a log may itself have failed during launch.
        messages.extend(_unrecovered_log_stops(path))
        if len(messages) >= 20:
            return messages[:20]
    return messages


def _unrecovered_log_stops(path: Path) -> list[str]:
    """A refinement stop is recovered only after retry and an accepted-step save."""
    fatal_markers = ("Error opening source file:", "Error opening destination file:",
                     "Error   : Unable to open file", "Problem in the time advancing scheme")
    refinement_markers = ("NR refinement recovery stopped:", "Oscillation refinement stopped:")
    detected_stops, current_trial_failures, pending_recovery_failures, recovered_lines = [], [], [], set()
    step = None
    with path.open("r", encoding="utf-8", errors="replace") as stream:
        for number, line in enumerate(stream, start=1):
            if match := re.search(r"Time iteration\s*=\s*(\d+)", line):
                next_step = int(match[1])
                if next_step != step:
                    pending_recovery_failures.clear()
                current_trial_failures.clear()
                step = next_step
            if any(marker in line for marker in refinement_markers):
                detected_stops.append((number, line.rstrip()))
                current_trial_failures.append(number)
            elif any(marker in line for marker in fatal_markers):
                detected_stops.append((number, line.rstrip()))
            # Recovery is printed by rank zero to stdout. Stderr errors retain
            # their fatal meaning, irrespective of stdout's later progress.
            if path.name != "stdout.log" or step is None:
                continue
            if re.match(r"\s*TIMESTEP REJECTED \(\d+\):", line):
                pending_recovery_failures.extend(current_trial_failures)
                current_trial_failures.clear()
            if match := OUTPUT_RE.search(line):
                if "_NR" not in Path(match[1].strip()).name:
                    recovered_lines.update(pending_recovery_failures)
                    pending_recovery_failures.clear()
    return [f"{path.name}:{number}: {line}" for number, line in detected_stops if number not in recovered_lines]


def reusable_outputs(directory):
    """Use per-run output identities; no suite-level copies or stage retries."""
    try:
        metadata = load_json(directory / "run_metadata.json", "run metadata")
        if metadata.get("status") != "completed":
            return False
        if metadata.get("stages"):
            return all(stage.get("status") == "completed" and reusable_outputs(Path(stage["run_directory"]))
                       for stage in metadata["stages"])
        return outputs_unchanged(directory, metadata)
    except (HarnessError, OSError, KeyError, TypeError):
        return False


def outputs_unchanged(directory, metadata):
    """Check recorded output identities independently of the scientific outcome."""
    try:
        outputs = metadata.get("output_files", [])
        return bool(outputs) and bool(metadata.get("hdf5_outputs")) and all(
            file_identity(directory / item["path"]) == {key: item[key] for key in ("sha256", "size_bytes")}
            for item in outputs
        )
    except (HarnessError, OSError, KeyError, TypeError):
        return False


def execution_failures(directory):
    """Read output-contract failures from the last attempted execution."""
    metadata = load_json(directory / "run_metadata.json", "run metadata")
    if metadata.get("stages"):
        attempted = [stage for stage in metadata["stages"] if stage["status"] != "not_run"]
        if attempted:
            metadata = load_json(Path(attempted[-1]["run_directory"]) / "run_metadata.json", "stage metadata")
    return metadata.get("output_contract", {}).get("failures", [])
