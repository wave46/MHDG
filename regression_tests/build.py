"""Build the required solver models and execution variants and record their provenance."""

from __future__ import annotations

import os
import shlex
import shutil
import subprocess
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from .documents import write_json_atomic
from .config import source_environment, RUNTIME_FILE, EXECUTIONS, build_key, solver_dimension, build_dimensions
from .support import BundleError, utc_now
from .files import file_identity


@dataclass(frozen=True)
class BuildResult:
    path: Path
    metadata_path: Path
    executables: dict[str, Path]


def build_solver(
    settings: dict[str, Any], repository_root: Path, jobs: int | None = None,
    *, requirements, newton_probe=False,
) -> BuildResult:
    """Build each selected variant once; return artifacts without writing settings."""
    # Deduplicate requirements; group by model, serial before MPI.
    selected = sorted(set(requirements), key=lambda item: (item[0], item[1] != "serial"))
    if not selected:
        raise BundleError("no solver builds required")
    observed = set(selected) if newton_probe is True else set(newton_probe or ())
    if observed - set(selected):
        raise BundleError("Newton observation variants must belong to the selected build")
    for model, execution in selected:
        build_key(model, execution)
    try:
        jobs = int(settings.get("MHDG_REGRESSION_BUILD_JOBS", "8")) if jobs is None else jobs
    except ValueError as exc:
        raise BundleError("build jobs must be a positive integer") from exc
    if type(jobs) is not int or jobs < 1:
        raise BundleError("build jobs must be a positive integer")
    repository_root = repository_root.resolve()
    library = repository_root / "lib"
    if not library.is_dir():
        raise BundleError(f"solver library directory does not exist: {library}")
    runtime = repository_root / "test" / RUNTIME_FILE
    if not runtime.is_file() or (repository_root / "src/HDG/triangle_fekete_nodes.inc").is_file():
        runtime = None
    root = settings.get("MHDG_REGRESSION_BUILD_ROOT")
    if root is None:
        run_root = settings.get("MHDG_REGRESSION_RUN_ROOT")
        if not run_root:
            raise BundleError("settings must define a build root or run root")
        root = str(Path(run_root) / "builds")
    build_root = Path(root).expanduser()
    if not build_root.is_absolute():
        raise BundleError("regression build root must be an absolute path")

    script = None
    environment = dict(os.environ)
    if configured := settings.get("MHDG_ENVIRONMENT_SCRIPT"):
        script, environment = source_environment(Path(configured).expanduser())
    revision = _capture(["git", "rev-parse", "HEAD"], repository_root).strip()
    changes = _capture(
        ["git", "status", "--porcelain=v1", "--untracked-files=all"], repository_root,
    ).splitlines()
    timestamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    build_id = f"{timestamp}-{revision[:8]}" + ("-dirty" if changes else "")
    directory = build_root.resolve() / build_id
    try:
        (directory / "bin").mkdir(parents=True)
        (directory / "logs").mkdir()
    except OSError as exc:
        raise BundleError(f"cannot create build directory {directory}: {exc}") from exc

    started = utc_now()
    commands = []
    executables = {}
    observed_executables = {}
    probe_records = {}
    # Existing objects/generated sources may come from a manual build with other
    # flags. An empty tree needs no clean; every serial/MPI transition does.
    clean_needed = any(
        any(library.glob(pattern))
        for pattern in ("*.o", "*.mod", "*.smod", "*.kmo", "*.F", "*.f90", "*.F90", "MHDG-*")
    )
    for model, execution in selected:
        variant, mode = build_key(model, execution), EXECUTIONS[execution]
        dimension = solver_dimension(model)
        target = f"MHDG-{model}-{mode}-{dimension}"
        libraries = ["PETSC=yes", "PASTIX=no"] if dimension == "3D" else []
        compile_command = [
            "make", f"-j{jobs}", f"MODE={mode}", "COMPTYPE=opt",
            f"MDL={model}", f"DIM={dimension}", *libraries,
            f"MHDG_GIT_COMMIT={revision}", f"MHDG_GIT_DIRTY={'true' if changes else 'false'}",
            f"MHDG_BUILD_ID={build_id}", target,
        ]
        steps = [["make", "clean"], compile_command] if clean_needed else [compile_command]
        commands.extend(steps)
        _run_logged(steps, library, environment, directory / "logs" / f"{model}-{execution}.log")
        source = library / target
        if not source.is_file() or not os.access(source, os.X_OK):
            raise BundleError(f"built {variant} executable was not produced: {source}")
        destination = directory / "bin" / target
        shutil.copy2(source, destination)
        if (model, execution) in observed:
            from .newton_probe import build_probe
            observed_destination = directory / "newton" / "bin" / target
            observed_destination.parent.mkdir(parents=True, exist_ok=True)
            probe_records[variant] = build_probe(
                repository_root, observed_destination, environment, compile_command[2:],
                directory / "logs" / f"{model}-{execution}-newton_probe.log",
            )
            observed_executables[variant] = observed_destination
        executables[variant] = destination
        clean_needed = True

    metadata_path = directory / "build_metadata.json"
    metadata = {
        "schema_version": 3,
        "build_id": build_id,
        "status": "completed",
        "started_utc": started,
        "finished_utc": utc_now(),
        "repository": {
            "root": str(repository_root), "revision": revision,
            "dirty": bool(changes), "changes": changes,
        },
        "profile": {
            "dimension": build_dimensions(executables),
            "compile_type": "opt", "jobs": jobs,
        },
        "commands": commands,
        "environment_script": _file_record(script) if script else None,
        "toolchain": {
            "make": _version(["make", "--version"], environment),
            "fortran_compiler": _version(["mpifort", "--version"], environment),
            "compiler_command": _version(["mpifort", "-show"], environment),
        },
        "artifacts": {name: _file_record(path) for name, path in executables.items()},
        "runtime_files": _stage_legacy_table(runtime, directory / "bin"),
    }
    if observed:
        observed_manifest = directory / "newton" / "build_metadata.json"
        observation = {
            **metadata,
            "profile": {**metadata["profile"], "dimension": build_dimensions(observed_executables)},
            "artifacts": {name: _file_record(path) for name, path in observed_executables.items()},
            "runtime_files": _stage_legacy_table(runtime, observed_manifest.parent / "bin"),
            "newton_probe": {"kind": "mixed_linear_residual_observation", "variants": probe_records},
        }
        write_json_atomic(observed_manifest, observation, "Newton observation build metadata")
        metadata["newton_probe"] = {"manifest": _file_record(observed_manifest)}
    write_json_atomic(metadata_path, metadata, "build metadata")
    return BuildResult(directory, metadata_path, executables)


def _stage_legacy_table(source, directory):
    if source is None:
        return {}
    destination = directory / RUNTIME_FILE
    shutil.copy2(source, destination)
    return {RUNTIME_FILE: _file_record(destination)}


def _file_record(path):
    return {"path": str(path.resolve()), **file_identity(path)}


def _run_logged(commands, directory, environment, log_path):
    environment = {**environment, "PWD": str(directory)}
    try:
        with log_path.open("w", encoding="utf-8") as log:
            for command in commands:
                rendered = shlex.join(command)
                print(f"build: {rendered}", flush=True)
                print(f"$ {rendered}", file=log, flush=True)
                with subprocess.Popen(
                    command, cwd=directory, env=environment, stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT, text=True, bufsize=1,
                ) as process:
                    for line in process.stdout:
                        print(line, end="")
                        log.write(line)
                    if process.wait() != 0:
                        raise BundleError(f"command failed; see {log_path}: {rendered}")
    except OSError as exc:
        raise BundleError(f"cannot run build; see {log_path}: {exc}") from exc


def _capture(command, directory, environment=None):
    try:
        return subprocess.run(
            command, cwd=directory, env=environment, check=True, capture_output=True, text=True,
        ).stdout
    except (OSError, subprocess.CalledProcessError) as exc:
        raise BundleError(f"cannot run {shlex.join(command)}") from exc


def _version(command, environment):
    try:
        lines = _capture(command, Path.cwd(), environment).splitlines()
        return lines[0] if lines else None
    except BundleError:
        return None
