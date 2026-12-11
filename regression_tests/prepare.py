"""Prepare isolated warm/cold runs from case-owned inputs and shared workflows."""

from __future__ import annotations

import tempfile
import math
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

from .catalog import load_case_definition, workflow_required_roles, load_layout
from .documents import write_json_direct
from .config import (bundle_root_from_settings, absolute_setting, solver_executable,
                     runtime_files, selected_mpi_launcher, solver_dimension)
from .bundles import validate_bundle_root, load_manifest, artifact_path
from .support import BundleError, IDENTIFIER_RE, utc_now, utc_run_id
from .parameters import render_parameter_file, read_selected_input_values
from .files import file_identity
from .equilibrium import trajectory_times, select_trajectory_frames


@dataclass(frozen=True)
class PreparedRun:
    path: Path
    command: list[str]
    omp_threads: int
    executable: Path
    runtime_files: dict[str, Path]


@dataclass(frozen=True)
class PreparedStage:
    stage_id: str
    restart_from: str
    run: PreparedRun


@dataclass(frozen=True)
class PreparedStagedRun:
    path: Path
    stages: list[PreparedStage]


PreparedExecution = PreparedRun | PreparedStagedRun


@dataclass(frozen=True)
class PreparationInputs:
    run_directory: Path
    executable: Path
    launcher: Path | None
    layout: dict[str, Any]
    artifacts: dict[str, Path]
    runtime_files: dict[str, Path]
    case: dict[str, Any]
    workflow_id: str
    workflow: dict[str, Any]
    layout_id: str
    bundle_root: Path
    manifest: dict[str, Any]
    requested_overrides: dict[str, bool | float | int | str]
    bootstrap_dependency: dict | None = None


def openmp_environment(threads: int) -> dict[str, str]:
    """Return deterministic OpenMP placement for one solver process."""
    return {
        "OMP_NUM_THREADS": str(threads),
        "OMP_PLACES": "cores",
        "OMP_PROC_BIND": "spread",
    }


def restart_path(dimension: str) -> Path:
    # The 3D reader recognizes Sol3D at the start of the command argument.
    return Path("Sol3D_restart.h5") if dimension == "3D" else Path("inputs/restart.h5")


def solver_command(
    run_directory: Path,
    executable: Path,
    launcher: Path | None,
    layout: dict[str, Any],
    restart: bool,
    dimension: str = "2D",
) -> list[str]:
    """Build the serial or MPI solver command for one prepared run."""
    arguments = [
        str(executable),
        str(run_directory / "inputs" / "mesh"),
    ]
    if restart:
        path = restart_path(dimension)
        arguments.append(str(path) if dimension == "3D" else str(run_directory / path.with_suffix("")))
    if launcher is None:
        return arguments
    return [
        str(launcher),
        "--bind-to",
        "core",
        "--map-by",
        f"slot:PE={layout['omp_threads']}",
        "-n",
        str(layout["mpi_ranks"]),
        *arguments,
    ]


def load_preparation_inputs(
    settings: dict[str, Any],
    case_id: str,
    workflow_id: str,
    layout_id: str,
    case_directory: Path,
    layouts_path: Path,
    run_id: str | None,
    validate_bundle: bool,
    requested_overrides: dict[str, bool | float | int | str] | None = None,
    artifact_overrides: dict[str, Path] | None = None,
    require_reference: bool = True,
    catalog=None,
    manifest=None,
) -> PreparationInputs:
    """Resolve the files and declarations needed to prepare one run."""
    catalog = {} if catalog is None else catalog
    bundle_root = bundle_root_from_settings(settings)
    manifest = manifest if manifest is not None else load_manifest(bundle_root, case_directory, case_id=case_id)
    if validate_bundle:
        validate_bundle_root(bundle_root, case_directory, manifest=manifest, catalog=catalog)

    case = load_case_definition(case_id, case_directory, catalog=catalog)
    workflow = case["workflows"].get(workflow_id)
    if workflow is None:
        raise BundleError(f"case {case_id} has no workflow {workflow_id}")
    layout_id = layout_id or workflow["layout"]
    layout = load_layout(layout_id, layouts_path, catalog=catalog)
    artifacts = _case_artifacts(
        bundle_root,
        workflow_id,
        manifest,
        workflow,
        artifact_overrides or {},
        require_reference,
    )
    bootstrap_dependency = None
    if case_id == "moving_equilibrium":
        from .moving_bootstrap import resolve_bootstrap
        artifacts["bootstrap"], bootstrap_dependency = resolve_bootstrap(
            artifacts["bootstrap"], settings, case_directory)

    run_root = absolute_setting(settings, "MHDG_REGRESSION_RUN_ROOT")
    executable = solver_executable(settings, layout["execution"], workflow["model"])
    runtime_inputs = runtime_files(executable)
    launcher = selected_mpi_launcher(settings) if layout["execution"] == "mpi" else None
    run_directory = _run_directory(
        run_root,
        case_id,
        workflow_id,
        layout_id,
        run_id or utc_run_id(),
    )
    return PreparationInputs(
        run_directory=run_directory,
        executable=executable,
        launcher=launcher,
        layout=layout,
        artifacts=artifacts,
        runtime_files=runtime_inputs,
        case=case,
        workflow_id=workflow_id,
        workflow=workflow,
        layout_id=layout_id,
        bundle_root=bundle_root,
        manifest=manifest,
        requested_overrides=dict(requested_overrides or {}),
        bootstrap_dependency=bootstrap_dependency,
    )


def _run_directory(
    run_root: Path,
    case_id: str,
    workflow_id: str,
    layout_id: str,
    run_id: str,
) -> Path:
    if not IDENTIFIER_RE.fullmatch(run_id):
        raise BundleError(f"invalid run identifier: {run_id}")
    run_directory = run_root / case_id / workflow_id / layout_id / run_id
    if run_directory.exists():
        raise BundleError(f"run directory already exists: {run_directory}")
    return run_directory


def _case_artifacts(
    bundle_root: Path,
    workflow_id: str,
    manifest: dict[str, Any],
    workflow: dict[str, Any],
    overrides: dict[str, Path],
    require_reference: bool,
) -> dict[str, Path]:
    paths = {}
    for role in workflow_required_roles(workflow, references=require_reference):
        if role in overrides:
            paths[role] = overrides[role].resolve(strict=True)
            if not paths[role].is_file():
                raise BundleError(f"producer input is not a file: {paths[role]}")
            continue
        try:
            artifact_id = manifest["roles"][role]
        except KeyError as exc:
            raise BundleError(
                f"bundle does not provide role {role} for workflow {workflow_id}"
            ) from exc
        relative_path = manifest["artifacts"][artifact_id]["path"]
        paths[role] = artifact_path(bundle_root, relative_path, f"workflow role {role}")
    return paths




COMMON_INPUT_LINKS = {
    "geometry": "geometry.geo",
    "equilibrium_magnetic_field": "equilibrium.h5",
}


@contextmanager
def temporary_run_directory(final_directory: Path) -> Iterator[Path]:
    """Build a run beside its destination and publish it atomically."""
    try:
        final_directory.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(
            prefix=f".{final_directory.name}.",
            dir=final_directory.parent,
        ) as workspace:
            staging = Path(workspace) / "run"
            staging.mkdir()
            yield staging
            staging.rename(final_directory)
    except OSError as exc:
        raise BundleError(
            f"cannot prepare run {final_directory}: {exc}"
        ) from exc


def _populate_run(staging: Path, inputs: PreparationInputs, overrides, stage=None):
    """Link immutable inputs and render parameter/transport overrides locally."""
    directory = staging / "inputs"
    directory.mkdir(parents=True)
    (staging / "outputs").mkdir()
    (staging / "res").mkdir()
    workflow, artifacts = inputs.workflow, inputs.artifacts
    moving = workflow.get("moving_equilibrium")
    if moving and stage is not None:
        raise BundleError("ME preparation requires a single warm-restart workflow")
    sources = {filename: artifacts[role] for role, filename in COMMON_INPUT_LINKS.items()
               if not moving or role == "geometry"}
    recipe = stage if stage is not None else workflow
    for role, filename in (
        (workflow.get("mesh"), "mesh.msh"),
        (recipe.get("transport"), "transport_model.nml"),
        (workflow.get("impurity_configuration"), "impurity_model.nml"),
    ):
        if role:
            sources[filename] = artifacts[role]
    if stage is None or stage["restart_from"] == "bundle":
        (staging / restart_path(solver_dimension(workflow["model"]))).symlink_to(artifacts[workflow["restart"]])
    if stage is None:
        if workflow.get("reference") in artifacts:
            sources["reference.h5"] = artifacts[workflow["reference"]]
        if moving and (check := moving.get("restart_check")):
            sources["restart_reference.h5"] = artifacts[check["reference"]]
    replacements = _parameter_replacements(inputs.run_directory)
    namelists = {"transport_model_path": "input_lst", "impurity_model_path": "input_lst",
                 **workflow.get("parameter_namelists", {}), **(stage or {}).get("parameter_namelists", {})}
    preparation = None
    omit_parameters = ()
    impurity_paths = {}
    if moving:
        paths, derived, preparation = _prepare_me_fields(staging, inputs, overrides)
        if preparation.get("time_mode"):
            omit_parameters = ("me", "tfi")
            overrides = {key: value for key, value in overrides.items() if key.lower() not in omit_parameters}
        replacements.update(paths)
        overrides = {**{key: value for key, value in overrides.items() if key.lower() not in derived}, **derived}
        namelists.update(me="switch_lst", steady="switch_lst", psdtime="switch_lst",
                         nts="time_lst", dt0="time_lst", tfi="time_lst")
        namelists.update({key: "time_lst" for key in (
            "time_mode", "time_units", "t_start", "t_final", "tis", "dt_min", "dt_max",
            "dt_reduce_on_failure", "dt_grow_on_easy", "dt_growth_factor", "dt_growth_easy_steps",
            "newton_predictor", "newton_predictor_rate_limit")})
        control_sources, control_paths, impurity_paths = _prepare_control_inputs(
            inputs, recipe, physical=bool(preparation.get("time_mode")))
        if inputs.bootstrap_dependency is not None:
            from .moving_bootstrap import prepare_bootstrap_controls
            generated, anchor = prepare_bootstrap_controls(
                artifacts["bootstrap"], artifacts, moving.get("controls", {}), directory)
            for relative in generated:
                control_sources.pop(Path(relative).name, None)
            preparation["generated_files"].update(generated)
            preparation["bootstrap_dependency"] = inputs.bootstrap_dependency
            preparation["bootstrap_controls"] = anchor
            overrides["puff"] = anchor["puff_particles_per_s"]
            namelists["puff"] = "phys_lst"
        sources.update(control_sources)
        replacements.update(control_paths)
        namelists.update({key: "input_lst" for key in control_paths})
    render_parameter_file(
        artifacts[recipe["parameters"]], staging / "param.txt",
        replacements, overrides, namelists, omit_parameters=omit_parameters,
    )
    switches = read_selected_input_values(
        staging / "param.txt", {"readMeshFromSol", "transport_1d", "impurity_radiation"},
    )
    restart = stage is None or stage["restart_from"] != "analytical"
    if switches.get("readmeshfromsol"):
        if not restart:
            raise BundleError("readMeshFromSol requires a restart, not analytical initialization")
        sources.pop("mesh.msh", None)
    elif "mesh.msh" not in sources:
        raise BundleError("readMeshFromSol is not enabled: declare a mesh input")
    for switch, filename in (("transport_1d", "transport_model.nml"),
                             ("impurity_radiation", "impurity_model.nml")):
        if switches.get(switch) and filename not in sources:
            raise BundleError(f"{switch} is enabled but {filename} has no declared input")
        if not switches.get(switch):
            sources.pop(filename, None)
    transport_overrides = {**workflow.get("transport_overrides", {}),
                           **(stage or {}).get("transport_overrides", {})}
    for filename, source in sources.items():
        if filename == "transport_model.nml" and transport_overrides:
            render_parameter_file(source, directory / filename, {}, transport_overrides,
                                  {key: "transport_model_1d_lst" for key in transport_overrides})
        elif moving and filename == "impurity_model.nml":
            existing = read_selected_input_values(source, {"impurity_concentration_path"})
            if existing.get("impurity_concentration_path") and not impurity_paths:
                raise BundleError("ME impurity schedule requires a declared input")
            render_parameter_file(source, directory / filename, impurity_paths, {},
                                  {key: "impurity_radiation_lst" for key in impurity_paths})
        else:
            (directory / filename).symlink_to(source)
    for filename, source in inputs.runtime_files.items():
        (staging / filename).symlink_to(source)
    return overrides, preparation


def _prepare_control_inputs(inputs, recipe, *, physical):
    """Resolve declared schedules; physical recipes use constants for omitted ones."""
    controls = inputs.workflow["moving_equilibrium"].get("controls", {})
    sources, paths, impurity_paths = {}, {}, {}
    if physical:
        paths = {f"{name}_path": "" for name in ("puff", "target_density", "zeff")}
        impurity_paths["impurity_concentration_path"] = ""
    else:
        template = read_selected_input_values(inputs.artifacts[recipe["parameters"]],
            {f"{name}_path" for name in ("puff", "target_density", "zeff")})
        if any(value and key[:-5] not in controls for key, value in template.items()):
            raise BundleError("ME control paths require declared inputs")
    for name, role in controls.items():
        filename = f"{name}.h5"
        sources[filename] = inputs.artifacts[role]
        owner = impurity_paths if name == "impurity_concentration" else paths
        owner[f"{name}_path"] = inputs.run_directory / "inputs" / filename
    return sources, paths, impurity_paths


def _prepare_me_fields(staging, inputs, overrides):
    """Select initial/endpoint frames into one trajectory at the prescribed dt."""
    if {key.lower(): value for key, value in overrides.items()}.get("time_mode", "legacy") != "legacy":
        return _prepare_physical_fields(staging, inputs, overrides)
    import h5py
    import numpy as np
    from .compare_fixed import required_scalar
    from .support import ComparisonError

    moving = inputs.workflow["moving_equilibrium"]
    source = inputs.artifacts[moving["series"]]
    times = trajectory_times(source)
    dt = moving.get("time_step_s", times[1]-times[0] if len(times) > 1 else 0.)
    if not math.isfinite(dt) or dt <= 0 or not math.isclose(times[0], 0., abs_tol=1e-12):
        raise BundleError("ME trajectory requires a positive timestep and initial time zero")
    last_step = math.floor((times[-1] + 1e-12) / dt)
    values = {key.lower(): value for key, value in overrides.items()}
    steps = values.get("nts", last_step)
    if isinstance(steps, bool) or not isinstance(steps, int) or not 1 <= steps <= last_step:
        raise BundleError("ME nts must be an integer within the canonical series duration")
    if {"dt0", "tfi"} & values.keys() or values.get("me") is False:
        raise BundleError("ME timestep determines dt0/tfi and requires me=true")
    indices = []
    for endpoint in np.arange(steps+1)*dt:
        index = int(np.argmin(abs(times-endpoint)))
        if not math.isclose(times[index], endpoint, rel_tol=1e-10, abs_tol=1e-12):
            raise BundleError("ME supplied timestamps must include every prescribed endpoint")
        indices.append(index)
    target = staging / "inputs/equilibrium.h5"
    try:
        with h5py.File(inputs.artifacts[inputs.workflow["restart"]]) as handle:
            scale = required_scalar(handle, "simulation_parameters/adimensionalization", "time_scale")
            # Static bootstraps start a new ME clock; real ME checkpoints keep it.
            saved_step = (required_scalar(handle, "simulation_parameters/time", "Current_time_step_number")
                          if "simulation_parameters/time/Current_time_step_number" in handle else 0)
            saved_me = (required_scalar(handle, "simulation_parameters/switches", "ME")
                        if "simulation_parameters/switches/ME" in handle else 0)
            initial_step = saved_step if saved_me or saved_step > 1 else 0
            if int(initial_step) != initial_step or not 0 <= initial_step < steps:
                raise BundleError("ME restart step must precede the requested final step")
            initial_step = int(initial_step)
            if initial_step:
                saved_time = required_scalar(handle, "simulation_parameters/time", "Current_time") * scale
                if not math.isclose(saved_time, initial_step * dt, rel_tol=1e-10, abs_tol=1e-12):
                    raise BundleError("ME restart time differs from the selected constant timestep sequence")
        if not math.isfinite(scale) or scale <= 0:
            raise BundleError("ME bootstrap time_scale must be positive and finite")
        select_trajectory_frames(source, target, indices)
        _check_me_controls(inputs, steps * dt)
    except (OSError, KeyError, ValueError, TypeError, IndexError, ComparisonError) as exc:
        raise BundleError(f"cannot prepare ME fields: {exc}") from exc
    paths = {"field_path": inputs.run_directory / "inputs/equilibrium.h5", "jtor_path": ""}
    record = {"source_manifest": file_identity(inputs.bundle_root / "manifest.json"),
              "time_step_s": dt, "initial_step": initial_step,
              "canonical_frames": [index+1 for index in indices],
              "generated_files": {"inputs/equilibrium.h5": file_identity(target)}}
    return paths, {"me": True, "nts": steps, "dt0": dt / scale, "tfi": steps * dt / scale}, record


def _prepare_physical_fields(staging, inputs, overrides):
    """Prepare physical-time inputs without equating accepted steps with frames."""
    from .support import ComparisonError

    moving = inputs.workflow["moving_equilibrium"]
    values = {key.lower(): value for key, value in overrides.items()}
    mode = values["time_mode"]
    if mode not in {"fixed", "prescribed", "adaptive"}:
        raise BundleError("unknown physical time_mode")
    if values.get("time_units", "seconds") != "seconds" or {"dt0", "tfi"} & values.keys():
        raise BundleError("physical regression recipes use seconds and derive dt0/tfi")
    start, final = values.get("t_start", 0.), values.get("t_final")
    dt = moving.get("time_step_s")
    if not all(isinstance(v, (int, float)) and math.isfinite(v) for v in (start, final, dt)) or not dt > 0 or final <= start:
        raise BundleError("physical recipes require finite t_start < t_final and positive time_step_s")
    source = inputs.artifacts[moving["series"]]
    times = trajectory_times(source)
    try:
        initial_step, initial_time = _physical_restart_clock(inputs.artifacts[inputs.workflow["restart"]], start)
        if (not math.isfinite(initial_step) or initial_step != int(initial_step) or initial_step < 0
                or not math.isfinite(initial_time) or not start <= initial_time < final):
            raise BundleError("physical restart must have a nonnegative accepted step and precede t_final")
        indices = _physical_frame_indices(times, moving, mode, initial_time, final, dt)
        target = staging / "inputs/equilibrium.h5"
        select_trajectory_frames(source, target, indices)
        _check_me_controls(inputs, final, initial_time)
    except (OSError, KeyError, ValueError, TypeError, IndexError, ComparisonError) as exc:
        raise BundleError(f"cannot prepare physical-time fields: {exc}") from exc
    record = {"source_manifest": file_identity(inputs.bundle_root / "manifest.json"),
              "time_mode": mode, "time_step_s": dt, "initial_step": int(initial_step),
              "initial_time_s": initial_time, "final_time_s": final,
              "equilibrium_times_s": [float(times[index]) for index in indices],
              "canonical_frames": [index+1 for index in indices],
              "generated_files": {"inputs/equilibrium.h5": file_identity(target)}}
    paths = {"field_path": inputs.run_directory / "inputs/equilibrium.h5", "jtor_path": ""}
    derived = {"steady": False, "psdtime": False,
               "time_units": "seconds", "dt0": dt, "tis": 1}
    return paths, derived, record


def _physical_restart_clock(path, start):
    """Mirror the solver's steady-seed versus physical-checkpoint classification."""
    import h5py
    from .compare_fixed import required_scalar

    with h5py.File(path) as handle:
        group = "simulation_parameters"
        def optional(key, default=None):
            return required_scalar(handle, group, key) if f"{group}/{key}" in handle else default
        physical = optional("time/Physical_time_evolution")
        if physical is None:
            steady, pseudo = optional("switches/steady"), optional("switches/psdtime")
            physical = (not steady and not pseudo and
                        (steady is not None and pseudo is not None or optional("switches/ME", 0) != 0))
        if not physical:
            return 0, start
        step = required_scalar(handle, group, "time/Current_time_step_number")
        seconds = optional("time/Current_time_seconds")
        if seconds is None:
            seconds = (required_scalar(handle, group, "time/Current_time") *
                       required_scalar(handle, group, "adimensionalization/time_scale"))
        return step, seconds


def _physical_frame_indices(times, moving, mode, initial, final, dt):
    """Select a fixed frame, prescribed cadence, or the full interpolation series."""
    import numpy as np

    def supplied_frame(time):
        index = int(np.argmin(abs(times-time)))
        if not math.isclose(times[index], time, rel_tol=1e-10, abs_tol=1e-12):
            raise BundleError("requested equilibrium time must select a supplied frame")
        return index
    if "equilibrium_time_s" in moving:
        if mode == "prescribed":
            raise BundleError("prescribed stepping requires a trajectory, not a fixed equilibrium")
        return [supplied_frame(moving["equilibrium_time_s"])]
    if times[0] > initial + 1e-12 or times[-1] < final - 1e-12:
        raise BundleError("equilibrium trajectory does not cover the physical run")
    if mode == "prescribed":
        # Include the bracket above a shortened final interval. Numerical
        # substeps are interpolated and do not need their own supplied frames.
        count = math.ceil((final-times[0])/dt - 1e-10)
        return [supplied_frame(times[0]+number*dt) for number in range(count+1)]
    return list(range(len(times)))


def _check_me_controls(inputs, last_load_time, first_load_time=0.):
    """Check supplied curves cover the prescribed physical endpoints."""
    import h5py
    from .compare_fixed import required_array

    for name, role in inputs.workflow["moving_equilibrium"].get("controls", {}).items():
        with h5py.File(inputs.artifacts[role]) as handle:
            times = required_array(handle, "", "time")
            if (times.ndim != 1 or len(times) < 2 or not all(math.isfinite(t) for t in times)
                    or any(a >= b for a, b in zip(times[:-1], times[1:]))
                    or times[0] > first_load_time + 1e-12 or times[-1] < last_load_time - 1e-12):
                raise BundleError("ME control times must cover all timestep endpoints")


def _parameter_replacements(final_directory: Path) -> dict[str, Path | str]:
    inputs = final_directory / "inputs"
    return {
        "transport_model_path": inputs / "transport_model.nml",
        "impurity_model_path": inputs / "impurity_model.nml",
        "field_path": inputs / "equilibrium.h5",
        "jtor_path": "",
        "geometry_path": inputs / "geometry.geo",
        "save_folder": f"{final_directory / 'outputs'}/",
    }


def write_run_plan(
    staging_directory: Path,
    inputs: PreparationInputs,
    command: list[str],
    stage: dict[str, Any] | None = None,
    applied_overrides: dict[str, Any] | None = None,
    input_preparation: dict[str, Any] | None = None,
) -> None:
    """Write the plan for one warm run or one workflow stage."""
    plan = _base_plan(inputs, inputs.run_directory, command=command)
    if stage is not None:
        plan["stage_id"] = stage["id"]
        plan["restart_from"] = stage["restart_from"]
    if applied_overrides is not None:
        plan["parameter_overrides"] = applied_overrides
    if input_preparation is not None:
        plan["moving_equilibrium_inputs"] = input_preparation
    transport_overrides = {**inputs.workflow.get("transport_overrides", {}),
                           **(stage or {}).get("transport_overrides", {})}
    if transport_overrides:
        plan["transport_overrides"] = transport_overrides
    write_json_direct(staging_directory / "run_plan.json", plan)


def write_staged_plan(
    staging_directory: Path,
    inputs: PreparationInputs,
    stages: list[PreparedStage],
) -> None:
    """Write the parent plan describing every prepared workflow stage."""
    plan = _base_plan(
        inputs,
        inputs.run_directory,
        workflow_kind=inputs.workflow["type"],
    )
    plan["stages"] = [
        {
            "stage_id": stage.stage_id,
            "restart_from": stage.restart_from,
            "working_directory": str(stage.run.path),
            "command": stage.run.command,
            "parameter_overrides": parameter_overrides(
                inputs.workflow,
                inputs.workflow["stages"][index],
                inputs.requested_overrides,
            ),
        }
        for index, stage in enumerate(stages)
    ]
    write_json_direct(staging_directory / "run_plan.json", plan)


def parameter_overrides(
    workflow: dict[str, Any],
    stage: dict[str, Any],
    requested: dict[str, bool | float | int | str] | None = None,
) -> dict[str, Any]:
    """Merge workflow-wide and stage-specific parameter values."""
    return {
        **workflow.get("parameter_overrides", {}),
        **stage.get("parameter_overrides", {}),
        **(requested or {}),
    }


def _base_plan(
    inputs: PreparationInputs,
    run_directory: Path,
    workflow_kind: str | None = None,
    command: list[str] | None = None,
) -> dict[str, Any]:
    return {
        "schema_version": 2, "created_utc": utc_now(),
        "case_id": inputs.case["case_id"], "workflow_id": inputs.workflow_id,
        **({"workflow_kind": workflow_kind} if workflow_kind is not None else {}),
        "layout_id": inputs.layout_id, "layout": inputs.layout, "model": inputs.workflow["model"],
        "working_directory": str(run_directory),
        "environment": openmp_environment(inputs.layout["omp_threads"]),
        **({"command": command} if command is not None else {}),
        "bundle": {
            "root": str(inputs.bundle_root), "bundle_id": inputs.manifest["bundle_id"],
            "bundle_version": inputs.manifest["bundle_version"],
        },
        "artifacts": {role: str(path) for role, path in sorted(inputs.artifacts.items())},
        "runtime_files": {name: str(path) for name, path in sorted(inputs.runtime_files.items())},
    }



def prepare_warm_run(inputs: PreparationInputs) -> PreparedRun:
    """Prepare one warm-restart run, with a reference when declared."""
    overrides = {
        **inputs.workflow.get("parameter_overrides", {}),
        **inputs.requested_overrides,
    }
    command = solver_command(
        inputs.run_directory,
        inputs.executable,
        inputs.launcher,
        inputs.layout,
        restart=True,
        dimension=solver_dimension(inputs.workflow["model"]),
    )
    with temporary_run_directory(inputs.run_directory) as staging:
        applied, preparation = _populate_run(staging, inputs, overrides)
        write_run_plan(staging, inputs, command, applied_overrides=applied, input_preparation=preparation)
    return _prepared_run(inputs, command)


def prepare_staged_run(inputs: PreparationInputs) -> PreparedStagedRun:
    """Prepare every stage, starting analytically or from a bundle restart."""
    prepared_stages = []
    with temporary_run_directory(inputs.run_directory) as staging:
        (staging / "inputs").mkdir()
        (staging / "stages").mkdir()
        reference_role = inputs.workflow.get("reference")
        if reference_role in inputs.artifacts:
            (staging / "inputs" / "reference.h5").symlink_to(
                inputs.artifacts[reference_role]
            )
        for index, stage in enumerate(inputs.workflow["stages"], start=1):
            prepared_stages.append(_prepare_stage(inputs, staging, index, stage))
        write_staged_plan(staging, inputs, prepared_stages)
    return PreparedStagedRun(inputs.run_directory, prepared_stages)


def _prepare_stage(
    inputs: PreparationInputs,
    staging: Path,
    index: int,
    stage: dict[str, Any],
) -> PreparedStage:
    directory_name = f"{index:02d}_{stage['id']}"
    stage_directory = inputs.run_directory / "stages" / directory_name
    staging_stage = staging / "stages" / directory_name
    command = solver_command(
        stage_directory,
        inputs.executable,
        inputs.launcher,
        inputs.layout,
        restart=stage["restart_from"] != "analytical",
        dimension=solver_dimension(inputs.workflow["model"]),
    )
    overrides = parameter_overrides(
        inputs.workflow,
        stage,
        inputs.requested_overrides,
    )
    stage_inputs = replace(inputs, run_directory=stage_directory)
    _populate_run(staging_stage, stage_inputs, overrides, stage)
    write_run_plan(
        staging_stage,
        stage_inputs,
        command,
        stage,
        applied_overrides=overrides,
    )
    return PreparedStage(
        stage["id"],
        stage["restart_from"],
        _prepared_run(stage_inputs, command),
    )


def _prepared_run(
    inputs: PreparationInputs,
    command: list[str],
) -> PreparedRun:
    return PreparedRun(
        inputs.run_directory,
        command,
        inputs.layout["omp_threads"],
        inputs.executable,
        inputs.runtime_files,
    )


def prepare_run(
    settings: dict[str, Any],
    case_id: str,
    workflow_id: str,
    layout_id: str,
    case_dir: Path,
    layouts_path: Path,
    run_id: str | None = None,
    validate_bundle: bool = True,
    requested_overrides: dict[str, bool | float | int | str] | None = None,
    *, artifact_overrides: dict[str, Path] | None = None,
    require_reference: bool = True,
    catalog=None,
    manifest=None,
) -> PreparedExecution:
    """Create one validated, isolated run or staged workflow directory."""
    inputs = load_preparation_inputs(
        settings,
        case_id,
        workflow_id,
        layout_id,
        case_dir,
        layouts_path,
        run_id,
        validate_bundle,
        requested_overrides,
        artifact_overrides,
        require_reference,
        catalog,
        manifest,
    )
    workflow_kind = inputs.workflow["type"]
    if workflow_kind == "warm_same_state":
        return prepare_warm_run(inputs)
    if workflow_kind in {"staged_fixed_mesh", "staged_adaptive_mesh"}:
        return prepare_staged_run(inputs)
    raise BundleError(
        f"run preparation does not support workflow kind {workflow_kind}"
    )
