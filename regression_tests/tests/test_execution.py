"""Process outcomes and restart propagation, using tiny executable fixtures."""

import json
import shutil
from dataclasses import replace

import pytest
import h5py
import shlex
import sys

from regression_tests.execute import execute_prepared, final_execution
from regression_tests.prepare import prepare_run
from regression_tests.support import BundleError
from regression_tests.tests.fixtures.harness import create_harness, run_command


@pytest.fixture
def harness(tmp_path):
    return create_harness(tmp_path, solver=SOLVER, include_provenance=True)


def run(harness, workflow="warm", layout="serial_omp1"):
    completed = run_command(
        "run", "legacy_case", workflow, "--settings", str(harness.settings),
        "--layout", layout, "--run-id", "execution-test", catalog=harness.catalog,
    )
    directory = harness.run_directory(workflow, layout, "execution-test")
    metadata = json.loads((directory / "run_metadata.json").read_text())
    return completed, directory, metadata


def test_parallel_logs_environment_and_provenance(harness):
    completed, directory, metadata = run(harness, layout="mpi4_omp4")
    assert completed.returncode == 0, completed.stderr
    assert (directory / "stdout.log").read_text() == "solver stdout\n"
    assert (directory / "stderr.log").read_text() == "solver stderr\n"
    for filename, value in {
        "mpi_ranks": "4", "omp_threads": "4", "omp_places": "cores",
        "omp_proc_bind": "spread", "environment": "loaded",
    }.items():
        assert (directory / f"outputs/{filename}.txt").read_text() == value + "\n"
    assert metadata["status"] == "completed"
    assert metadata["solver"]["build_manifest"]["path"] == str(harness.build_manifest)
    assert metadata["hdf5_outputs"] == ["outputs/result.h5"]
    assert metadata["executable"]["path"] == str(harness.parallel_executable)


@pytest.mark.parametrize("solver,workflow,status,exit_code", [
    ("no_output", "warm", "missing_hdf5_output", 0),
    ("file_error", "cold_adaptive", "solver_reported_error", 0),
])
def test_solver_outcomes(harness, solver, workflow, status, exit_code):
    harness.install_solver({
        "no_output": NO_OUTPUT_SOLVER,
        "file_error": FATAL_FILE_ERROR_SOLVER,
    }[solver], "serial")
    completed, directory, metadata = run(harness, workflow)
    assert completed.returncode == 1
    assert metadata["status"] == status
    assert metadata["exit_code"] == exit_code
    if solver == "file_error":
        first = json.loads((directory / "stages/01_initial/run_metadata.json").read_text())
        assert len(first["fatal_log_messages"]) == 2
        assert all(stage["status"] == "not_run" for stage in metadata["stages"][1:])


@pytest.mark.parametrize('message', [
    'NR refinement recovery stopped: per-timestep refinement limit reached: 0',
    'Oscillation refinement stopped: per-timestep refinement limit reached: 1',
    'Problem in the time advancing scheme',
])
def test_numerical_stop_with_zero_exit_and_existing_hdf5_is_failure(harness, message):
    harness.install_solver(SOLVER + f"printf '%s\\n' '{message}'\n", 'serial')
    completed, _, metadata = run(harness)
    assert completed.returncode == 1
    assert metadata['exit_code'] == 0 and metadata['status'] == 'solver_reported_error'
    assert metadata['hdf5_outputs'] and len(metadata['fatal_log_messages']) == 1


@pytest.mark.parametrize('ending', ['accepted', 'unfinished', 'nr_only', 'terminal', 'file_error'])
def test_refinement_stops_require_completed_temporal_recovery(harness, ending):
    divergence = 'NR refinement recovery stopped: per-timestep refinement limit reached: 0'
    oscillation = 'Oscillation refinement stopped: per-timestep refinement limit reached: 1'
    lines = ['Time iteration = 3', divergence, 'TIMESTEP REJECTED (1): divergence',
             'Time iteration = 3', oscillation, 'TIMESTEP REJECTED (2): oscillation',
             'Time iteration = 3']
    if ending == 'file_error':
        lines.append('Error opening source file: missing-input.h5')
    if ending == 'nr_only':
        lines.append('Output written to file outputs/result_NR0001.h5')
    elif ending != 'unfinished':
        lines.append('Output written to file outputs/result.h5')
    if ending == 'terminal':
        lines.extend(['Time iteration = 4', oscillation])
    # The executable already leaves a valid HDF5 file, even for incomplete retry.
    command = shlex.join(['printf', '%s\n', *lines])
    harness.install_solver(SOLVER + command + '\n', 'serial')
    completed, directory, metadata = run(harness)
    passed = ending == 'accepted'
    assert completed.returncode == (0 if passed else 1)
    assert metadata['status'] == ('completed' if passed else 'solver_reported_error')
    messages = metadata['fatal_log_messages']
    assert len(messages) == (0 if passed else 2 if ending in {'unfinished', 'nr_only'} else 1)
    if ending == 'file_error':
        assert 'Error opening source file:' in messages[0]
    if ending == 'terminal':
        assert oscillation in messages[0]
    assert divergence in (directory/'stdout.log').read_text()  # Preserve diagnostic evidence.


def test_stages_pass_selected_output_to_next_restart(harness):
    # Multiple outputs force selection from the solver log, not filename ordering.
    harness.install_solver(STAGED_SOLVER + "printf 'decoy\\n' > outputs/another.h5\n", "serial")
    completed, directory, metadata = run(harness, "cold_fixed")
    assert completed.returncode == 0, completed.stderr
    stages = sorted((directory / "stages").iterdir())
    assert metadata["status"] == "completed"
    assert [stage["status"] for stage in metadata["stages"]] == ["completed"] * len(stages)
    final = stages[-1] / "outputs/result.h5"
    assert metadata["hdf5_outputs"] == [final.relative_to(directory).as_posix()]
    with h5py.File(final) as h:
        assert h.attrs["fixture_text"] == ">".join(path.name for path in stages) + "\n"
    assert not (stages[0] / "inputs/restart.h5").exists()
    for previous, current in zip(stages, stages[1:]):
        assert (current / "inputs/restart.h5").resolve() == previous / "outputs/result.h5"
    assert (directory / "stdout.log").resolve() == stages[-1] / "stdout.log"
    observed_directory, observed = final_execution(directory, metadata)
    assert observed_directory == stages[-1]
    assert observed["executable"]["path"] == str(harness.serial_executable)


def test_staged_restart_renders_transport_without_changing_source(harness):
    from regression_tests.parameters import read_selected_input_values

    path = harness.catalog / "workflows.json"
    document = json.loads(path.read_text())
    document["workflows"]["ramp"] = {
        "extends": "warm", "type": "staged_fixed_mesh",
        "transport_overrides": {"diff_n_min_phys": 8.0},
        "stages": [{"id": "start"}, {"id": "finish", "transport_overrides": {"diff_n_min_phys": 0.1}}],
    }
    path.write_text(json.dumps(document))
    path = harness.catalog / "cases/legacy_case.json"
    document = json.loads(path.read_text())
    document["workflows"]["ramp"] = {}
    path.write_text(json.dumps(document))
    restart = harness.root / "bootstrap.h5"
    shutil.copy2(harness.bundle / "inputs/restart.h5", restart)
    with h5py.File(restart, "r+") as handle:
        handle.attrs["fixture_text"] = "bootstrap"
    original = (harness.bundle / "inputs/transport_model.nml").read_bytes()
    transport_metadata = """
@PYTHON@ - <<'PY'
import h5py
from pathlib import Path

namelist = Path('inputs/transport_model.nml').read_text()
floor = next(float(line.split('=', 1)[1].split('!', 1)[0])
             for line in namelist.splitlines() if line.strip().startswith('diff_n_min_phys'))
with h5py.File('outputs/result.h5', 'r+') as handle:
    handle['simulation_parameters/adimensionalization/diffusion_scale'] = 2.0
    handle['transport_1d/params/diff_n_min'] = floor / 2.0
PY
""".replace("@PYTHON@", shlex.quote(sys.executable))
    harness.install_solver(STAGED_SOLVER + transport_metadata, "serial")
    prepared = prepare_run(harness.values, "legacy_case", "ramp", "serial_omp1",
                           harness.catalog / "cases", harness.catalog / "layouts.json",
                           artifact_overrides={"warm_restart": restart})
    first, last = [stage.run.path for stage in prepared.stages]
    assert (first / "inputs/restart.h5").resolve() == restart
    for directory, floor in ((first, 8.0), (last, 0.1)):
        namelist = directory / "inputs/transport_model.nml"
        assert not namelist.is_symlink()
        assert read_selected_input_values(namelist, {"diff_n_min_phys", "c_pinch"}) == {
            "diff_n_min_phys": floor, "c_pinch": 0.5}
        assert not (directory / "inputs/mesh.msh").exists()
    result = execute_prepared(prepared, harness.values)
    assert result.status == "completed"
    assert (last / "inputs/restart.h5").resolve() == first / "outputs/result.h5"
    with h5py.File(result.selected_output) as handle:
        assert handle.attrs["fixture_text"] == "bootstrap>01_start>02_finish\n"
    assert (harness.bundle / "inputs/transport_model.nml").read_bytes() == original


@pytest.mark.parametrize("ambiguous", [False, True])
def test_stages_stop_when_producer_fails_or_output_is_ambiguous(harness, ambiguous):
    solver = FAILING_STAGED_SOLVER
    if ambiguous:
        solver = solver.replace(
            "exit 7", "touch outputs/one.h5 outputs/two.h5\n  exit 0",
        )
    harness.install_solver(solver, "serial")
    completed, directory, metadata = run(harness, "cold_fixed")
    expected = "output_selection_failed" if ambiguous else "solver_failed"
    assert completed.returncode == 1
    assert metadata["status"] == expected
    assert metadata["exit_code"] == (0 if ambiguous else 7)
    assert [stage["status"] for stage in metadata["stages"]] == [
        "completed", expected, "not_run",
    ]
    assert metadata["hdf5_outputs"] == []
    assert not (directory / "stages/03_final/run_metadata.json").exists()
    assert not (directory / "stages/03_final/inputs/restart.h5").exists()


def test_launch_failure_is_recorded(harness):
    prepared = prepare_run(
        harness.values, "legacy_case", "warm", "serial_omp1",
        harness.catalog / "cases", harness.catalog / "layouts.json", "launch-failure",
    )
    prepared = replace(prepared, command=[str(harness.root / "missing-command")])
    result = execute_prepared(prepared, harness.values)
    metadata = json.loads((prepared.path / "run_metadata.json").read_text())
    assert result.status == metadata["status"] == "launch_failed"
    assert result.exit_code is None
    assert metadata["launch_error"]


SOLVER = """#!/usr/bin/env bash
set -euo pipefail
test -d res
printf 'solver stdout\n'
printf 'solver stderr\n' >&2
printf '%s\n' "$OMP_NUM_THREADS" > outputs/omp_threads.txt
printf '%s\n' "$OMP_PLACES" > outputs/omp_places.txt
printf '%s\n' "$OMP_PROC_BIND" > outputs/omp_proc_bind.txt
printf '%s\n' "$MHDG_TEST_ENV" > outputs/environment.txt
cp "$(dirname "$0")/seed.h5" outputs/result.h5
"""

NO_OUTPUT_SOLVER = """#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$OMP_NUM_THREADS" > outputs/omp_threads.txt
"""

STAGED_SOLVER = """#!/usr/bin/env bash
set -euo pipefail
test -d res
stage=${PWD##*/}
if (($# == 1)); then
  history=$stage
else
  history=$(@PYTHON@ -c 'import h5py,sys; print(h5py.File(sys.argv[1]).attrs["fixture_text"],end="")' "$2.h5")
  history=${history%$'\\n'}">"$stage
fi
cp "$(dirname "$0")/seed.h5" outputs/result.h5
@PYTHON@ -c 'import h5py,sys; h=h5py.File("outputs/result.h5","r+"); h.attrs["fixture_text"]=sys.argv[1]+"\\n"; h.close()' "$history"
printf 'Error: 1.0E-5\n'
printf 'Output written to file %s\n' "$PWD/outputs/result.h5"
""".replace("@PYTHON@", shlex.quote(sys.executable))

FATAL_FILE_ERROR_SOLVER = """#!/usr/bin/env bash
set -euo pipefail
test -d res
cp "$(dirname "$0")/seed.h5" outputs/result.h5
printf 'Error opening destination file:./res/temp.msh\n'
printf "Error   : Unable to open file './res/temp.msh'\n" >&2
"""

FAILING_STAGED_SOLVER = """#!/usr/bin/env bash
set -euo pipefail
stage=${PWD##*/}
if [[ "$stage" == '02_continued' ]]; then
  printf 'failed stage\n' >&2
  exit 7
fi
cp "$(dirname "$0")/seed.h5" outputs/result.h5
printf 'Output written to file %s\n' "$PWD/outputs/result.h5"
"""


def test_changed_executable_is_rejected_after_preparation(harness):
    values = harness.values
    prepared = prepare_run(values, "legacy_case", "warm", "serial_omp1",
                           harness.catalog / "cases", harness.catalog / "layouts.json", "changed-binary")
    harness.serial_executable.write_text(harness.serial_executable.read_text() + "\n")
    with pytest.raises(BundleError, match="checksum/size changed"):
        execute_prepared(prepared, values)
    assert not (prepared.path / "stdout.log").exists()


@pytest.mark.parametrize("defect", ["model", "provenance", "feature"])
def test_wrong_model_provenance_or_feature_rejects_zero_exit_output(harness, defect):
    workflow = "warm"
    if defect == "model":
        # A mislabeled build must not make the ordinary five-equation solver
        # count as Gamma coverage, even if its executable hash is valid.
        record = json.loads(harness.build_manifest.read_text())
        record["artifacts"]["NGammaTiTeNeutralGamma/serial"] = record["artifacts"].pop("NGammaTiTeNeutral/serial")
        harness.build_manifest.write_text(json.dumps(record))
        workflow = "cold_step_neutralgamma"
        expected = "simulation_parameters/model"
    else:
        key, value = ("provenance/git_commit", "wrong-revision") if defect == "provenance" else (
            "simulation_parameters/switches/impurity_radiation", 0)
        code = f"import h5py; h=h5py.File('outputs/result.h5','r+'); del h[{key!r}]; h[{key!r}]={value!r}; h.close()"
        harness.serial_executable.write_text(harness.serial_executable.read_text() + shlex.join([sys.executable, "-c", code]) + "\n")
        harness.write_build_record()
        expected = key
    completed, _, metadata = run(harness, workflow)
    assert completed.returncode == 1
    assert metadata["status"] == "output_contract_failed"
    assert expected in completed.stdout


@pytest.mark.parametrize("tn_source", ["fixed", "ti"])
def test_candidate_override_checks_its_provenance_and_original_run_parameters(harness, tn_source):
    from regression_tests.compare import compare_completed_run

    completed, directory, _ = run(harness)
    assert completed.returncode == 0, completed.stderr
    (directory / "stdout.log").write_text("Error: 1.0E-5\n")
    parameters = directory / "param.txt"
    parameters.write_text(parameters.read_text().replace("&PHYS_LST", f"""&PHYS_LST
 neutral_flux_limiter_tn_source = '{tn_source}'
 Neutral_Flux_Limiter_Tn_eV = 1.0D2"""))
    original = directory / "outputs/result.h5"
    candidate = harness.root / "external-candidate.h5"
    shutil.copy2(original, candidate)
    with h5py.File(candidate, "r+") as handle:
        handle["simulation_parameters/physics/neutral_flux_limiter_tn_source"] = tn_source
        handle["simulation_parameters/adimensionalization/temperature_scale"] = 50.
        handle["simulation_parameters/physics/neutral_flux_limiter_tn"] = 2.

    def compare():
        return compare_completed_run(
            directory, harness.catalog / "cases", harness.catalog / "tolerances.json",
            candidate_override=candidate, reference_override=original,
        )[2]

    # The candidate can live outside the run; expected values still come from
    # that run's inputs. A defect in the unselected original must not reject it.
    provenance = "provenance/git_commit"
    with h5py.File(original, "r+") as handle:
        del handle[provenance]
        handle[provenance] = "unselected-revision"
    assert compare()["status"] == "passed"
    for key, wrong in ((provenance, "wrong-revision"),
                       ("simulation_parameters/physics/neutral_flux_limiter_tn", 3.)):
        with h5py.File(candidate, "r+") as handle:
            correct = handle[key][()]
            del handle[key]
            handle[key] = wrong
        report = compare()
        assert report["status"] == "failed"
        assert any(key in failure for failure in report["failures"])
        with h5py.File(candidate, "r+") as handle:
            del handle[key]
            handle[key] = correct


@pytest.mark.parametrize("overrides,expected", [
    ({"Re_n": .99}, (.99, .95)),
    ({"Re_n": .99, "Re_n_pump": .99}, (.99, .99)),
    ({"Re_n": .99, "Re_n_pump": .95}, (.99, .95)),
    ({"Re_n_pump": .95}, (1., .95)),
])
def test_neutral_wall_recycling_input_and_output_contract(harness, overrides, expected):
    catalog_path = harness.catalog / "workflows.json"
    catalog = json.loads(catalog_path.read_text())
    catalog["parameter_namelists"] = {"Re_n": "phys_lst", "Re_n_pump": "phys_lst"}
    catalog_path.write_text(json.dumps(catalog))
    seed = harness.serial_executable.parent / "seed.h5"
    with h5py.File(seed, "r+") as handle:
        handle["simulation_parameters/physics/recycling_neutral"] = expected[0]
        handle["simulation_parameters/physics/recycling_neutral_pump"] = expected[1]
    prepared = prepare_run(harness.values, "legacy_case", "warm", "serial_omp1",
                           harness.catalog / "cases", harness.catalog / "layouts.json", "wall-pass",
                           requested_overrides=overrides)
    parameters = (prepared.path / "param.txt").read_text().lower()
    assert ("re_n_pump =" in parameters) == ("Re_n_pump" in overrides)
    assert execute_prepared(prepared, harness.values).status == "completed"
    with h5py.File(seed, "r+") as handle:
        handle["simulation_parameters/physics/recycling_neutral_pump"][()] = 1.
    wrong = prepare_run(harness.values, "legacy_case", "warm", "serial_omp1",
                        harness.catalog / "cases", harness.catalog / "layouts.json", "wall-fail",
                        requested_overrides=overrides)
    assert execute_prepared(wrong, harness.values).status == "output_contract_failed"
