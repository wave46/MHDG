"""Behavior of shared workflow composition, independent of production cases."""

import json
import shutil
from pathlib import Path

import pytest


from regression_tests.catalog import load_case_definition
from regression_tests.config import solver_dimension
from regression_tests.support import BundleError


REGRESSION_ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("case_id", ["legacy_case", "diverted_case", "moving_equilibrium"])
def test_production_workflows_preserve_reference_settings(case_id):
    case = load_case_definition(case_id, REGRESSION_ROOT / "cases")
    policy = {"stab": 2, "newton_formulation": "absolute", "newton_convergence": "update",
              "flux_limiter": True, "c_fli": 0.6, "c_fle": 0.3,
              "T_fluxlim_maxi": 150000., "T_fluxlim_maxe": 150000.,
              "core_heat_conduction_mode": "mean_free_path", "recycle_plasma_diffusion": False}
    for name, workflow in case["workflows"].items():
        overrides = workflow["parameter_overrides"]
        assert not overrides["repair_initial_mesh"] and not overrides["limit_transfer"]
        backtracking = name in {"bootstrap_adaptive", "bootstrap_fixed", "adaptive_aligned"}
        assert overrides["newton_positivity_backtracking"] is backtracking, name
        if solver_dimension(workflow["model"]) == "3D":
            assert overrides["newton_formulation"] == "absolute"
            assert overrides["bohm_momentum_always_include_diffusion"] is True
            continue
        expected = dict(policy)
        if name.startswith("newton_"):
            expected["newton_formulation"] = name.removeprefix("newton_")
        assert {key: overrides[key] for key in expected} == expected, name
        assert overrides["Re_n_pump"] == {
            "neutral_wall_absorption": .99, "neutral_wall_absorption_pump": .95,
        }.get(name, 1.)
        limited = name.startswith(("neutral_limiter_", "neutral_wall_absorption"))
        assert overrides["neutral_flux_limiter_mode"] == ("lagged_flux_limiter" if limited else "off")
        assert overrides["align_mesh"] is (name == "adaptive_aligned")
        if name == "adaptive_aligned":
            assert overrides["gradient_fields"] == [7, 8, 11]
        cold = name.startswith(("bootstrap_", "cold_step_")) or name == "adaptive_source_short"
        assert overrides["bohm_momentum_always_include_diffusion"] is (cold or name == "baseline_warm")
        assert overrides["field_direction_from_element_flux"] is (name != "stored_field")
        assert all(not set(stage.get("parameter_overrides", {})) & set(policy)
                   for stage in workflow.get("stages", [])), name


def test_full_includes_extended_checks_without_overlapping_run_directories():
    from regression_tests.catalog import load_selection

    def checks(profile):
        return load_selection(profile, REGRESSION_ROOT / "suites.json",
                              REGRESSION_ROOT / "layouts.json", REGRESSION_ROOT / "cases")[1]

    extended = checks("routine-extended")
    full = checks("full")
    assert full[:len(extended)] == extended
    # All suites in a profile share a run ID and the same output root.
    cells = [(check["case_id"], workflow, layout) for check in full
             for workflow in check["workflow_ids"] for layout in check["layouts"]]
    assert len(cells) == len(set(cells))


def test_3d_checks_extend_both_profiles_without_2d_golden_producers():
    from regression_tests.catalog import load_selection
    from regression_tests.golden import _recipe

    def selection(profile):
        _, checks = load_selection(profile, REGRESSION_ROOT / "suites.json",
                                   REGRESSION_ROOT / "layouts.json", REGRESSION_ROOT / "cases")
        return {check["suite_id"]: check for check in checks}

    routine = selection("routine")
    extended = selection("routine-extended")
    assert set(routine) <= set(extended)
    assert "cold_3d" not in routine
    assert routine["warm_3d"]["layouts"] == ["mpi4_omp4"]
    cold = extended["cold_3d"]
    assert cold["layouts"] == ["serial_omp1", "mpi4_omp1", "mpi4_omp4"]
    assert cold["workflow_ids"] == ["cold_3d_ngamma", "cold_3d_ngammatite"]
    _, producers, checks, requirements, inputs = _recipe("diverted_case", REGRESSION_ROOT, {}, "3d")
    assert [producer["workflow"] for producer in producers] == ["bootstrap_3d", "warm_3d"]
    assert [check["suite_id"] for check in checks] == ["warm_3d"]
    assert requirements == {("NGammaTiTe", "mpi")}
    assert inputs["axisymmetric_3d_parameters"].is_file()


def test_newton_pair_uses_same_restart_and_production_controls():
    workflows = load_case_definition("diverted_case", REGRESSION_ROOT / "cases")["workflows"]
    warm = workflows["baseline_warm"]
    absolute, incremental = (workflows[name] for name in ("newton_absolute", "newton_incremental"))
    assert warm["restart"] == absolute["restart"] == incremental["restart"]
    controls = [dict(workflow["parameter_overrides"]) for workflow in (absolute, incremental)]
    assert controls[0].pop("newton_formulation") == "absolute"
    assert controls[1].pop("newton_formulation") == "incremental"
    assert controls[0] == controls[1]
    assert controls[0]["flux_limiter"] is True
    assert warm["reference"] == "baseline_reference"
    assert absolute["outputs"] == [absolute["reference"]] == ["newton_absolute_reference"]
    assert incremental["outputs"] == [incremental["reference"]] == ["newton_incremental_reference"]


def test_diverted_full_and_refresh_check_warm_restart_and_newton_formulations():
    from regression_tests.catalog import load_selection, newton_probe_builds, load_layouts

    _, checks = load_selection("full", REGRESSION_ROOT / "suites.json", REGRESSION_ROOT / "layouts.json",
                               REGRESSION_ROOT / "cases")
    diverted = [check for check in checks if check["case_id"] == "diverted_case"]
    assert any(check["suite_id"] == "warm" for check in diverted)
    pair = next(check for check in diverted if check["suite_id"] == "newton_formulations")
    assert pair["workflow_ids"] == ["newton_absolute", "newton_incremental"]
    assert pair["reference_comparisons"] is True
    assert pair["tolerance_profile"] == "newton_formulations"
    assert newton_probe_builds(checks, REGRESSION_ROOT / "cases", load_layouts(REGRESSION_ROOT / "layouts.json")) == {
        ("NGammaTiTeNeutral", "mpi")}
    recipe = json.loads((REGRESSION_ROOT / "golden.json").read_text())["cases"]["diverted_case"]
    assert recipe["producers"].count("baseline_warm") == 1
    assert recipe["producers"].count("newton_absolute") == 1
    assert recipe["producers"].count("newton_incremental") == 1
    assert {"newton_formulations", "warm"} <= set(recipe["checks"])


@pytest.fixture
def catalog(tmp_path):
    (tmp_path / "schemas").mkdir()
    shutil.copy2(
        REGRESSION_ROOT / "schemas/case.schema.json",
        tmp_path / "schemas/case.schema.json",
    )
    cases = tmp_path / "cases"
    cases.mkdir()
    shared = {
        "schema_version": 2,
        "sequences": {
            "bootstrap": [
                {"id": "initial", "parameters": "parameters", "transport": "transport"},
                {"id": "settle", "parameters": "parameters", "transport": "transport",
                 "parameter_overrides": {"tNR": 0.001}},
            ],
        },
        "workflows": {
            "cold_fixed": {
                "description": "Fixed bootstrap",
                "type": "staged_fixed_mesh",
                "mesh": "mesh",
                "stages": ["bootstrap"],
                "parameter_overrides": {"nrp": 40, "rest_adapt": False},
            },
            "cold_adaptive": {
                "extends": "cold_fixed",
                "description": "Adaptive bootstrap",
                "type": "staged_adaptive_mesh",
                "adaptive_stages": ["initial"],
            },
        },
    }
    (tmp_path / "workflows.json").write_text(json.dumps(shared))
    declaration = {
        "schema_version": 2,
        "description": "An independently supplied case",
        "files": {"required": {
            "mesh": "third_case.msh", "parameters": "third_case.txt",
            "transport": "third_case.nml",
        }},
        "workflows": {"cold_fixed": {}, "cold_adaptive": {}},
    }
    return cases, declaration


def load_case(catalog, name="third_case"):
    cases, declaration = catalog
    (cases / f"{name}.json").write_text(json.dumps(declaration))
    return load_case_definition(name, cases)


def test_case_overrides_reach_derived_workflows_without_changing_shared_inputs(catalog):
    cases, declaration = catalog
    original_shared = (cases.parent / "workflows.json").read_bytes()
    declaration["workflows"]["cold_fixed"] = {
        "parameter_overrides": {"nrp": 12},
        "parameter_namelists": {"nrp": "numerics"},
        "stage_overrides": {"settle": {
            "parameter_overrides": {"tNR": 0.0001},
            "parameter_namelists": {"tNR": "convergence"},
        }},
    }
    declaration["parameter_namelists"] = {"new_knob": "case_physics"}
    case = load_case(catalog)
    adaptive = case["workflows"]["cold_adaptive"]
    assert adaptive["parameter_overrides"] == {"nrp": 12, "rest_adapt": False}
    assert adaptive["parameter_namelists"] == {"new_knob": "case_physics", "nrp": "numerics"}
    assert adaptive["stages"][1]["parameter_namelists"] == {"tNR": "convergence"}
    assert adaptive["stages"][0]["parameter_overrides"] == {"rest_adapt": True}
    assert adaptive["stages"][1]["parameter_overrides"] == {"tNR": 0.0001}

    declaration["files"]["required"]["mesh"] = "another_case.msh"
    declaration["workflows"]["cold_fixed"] = {}
    other = load_case(catalog, "another_case")
    assert other["workflows"]["cold_adaptive"]["stages"][1]["parameter_overrides"] == {
        "tNR": 0.001,
    }
    assert (cases.parent / "workflows.json").read_bytes() == original_shared


def test_custom_workflow_can_extend_an_unselected_shared_parent(catalog):
    catalog[1]["workflows"] = {
        "custom": {"extends": "cold_adaptive", "parameter_overrides": {"nrp": 2}},
    }
    case = load_case(catalog)
    assert list(case["workflows"]) == ["custom"]
    assert case["workflows"]["custom"]["parameter_overrides"]["nrp"] == 2


@pytest.mark.parametrize("workflows, message", [
    ({"a": {"extends": "b"}, "b": {"extends": "a"}}, "inheritance cycle"),
    ({"a": {"extends": "missing"}}, "extends unknown workflow"),
    ({"a": {}}, "resolved workflow is missing"),
    ({"cold_fixed": {"stages": ["missing"]}}, "unknown stage sequence"),
    ({"cold_fixed": {"stage_overrides": {"missing": {}}}}, "unknown stages"),
    ({"cold_fixed": {"mesh": "missing"}}, "undefined artifact roles"),
])
def test_invalid_composition_fails_before_preparation(catalog, workflows, message):
    catalog[1]["workflows"] = workflows
    with pytest.raises(BundleError, match=message):
        load_case(catalog)
