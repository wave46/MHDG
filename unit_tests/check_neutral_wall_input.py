"""Check the production input loader without running a solver simulation."""

from pathlib import Path
import re
import subprocess
import sys
import tempfile


def main():
    executable = Path(sys.argv[1]).resolve()
    build_kind = subprocess.check_output(
        [str(executable), "--build-kind"], text=True, timeout=15).strip()
    if build_kind not in ("k", "non-k"):
        raise SystemExit(f"unexpected input-check build kind: {build_kind!r}")
    k_equation = build_kind == "k"
    repository = Path(__file__).resolve().parents[1]
    template = (repository / "test/param_initial.txt").read_text()
    # Omission and override cases must not inherit explicit template albedos.
    template = re.sub(r"(?mi)^\s*Re_n(?:_pump)?\s*=[^\n]*\n", "", template)
    template = re.sub(r"(?mi)^\s*recycle_plasma_diffusion\s*=[^\n]*\n", "", template)
    template = re.sub(r"(?mi)^\s*bohm_momentum_always_include_diffusion\s*=[^\n]*\n", "", template)
    template = re.sub(r"(?mi)^\s*(newton_formulation|newton_convergence|residual_atol|residual_rtol|residual_scales|residual_diagnostics_mode)\s*=[^\n]*\n", "", template)
    template = re.sub(r"(?mi)^\s*(core_heat_conduction_mode|epn)\s*=[^\n]*\n", "", template)
    if k_equation:
        template = template.replace("&PHYS_LST", "&PHYS_LST\n"
            "  diff_k_min=10, diff_k_max=10, k_max=1.e10", 1)
    default_albedos = (1.0, 0.95)
    valid = [
        ("omitted", "", default_albedos),
        ("diffusion_false", "recycle_plasma_diffusion=.false.", default_albedos),
        ("diffusion_true", "recycle_plasma_diffusion=.true.", default_albedos),
        ("momentum_diffusion_false", "bohm_momentum_always_include_diffusion=.false.", default_albedos),
        ("momentum_diffusion_true", "bohm_momentum_always_include_diffusion=.true.", default_albedos),
        ("explicit_inactive", "Re_n=1, Re_n_pump=1", (1.0, 1.0)),
        ("wall_only", "Re_n=0.99", (0.99, 0.95)),
        ("pump_override", "Re_n=0.99, Re_n_pump=0.95", (0.99, 0.95)),
        ("pump_only", "Re_n_pump=0.99", (1.0, 0.99)),
        ("wall_zero", "Re_n=0, Re_n_pump=1", (0.0, 1.0)),
        ("pump_zero", "Re_n=1, Re_n_pump=0", (1.0, 0.0)),
    ]
    invalid = [
        (f"{key}_{label}", f"{key}={value}",
         f"{key} must be finite and in [0,1]")
        for key in ("Re_n", "Re_n_pump")
        for label, value in (("negative", "-0.01"), ("too_large", "1.01"),
                             ("nan", "NaN"), ("infinity", "Infinity"))
    ]
    invalid.append(("removed_iter_core", "bcflags(8)=6",
                    "Boundary condition 6 (ITER core) has been removed"))
    invalid.extend([
        ("neutral_negative_floor", "diff_nn_min=-1", "diff_nn_min must be non-negative"),
        ("neutral_reversed_bounds", "diff_nn_min=11, diff_nn=10", "diff_nn_min must not exceed diff_nn"),
        ("neutral_nan", "diff_nn=NaN", "diff_nn and diff_nn_min must be finite"),
    ])
    valid.append(("bohm_unsuppressed", "bohm_energy_thresh=0, bohmth=0", default_albedos))
    invalid.extend((f"bohm_energy_{name}", f"bohm_energy_thresh={value}",
                    "bohm_energy_thresh must be finite and nonnegative")
                   for name, value in (("negative", "-1"), ("nan", "NaN"), ("infinite", "Infinity")))
    invalid.extend((f"bohm_angle_{name}", f"bohmth={value}", "bohmth must be finite")
                   for name, value in (("nan", "NaN"), ("infinite", "Infinity")))
    cases = [("PHYS_LST", *case) for case in valid + invalid]
    cases.extend([
        ("NUMER_LST", "stabilization_prescribed", "stab=1, tau=0.11,0.22,0.33,0.44,0.55", default_albedos),
        ("NUMER_LST", "stabilization_automatic", "stab=2", default_albedos),
    ])
    cases.extend(("NUMER_LST", f"invalid_stabilization_{value}", f"stab={value}",
                  "stab must be 1 (prescribed diagonal tau) or 2 (automatic diagonal tau)")
                 for value in (-1, 0, 3, 4, 5, 6))
    cases.append(("NUMER_LST", "stabilization_missing", "", default_albedos))
    cases.append(("NUMER_LST", "legacy_bohm_zero", "bohmtypebc=0", default_albedos))
    cases.extend(("NUMER_LST", f"removed_bohm_{value}", f"bohmtypebc={value}",
                  "Alternate Bohm boundary conditions have been removed")
                 for value in (1, 2))
    cases.extend([
        ("SWITCH_LST", "legacy_savetau_false", "saveTau=.false.", default_albedos),
        ("SWITCH_LST", "removed_savetau_true", "saveTau=.true.",
         "saveTau output has been removed"),
        ("SWITCH_LST", "legacy_limrho_zero", "limrho=0", default_albedos),
        ("NUMER_LST", "legacy_limrho_coefficients", "minrho=1.e-12, so_coe=0.01, df_coe=100", default_albedos),
    ])
    cases.extend(("SWITCH_LST", f"removed_limrho_{value}", f"limrho={value}",
                  "limrho has been removed")
                 for value in (-1, 1, 2, 3))
    cases.extend(("SWITCH_LST", f"retired_iter_{value}", f"testcase={value}",
                  "ITER testcases 80-84 and 86-89 have been removed")
                 for value in range(80, 90) if value != 85)
    cases.append(("SWITCH_LST", "legacy_85", "testcase=85", default_albedos))
    cases.extend(("SWITCH_LST", f"supported_{value}", f"testcase={value}", default_albedos)
                 for value in (52, 60))
    cases.extend([
        ("SWITCH_LST", "legacy_diffmin", "diffmin=0.1", default_albedos),
        ("PHYS_LST", "legacy_core_sources", "part_source=1, ener_source=20e6", default_albedos),
    ])
    cases.extend(("SWITCH_LST", f"k_range_{value}", f"testcase={value}",
                  "k-equation builds require testcase in 50-69"
                  if k_equation and not 50 <= value <= 69 else default_albedos)
                 for value in (2, 49, 50, 69, 70))
    cases.extend([
        ("NUMER_LST", "newton_absolute", "newton_formulation='absolute'", default_albedos),
        ("NUMER_LST", "newton_incremental", "newton_formulation='incremental'", default_albedos),
        ("NUMER_LST", "newton_invalid", "newton_formulation='unknown'", "newton_formulation must be"),
        ("NUMER_LST", "residual_enabled", "newton_convergence='residual'", default_albedos),
        ("NUMER_LST", "residual_both", "newton_convergence='both'", default_albedos),
        ("NUMER_LST", "residual_invalid_choice", "newton_convergence='unknown'", "newton_convergence must be"),
        ("NUMER_LST", "residual_negative_atol", "residual_atol=-1", "Residual tolerances require"),
        ("NUMER_LST", "residual_nan_atol", "residual_atol=NaN", "Residual tolerances require"),
        ("NUMER_LST", "residual_nan_rtol", "residual_rtol=NaN", "Residual tolerances require"),
        ("NUMER_LST", "residual_invalid_rtol", "residual_rtol=1", "Residual tolerances require"),
        ("NUMER_LST", "residual_zero_tolerances", "residual_atol=0,residual_rtol=0", "At least one residual tolerance"),
        ("NUMER_LST", "residual_invalid_scale", "residual_scales(4)=0", "residual_scales must be"),
        ("NUMER_LST", "residual_nan_scale", "residual_scales(1)=NaN", "residual_scales must be"),
    ])
    cases.extend([
        ("UTILS_LST", "residual_report_summary", "residual_diagnostics_mode='summary',balance_diagnostics_mode='off'", default_albedos),
        ("UTILS_LST", "residual_report_equations", "residual_diagnostics_mode='equations',balance_diagnostics_mode='off'", default_albedos),
        ("UTILS_LST", "residual_report_off", "residual_diagnostics_mode='off',balance_diagnostics_mode='detailed'", default_albedos),
        ("UTILS_LST", "residual_report_invalid", "residual_diagnostics_mode='invalid'", "residual_diagnostics_mode must be"),
    ])
    cases.extend([
        ("PHYS_LST","heat_neoclassical","core_heat_conduction_mode='neoclassical'",default_albedos),
        ("PHYS_LST","heat_mean_free_path","core_heat_conduction_mode='mean_free_path'",default_albedos),
        ("PHYS_LST","heat_off","core_heat_conduction_mode='off'",default_albedos),
        ("PHYS_LST","heat_mode_invalid","core_heat_conduction_mode='invalid'","core_heat_conduction_mode must be"),
        ("INPUT_LST","heat_stored_field","compute_from_flux=.false.",default_albedos),
        ("INPUT_LST","heat_missing_geometry","field_from_grid=.false.","Closed-surface heat geometry currently uses an equilibrium grid"),
        ("PHYS_LST","heat_bad_power","core_heat_conduction_mode='neoclassical',epn=2","requires epn=2.5"),
    ])
    flux_key = "field_direction_from_element_flux"
    template = re.sub(rf"(?mi)^\s*{flux_key}\s*=[^\n]*\n", "", template)
    cases.extend([
        ("INPUT_LST", "flux_default", "", default_albedos),
        ("INPUT_LST", "flux_disabled", f"{flux_key}=.false.", default_albedos),
        ("INPUT_LST", "flux_stored_requested", f"compute_from_flux=.false., {flux_key}=.true.",
         f"{flux_key} requires an unperturbed axisymmetric 2D flux-derived grid equilibrium"),
        ("SWITCH_LST", "flux_perturbed_default", "RMP=.true.", default_albedos),
    ])
    with tempfile.TemporaryDirectory(prefix="mhdg-neutral-wall-input-") as scratch:
        check_defaults(executable, Path(scratch))
        for namelist, name, entries, expected in cases:
            directory = Path(scratch) / name
            directory.mkdir()
            source = template
            if name == "stabilization_missing":
                source = re.sub(r"(?mi)^\s*stab\s*=[^\n]*\n", "", source)
            if name in ('heat_stored_field','heat_missing_geometry'):
                source = source.replace('&PHYS_LST', "&PHYS_LST\n core_heat_conduction_mode='neoclassical'", 1)
            text = re.sub(rf"(?ms)(&{namelist}\b.*?)(^\s*/\s*$)",
                          lambda match: f"{match[1]}  {entries}\n{match[2]}",
                          source, count=1)
            (directory / "param.txt").write_text(text)
            run = subprocess.run([str(executable)], cwd=directory,
                                 capture_output=True, text=True, timeout=15)
            output = run.stdout + run.stderr
            if isinstance(expected, tuple):
                match = re.search(r"^NEUTRAL_WALL_ALBEDOS\s+(\S+)\s+(\S+)",
                                  output, re.M)
                passed = run.returncode == 0 and match is not None
                if passed:
                    values = tuple(float(value) for value in match.groups())
                    passed = values == expected
                    flag = re.search(r"^RECYCLE_PLASMA_DIFFUSION\s+([TF])", output, re.M)
                    passed = passed and flag is not None and (flag[1] == "T") == (name == "diffusion_true")
                    flag = re.search(r"^BOHM_MOMENTUM_ALWAYS_INCLUDE_DIFFUSION\s+([TF])", output, re.M)
                    passed = passed and flag is not None and (flag[1] == "T") == (name == "momentum_diffusion_true")
            else:
                passed = (run.returncode != 0 and expected in output
                          and "NEUTRAL_WALL_ALBEDOS" not in output)
            if passed and isinstance(expected, tuple):
                formulation = re.search(r"^NEWTON_FORMULATION\s+(\S+)", output, re.M)
                choice = "absolute" if name == "newton_absolute" else "incremental"
                passed = formulation is not None and formulation[1] == choice
                selected = re.search(r"^NEWTON_CONVERGENCE\s+(\S+)", output, re.M)
                choice = {"residual_enabled": "residual", "residual_both": "both"}.get(name, "update")
                passed = passed and selected is not None and selected[1] == choice
                report = re.search(r"^RESIDUAL_REPORT_MODE\s+(\S+)", output, re.M)
                report_choice={"residual_report_off": "off", "residual_report_equations": "equations"}.get(name, "summary")
                passed = passed and report is not None and report[1] == report_choice
            if passed and isinstance(expected, tuple):
                mode = re.search(r"^CORE_HEAT_MODE\s+(\S+)", output, re.M)
                choice = {"heat_neoclassical": "neoclassical", "heat_off": "off",
                          "heat_stored_field": "neoclassical"}.get(name, "mean_free_path")
                if name in ("supported_60", "k_range_2", "k_range_49", "k_range_69", "k_range_70"):
                    choice = "off"
                passed = mode is not None and mode[1] == choice
            if passed and name in ("flux_default", "flux_disabled", "heat_stored_field", "flux_perturbed_default"):
                expected_flag = "T" if name == "flux_default" else "F"
                passed = f"FIELD_DIRECTION_FROM_ELEMENT_FLUX {expected_flag}" in output.splitlines()
            if passed and name == "legacy_85":
                passed = "TESTCASE 54" in output.splitlines()
            if passed and name == "stabilization_prescribed":
                selected = re.search(r"^STABILIZATION_TYPE\s+(\d+)", output, re.M)
                prescribed = re.search(r"^STABILIZATION_TAU\s+(.+)$", output, re.M)
                passed = selected is not None and selected[1] == "1" and prescribed is not None
                if passed:
                    values = tuple(float(value) for value in prescribed[1].split())
                    passed = all(abs(actual-expected) < 1.e-14
                                 for actual, expected in zip(values, (.11,.22,.33,.44,.55)))
            if passed and name in ("stabilization_automatic", "stabilization_missing"):
                selected = re.search(r"^STABILIZATION_TYPE\s+(\d+)", output, re.M)
                passed = selected is not None and selected[1] == "2"
            if not passed:
                raise SystemExit(f"FAIL: {name}\n{output}")
    print(f"neutral wall input checks: {len(cases)} PASS")


def check_defaults(executable, directory):
    # Read a second, sparse deck in the same process to expose retained settings.
    deck = """&SWITCH_LST read_gmsh=.true. /
&INPUT_LST field_path='equilibrium.h5' /
&NUMER_LST /
&ADAPT_LST /
&GEOM_LST /
&MAGN_LST /
&TIME_LST /
&PHYS_LST /
&UTILS_LST /
&LSSOLV_LST /
"""
    overrides = deck
    for group, values in {
        "SWITCH_LST": "testcase=52, neutral_perpendicular_diffusion=.false., diffred=0.75",
        "INPUT_LST": "transport_model_path='other.nml', impurity_model_path='w.nml'",
        "NUMER_LST": "newton_positivity_backtracking=.false.",
        "ADAPT_LST": "param_est=1,2, n_quant_ind=1, repair_initial_mesh=.false.",
        "TIME_LST": "dt0=100, nts=10",
        "PHYS_LST": "epn=0, core_heat_conduction_mode='off', diff_n=20, diff_nn=300, bcflags(2)=1, Pohmic=42",
    }.items():
        overrides = overrides.replace(f"&{group}", f"&{group} {values}\n")
    (directory / "param.txt").write_text(overrides)
    (directory / "defaults").mkdir()
    (directory / "defaults/param.txt").write_text(deck)
    run = subprocess.run([executable, "--defaults"], cwd=directory, text=True, capture_output=True, timeout=15)
    if run.returncode or "NAMELIST DEFAULTS PASS" not in run.stdout:
        raise SystemExit(f"FAIL: namelist defaults\n{run.stdout}{run.stderr}")
    if run.stdout.count("WARNING: Pohmic is obsolete and ignored") != 1:
        raise SystemExit("FAIL: expected a warning only for the deck containing Pohmic")

    for mode, settings, expected in [
        (1, "", (100., 0., 12.)),
        (3, "feedback_derivative_gain=0", (100., 0., 0.)),
        (2, "", (0., 0., 0.)),
        (2, "feedback_propotional_gain=2.e-20, feedback_integral_gain=2.e-21", (2.e-20, 2.e-21, 0.)),
    ]:
        text = deck.replace("&SWITCH_LST", f"&SWITCH_LST target_variable={mode},")
        text = text.replace("&PHYS_LST", f"&PHYS_LST {settings}")
        text = text.replace("&ADAPT_LST", "&ADAPT_LST adaptivity=.false.")
        (directory / "param.txt").write_text(text)
        run = subprocess.run([executable, "--feedback"], cwd=directory, text=True, capture_output=True, timeout=15)
        gains = re.search(r"^FEEDBACK_GAINS\s+(\S+)\s+(\S+)\s+(\S+)", run.stdout, re.M)
        if run.returncode or not gains or tuple(map(float, gains.groups())) != expected:
            raise SystemExit(f"FAIL: feedback mode {mode} {settings}\n{run.stdout}{run.stderr}")


if __name__ == "__main__":
    main()
