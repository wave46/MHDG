# Tutorial 4: compose a profile across cases

[Tutorial 3](03-scientific-suite.md) groups workflows in a suite.
A profile selects suites across cases, keeping each suite's tolerances,
layouts and comparison rules.

## Read the `full` profile

The [profile definitions](../suites.json) use `include` to run the parent
profiles first. This excerpt shows how `full` adds checks to
`routine-extended`.

```json
"full": {
  "include": ["routine-extended"],
  "checks": [
    {"suite": "bootstrap"}, {"suite": "bootstrap_limited"},
    {"suite": "warm", "case": "legacy_case"}, {"suite": "newton_formulations"}
  ]
}
```

1. `routine` runs the diverted warm checks in 2D and 3D and a short adaptive run.
2. `routine-extended` adds 3D cold starts, moving equilibria, neutral and
   impurity checks, diffusion recovery and aligned remeshing.
3. `full` adds both cold bootstraps, the limited warm restart, Newton
   formulation comparisons and longer physics and parallel checks.

The harness runs each suite once per case. For example, `warm` in
`routine` uses the default diverted case. The explicit `legacy_case`
above runs it again for a limited plasma. The `bootstrap_limited` suite
already selects that case and compares adaptive and fixed meshes.

## Select machine inputs and run

Set the paths for `legacy_case`, `diverted_case` and `moving_equilibrium`
in `settings.local.json` using the [example settings](../settings.example.json). Use a build manifest
for the whole profile. It needs serial and MPI versions of 2D
`NGammaTiTeNeutral` and 3D `NGamma` and `NGammaTiTe`, plus serial 2D
`NGammaTiTeNeutralGamma`. The 3D builds use PETSc with MUMPS.

```bash
python -m regression_tests doctor full
python -m regression_tests check full
```

`doctor` checks the prerequisites without launching the solver.
`check` stops at the first failed suite. Follow the links from
`profile_summary.json` to each `suite_summary.json` for workflow and
comparison results. [Refreshing reference solutions](../README.md#external-bundles-and-golden-references)
is a separate operation.

## Apply the pattern

Add a suite to `checks` when it covers a distinct physical or numerical
question. Specify `case` only to override the suite or catalog default.

[Tutorial 5](05-real-case-bundle.md) shows how to add a case and its input bundle.
