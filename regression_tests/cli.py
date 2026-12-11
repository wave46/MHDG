"""Public commands; repository catalogs are discovered beside this module."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import reporting

ROOT = Path(__file__).resolve().parent


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(
        prog="python -m regression_tests", description="MHDG scientific regression checks.",
        allow_abbrev=False,
    )
    commands = result.add_subparsers(dest="command", required=True)

    def command(name, help, *, parent=commands, settings=False):
        child = parent.add_parser(name, help=help, description=help, allow_abbrev=False)
        if settings:
            child.add_argument(
                "--settings", type=Path,
                help="machine JSON (default: settings.local.json or MHDG_REGRESSION_SETTINGS)",
            )
        return child

    def selection(child):
        child.add_argument("--bundle", type=Path, help="external bundle; overrides the selected case default")
        child.add_argument("--build-manifest", type=Path, help="build_metadata.json; overrides the default build")
        child.add_argument("--bootstrap-bundle", type=Path, help="limited bundle containing the pinned moving initial state")

    check = command("check", "Run a scientific profile or focused suite.", settings=True)
    selection(check)
    check.add_argument("suite", nargs="?", default="routine", metavar="PROFILE_OR_SUITE")
    check.add_argument("--case", help="case override for a focused suite")
    check.add_argument("--run-id")
    check.add_argument("--resume", action="store_true", help="resume an existing suite run")
    check.add_argument("--allow-candidate", action="store_true", help="also accept candidate bundles")
    check.add_argument("--build", action="store_true", help="build executables before checking")
    check.add_argument("--build-jobs", type=_positive_integer, metavar="N")
    check.add_argument("--diagnostics", choices=("off", "summary", "equations", "detailed"))

    for name, help in (
        ("run", "Prepare and execute one workflow; use check for comparisons."),
        ("prepare", "Debug: prepare one workflow without execution."),
    ):
        run = command(name, help, settings=True)
        selection(run)
        run.add_argument("case", metavar="CASE")
        run.add_argument("workflow", metavar="WORKFLOW")
        run.add_argument("--layout", metavar="LAYOUT", help="override the workflow default")
        run.add_argument("--run-id")

    listing = command("list", "Show available scientific selections without machine settings.")
    lists = listing.add_subparsers(dest="listing", required=True)
    for name in ("cases", "suites", "layouts", "workflows"):
        item = command(name, f"List {name}.", parent=lists)
        if name == "workflows":
            item.add_argument("case", nargs="?", metavar="CASE")

    build = command("build", "Build regression executables.", settings=True)
    build.add_argument("suite", nargs="?", default="routine", metavar="PROFILE_OR_SUITE")
    build.add_argument("--case")
    build.add_argument("--jobs", type=_positive_integer, metavar="N")

    doctor = command("doctor", "Check selected catalogs, data, build and machine prerequisites.", settings=True)
    selection(doctor)
    doctor.add_argument("--case", help="case override for a focused suite")
    doctor.add_argument("suite", nargs="?", default="routine", metavar="PROFILE_OR_SUITE")

    compare = command("compare", "Debug: compare a saved run or suite summary.")
    compare.add_argument("path", type=Path, metavar="RUN_OR_SUITE_SUMMARY")
    compare.add_argument("--suite", action="store_true", help="compare a saved suite summary")
    compare.add_argument("--diagnostics", action="store_true", help="with --suite, validate saved balance diagnostics")
    compare.add_argument("--candidate", type=Path)
    compare.add_argument("--reference", type=Path)
    compare.add_argument("--tolerance-profile")
    compare.add_argument("--report", type=Path)

    bundle = command("bundle", "Inspect readiness, create or validate external regression data.")
    bundles = bundle.add_subparsers(dest="action", required=True)
    readiness = command("readiness", "Report required files and declared producer prerequisites.", parent=bundles)
    readiness.add_argument("case", metavar="CASE")
    readiness.add_argument("--source", required=True, type=Path, help="prepared source directory")
    create = command("create", "Copy prepared inputs into a new candidate bundle.", parent=bundles)
    create.add_argument("--case", required=True, metavar="CASE")
    create.add_argument("--source", required=True, type=Path)
    create.add_argument("--output", required=True, type=Path)
    create.add_argument("--bundle-version", default="1.0.0", metavar="VERSION")
    validate = command("validate", "Validate a bundle, including artifact checksums.", parent=bundles)
    validate.add_argument("path", type=Path, metavar="BUNDLE")
    for item in (readiness, create, validate):
        item.add_argument("--workflow", action="append", default=[], metavar="WORKFLOW",
                          help="require this workflow's files too; repeat to select several")
    golden = command("golden", "Refresh reference data, then explicitly publish reviewed results.")
    actions = golden.add_subparsers(dest="action", required=True)
    refresh = command("refresh", "Build once, run producers and validate a review candidate.", parent=actions, settings=True)
    refresh.add_argument("case", metavar="CASE")
    refresh.add_argument("--bundle", type=Path, help="source bundle; overrides the case default")
    refresh.add_argument("--bootstrap-bundle", type=Path, help="limited bundle to use for the new moving references")
    refresh.add_argument("--workspace", required=True, type=Path)
    refresh.add_argument("--jobs", type=_positive_integer)
    refresh.add_argument("--recipe", help="run a named subset of this case's golden producers and checks")
    continuation = command("continue", "Continue validation using completed producers and a new build.", parent=actions, settings=True)
    continuation.add_argument("workspace", type=Path)
    continuation.add_argument("--rerun", action="append", required=True, metavar="WORKFLOW",
                              help="validation workflow to rerun; repeat for several")
    continuation.add_argument("--jobs", type=_positive_integer)
    continuation.add_argument("--bootstrap-bundle", type=Path, help="limited bundle containing the campaign's pinned initial state")
    publish = command("publish", "Revalidate and publish a reviewed refresh workspace.", parent=actions)
    publish.add_argument("workspace", type=Path, metavar="WORKSPACE")
    publish.add_argument("--output", required=True, type=Path)
    publish.add_argument("--bundle-version", required=True)
    publish.add_argument("--reason", required=True)
    publish.add_argument("--provenance", required=True, help="review or scientific-change context; build identity is recorded automatically")
    clean = command("clean", "Preview explicit storage selections; remove only with --delete.", settings=True)
    clean.add_argument("root", type=Path, metavar="STORAGE_ROOT")
    clean.add_argument("paths", nargs="*", type=Path, metavar="DIRECTORY",
                       help="whole inventoried directories, absolute or relative to STORAGE_ROOT")
    clean.add_argument("--keep", action="append", default=[], type=Path, metavar="DIRECTORY",
                       help="retain this directory and inspect its dependencies, including outside STORAGE_ROOT")
    clean.add_argument("--delete", action="store_true", help="remove the explicitly selected, unprotected directories")
    suggest = command("suggest", "Suggest checks from changed files; never execute them.")
    suggest.add_argument("--base", metavar="REVISION",
                         help="include committed changes since the merge base with this revision, plus local changes")
    return result


def _positive_integer(value: str) -> int:
    try:
        number = int(value)
    except ValueError:
        number = 0
    if number < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return number


def main(argv: list[str] | None = None) -> int:
    arguments = sys.argv[1:] if argv is None else argv
    command_parser = parser()
    if not arguments:
        command_parser.print_help()
        return 0
    args = command_parser.parse_args(arguments)
    from .support import HarnessError

    try:
        return _dispatch(args)
    except (HarnessError, OSError) as exc:
        return reporting.error(str(exc))
    except KeyboardInterrupt:
        reporting.error("interrupted")
        return 130


def _dispatch(args: argparse.Namespace) -> int:
    if args.command == "list":
        return _list(args)
    if args.command == "check":
        return _check(args)
    if args.command == "doctor":
        from .doctor import diagnose

        return diagnose(args, ROOT)
    if args.command in {"run", "prepare"}:
        from .catalog import load_layout, load_case_definition, required_builds
        from .prepare import prepare_run
        from .execute import execute_prepared

        catalog = {}
        settings = _settings(args, args.case)
        from .config import runtime_settings

        case = load_case_definition(args.case, ROOT / "cases", catalog=catalog)
        if args.workflow not in case["workflows"]:
            from .support import BundleError
            raise BundleError(f"case {args.case} has no workflow {args.workflow}")
        layout = args.layout or case["workflows"][args.workflow]["layout"]
        runtime_settings(settings, required_builds(case, [args.workflow],
                         [load_layout(layout, ROOT / "layouts.json", catalog=catalog)]))
        prepared = prepare_run(
            settings, args.case, args.workflow, layout,
            ROOT / "cases", ROOT / "layouts.json", args.run_id, catalog=catalog, require_reference=False,
        )
        reporting.prepared(prepared)
        if args.command == "prepare":
            return 0
        result = execute_prepared(prepared, settings)
        return reporting.run_result(result)
    if args.command == "build":
        from .build import build_solver
        from .config import settings

        from .catalog import load_selection, load_layouts, selection_builds, newton_probe_builds
        catalog = {}
        _, checks = load_selection(args.suite, ROOT / "suites.json", ROOT / "layouts.json", ROOT / "cases", case_id=args.case, catalog=catalog)
        requirements = selection_builds(checks, ROOT / "cases", load_layouts(ROOT / "layouts.json", catalog=catalog), catalog=catalog)
        result = build_solver(settings(args.settings, use_build=False), ROOT.parent, args.jobs, requirements=requirements,
                              newton_probe=newton_probe_builds(checks, ROOT / "cases", load_layouts(ROOT / "layouts.json", catalog=catalog), catalog=catalog))
        reporting.status("build", "completed", result.path)
        print(f"select with --build-manifest {result.metadata_path}")
        return 0
    if args.command == "compare":
        return _compare(args)
    if args.command == "clean":
        from .clean import cleanup

        report = cleanup(args.root, args.paths, delete=args.delete, keep=args.keep, settings=args.settings)
        reporting.cleanup(report)
        return 1 if report["blocked"] else 0
    if args.command == "suggest":
        from .suggest import suggest

        reporting.suggestions(suggest(ROOT.parent, args.base))
        return 0
    if args.command == "golden":
        from . import golden, config
        from .support import BundleError

        if args.action == "refresh":
            values = config.settings(args.settings, case=args.case, bundle=args.bundle, use_build=False,
                                     bootstrap_bundle=args.bootstrap_bundle)
            if not values.get("MHDG_REGRESSION_DATA_ROOT"):
                raise BundleError("no source bundle selected; pass --bundle DIR or set defaults.bundles")
            path, report = golden.refresh(args.case, values, args.workspace, args.jobs, recipe=args.recipe)
            reporting.golden_review(path, report)
        elif args.action == "continue":
            from .golden_continue import continue_refresh

            values = config.settings(args.settings, use_build=False, bootstrap_bundle=args.bootstrap_bundle)
            path, report = continue_refresh(args.workspace, values, args.rerun, args.jobs)
            reporting.golden_review(path, report)
        else:
            summary = golden.publish(args.workspace, args.output, args.bundle_version, args.reason, args.provenance)
            reporting.status("golden", "published", args.output)
            reporting.bundle(summary)
        return 0
    if args.command == "bundle":
        from .bundles import bundle_readiness, create_bundle, validate_bundle_root

        if args.action == "readiness":
            report = bundle_readiness(args.case, args.source, ROOT / "cases", workflows=args.workflow)
            reporting.readiness(report)
            return 0 if report["status"] == "ready" else 1
        elif args.action == "create":
            summary = create_bundle(
                args.case, args.source, args.output, ROOT / "cases", args.bundle_version,
                workflows=args.workflow,
            )
            reporting.status("bundle", "created", args.output)
        else:
            summary = validate_bundle_root(args.path, ROOT / "cases", workflows=args.workflow)
            reporting.status("bundle", "valid", args.path)
        reporting.bundle(summary)
        return 0
    raise AssertionError(f"unhandled command: {args.command}")


def _check(args: argparse.Namespace) -> int:
    from .build import build_solver
    from .suites import run_suite, run_profile
    from .bundles import preflight_bundles
    from .catalog import load_selection, selection_builds, newton_probe_builds
    from .config import build_settings, runtime_settings
    from .catalog import load_layouts
    from .support import BundleError

    if args.build and args.resume:
        raise BundleError("--build cannot be used with --resume; reuse the original build settings")
    if args.build_jobs is not None and not args.build:
        raise BundleError("--build-jobs requires --build")
    if args.build and args.build_manifest:
        raise BundleError("select --build or --build-manifest, not both")
    catalog = {}
    profile, checks = load_selection(
        args.suite, ROOT / "suites.json", ROOT / "layouts.json", ROOT / "cases", case_id=args.case, catalog=catalog,
    )
    cases = list(dict.fromkeys(check["case_id"] for check in checks))
    if args.bundle and len(cases) != 1:
        raise BundleError("--bundle requires a single-case selection; configure defaults.bundles for this profile")
    values = {case: _settings(args, case, use_build=not args.build) for case in cases}
    layouts = load_layouts(ROOT / "layouts.json", catalog=catalog)
    required_class = None if args.allow_candidate else "golden"
    manifests = preflight_bundles(checks, values, ROOT / "cases", required_bundle_class=required_class, catalog=catalog)
    if args.build:
        requirements = selection_builds(checks, ROOT / "cases", layouts, catalog=catalog)
        build = build_solver(values[cases[0]], ROOT.parent, args.build_jobs, requirements=requirements,
                             newton_probe=newton_probe_builds(checks, ROOT / "cases", layouts, catalog=catalog))
        selected_build = build_settings(build.metadata_path)
        for settings in values.values():
            settings.update(selected_build)
        reporting.status("build", "completed", build.path)
        print(f"select with --build-manifest {build.metadata_path}")
    for case, settings in values.items():
        selected = [check for check in checks if check["case_id"] == case]
        runtime_settings(settings, selection_builds(selected, ROOT / "cases", layouts, catalog=catalog))
    options = dict(
        required_bundle_class=required_class, catalog=catalog,
        resume=args.resume,
        parameter_overrides={"balance_diagnostics_mode": args.diagnostics} if args.diagnostics else None,
    )
    if profile:
        path, summary = run_profile(args.suite, checks, values, ROOT, args.run_id, manifests=manifests, **options)
        reporting.status("profile", summary["status"], path)
    else:
        path, summary = run_suite(
            values[cases[0]], args.suite, ROOT / "cases", ROOT / "layouts.json",
            ROOT / "suites.json", ROOT / "tolerances.json", args.run_id, case_id=cases[0],
            suite=checks[0], manifest=manifests[cases[0]], **options,
        )
        reporting.print_run_summary(summary, path)
    return 0 if summary["status"] == "passed" else 1


def _settings(args, case, *, use_build=True):
    from .config import settings
    from .support import BundleError

    values = settings(
        args.settings, case=case, bundle=args.bundle,
        build_manifest=args.build_manifest, use_build=use_build,
        bootstrap_bundle=args.bootstrap_bundle,
    )
    if not values.get("MHDG_REGRESSION_DATA_ROOT"):
        raise BundleError(f"no bundle selected for {case}; pass --bundle DIR or set defaults.bundles")
    print(f"case: {case}")
    print(f"bundle: {values['MHDG_REGRESSION_DATA_ROOT']}")
    selected_build = values.get("MHDG_BUILD_MANIFEST", "not selected")
    print(f"build: {selected_build if use_build else 'new build requested'}")
    if use_build and values.get("MHDG_SOLVER_REVISION"):
        print(f"solver revision: {values['MHDG_SOLVER_REVISION']}")
    return values


def _compare(args: argparse.Namespace) -> int:
    from .support import BundleError

    if args.diagnostics and not args.suite:
        raise BundleError("--diagnostics requires --suite")
    if args.suite:
        if any((args.candidate, args.reference, args.tolerance_profile, args.report)):
            raise BundleError("--suite cannot be combined with individual comparison overrides")
        if args.diagnostics:
            from .diagnostics import check_suite
            from .documents import write_json_atomic

            report = check_suite(args.path)
            path = args.path.parent / "balance_diagnostics_check.json"
            write_json_atomic(path, report, "balance diagnostics report")
            reporting.diagnostics(report, path)
            return 0 if report["status"] == "passed" else 1
        from .suites import verify_suite
        from .reporting import print_verification_summary

        path, summary = verify_suite(args.path, ROOT / "cases", ROOT / "tolerances.json")
        print_verification_summary(summary, path)
        return 0 if summary["status"] == "passed" else 1
    from .compare import compare_completed_run

    policy, path, report = compare_completed_run(
        args.path, ROOT / "cases", ROOT / "tolerances.json",
        candidate_override=args.candidate, reference_override=args.reference,
        tolerance_profile_override=args.tolerance_profile, report_override=args.report,
    )
    reporting.comparison(policy, path, report)
    return 0 if report["status"] == "passed" else 1


def _list(args: argparse.Namespace) -> int:
    from .catalog import load_case_definition
    from .documents import load_validated_json
    from .catalog import load_layouts

    resolved = {}
    if args.listing == "layouts":
        entries = load_layouts(ROOT / "layouts.json")
    elif args.listing == "suites":
        catalog = load_validated_json(
            ROOT / "suites.json", ROOT / "schemas/suites.schema.json", "suites",
        )
        entries = {**catalog.get("profiles", {}), **catalog["suites"]}
    else:
        names = [args.case] if getattr(args, "case", None) else [
            path.stem for path in sorted((ROOT / "cases").glob("*.json"))
        ]
        entries = {}
        for name in names:
            case = load_case_definition(name, ROOT / "cases", catalog=resolved)
            if args.listing == "cases":
                entries[name] = case
            else:
                for workflow, definition in case["workflows"].items():
                    label = workflow if args.case else f"{name}/{workflow}"
                    entries[label] = definition
    for name, definition in entries.items():
        print(f"{name}: {definition['description']}")
    return 0
