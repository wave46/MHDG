#!/usr/bin/env python3
"""Gather the seed and accepted HDG puff scan solutions."""

import argparse
import csv
import errno
import fcntl
import filecmp
import json
import math
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile

if __package__:
    from .puff_scan import checkpoint
else:
    from puff_scan import checkpoint


ATTEMPT_NAME = re.compile(r"(?:down|up)-[-]?\d+(?:\.\d+)?(?:e[+-]\d+)?-[a-z0-9_]{8}")
TRANSIENT_NAME = re.compile(r"transient-[a-z0-9_]{8}")
SUMMARY_FIELDS = ("file", "puff_particles_per_s", "direction", "elements", "reason", "attempt")


def accepted_files(root, state):
    files = []
    seen = set()
    for attempt in state["attempts"]:
        if attempt["status"] != "accepted":
            continue
        directory, direction = attempt["directory"], attempt["direction"]
        saved = Path(attempt["solution"])
        if (direction not in ("down", "up") or not ATTEMPT_NAME.fullmatch(directory)
                or not directory.startswith(f"{direction}-")
                or saved.parent.parts[-2:] != (directory, "res") or directory in seen):
            raise ValueError(f"Unexpected checkpoint location in scan.json: {saved}")
        seen.add(directory)
        source = root / directory / "res" / saved.name
        if not source.is_file() or any(p.is_symlink() for p in (source, source.parent, source.parent.parent)):
            raise ValueError(f"Expected a saved checkpoint at {source}")

        row = dict(puff_particles_per_s=attempt["puff"], direction=direction,
                   elements=attempt["elements"], reason=attempt["reason"], attempt=directory)
        files.append((source, row))
    return files


def name_files(files):
    files = sorted(files, key=lambda entry: entry[1]["puff_particles_per_s"])
    puffs = [row["puff_particles_per_s"] for _, row in files]
    if not all(map(math.isfinite, puffs)) or len(set(puffs)) != len(puffs):
        raise ValueError("Puff filenames require distinct, finite puff rates")
    for places in range(2, 17):
        stems = [f"{puff:.{places}e}".replace("e+", "e") for puff in puffs]
        if len(set(stems)) == len(puffs):
            for (_, row), stem in zip(files, stems):
                row["file"] = f"{stem}.h5"
            return files
    raise ValueError("Cannot distinguish all puff rates in the summary")


def fallback_prune_paths(root, state):
    if (root / "fallback").is_symlink():
        return []
    paths = []
    for branch in state["branches"].values():
        for recovery in branch.get("fallbacks", []):
            if recovery["status"] not in ("steady_reconverged", "steady_iteration_limit",
                                          "steady_retry_failed", "transient_failed"):
                continue
            attempt = recovery["failed_attempt"]
            launches = [Path(name) for name in recovery["launches"]]
            if not ATTEMPT_NAME.fullmatch(attempt) or any(
                launch.parent != Path("fallback") / attempt or not TRANSIENT_NAME.fullmatch(launch.name)
                for launch in launches
            ):
                raise ValueError(f"Unexpected fallback launch location in scan.json for {attempt}")

            keep = None
            if saved := recovery.get("checkpoint"):
                # scan.json can still contain the original path after moving the scan.
                relative = Path(*Path(saved["solution"]).parts[-5:])
                if relative.parent.name != "res" or relative.parent.parent not in launches:
                    raise ValueError(f"Unexpected fallback checkpoint location in scan.json: {saved['solution']}")
                keep = root / relative
                if not keep.is_file():
                    continue

            for launch in launches:
                output = root / launch / "res"
                if any(path.is_symlink() for path in (output, output.parent, output.parent.parent)):
                    continue
                paths.extend(path for path in sorted(output.glob("Sol2D_*.h5"))
                             if path != keep and path.is_file() and not path.is_symlink())
    return paths


def prune_paths(root, state, files, seed):
    accepted = {source.parent.parent: source for source, _ in files}
    recorded = {attempt["directory"] for attempt in state["attempts"]}
    paths = []
    for directory in sorted(root.iterdir()):
        if not ATTEMPT_NAME.fullmatch(directory.name) or directory.is_symlink() or not directory.is_dir():
            continue
        if directory in accepted:
            final = accepted[directory]
            paths.extend(path for path in sorted(final.parent.iterdir()) if path != final)
        elif directory.name in recorded or (directory / "res").is_dir():
            paths.append(directory)
    paths.extend(fallback_prune_paths(root, state))

    inputs = [state["config"].get(key) for key in ("seed", "mesh", "fekete")]
    inputs.extend(branch["checkpoint"] for branch in state["branches"].values())
    protected = {Path(value) for value in inputs if value and Path(value).is_absolute()}
    protected.add(seed)
    protected.update(item.resolve() for item in tuple(protected))
    for path in paths:
        if any(item.is_relative_to(path) for item in protected):
            raise ValueError(f"Cleanup would remove a scan input or restart under {path}")
    return paths


def publish_file(source, target, is_seed):
    try:
        os.link(source, target)
    except OSError as error:
        if not is_seed or error.errno != errno.EXDEV:
            raise
        # A seed can live on a different filesystem from the scan.
        with tempfile.NamedTemporaryFile(prefix=".seed-", dir=target.parent) as temporary:
            shutil.copy2(source, temporary.name)
            os.link(temporary.name, target)


def matches_checkpoint(target, source, is_seed):
    return target.is_file() and not target.is_symlink() and (
        target.samefile(source) or (is_seed and filecmp.cmp(source, target, shallow=False))
    )


def publish(folder, files):
    if folder.is_symlink() or (folder.exists() and not folder.is_dir()):
        raise ValueError(f"Expected a summary directory at {folder}")
    index = folder / "summary.csv"
    if index.is_symlink() or (index.exists() and not index.is_file()):
        raise ValueError(f"Expected a summary file at {index}")
    previous = []
    if index.exists():
        with index.open(newline="") as stream:
            table = csv.DictReader(stream)
            if tuple(table.fieldnames or ()) != SUMMARY_FIELDS:
                raise ValueError(f"Existing file is not a puff scan summary: {index}")
            previous = list(table)
    for source, row in files:
        target = folder / row["file"]
        if target.is_symlink():
            raise ValueError(f"Summary path is a symbolic link: {target}")
        if target.exists() and not matches_checkpoint(target, source, row["direction"] == "seed"):
            raise ValueError(f"Summary path already exists with different content: {target}")

    folder.mkdir(exist_ok=True)
    for source, row in files:
        target = folder / row["file"]
        if not target.exists():
            publish_file(source, target, row["direction"] == "seed")

    # Previous names can become obsolete when a later scan point needs more digits.
    by_attempt = {row["attempt"]: source for source, row in files}
    names = {row["file"] for _, row in files}
    for row in previous:
        name = row["file"] or ""
        source = by_attempt.get(row["attempt"])
        if source is None or name in names or Path(name).name != name or not name.endswith(".h5"):
            continue
        alias = folder / name
        if matches_checkpoint(alias, source, row["direction"] == "seed"):
            alias.unlink()

    stream = tempfile.NamedTemporaryFile(mode="w", newline="", dir=folder, delete=False)
    temporary = Path(stream.name)
    try:
        with stream:
            table = csv.DictWriter(stream, fieldnames=SUMMARY_FIELDS)
            table.writeheader()
            table.writerows(row for _, row in files)
        temporary.replace(index)
    finally:
        temporary.unlink(missing_ok=True)


def summarize(root, state, prune, dry_run, seed_override):
    folder = root / "accepted"
    seed = Path(seed_override or state["config"]["seed"]).resolve()
    if not seed.is_file():
        raise ValueError(f"Missing seed checkpoint {seed}. Use --seed to point to a copy.")
    puff, elements = checkpoint(seed)
    files = accepted_files(root, state)
    paths = prune_paths(root, state, files, seed) if prune else []
    seed_row = dict(puff_particles_per_s=puff, direction="seed", elements=elements,
                    reason="initial checkpoint", attempt="")
    count = f"{len(files)} accepted checkpoints and the seed"
    files = name_files([(seed, seed_row), *files])
    if dry_run:
        for source, row in files:
            display = source.relative_to(root) if source.is_relative_to(root) else source
            print(f"{display} -> accepted/{row['file']}")
        for path in paths:
            print(f"Would remove {path.relative_to(root)}")
        print(f"{count}, {len(paths)} paths to remove")
        return

    publish(folder, files)
    print(f"{count} listed in {folder / 'summary.csv'}")
    for path in paths:
        if path.is_dir() and not path.is_symlink():
            shutil.rmtree(path)
        else:
            path.unlink()
    if prune:
        print(f"Removed {len(paths)} paths from attempt directories")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scan", type=Path, help="directory containing scan.json")
    parser.add_argument("--seed", type=Path, help="path to the original seed if it was moved")
    parser.add_argument("--prune", action="store_true", help="remove failed steady attempts and intermediate output")
    parser.add_argument("--dry-run", action="store_true", help="show the summary and cleanup plan")
    args = parser.parse_args()
    try:
        root = args.scan.resolve(strict=True)
        manifest = root / "scan.json"
        if not manifest.is_file():
            raise ValueError(f"Missing scan manifest {manifest}")
        lock_path = root / ".lock"
        if args.dry_run and not lock_path.exists():
            return summarize(root, json.loads(manifest.read_text()), args.prune, True, args.seed)
        mode = fcntl.LOCK_SH if args.dry_run else fcntl.LOCK_EX
        with lock_path.open("r" if args.dry_run else "a") as lock:
            try:
                fcntl.flock(lock, mode | fcntl.LOCK_NB)
            except BlockingIOError as error:
                raise ValueError(f"Another scan or summary is running in {root}") from error
            summarize(root, json.loads(manifest.read_text()), args.prune, args.dry_run, args.seed)
    except (OSError, ValueError, KeyError, TypeError) as error:
        sys.exit(f"summarize_puff_scan: {error}")


if __name__ == "__main__":
    main()
