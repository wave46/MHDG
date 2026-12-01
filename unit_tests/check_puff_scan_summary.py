#!/usr/bin/env python3
"""Exercise summary publication and cleanup using a generated scan directory."""

import csv
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import h5py


TOOL = Path(__file__).resolve().parents[1] / "tools" / "summarize_puff_scan.py"


def make_attempt(root, name):
    work = root / name
    (work / "res").mkdir(parents=True)
    (work / "res" / "Sol2D_test_0000.h5").write_text("intermediate")
    (work / "hdg.log").write_text("HDG output")
    (work / "param.txt").write_text("HDG input")
    return work


def main():
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch)
        accepted = []
        attempts = []
        seed = root / "seed.h5"
        with h5py.File(seed, "w") as file:
            file["simulation_parameters/physics/puff"] = [3e20]
            file["mesh/Ndim"] = [2]
            file["mesh/Nelems"] = [25]
            for key in ("mesh/T", "solution/u", "solution/q", "solution/u_tilde"):
                file[key] = [1]
        for puff, reason, name in (
            (2.996e20, "Newton iteration limit", "down-2.996e+20-aaaa0002"),
            (3.0001e20, "converged", "up-3.0001e+20-aaaa0001"),
        ):
            work = make_attempt(root, name)
            final = work / "res" / "Sol2D_test.h5"
            final.write_text(reason)
            accepted.append(final)
            attempts.append(dict(status="accepted", directory=name, solution=str(final),
                                 puff=puff, direction=name.split("-")[0], elements=30, reason=reason))
        rejected = make_attempt(root, "down-2.9e+20-aaaa0003")
        interrupted = make_attempt(root, "down-2.8e+20-aaaa0004")
        attempts.append(dict(status="rejected", directory=rejected.name, solution=None))
        external = root / "notes"
        external.mkdir()
        (rejected / "user-link").symlink_to(external, target_is_directory=True)
        state = dict(attempts=attempts, config=dict(seed=str(seed)),
                     branches=dict(up=dict(checkpoint=str(accepted[-1]))))
        manifest = root / "scan.json"
        original = json.dumps(state)
        manifest.write_text(original)
        folder = root / "accepted"
        command = [sys.executable, str(TOOL), str(root)]

        preview = subprocess.run([*command, "--prune", "--dry-run"], check=True,
                                 capture_output=True, text=True)
        assert rejected.name in preview.stdout and interrupted.name in preview.stdout
        assert not folder.exists() and not (root / ".lock").exists()
        with (root / ".lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            busy = subprocess.run([*command, "--prune"], capture_output=True, text=True)
            assert busy.returncode == 1 and "Another scan" in busy.stderr
        folder.mkdir()
        legacy = folder / "up-3.00e20.h5"
        rounded_seed = folder / "3.00e20.h5"
        numbered = folder / "3.00e20-2.h5"
        os.link(accepted[-1], legacy)
        os.link(seed, rounded_seed)
        os.link(accepted[0], numbered)
        (folder / "summary.csv").write_text(
            "file,puff_particles_per_s,direction,elements,reason,attempt\n"
            f"{legacy.name},3.0001e20,up,30,converged,{attempts[1]['directory']}\n"
            f"{rounded_seed.name},3e20,seed,25,initial checkpoint,\n"
            f"{numbered.name},2.996e20,down,30,Newton iteration limit,{attempts[0]['directory']}\n"
        )
        subprocess.run(command, check=True, capture_output=True)
        assert not any(path.exists() for path in (legacy, rounded_seed, numbered))
        assert rejected.is_dir() and interrupted.is_dir()
        with (folder / "summary.csv").open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        assert [row["file"] for row in rows] == ["2.9960e20.h5", "3.0000e20.h5", "3.0001e20.h5"]
        assert [row["direction"] for row in rows] == ["down", "seed", "up"]
        assert [float(row["puff_particles_per_s"]) for row in rows] == [2.996e20, 3e20, 3.0001e20]
        sources = [accepted[0], seed, accepted[1]]
        assert all((folder / row["file"]).samefile(source) for row, source in zip(rows, sources))

        new = make_attempt(root, "up-3.00011e+20-aaaa0005")
        final = new / "res" / "Sol2D_test.h5"
        final.write_text("converged")
        accepted.append(final)
        attempts.append(dict(status="accepted", directory=new.name, solution=str(final),
                             puff=3.00011e20, direction="up", elements=30, reason="converged"))
        original = json.dumps(state)
        manifest.write_text(original)
        subprocess.run(command, check=True, capture_output=True)
        assert sorted(path.name for path in folder.glob("*.h5")) == [
            "2.99600e20.h5", "3.00000e20.h5", "3.00010e20.h5", "3.00011e20.h5",
        ]
        assert (folder / "3.00010e20.h5").samefile(accepted[1])
        assert (folder / "3.00011e20.h5").samefile(final)

        state["config"]["mesh"] = str(rejected / "param.txt")
        manifest.write_text(json.dumps(state))
        protected = subprocess.run([*command, "--prune"], capture_output=True, text=True)
        assert protected.returncode == 1 and "scan input or restart" in protected.stderr
        assert rejected.is_dir() and interrupted.is_dir()
        manifest.write_text(original)

        for _ in range(2):
            subprocess.run([*command, "--prune"], check=True, capture_output=True)
        assert not rejected.exists() and not interrupted.exists()
        assert external.is_dir() and seed.is_file() and manifest.read_text() == original
        for source in accepted:
            assert list(source.parent.iterdir()) == [source]
            assert (source.parent.parent / "hdg.log").is_file()
            assert (source.parent.parent / "param.txt").is_file()
    print("Puff scan summary and cleanup passed")


if __name__ == "__main__":
    main()
