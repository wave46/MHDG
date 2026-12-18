#!/usr/bin/env python3
"""Prepare independent run directories from the diverted example data."""

import argparse
from pathlib import Path
from shutil import copyfile

import f90nml
import h5py
import numpy as np


EXAMPLE = Path(__file__).resolve().parents[1] / "examples/diverted"


def check_inputs(data):
    for name in ("mesh.msh", "geometry.geo", "equilibrium.h5", "equilibrium_series.h5"):
        if not (data / name).is_file():
            raise FileNotFoundError(
                f"Missing {data / name}. Extract SolEdge-HDG-simulation-examples.zip "
                f"into {data} or point --data to the extracted data folder."
            )
    with h5py.File(data / "equilibrium.h5") as field:
        if "equilibrium/psi" not in field:
            raise ValueError("Expected the stationary equilibrium from the simulation ZIP")
    with h5py.File(data / "equilibrium_series.h5") as series:
        times = series["time"][:]
        if (times.shape != (26,) or not np.allclose(times, np.arange(26) * 0.02)
                or not np.allclose(series["provenance/source_time"][:], 0.5 - times)):
            raise ValueError("Expected the diverted-to-limited history from the simulation ZIP")


def copy_history(history, output, to_limited):
    if to_limited:
        copyfile(history, output)
        return
    # Keep only the three frames used by the short restart.
    with h5py.File(history) as source, h5py.File(output, "x") as target:
        source.copy("grid", target)
        for key in ("time", "provenance/source_time"):
            target[key] = source[key][:3]
        for key, field in source["equilibrium"].items():
            target["equilibrium/" + key] = field[:3]


def prepare(directory, data, steps, to_limited=False, transport=False):
    if steps is not None and steps < 1:
        raise ValueError("The pseudo-step budget must be positive")
    check_inputs(data)
    directory.mkdir()
    moving = "param_moving_to_limited.txt" if to_limited else "param_moving.txt"
    stages = [
        ("initial", "param_initial.txt", None),
        ("steady", "param_steady.txt", None),
        ("moving", moving, None),
    ]
    if transport:
        for i in range(1, 4):
            stages.append((f"transport-{i}", f"param_transport_{i}.txt", f"transport_model_{i}.nml"))
    for stage, filename, model in stages:
        run = directory / stage
        (run / "res").mkdir(parents=True)
        for name in ("mesh.msh", "geometry.geo"):
            copyfile(data / name, run / name)
        if stage == "initial" and steps is not None:
            f90nml.patch(EXAMPLE / filename, {"time_lst": {"nts": steps}}, run / "param.txt")
        else:
            copyfile(EXAMPLE / filename, run / "param.txt")
        if model:
            copyfile(EXAMPLE / model, run / "transport_model.nml")
        if stage == "moving":
            copy_history(data / "equilibrium_series.h5", run / "equilibrium_series.h5", to_limited)
        else:
            copyfile(data / "equilibrium.h5", run / "equilibrium.h5")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="New directory for all stages")
    parser.add_argument("--steps", type=int, help="Override nts from param_initial.txt")
    parser.add_argument("--to-limited", action="store_true",
                        help="Follow the full 500 ms ramp instead of its first 40 ms")
    parser.add_argument("--transport", action="store_true", help="Prepare three steady transport restarts")
    parser.add_argument("--data", type=Path, default=EXAMPLE / "data",
                        help="Directory containing mesh.msh and the equilibrium files")
    args = parser.parse_args()
    try:
        prepare(args.directory, args.data, args.steps, args.to_limited, args.transport)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))
