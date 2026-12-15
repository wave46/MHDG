"""Export the solver's standard triangular nodes for legacy builds."""

import argparse
from functools import lru_cache
from pathlib import Path
import re

import h5py
import numpy as np


TABLE = Path(__file__).resolve().parents[1] / "src/HDG/triangle_fekete_nodes.inc"


@lru_cache(maxsize=None)
def triangle_fekete_nodes(degree: int) -> np.ndarray:
    """Return one reference coordinate pair per row in solver node order."""
    source = TABLE.read_text(encoding="ascii")
    match = re.search(rf"\bfekete_p{degree}\(\d+\) = \[([^\]]+)\]", source)
    if match is None:
        raise ValueError(f"No standard Fekete table for triangular degree {degree}")
    values = np.asarray(re.findall(r"([+-]?\d+\.\d+e[+-]\d+)_float", match[1]), dtype=np.float64)
    count = (degree + 1) * (degree + 2) // 2
    if values.size != 2 * count or not np.isfinite(values).all():
        raise ValueError(f"Invalid standard Fekete table for triangular degree {degree}")
    coordinates = values.reshape(count, 2)
    coordinates.setflags(write=False)
    return coordinates


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new HDF5 output path")
    args = parser.parse_args()
    with h5py.File(args.output, "x") as output:
        for degree in range(3, 21):
            output[f"P{degree}"] = triangle_fekete_nodes(degree).T


if __name__ == "__main__":
    main()
