"""Check physical radii on startup, native restart and remeshing with the 2D thermal neutral solver."""
import argparse
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

import h5py
import numpy as np


GEOMETRY = """Point(1)={-.3,-.3,0,.3};
Point(2)={.3,-.3,0,.3};
Point(3)={.3,.3,0,.3};
Point(4)={-.3,.3,0,.3};
Line(1)={1,2};
Line(2)={2,3};
Line(3)={3,4};
Line(4)={4,1};
Curve Loop(1)={1,2,3,4};
Plane Surface(1)={1};
Physical Curve(2)={1,2,3,4};
Physical Surface(4)={1};
"""

PARAMETERS = """&SWITCH_LST testcase=60, axisym=.true., read_gmsh=.true., readMeshFromSol={restart} /
&INPUT_LST /
&NUMER_LST nrp=8, tNR=1e-4 /
&ADAPT_LST
    geometry_path='{geometry}', adaptivity={restart}, time_adapt={restart}
    evaluator=1, align_mesh=.false., mesh_size_max=.12, div_adapt=.false., osc_adapt=.false.
/
&GEOM_LST R0=3.4, q=3.5 /
&MAGN_LST /
&TIME_LST dt0=.001, nts={steps} /
&PHYS_LST bcflags(2)=1, diff_nn=2e4 /
&UTILS_LST printint=0 /
&LSSOLV_LST /
&INITIAL_STATE_LST density=1e19, parallel_velocity=0., ion_temperature=30., electron_temperature=30., neutral_density=1e17 /
"""


def coordinates(path):
    with h5py.File(path) as solution:
        xy = solution["mesh/X"][:]
        assert np.isfinite(solution["solution/u"][:]).all()
    np.testing.assert_allclose(xy.min(axis=1), [3.1, -.3], rtol=0, atol=1e-12)
    np.testing.assert_allclose(xy.max(axis=1), [3.7, .3], rtol=0, atol=1e-12)
    return xy


def main(executable, mode, demo=None):
    launcher = shlex.split(os.environ.get("MPIEXEC", "mpirun.openmpi")) + ["-n", "2"] if mode == "parall" else []
    geometry = Path("inputs/square.geo")
    if demo is None:
        # Exercise the full path in the CLI, partition files and restart namelist.
        geometry = Path(*(["geometry_" + "x" * 120] * 8)) / geometry
    command = [*launcher, Path(executable).resolve(), geometry]
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}

    def parameters(restart, steps):
        return PARAMETERS.format(geometry=geometry, restart=restart, steps=steps)

    def startup(root):
        (root / geometry).parent.mkdir(parents=True)
        (root / geometry).write_text(GEOMETRY)
        (root / "param.txt").write_text(parameters(".false.", 1))
        subprocess.run(command, cwd=root, env=env, check=True, timeout=60)
        checkpoint, = root.glob("Sol2D_square*_0001.h5")
        if mode == "parall":
            for rank in (1, 2):
                assert (root / geometry.with_name(f"square_{rank}_2.h5")).is_file()
        return checkpoint, coordinates(checkpoint)

    if demo is not None:
        from hdg_postprocess.api import load_solution

        demo.mkdir()
        checkpoint, _ = startup(demo)
        solution = load_solution(checkpoint)
        figure, axes, fields = solution.plot.physical_overview()
        if not np.isfinite(fields).all():
            raise ValueError(f"Nonfinite physical fields in {checkpoint}")
        solution.mesh.plot.full(ax=axes[-1, -1], linewidth=0.8)
        axes[-1, -1].set_title("Poloidal mesh")
        plot = demo / "overview.png"
        figure.savefig(plot, dpi=150, bbox_inches="tight")
        print(f"Checkpoint {checkpoint}\nPlot {plot}")
        return

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        checkpoint, original = startup(root)
        checkpoint.rename(root / "Sol2D_saved.h5")
        (root / "param.txt").write_text(parameters(".true.", 2))
        subprocess.run([*command, "Sol2D_saved"], cwd=root, env=env, check=True, timeout=60)
        first, = root.glob("Sol2D*_0001.h5")
        second, = root.glob("Sol2D*_0002.h5")
        np.testing.assert_allclose(coordinates(first), original, rtol=0, atol=1e-12)
        assert coordinates(second).shape[1] > original.shape[1], "expected a finer mesh after transfer"
    print("Circular mesh startup, restart and remeshing passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("mode", choices=("serial", "parall"))
    parser.add_argument("--demo", type=Path, help="Keep the first step and plot in a new directory, skipping restart")
    main(**vars(parser.parse_args()))
