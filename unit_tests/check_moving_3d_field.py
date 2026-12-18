"""Cold solver check for 3D field sampling between two physical timestamps."""
from math import erf
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.convert_equilibrium import convert_equilibria


TIMESTEP = 7.5e-9
FRAME_TIME = 1.e-8
TOROIDAL_SPAN = 6.0
DENSITY = 1.e19
MESH = """$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
4
1 2.0 0.0 0
2 2.6 0.0 0
3 2.6 0.6 0
4 2.0 0.6 0
$EndNodes
$Elements
6
1 1 2 2 2 1 2
2 1 2 2 2 2 3
3 1 2 2 2 3 4
4 1 2 2 2 4 1
5 2 2 4 4 1 2 3
6 2 2 4 4 1 3 4
$EndElements
"""


def write_parameters(directory):
    template = ROOT / "regression_tests/cases/inputs/param_axisymmetric_3d.txt"
    text = re.sub(r"(?m)^[ \t]*(ME|field_dimensions\([12]\))\s*=.*\n", "", template.read_text())
    settings = {
        "steady": ".false.", "dt0": f"{TIMESTEP:.17g}", "tmax": f"{TOROIDAL_SPAN}",
        "nrp": "1", "tNR": "1e-3", "flux_gaussian_width": "0.0", "density": f"{DENSITY}", "printint": "0",
    }
    for key, value in settings.items():
        text, count = re.subn(rf"(?m)^([ \t]*{key}\s*=).*$", rf"\g<1> {value}", text)
        if count != 1:
            raise ValueError(f"Expected one {key} in {template}")
    text = text.replace(
        "&TIME_LST", f"&TIME_LST\n  time_mode = 'fixed'\n  time_units = 'seconds'\n  t_final = {TIMESTEP:.17g}",
    )
    # The PETSc trace-guess test compares direct and iterative solves of the absolute system.
    text = text.replace("&NUMER_LST", "&NUMER_LST\n  newton_formulation = 'absolute'")
    text = text.replace("&UTILS_LST", "&UTILS_LST\n  balance_diagnostics_mode = 'detailed'")
    (directory / "param.txt").write_text(text)


def write_field(directory):
    phi = np.arange(4)*np.pi/2
    r, z = np.array([1.8, 2.3, 2.8]), np.array([-.2, .4, .8])
    angle, radius, height = np.meshgrid(phi, r, z, indexing="ij")
    frames = []
    for index, timestamp in enumerate((0., FRAME_TIME)):
        path = directory / f"field_{index:04d}.h5"
        with h5py.File(path, "w") as field:
            field["r2D"], field["z2D"] = np.meshgrid(r, z, indexing="ij")
            field["phi"], field["time"] = phi, timestamp
            field["Br3D"] = np.zeros_like(radius)
            field["Bz3D"] = .001*np.cos(angle) + .002*index
            field["Bphi3D"] = 4 + .1*radius - .05*height + .75*index
            field["flux3D"] = .3*radius + .2*height + .1*index
        frames.append(path)
    convert_equilibria(frames, directory / "equilibrium.h5")
    return phi


def check_checkpoint(directory, phi):
    checkpoint, = directory.glob("Sol3D*_0001.h5")
    with h5py.File(checkpoint) as h:
        assert "feedback_chord" not in h["simulation_parameters/physics"]
        time = h["simulation_parameters/time"]
        fraction = TIMESTEP/FRAME_TIME
        np.testing.assert_allclose(time["Current_time_seconds"][:], [TIMESTEP], rtol=0, atol=1e-16)
        np.testing.assert_allclose(time["Equilibrium_fraction"][:], [fraction], rtol=0, atol=1e-12)
        assert time["Equilibrium_frame_left"][0] == 0
        assert time["Equilibrium_frame_right"][0] == 1
        assert not h["magnetic/normalized_flux_available"][0]
        r, z = h["mesh/X"][:]
        angles = h["mesh/toroidal"][:]
        shape = (len(angles), len(r))
        # The last mesh plane lies between the last input plane and 2*pi.
        bz = .001*np.interp(angles, np.r_[phi, 2*np.pi], np.r_[np.cos(phi), 1.]) + .002*fraction
        expected = np.array([np.zeros(shape), np.broadcast_to(bz[:, None], shape),
                             np.broadcast_to(4+.1*r-.05*z+.75*fraction, shape)]).reshape(3, -1)
        np.testing.assert_allclose(h["magnetic/magnetic_field"][:], expected, rtol=0, atol=5e-14)
        expected_flux = np.tile(.3*r+.2*z+.1*fraction, len(angles))
        np.testing.assert_allclose(h["magnetic/magnetic_flux"][:], expected_flux, rtol=0, atol=5e-14)
        # The first Newton assembly sees uniform density on the 0.6 x 0.6 rectangle at R=2.3 m.
        diagnostics = h["diagnostics"]
        particles = DENSITY * TOROIDAL_SPAN * .6**2 * 2.3
        np.testing.assert_allclose(diagnostics["equations/n/content"][:], particles, rtol=5e-13, atol=0.)
        assert diagnostics["physical_boundary_complete"][0]
        for field in ("u", "q", "u_tilde"):
            assert np.all(np.isfinite(h[f"solution/{field}"][:])), field


def check_trace_guess(directory, command, env):
    # The current trace already satisfies rtol relative to the large absolute RHS.
    # KSP must still resolve the correction, or Newton sees an almost zero update.
    param = directory / "param.txt"
    original = param.read_text()
    iterative = original.replace("KSPPREONLY", "KSPFGMRES").replace("rtol = 1e-8", "rtol = 1e-5")
    assert "KSPFGMRES" in iterative and "rtol = 1e-5" in iterative and "igz = .false." in iterative
    param.write_text(iterative)
    checkpoint, = directory.glob("Sol3D_mesh_*_0001.h5")
    direct = directory / "direct.h5"
    checkpoint.rename(direct)
    result = subprocess.run(command, cwd=directory, env=env, text=True, capture_output=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    with h5py.File(direct) as expected, h5py.File(checkpoint) as actual:
        for key in ("solution/u", "solution/q", "solution/u_tilde"):
            np.testing.assert_allclose(actual[key][:], expected[key][:], rtol=1.e-10, atol=1.e-12)
    # With Jacobi, the first correction meets the RHS-relative tolerance.
    # Requiring the same reduction relative to the initial residual takes extra iterations.
    jacobi = iterative.replace("PCLU", "PCJACOBI").replace("petsc_factor_solver = 'mumps'", "petsc_factor_solver = ''")
    param.write_text(jacobi)
    result = subprocess.run(command, cwd=directory, env=env, text=True, capture_output=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    assert re.findall(r"Number of Iterations:\s+(\d+)", result.stdout) == ["1"], result.stdout
    param.write_text(original)


def check_legacy_restart(directory, command, env):
    def solve(*args, expected_error=None):
        result = subprocess.run([*command, *args], cwd=directory, env=env,
                                text=True, capture_output=True, timeout=60)
        log = result.stdout + result.stderr
        if expected_error is None:
            assert result.returncode == 0, log
        else:
            assert result.returncode != 0 and expected_error in log, log
        return log

    def check_geometry(physics, phi):
        chord = physics["feedback_chord"]
        np.testing.assert_array_equal(chord["endpoints_m"][:], [2.1, .45, 2.5, .15])
        assert chord["phi_rad"][0] == phi
        assert "feedback_chord_xpr" not in physics
        assert "phi" not in physics["feedback_derivative"]

    param = directory / "param.txt"
    original = param.read_text()
    fixed = "\n&GAUSSIAN_SOURCE_LST r_center=2.3, z_center=.3, sigmar=1., sigmaz=1., ion_power=1000 /\n"
    param.write_text(original + fixed + "&GAUSSIAN_SOURCE_LST sigmar=.1, sigmaz=.1, ion_power=1000 /\n")
    solve(expected_error="Set r_center and z_center")
    param.write_text(original.replace("testcase = 54", "testcase = 52") + fixed)
    log = solve()
    assert log.count("no longer applies its legacy volume source") == 1, log
    with h5py.File(next(directory.glob("Sol3D_mesh_*_0001.h5"))) as h:
        # A centred Gaussian clipped by the 0.6 x 0.6 m rectangle and toroidal span.
        applied = 1000 * erf(.3)**2 * TOROIDAL_SPAN / (2*np.pi)
        eq = h["diagnostics/equations"]
        np.testing.assert_allclose(eq["nEi/physical/volume_components/prescribed_source"][:], applied, rtol=1.e-5)
        np.testing.assert_array_equal(eq["nEe/physical/volume_components/prescribed_source"][:], 0.)
        np.testing.assert_array_equal(eq["n/physical/volume_components/prescribed_source"][:], 0.)
    text = original.replace("&SWITCH_LST", "&SWITCH_LST\n  target_variable = 1")
    text = text.replace("&INPUT_LST", "&INPUT_LST\n  target_density_path = 'target.h5'")
    text = text.replace("&PHYS_LST", "&PHYS_LST\n  feedback_propotional_gain = 0.1")
    param.write_text(text)
    target = directory / "target.h5"
    with h5py.File(target, "w") as h:
        h["time"], h["target_density"] = [0., 1.], [1.2e19, 1.2e19]
        h["x_lower"], h["x_upper"] = 2.1, 2.5
        h["y_lower"], h["y_upper"] = .45, .15
        h["phi"] = np.nan
    solve(expected_error="Density feedback requires a finite phi")
    with h5py.File(target, "r+") as h:
        h["phi"][...] = 3.75
    log = solve()
    assert "missing /phi" not in log
    initial, = directory.glob("Sol3D_mesh_*_0000.h5")
    with h5py.File(initial) as h:
        physics = h["simulation_parameters/physics"]
        check_geometry(physics, 3.75)
        assert not physics["feedback_derivative/initialized"][0]
    seed, = directory.glob("Sol3D_mesh_*_0001.h5")
    # Uniform density on a 0.5 m chord crossing both triangles. The last
    # sample in the existing feedback quadrature is at 999/1000 of its length.
    uniform = DENSITY * .5 * .999
    with h5py.File(seed) as h:
        physics = h["simulation_parameters/physics"]
        check_geometry(physics, 3.75)
        np.testing.assert_allclose(physics["n_li"][:], uniform, rtol=1.e-12)
        np.testing.assert_allclose(physics["puff"][:], 4.e18 + .1*(6.e18-uniform), rtol=1.e-12)

    # Numbered legacy frames use the previous accepted clock to validate dt.
    text = re.sub(r"(?m)^  (time_mode|time_units|t_final) = .*\n", "", param.read_text())
    text = text.replace("&SWITCH_LST", "&SWITCH_LST\n  ME = .true.")
    text = text.replace("equilibrium.h5", "field_0000.h5").replace("nts = 1", "nts = 2")
    param.write_text(text)
    shutil.copyfile(directory / "field_0001.h5", directory / "field_0002.h5")
    for step in range(3):
        with h5py.File(directory / f"field_{step:04d}.h5", "r+") as frame:
            frame["time"][...] = step * FRAME_TIME
            frame["dt"] = FRAME_TIME

    solve()
    seed, = directory.glob("Sol3D_mesh_*_0001.h5")
    last, = directory.glob("Sol3D_mesh_*_0002.h5")
    continuous = directory / "continuous.h5"
    last.rename(continuous)
    solve(seed.name)
    with h5py.File(continuous) as expected, h5py.File(last) as actual:
        for key in ("simulation_parameters/time/Current_time", "simulation_parameters/time/Current_time_step_number",
                    "magnetic/magnetic_field", "solution/u", "solution/q", "solution/u_tilde"):
            np.testing.assert_allclose(actual[key][:], expected[key][:], rtol=1.e-12, atol=1.e-13)

        for name in ("n_li", "puff", "feedback_integral_error", "feedback_previous_error"):
            key = "simulation_parameters/physics/" + name
            np.testing.assert_allclose(actual[key][:], expected[key][:], rtol=1.e-12)

    # Discontinuous P1 density in two sectors. Check interior interpolation,
    # the increasing-angle side of an interface and the periodic seam.
    varying = directory / "Sol3D_varying.h5"
    shutil.copyfile(seed, varying)
    with h5py.File(varying, "r+") as h:
        # Older checkpoints have no chord metadata. Use the current target.
        del h["simulation_parameters/physics/feedback_chord"]
        u = h["solution/u"][:].reshape(2, 2, 2, 3, 4)
        u[..., 0] = 1. + 1.e-5*np.array([[1., 2.], [4., 8.]])[:, None, :, None]
        h["solution/u"][:] = u.ravel()
    for phi, factor in ((3.75, 5.), (3., 4.), (TOROIDAL_SPAN, 1.), (None, 1.)):
        with h5py.File(target, "r+") as h:
            if phi is None:
                del h["phi"]
            else:
                h["phi"][...] = phi
        log = solve(varying.name)
        assert log.count("Using phi = 0 rad for 3D density feedback") == int(phi is None), log
        with h5py.File(last) as h:
            physics = h["simulation_parameters/physics"]
            check_geometry(physics, 0. if phi is None else phi)
            np.testing.assert_allclose(physics["n_li"][:], uniform*(1. + 1.e-5*factor), rtol=1.e-12)

    for name, message in (("toroidal", "Toroidal restart angles"), ("X", "Restart coordinates"),
                          ("T", "Restart connectivity"), ("F", "Restart face numbering"),
                          ("Ndir", "Restart Dirichlet face count")):
        bad = directory / "Sol3D_bad.h5"
        shutil.copyfile(seed, bad)
        with h5py.File(bad, "r+") as checkpoint:
            data = checkpoint["mesh/" + name]
            values = data[:]
            values.flat[-1] += 1
            data[...] = values
        solve(bad.name, expected_error=message)


def main(executable, mode):
    executable = str(Path(executable).resolve())
    launcher = shlex.split(os.environ.get("MPIEXEC", "mpirun.openmpi")) + ["-n", "2"] if mode == "parall" else []
    with tempfile.TemporaryDirectory(prefix="mhdg-moving-3d-field-") as scratch:
        directory = Path(scratch)
        (directory / "res").mkdir()
        (directory / "mesh.msh").write_text(MESH)
        write_parameters(directory)
        phi = write_field(directory)
        env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
        run = subprocess.run([*launcher, executable, "mesh"], cwd=directory, env=env,
                             text=True, capture_output=True, timeout=60)
        if run.returncode != 0:
            raise SystemExit(run.stdout + run.stderr)
        assert "Balance diagnostics (" not in run.stdout
        check_checkpoint(directory, phi)
        check_trace_guess(directory, [*launcher, executable, "mesh.msh"], env)
        check_legacy_restart(directory, [*launcher, executable, "mesh.msh"], env)
    print("Moving 3D field cold and restart checks passed")


if __name__ == "__main__":
    main(*sys.argv[1:])
