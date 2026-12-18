"""Check the solver's analytical profiles, channel selection and source metadata."""
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

import h5py
import numpy as np


executable = Path(sys.argv[1]).resolve()
mode, model, dimension = sys.argv[2:]
thermal = "TiTe" in model
neutral = "Neutral" in model
momentum = "NeutralGamma" in model
base = """&SWITCH_LST read_gmsh=.true., testcase=54 /
&INPUT_LST /
&NUMER_LST /
&ADAPT_LST /
&GEOM_LST /
&MAGN_LST /
&TIME_LST /
&PHYS_LST /
&UTILS_LST printint=0 /
&LSSOLV_LST /
"""
first = "dr=-.1, sigmar=.15, sigmaz=.22, particle_rate=1e20, parallel_force=-2"
second = "dr=.24, dz=.13, sigmar=.32, sigmaz=.09, particle_rate=2e20"
strengths = [[1.e20, 2.e20], [-2., 0.]]
if thermal:
    first += ", ion_power=1000"
    second += ", electron_power=500"
    strengths.extend([[1000., 0.], [0., 500.]])
if neutral:
    second += ", neutral_particle_rate=4e19"
    strengths.append([0., 4.e19])
if momentum:
    first += ", neutral_parallel_force=1.5"
    strengths.append([1.5, 0.])
if model.endswith("k"):
    strengths.append([0., 0.])
if model == "NGammaVort":
    strengths.extend([[0., 0.], [0., 0.]])

# Sample fixed physical positions as the magnetic axis moves. Include overlap,
# the 1/e point and points beyond the cutoff in each direction.
points = np.array([[2., .1], [2.15, .1], [2.34, .23], [2.55, .28], [1.4, .1], [2.1, .9]])


def profile(dr, dz, sr, sz):
    rc = np.array([[2.1], [2.2]]) + dr
    x = (points[:, 0] - rc) / sr
    y = (points[:, 1] - .1 - dz) / sz
    g = np.where(np.maximum(abs(x), abs(y)) < 3, np.exp(-x*x-y*y), 0.)
    return g / (2 * np.pi**2 * rc * sr * sz)


def run(groups, argument, ranks=1, threads=1, error=None, legacy="", testcase=54):
    text = base.replace("&PHYS_LST /", f"&PHYS_LST {legacy} /")
    text = text.replace("testcase=54", f"testcase={testcase}").replace("&GEOM_LST /", "&GEOM_LST R0=2.1 /")
    text += "".join(f"&GAUSSIAN_SOURCE_LST {group} /\n" for group in groups)
    (directory / "param.txt").write_text(text)
    cmd = [str(executable), argument]
    if ranks > 1:
        cmd = shlex.split(os.environ.get("MPIEXEC", "mpirun.openmpi")) + ["-n", str(ranks)] + cmd
    env = {**os.environ, "OMP_NUM_THREADS": str(threads), "OPENBLAS_NUM_THREADS": "1"}
    result = subprocess.run(cmd, cwd=directory, env=env, text=True, capture_output=True, timeout=45)
    output = result.stdout + result.stderr
    if error:
        assert result.returncode and error in output, output
    else:
        assert result.returncode == 0 and "HDF5-DIAG" not in output, output
    if argument == "sample" and not error:
        rows = [line.split()[1:] for line in output.splitlines() if line.startswith("GAUSSIAN_POINT")]
        return np.array(rows, float).reshape(2, len(points), len(strengths))
    return output


with tempfile.TemporaryDirectory(prefix="gaussian-sources-") as root:
    directory = Path(root)
    np.savetxt(directory / "points.txt", points, header=str(len(points)), comments="")
    assert "INACTIVE_PASS" in run([], "input")
    assert "INACTIVE_PASS" in run(["particle_rate=0"], "input")
    retired = "no longer applies its legacy volume source"
    old_keys = "density_source=1.59, ener_source_e=150, ener_source_ee=150, sigma_source=.05, fluxg_trunc=.2"
    assert retired not in run([], "input", legacy=old_keys)
    assert retired not in run([], "input", testcase=60)
    if dimension == "3D":
        for case in (51, 53, 55):
            assert retired in run([], "input", testcase=case)
        assert (retired in run([], "input", testcase=52)) == (thermal or not neutral)
    else:
        assert retired not in run([], "input", testcase=52)
        assert retired in run([], "input", testcase=52, legacy=old_keys)
        for case in (61, 62):
            assert (retired in run([], "input", testcase=case)) == thermal
    run([first, "particle_rate=1"], "input", error="positive sigmar")
    run(["ion_power=-1"], "input", error="nonnegative")
    run(["parallel_force=NaN"], "input", error="must be finite")
    run([first + ", r_center=2.1, z_center=.1"], "input", error="use either")
    run([second + ", z_center=.1"], "input", error="specify both")
    run(["r_center=0, z_center=.1, particle_rate=1"], "input", error="positive r_center")
    if not thermal:
        run([first + ", ion_power=1"], "input", error="require energy equations")
    if not neutral:
        run([second + ", neutral_particle_rate=1"], "input", error="requires neutral density")
    if not momentum:
        run([second + ", neutral_parallel_force=1"], "input", error="requires neutral momentum")
    run(["dr=-10, sigmar=.1, sigmaz=.1, particle_rate=1"], "sample", error="positive radial centre")
    outside = run(["dr=10, sigmar=.1, sigmaz=.1, particle_rate=1"], "sample")
    np.testing.assert_array_equal(outside, 0.)

    shapes = np.stack([profile(-.1, 0., .15, .22), profile(.24, .13, .32, .09)], axis=-1)
    expected = shapes @ np.array(strengths).T
    # The first axis is (2.1, .1). A fixed centre or circular (R0, 0)
    # with a vertical offset gives the same profile on both trials.
    fixed = first.replace("dr=-.1", "r_center=2., z_center=.1")
    circular = first.replace("dr=-.1", "dr=-.1, dz=.1")
    fixed_values = shapes[0, :, 0, None] * np.array(strengths)[:, 0]
    np.testing.assert_allclose(run([circular], "sample", testcase=62), [fixed_values]*2, rtol=2.e-13)
    mixed = run([fixed, second], "sample")
    np.testing.assert_allclose(mixed, fixed_values + shapes[:, :, 1, None]*np.array(strengths)[:, 1], rtol=2.e-13)
    with h5py.File(directory / "sources.h5") as h:
        np.testing.assert_array_equal(h["gaussian_sources/r_center_m"][:], [2., 0.])
        np.testing.assert_array_equal(h["gaussian_sources/z_center_m"][:], [.1, 0.])
    if thermal:
        tiny = "heating_power=1.e-6, heating_sigmar=.15, heating_sigmaz=.22"
        np.testing.assert_array_equal(run([], "sample", legacy=tiny), 0.)
        explicit = run(["ion_power=1.e-6, sigmar=.15, sigmaz=.22"], "sample")
        np.testing.assert_allclose(explicit[:, :, 2], 1.e-6 * profile(0., 0., .15, .22), rtol=2.e-13)
        legacy = "heating_power=2000, heating_dr=-.1, heating_sigmar=.15, heating_sigmaz=.22"
        for selector, fraction in [("heating_equation=4", 0.), ("heating_equation=3, heating_ion_fraction=.25", .25)]:
            heat = np.zeros_like(expected)
            heat[:, :, 2] = 2000 * fraction * shapes[:, :, 0]
            heat[:, :, 3] = 2000 * (1-fraction) * shapes[:, :, 0]
            old = legacy + ", " + selector
            np.testing.assert_allclose(run([], "sample", legacy=old), heat, rtol=2.e-13)
            combined = run([first, second], "sample", legacy=old)
            np.testing.assert_allclose(combined, expected + heat, rtol=2.e-13)

    for ranks, threads in [(1, 1), (2 if mode == "parall" else 1, 2)]:
        actual = run([first, second], "sample", ranks, threads)
        np.testing.assert_allclose(actual, expected, rtol=2.e-13)
        with h5py.File(directory / "sources.h5") as h:
            sources = h["gaussian_sources"]
            metadata = {
                "dr_m": [-.1, .24], "dz_m": [0., .13],
                "sigmar_m": [.15, .32], "sigmaz_m": [.22, .09],
                "particle_rate_s-1": [1.e20, 2.e20], "parallel_force_N": [-2., 0.],
                "ion_power_W": [1000. if thermal else 0., 0.],
                "electron_power_W": [0., 500. if thermal else 0.],
                "neutral_particle_rate_s-1": [0., 4.e19 if neutral else 0.],
                "neutral_parallel_force_N": [1.5 if momentum else 0., 0.],
            }
            for key, values in metadata.items():
                np.testing.assert_allclose(sources[key][:], values, rtol=1.e-14)
        print(f"Gaussian sources: {model} {dimension}, {ranks} ranks, {threads} threads PASS")
