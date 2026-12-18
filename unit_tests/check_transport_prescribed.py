"""Check prescribed transport through the namelist, HDF5 and diffusion model."""

from pathlib import Path
import subprocess
import sys
import tempfile

import h5py
import numpy as np


def main():
    executable = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        profile = directory / "profile.h5"
        settings = "transport_model='prescribed', profile_path='profile.h5'"

        def run(mode, entries, error=None):
            (directory / "transport_model.nml").write_text(f"&TRANSPORT_MODEL_1D_LST\n{entries}\n/\n")
            result = subprocess.run([executable, mode], cwd=directory, text=True,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if error:
                assert result.returncode and error in result.stdout, result.stdout
            else:
                assert result.returncode == 0, result.stdout

        with h5py.File(profile, "w") as data:
            data["rho_pol"] = [0., .25, 1.]
            for i, key in enumerate(("d", "mu", "chii", "chie"), 1):
                data[key] = 8. * i * np.array([1., 3., 5.])
        run("replace", settings)
        with h5py.File(directory / "output.h5") as data:
            np.testing.assert_array_equal(data["profiles/rho_grid"], [0., .25, 1.])
            np.testing.assert_array_equal(data["coefficients/chi_e_fs"], [4., 12., 20.])
            for name, value in (("transport_model", b"prescribed"), ("profile_operation", b"replace"),
                                ("transport_region_policy", b"core_only")):
                assert data["params/" + name][()].item().strip() == value

        with h5py.File(profile, "a") as data:
            data["size"] = 3
        run("add", settings + ", profile_operation='add', transport_region_policy='core_and_main_sol'")
        run("add_all", settings + ", profile_operation='add', transport_region_policy='legacy_all_regions'")
        run("bad", "profile_path='profile.h5'", "Profile settings require transport_model=prescribed")
        run("bad", "transport_model='unknown'", "transport_model must be")
        run("bad", "transport_model='prescribed'", "requires profile_path")
        run("bad", settings + ", profile_operation='sum'", "profile_operation must be")
        for key, values, error in [
            ("size", 2, "size disagrees"),
            ("rho_pol", [0., .25, .25], "strictly increasing"),
            ("d", [[1., 2., 3.]], "Invalid prescribed transport dataset"),
            ("mu", [1., -1., 3.], "finite and nonnegative"),
            ("chie", [np.nan, 2., 3.], "finite and nonnegative"),
        ]:
            with h5py.File(profile, "a") as data:
                original = data[key][()]
                del data[key]
                data[key] = values
            run("bad", settings, error)
            with h5py.File(profile, "a") as data:
                del data[key]
                data[key] = original
    print("prescribed transport checks: PASS")


if __name__ == "__main__":
    main()
