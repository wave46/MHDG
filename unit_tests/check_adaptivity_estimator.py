"""Run an adaptivity unit driver with the shared triangle node table."""
from pathlib import Path
import os
import shlex
import subprocess
import sys
import tempfile


def main():
    executable = Path(sys.argv[1]).resolve()
    environment = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    with tempfile.TemporaryDirectory(prefix="mhdg-estimator-") as directory:
        scratch = Path(directory)
        launcher = []
        if sys.argv[2:] == ["parall"]:
            launcher = [*shlex.split(os.environ.get("MPIEXEC", "mpirun.openmpi")), "-n", "2"]
        subprocess.run([*launcher, str(executable)], cwd=scratch, env=environment,
                       check=True, timeout=60)


if __name__ == "__main__":
    main()
