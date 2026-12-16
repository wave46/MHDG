"""Check production automatic tau values and geometry in 2D and TOR3D.

Uses existing support modules in --build-dir; each physics variant is compiled
in isolation, without rebuilding or running the solver.
"""
from pathlib import Path
import argparse
import subprocess
import tempfile

from check_stabilization import FLAGS, ROOT


def check_dimension(build, ndim):
    flags = [*FLAGS, *(['-DTOR3D'] if ndim == 3 else [])]
    with tempfile.TemporaryDirectory(prefix=f'tau_values_{ndim}d_') as directory:
        tmp = Path(directory)
        includes = ['-I', str(tmp), '-I', str(build), '-J', str(tmp)]

        def run(command):
            subprocess.run(command, cwd=tmp, check=True)

        objects = []
        for name in ['physics', 'heat_fluxes/heat_fluxes', 'heat_fluxes/classical',
                     'heat_fluxes/core_corrections', 'heat_fluxes/free_streaming', 'physics_stabilization']:
            source = ROOT/'src/Models/NGammaTiTe'/f'{name}.f90'
            obj = tmp/f'{source.stem}.o'
            run(['gfortran', *flags, *includes, '-c', str(source), '-o', str(obj)])
            objects.append(str(obj))
        run(['gfortran', *flags, *includes,
             str(ROOT/'unit_tests/fortran/test_stabilization_values.f90'),
             *objects, *[str(build/name) for name in ['globals.o', 'neutral_flux_limiter.o', 'interpolation.o', 'magnetic_topology.o', 'flux_surface_geometry.o', 'magnetic_geometry_state.o']],
             '-Wl,--gc-sections', '-o', str(tmp/'probe')])
        result = subprocess.run([str(tmp/'probe')], cwd=tmp, check=True,
                                capture_output=True, text=True)
        print(result.stdout, end='')
        if 'Stabilization values: PASS' not in result.stdout:
            raise RuntimeError(f'{ndim}D coefficient check did not finish')


def check_isothermal(build):
    flags = [flag for flag in FLAGS if not flag.startswith('-D') or flag == '-DNGAMMA']
    with tempfile.TemporaryDirectory(prefix='tau_values_isothermal_') as directory:
        tmp = Path(directory)
        includes = ['-I', str(tmp), '-I', str(build), '-J', str(tmp)]
        subprocess.run(['gfortran', *flags, *includes, '-c', str(ROOT/'src/Models/NGamma/physics.f90'),
                        '-o', 'physics.o'], cwd=tmp, check=True)
        subprocess.run(['gfortran', *flags, *includes,
                        str(ROOT/'unit_tests/fortran/test_stabilization_isothermal.f90'),
                        'physics.o', str(build/'globals.o'), '-Wl,--gc-sections', '-o', 'probe'], cwd=tmp, check=True)
        result = subprocess.run([str(tmp/'probe')], cwd=tmp, check=True, capture_output=True, text=True)
        print(result.stdout, end='')
        if 'Isothermal stabilization values: PASS' not in result.stdout:
            raise RuntimeError('Isothermal coefficient check did not finish')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build-dir', type=Path, default=ROOT/'lib')
    args = parser.parse_args()
    for ndim in (2, 3):
        check_dimension(args.build_dir.resolve(), ndim)
    check_isothermal(args.build_dir.resolve())


if __name__ == '__main__':
    main()
