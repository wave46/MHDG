"""Check real candidate caps and failure propagation on a generic square."""
from pathlib import Path
import os
import re
import shlex
import subprocess
import sys
import tempfile


GEOMETRY = """Point(1) = {1, 0, 0, 1};
Point(2) = {1.1, 0, 0, 1};
Point(3) = {1.1, 0.1, 0, 1};
Point(4) = {1, 0.1, 0, 1};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};
"""


def check_directional_edges(mesh, triangle_type=44, tangent=(1, 1)):
    """Check corner-edge elongation along the tangent and return the triangle count."""
    lines = mesh.read_text().splitlines()
    rows = lines[lines.index("$Nodes") + 2:lines.index("$EndNodes")]
    nodes = {int(i): (float(x), float(y)) for i, x, y, _ in (row.split() for row in rows)}
    tx, ty = tangent
    triangles = 0
    along = across = 0.0
    for row in lines[lines.index("$Elements") + 2:lines.index("$EndElements")]:
        _, element_type, ntags, *data = map(int, row.split())
        if element_type != triangle_type:
            continue
        triangles += 1
        a, b, c = (nodes[node] for node in data[ntags:ntags + 3])
        for start, end in ((a, b), (b, c), (c, a)):
            dx, dy = end[0] - start[0], end[1] - start[1]
            along += (tx * dx + ty * dy)**2
            across += (ty * dx - tx * dy)**2
    assert across > 0 and along > 4 * across, f"expected elongation along {tangent}"
    return triangles


def main():
    executable = Path(sys.argv[1]).resolve()
    repository = Path(__file__).resolve().parents[1]
    environment = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    template = (repository / "test/param_initial.txt").read_text()
    template = re.sub(r"(?m)^ *(?:alignment_max_stretch|align_mesh|gradient_fields) *=[^\n]*\n", "", template)
    mesh_options = {"aligned": "align_mesh = .true.\n    alignment_max_stretch = 3",
                    "native": "align_mesh = .true.\n    gradient_fields = 6",
                    "cap1": "align_mesh = .true.\n    alignment_max_stretch = 1",
                    "off": "align_mesh = .false.\n    alignment_max_stretch = 6"}
    launchers = [[]]
    if sys.argv[2] == "parall":
        launchers.append([*shlex.split(os.environ.get("MPIEXEC", "mpirun.openmpi")), "-n", "2"])
    with tempfile.TemporaryDirectory(prefix="mhdg-element-limit-") as directory:
        root = Path(directory)
        for index, launcher in enumerate(launchers):
            for mode in ["generate", *mesh_options, "reject", "periodic"]:
                scratch = root / f"{index}-{mode}"
                scratch.mkdir()
                (scratch / "res").mkdir()
                (scratch / "square.geo").write_text(GEOMETRY)
                (scratch / "positionFeketeNodesTri2D.h5").symlink_to(
                    repository / "test/positionFeketeNodesTri2D.h5"
                )
                if mode in mesh_options:
                    (scratch / "param.txt").write_text(template.replace("&ADAPT_LST",
                                                       "&ADAPT_LST\n    " + mesh_options[mode], 1))
                if mode in ("reject", "periodic"):
                    (scratch / "res/temp.msh").write_text("preserve previous candidate\n")
                run = subprocess.run([*launcher, str(executable), mode], cwd=scratch,
                                     env=environment, text=True, capture_output=True, timeout=60)
                output = run.stdout + run.stderr
                if mode == "periodic":
                    passed = run.returncode != 0 and "Periodic mesh adaptation failed:" in output
                else:
                    passed = run.returncode == 0 and "ADAPTIVE_ELEMENT_LIMIT_PASS" in output
                if not passed:
                    raise SystemExit(f"FAIL: launcher={launcher} mode={mode}\n{output}")
                if mode == "aligned":
                    candidate = scratch / "res/temp.msh"
                    assert candidate.read_bytes() == (scratch / "res/cap_mesh_n1.msh").read_bytes()
                    check_directional_edges(candidate)
                elif mode in ("cap1", "off"):
                    scalar = root / f"{index}-generate/res/cap_mesh_n2.msh"
                    assert (scratch / "res/temp.msh").read_bytes() == scalar.read_bytes(), mode
                elif mode == "native":
                    assert (scratch / "res/cap_mesh_n1.msh").read_bytes() == (scratch / "res/temp.msh").read_bytes()
                    assert not (scratch / "res/cap_mesh_n2.msh").exists()
                    count = check_directional_edges(scratch / "res/temp.msh", triangle_type=2, tangent=(1, 0))
                    if index:
                        assert count == single_rank_count
                    else:
                        single_rank_count = count
                elif mode == "generate":
                    assert (scratch / "res/cap_mesh_n1.msh").is_file()
                    generated = (scratch / "res/temp.msh").read_bytes()
                    assert (scratch / "res/cap_mesh_n2.msh").read_bytes() == generated
                    assert not (scratch / "res/cap_mesh_n3.msh").exists()
                else:
                    assert (scratch / "res/temp.msh").read_text() == "preserve previous candidate\n"
                    assert sorted(path.name for path in (scratch / "res").iterdir()) == ["temp.msh"]
        print("Adaptive element cap: unlimited/exact/oversized candidates, retained mesh/fields, "
              "Newton failure propagation and periodic stop PASS")


if __name__ == "__main__":
    main()
