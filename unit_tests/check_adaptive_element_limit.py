"""Check real candidate caps and failure propagation on a generic square."""
from pathlib import Path
from math import hypot, sqrt
from statistics import median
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


def curved_wall(height):
    # One coarse edge spans a quadratic wall that bends into the domain.
    return f"""Point(1) = {{1, 0, 0}};
Point(2) = {{1.1, 0, 0}};
Point(3) = {{1.1, 0.05, 0}};
Point(4) = {{1, 0.05, 0}};
Point(5) = {{1.05, {height}, 0}};
Bezier(1) = {{1,5,2}};
Line(2) = {{2,3}};
Line(3) = {{3,4}};
Line(4) = {{4,1}};
Curve Loop(1) = {{1,2,3,4}};
Plane Surface(1) = {{1}};
Transfinite Curve{{1}} = 2;
"""


def check_local_wall_spacing(mesh):
    # For this Bezier wall, x is linear in the curve parameter. Local bisection
    # retains a coarse wall segment while resolving the folded part more finely.
    text = mesh.read_text()
    nodes = text.split("$Nodes\n")[1].split("$EndNodes")[0].splitlines()[1:]
    x = {int(tag): float(value) for tag, value, *_ in map(str.split, nodes)}
    elements = text.split("$Elements\n")[1].split("$EndElements")[0].splitlines()[1:]
    widths = []
    for row in elements:
        _, kind, ntags, *data = map(int, row.split())
        if kind == 64 and data[1] == 1:  # P8 line on the Bezier wall
            a, b = data[ntags:ntags+2]
            widths.append(abs(x[a] - x[b]))
    assert max(widths) > 1.5 * min(widths), "expected different local split depths on the curved wall"


def check_directional_edges(mesh, triangle_type=44, tangent=(1, 1), normal_width=None):
    """Check elongation and, when requested, the median projected normal span."""
    lines = mesh.read_text().splitlines()
    rows = lines[lines.index("$Nodes") + 2:lines.index("$EndNodes")]
    nodes = {int(i): (float(x), float(y)) for i, x, y, _ in (row.split() for row in rows)}
    for axis, lower, upper in [(0, 1.0, 1.1), (1, 0.0, 0.1)]:
        values = [point[axis] for point in nodes.values()]
        assert abs(min(values) - lower) < 1e-10 and abs(max(values) - upper) < 1e-10, "exported square moved"
    tx, ty = tangent
    normal_spans = []
    triangles = 0
    along = across = 0.0
    for row in lines[lines.index("$Elements") + 2:lines.index("$EndElements")]:
        _, element_type, ntags, *data = map(int, row.split())
        if element_type != triangle_type:
            continue
        triangles += 1
        a, b, c = (nodes[node] for node in data[ntags:ntags + 3])
        if normal_width is not None:
            projections = [ty * x - tx * y for x, y in (a, b, c)]
            normal_spans.append((max(projections) - min(projections)) / hypot(tx, ty))
        for start, end in ((a, b), (b, c), (c, a)):
            dx, dy = end[0] - start[0], end[1] - start[1]
            along += (tx * dx + ty * dy)**2
            across += (ty * dx - tx * dy)**2
    assert across > 0 and along > 4 * across, f"expected elongation along {tangent}"
    if normal_width is not None:
        achieved = median(normal_spans)
        assert 0.75 * normal_width <= achieved <= 1.25 * normal_width, (
            f"median normal span {achieved:g} m, requested {normal_width:g} m"
        )
    return triangles


def p8_triangle_count(mesh):
    lines = mesh.read_text().splitlines()
    elements = lines[lines.index("$Elements") + 2:lines.index("$EndElements")]
    return sum(row.split()[1] == "44" for row in elements)


def check_adaptive_size_bounds(scratch, command, environment, geometry_size):
    # A 10 cm square at 25 mm spacing gives roughly 40 triangles. The
    # steep checkpoint requests 3.5 mm; the uniform checkpoint requests no refinement.
    (scratch / "square.geo").write_text(
        GEOMETRY + f"Mesh.MeshSizeMin = {geometry_size};\nMesh.MeshSizeMax = {geometry_size};\n"
    )
    param = scratch / "param.txt"
    param.write_text(re.sub(r"(?m)^( *mesh_size_(?:min|max) *=) [^!\n]*", r"\1 0.025 ", param.read_text()))
    subprocess.run(command, cwd=scratch, env=environment, check=True,
                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=60)
    for candidate in ("cap_mesh_n1.msh", "cap_mesh_n2.msh"):
        count = p8_triangle_count(scratch / "res" / candidate)
        assert 24 <= count <= 60, f"{candidate}: expected 25 mm P8 triangles, found {count}"


def main():
    executable = Path(sys.argv[1]).resolve()
    repository = Path(__file__).resolve().parents[1]
    environment = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    template = (repository / "test/param_initial.txt").read_text()
    template = re.sub(r"(?m)^ *(?:alignment_max_stretch|align_mesh|gradient_fields|gradient_spacing_ratio|max_boundary_repairs) *=[^\n]*\n", "", template)
    mesh_options = {"aligned": "align_mesh = .true.\n    alignment_max_stretch = 3\n    max_boundary_repairs = 0",
                    "native": "align_mesh = .true.\n    gradient_fields = 6",
                    "cap1": "align_mesh = .true.\n    alignment_max_stretch = 1",
                    "off": "align_mesh = .false.\n    alignment_max_stretch = 6"}
    gradient_sizing = "\n    gradient_spacing_ratio = 0.10\n    gradient_fields = 8"
    mesh_options["gradient_aligned"] = "align_mesh = .true.\n    alignment_max_stretch = 10" + gradient_sizing
    mesh_options["combined"] = mesh_options["gradient_aligned"]
    for mode in ("cap1", "off"):
        mesh_options[f"gradient_{mode}"] = mesh_options[mode] + gradient_sizing
    mesh_options["off"] += "\n    gradient_spacing_ratio = 0.10"  # Inactive in indicator mode.
    curve_limits = {"curve_repair": None, "curve_cap": None, "curve_exhausted": 1,
                    "curve_disabled": 0, "curve_limited": 2, "curve_extended": 4}
    for mode, limit in curve_limits.items():
        mesh_options[mode] = "align_mesh = .true."
        if limit is not None:
            mesh_options[mode] += f"\n    max_boundary_repairs = {limit}"
    mesh_options["curve_iso"] = "align_mesh = .false."
    mesh_options["curve_iso_disabled"] = "align_mesh = .false.\n    max_boundary_repairs = 0"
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
                geometry = GEOMETRY
                if mode.startswith("curve_"):
                    geometry = curved_wall(0.098 if mode in ("curve_exhausted", "curve_extended") else 0.085)
                (scratch / "square.geo").write_text(geometry)
                if mode in mesh_options:
                    evaluator = 3 if mode.startswith("gradient_") else 1
                    params = template
                    if mode == "combined":
                        evaluator = 4
                        params = re.sub(r"(?m)^( *param_est\s*=).*", r"\1 1", params)
                        params = re.sub(r"(?m)^( *tol_est\s*=).*", r"\1 1e-10", params)
                    params = re.sub(r"(?m)^(\s*evaluator\s*=\s*)\d+", rf"\g<1>{evaluator}", params)
                    (scratch / "param.txt").write_text(params.replace("&ADAPT_LST",
                                                       "&ADAPT_LST\n    " + mesh_options[mode], 1))
                if mode in ("reject", "periodic", "curve_cap", "curve_exhausted", "curve_disabled", "curve_limited", "curve_iso_disabled"):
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
                if mode.startswith("curve_"):
                    assert (scratch / "square.geo").read_text() == geometry
                if mode in ("curve_repair", "curve_extended", "curve_iso"):
                    assert (scratch / "res/temp.msh").read_bytes() == (scratch / "res/cap_mesh_n1.msh").read_bytes()
                    if mode == "curve_extended":
                        check_local_wall_spacing(scratch / "res/temp.msh")
                elif mode == "aligned":
                    candidate = scratch / "res/temp.msh"
                    assert candidate.read_bytes() == (scratch / "res/cap_mesh_n1.msh").read_bytes()
                    check_directional_edges(candidate)
                elif mode == "gradient_aligned":
                    flat_gradient_count = p8_triangle_count(scratch / "res/cap_mesh_n2.msh")
                    # h = p * eta / |grad(log Te)| for the fixture's (160, -160) /m gradient.
                    check_directional_edges(scratch / "res/cap_mesh_n1.msh",
                                            normal_width=8 * 0.10 / (160 * sqrt(2)))
                elif mode == "combined":
                    check_directional_edges(scratch / "res/cap_mesh_n1.msh")
                    refined = p8_triangle_count(scratch / "res/cap_mesh_n2.msh")
                    assert refined > flat_gradient_count, "density estimator should refine a uniform checkpoint"
                elif mode == "gradient_off":
                    scalar = root / f"{index}-gradient_cap1/res/cap_mesh_n1.msh"
                    result = (scratch / "res/cap_mesh_n1.msh").read_bytes()
                    assert result == scalar.read_bytes()
                    assert result != (root / f"{index}-off/res/temp.msh").read_bytes()
                elif mode == "gradient_cap1":
                    assert (scratch / "res/temp.msh").is_file()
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
                if mode in ("gradient_aligned", "gradient_off"):
                    steep = p8_triangle_count(scratch / "res/cap_mesh_n1.msh")
                    flat = p8_triangle_count(scratch / "res/cap_mesh_n2.msh")
                    assert flat < steep, f"{mode}: uniform checkpoint used {flat} triangles, steep used {steep}"
                    geometry_size = 0.0125 if mode == "gradient_aligned" else 0.05
                    check_adaptive_size_bounds(scratch, [*launcher, str(executable), mode], environment, geometry_size)
                if mode == "gradient_off" and not index:
                    invalid_params = params.replace("&ADAPT_LST", "&ADAPT_LST\n    gradient_spacing_ratio = 0", 1)
                    (scratch / "param.txt").write_text(invalid_params)
                    invalid = subprocess.run([str(executable), mode], cwd=scratch, env=environment,
                                             capture_output=True, text=True, timeout=60)
                    assert invalid.returncode != 0
                    assert "requires a positive finite gradient_spacing_ratio" in invalid.stdout + invalid.stderr
        print("Adaptive element cap: unlimited/exact/oversized candidates, retained mesh/fields, "
              "Newton failure propagation and periodic stop PASS")


if __name__ == "__main__":
    main()
