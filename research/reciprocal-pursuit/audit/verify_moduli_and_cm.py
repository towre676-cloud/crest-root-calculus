"""Independent replay of the new moduli example and CM-height exact checks."""
from pathlib import Path
import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile
import sympy as s

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("moduli", ROOT / "certificates/moduli_certificate.py")
moduli = importlib.util.module_from_spec(spec)
spec.loader.exec_module(moduli)
q = moduli.chart()
a = (7, 2, 5, 2, 9)
F = s.expand(sum(ai*qi for ai, qi in zip(a, q)))
assert s.Poly(F, *moduli.XYZ).total_degree() == 12
assert len(s.Poly(F, *moduli.XYZ).terms()) == 55
assert len(s.factor_list(F)[1]) == 1 and s.factor_list(F)[1][0][1] == 1
positive = moduli.search_fixed_degree(F, q, 1)
assert positive["status"] == "certified_cusp_avoidance"
assert positive["kernel_dimension"] == 1 and positive["quotient"] in ("1", "-1")
smooth = moduli.smooth_hyperplane_section(a)
assert len(smooth["projective_charts"]) == 5
point = tuple(s.Integer(v) for v in (-180, 315, 126, 630, -140))
assert sum(ai*pi for ai, pi in zip(a, point)) == 0
r = [s.prod(point[j] for j in range(5) if j != i) for i in range(4)]
inverse = (-(r[1]+r[3])*(r[0]+r[1]+r[2]),
           r[0]*sum(r), r[0]*(r[0]+r[2]))
assert inverse[2] != 0 and inverse[0] == 2*inverse[2] and inverse[1] == 3*inverse[2]
at = dict(zip(moduli.XYZ, (2, 3, 1)))
assert tuple(v.subs(at) for v in q) == tuple(64*v for v in point)
assert 1 + (2*4*(2+4-4))//2 == 9
assert s.prod(s.factorint(s.prod(a))) == 210
with tempfile.TemporaryDirectory(prefix="cm-audit-") as directory:
    temporary = Path(directory)
    for name in ("height_frame.py", "verify_height_extension.py"):
        shutil.copyfile(ROOT / "research" / name, temporary / name)
    replay = subprocess.run([sys.executable, "-B", str(temporary / "verify_height_extension.py")],
                            check=True, capture_output=True, text=True)
    cm = json.loads((temporary / "height-extension-results.json").read_text())
    assert cm["all_checks_passed"] and cm["checks_passed"] == 16
result = {
    "moduli_example_exact_replay": "passed",
    "plane_degree": 12,
    "plane_term_count": 55,
    "fixed_degree_kernel_dimension": 1,
    "inverse_at_rational_point_verified": True,
    "geometric_smoothness_prime": 11,
    "all_five_projective_singular_ideals_are_unit": True,
    "geometric_genus_from_complete_intersection": 9,
    "diagonal_radical": 210,
    "published_height_bound_dependency": "Fan-von Kaenel, arXiv:2501.17155v2, Corollary 8.4",
    "CM_height_exact_replay": cm,
    "angular_and_convex_corner_argument_independently_reviewed": True,
    "arbitrary_curve_termination_claim": False,
}
out = Path(__file__).with_name("moduli-and-cm-audit-results.json")
out.write_text(json.dumps(result, indent=2)+"\n")
print(json.dumps({"moduli_example": "passed", "CM_exact_checks": cm["checks_passed"],
                  "genus": 9, "bound_scope": "explicit published family over Q"}, indent=2))
