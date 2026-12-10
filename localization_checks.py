"""Exact separator, face-localization, and bounded-projection examples."""

import importlib.util
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod
from pathlib import Path


# Isolated Python omits the script directory from sys.path.
spec = importlib.util.spec_from_file_location(
    "contraction_checks", Path(__file__).with_name("contraction_checks.py"))
if spec is None or spec.loader is None:
    raise RuntimeError("cannot load the companion exact linear algebra")
core = importlib.util.module_from_spec(spec)
spec.loader.exec_module(core)
require, rank = core.require, core.rank


def evaluations(sites, degree):
    exponents = list(core.powers(len(sites[0]), degree))
    return [[core.value(x, e) for e in exponents] for x in sites]


def check_separators():
    # Edel's 20 vertices beat the four-independent-families capacity 4*4.
    axes = [tuple(s if i == j else 0 for i in range(3)) + (t,)
            for j in range(3) for s, t in product((-1, 1), repeat=2)]
    twenty = axes + [v + (0,) for v in product((-1, 1), repeat=3)]
    zero = (0, 0, 0, 0)
    require(len(twenty) == 20 and all(tuple(-a for a in x) in twenty for x in twenty),
            "centered 20-site support")
    # Its full affine lattice has odd sum of the first three coordinates.
    # The origin is an ambient relative-interior site in the enlarged lattice.
    markers = [zero, (1, 0, 0, 0), (-1, 0, 0, 0)]
    for p in (None, 7, 11):
        require(rank(evaluations(twenty + markers, 4), p) == 23,
                "twenty-vertex quartic plus three auxiliary sites")
    cube = list(product((0, 2), repeat=4))
    center = (1, 1, 1, 1)
    require(rank(evaluations(cube, 3)) == 15, "critical cube circuit")
    require(rank(evaluations(cube + [center], 4)) == 17, "separator in the circuit case")
    # More degree columns than vertices, but no separator: a 5-node quartic
    # interpolation rule on a line exactly represents evaluation at its sixth node.
    line = [(i, 0, 0, 0) for i in range(6)]
    require(comb(8, 4) > 5 and rank(evaluations(line, 4)) == 5, "dimension-count trap")
    # A simplex with a long edge realizes the obstruction to a further
    # uniform chord marker, even with the other vertices affinely independent.
    for d in (3, 4, 5):
        endpoints = [(0,)*d, (2*d,)+(0,)*(d-1)]
        x = endpoints + [tuple(int(i == j) for i in range(d)) for j in range(1, d)]
        inner = [(i,)+(0,)*(d-1) for i in range(1, d)]
        require(rank(evaluations(x + inner, d)) == len(x) + d-1, "chord packing")
        extra = (d,)+(0,)*(d-1)
        require(rank(evaluations(x + inner + [extra], d)) == len(x) + d-1,
                "d+2 collinear evaluation obstruction")
    print("Rational quartic on the 20-vertex facet, cube circuit, and sharp chord tests passed.")


def check_flat_caps_counterexample():
    # Thirty-three exposed integer points on an odd moment curve. Their
    # centered quartic row is dependent even with the specified small flat caps.
    positive = list(range(201,234,2))
    parameters = positive + [-t for t in positive[:-1]]
    require(len(parameters) == 33 and len(set(parameters)) == 33, "signed parameters")
    curve = [tuple(t**j for j in (1,3,5,7)) for t in parameters]
    for a in parameters:
        vals = [Fraction(3*t,2*a) - Fraction(t**3,2*a**3) for t in parameters]
        require(max(vals) == 1 and vals.count(1) == 1 and vals[parameters.index(a)] == 1,
                "vertex exposure on the odd moment curve")
    degrees = sorted({sum(i*j for i,j in zip(e,(1,3,5,7))) for e in core.powers(4,4)})
    require(degrees[0] == 0 and len(degrees) == 26 and max(degrees) == 28,
            "quartic restriction to the curve")
    matrix = [[t**j for j in degrees] for t in parameters]
    center = [int(j == 0) for j in degrees]
    require(rank(matrix) == rank(matrix + [center]) == 26, "rational center dependence")
    require(rank(evaluations(curve,4),1009) == rank(evaluations(curve+[(0,)*4],4),1009) == 26,
            "ambient quartic evaluations")
    print("33 convex integer vertices obey the small flat caps and have a dependent quartic center.")


def check_colored_faces():
    # A layer of an integral trapezoid has base interval [0,2] at y=0 and
    # [0,1] at y=1. In the cube directions every lattice coordinate is 0 or 1.
    for d in (4, 5, 6):
        corners = [(0, 0), (2, 0), (0, 1), (1, 1)]
        tags = list(product((0, 1), repeat=d-2))
        x = [c + tag for tag in tags for c in corners]
        chosen = tags[:3]
        q = [(1, 0) + tag for tag in chosen]
        t = x + q
        old_rank = rank(evaluations(x, d-1), 11)
        require(old_rank == len(x)-1 and rank(evaluations(t, d-1), 11) == old_rank+3,
                "three marked edges failed to add three independent rows")
        # The edge midpoints interpolate from their two endpoints for affine f,
        # and impose zero net cost on dim E relative to the original vertices.
        for index in range(len(x)):
            f = [int(i == index) for i in range(len(x))]
            f.extend(Fraction(f[4*tags.index(a)] + f[4*tags.index(a)+1], 2) for a in chosen)
            require(all(2*f[len(x)+i] == f[4*tags.index(a)] + f[4*tags.index(a)+1]
                        for i, a in enumerate(chosen)), "affine extension on an edge")
        for p in (3, 5, 7):
            # Enumerating the planar coordinates suffices after the binary
            # coordinates force one common tag. Counts are for unordered tuples.
            for tag in tags:
                section = corners + ([(1, 0)] if tag in chosen else [])
                nonconstant = 0
                for ix in combinations_with_replacement(range(len(section)), p):
                    if any(sum(section[i][j] for i in ix) % p for j in range(2)):
                        continue
                    if len(set(ix)) > 1:
                        require(4 in ix and set(ix) <= {0, 1, 4}, "nonlocalized zero sum")
                        nonconstant += 1
                require(nonconstant == ((p-1)//2 if tag in chosen else 0),
                        "wrong nonconstant count on marked edge")
    print("Zero-sum localization, affine degrees of freedom, and three-edge evaluation ranks passed.")


def check_affine_identity():
    # Two marked edges with a circuit carrying an actual critical annihilator.
    # Varying the weights independently also exercises the identity before
    # imposing the moment condition or constancy of the one-free convolution.
    sites = [(i, y) for y in (0, 1) for i in (0, 2, 1)]
    for p in (5, 7):
        weights_list = [[1, 1, -2, -1, -1, 2], [1, 2, 3, 4, 2, 1]]
        for which, h in enumerate(weights_list):
            steps = [{(0, 0): 1}]
            for _ in range(p-1):
                steps.append(core.convolve(steps[-1], dict(zip(sites, h)), p))
            one = [steps[p-1].get(tuple(-a % p for a in x), 0) for x in sites]
            two = [[steps[p-2].get(tuple((-a-b) % p for a, b in zip(x, y)), 0)
                    for y in sites] for x in sites]
            if which == 0:
                require(len(set(one)) == 1, "one-free contraction must be constant")
                require(all(sum(k*core.value(v, e) for k, v in zip(h, sites)) % p == 0
                            for e in core.powers(2, 1)), "critical moment")
            for idx in (0, 1, 3, 4):
                f = [int(i == idx) for i in range(6)]
                f[2] = (f[0] + f[1])*pow(2, -1, p) % p
                f[5] = (f[3] + f[4])*pow(2, -1, p) % p
                require(all((sum(a*b*c for a,b,c in zip(row,h,f)) - s*y) % p == 0
                            for row,s,y in zip(two,one,f)), "piecewise-affine identity")
    print("Two-free piecewise-affine contraction identity passed.")


def check_projected_fibers():
    # A width-one projected base, with two genuinely different fiber heights
    # in each layer, and arbitrary additional test heights at a base vertex.
    for p in (5, 7, 11):
        x = [(0, 0), (0, 2), (1, 1), (1, 4)]
        t = x + [(0, y) for y in range(p) if (0, y) not in x]
        for n in range(p+1):
            require((n % p == 0) == (n in (0, p)), "mixed base layers")
        markers = [j for j, a in enumerate(t) if a not in x]
        for ix in combinations_with_replacement(range(len(t)), p) if p <= 7 else ():
            if not any(i in markers for i in ix):
                continue
            if any(sum(t[i][axis] for i in ix) % p for axis in range(2)):
                continue
            require(all(t[i][0] == 0 for i in ix), "free-fiber localization")
        require(len(set(t)) == p+2 and rank(evaluations([(i,) for i in range(p)], 3), p) == 4,
                "fiber evaluation budget")
    print("Bounded-projection localization with arbitrary auxiliary fiber heights passed.")


def check_defect_one():
    for d in range(5, 180):
        n = comb(2*d-1, d)
        previous = comb(2*d-3, d-1)
        core_cap = comb(2*d-5, d-2)
        require(n - 1 - 2*previous > core.budget(d), "two-face exterior budget")
        require(n - 1 - previous > 2**d, "second maximal mark")
        require(n - 1 > 3*2**d + core_cap, "projective core and parity budget")
        require(n - comb(d+1, 2) + 4 >= core.budget(d) + previous,
                "projected fiber cutoff")
    # A family of four noncore vertices of one parity must assign different
    # nonempty incidence intersections to the three midpoints from each vertex.
    # Enumerate even nonpolygonal incidence patterns on up to five facets.
    for m in range(2, 6):
        types = [frozenset(c) for j in (1, 2) for c in combinations(range(m), j)]
        for family in combinations_with_replacement(types, 4):
            valid = True
            for a in range(4):
                meets = [family[a] & family[b] for b in range(4) if b != a]
                if any(not s for s in meets) or len(set(meets)) < 3:
                    valid = False
                    break
            require(not valid, "a four-vertex private parity pattern survived")
    # The affine coordinate gluing step for a common moment functional.
    blocks = [{0,1,2,3}, {2,3,4}, {0,4,5}, {0,2,5}]
    shared = [3, -7, 4, 2, 5, -1, 9]
    coefficients = [[u + ((i+2)*(j+1) if j in block else 0)
                     for j, u in enumerate(shared)] for i, block in enumerate(blocks)]
    recovered = [next((c[x] for c, b in zip(coefficients, blocks) if x not in b), 0)
                 for x in range(len(shared))]
    require(all(all(c[x] == recovered[x] for x in range(len(shared)) if x not in b)
                for c, b in zip(coefficients, blocks)), "common representative")
    print("Defect-one numerical gaps, common representative, and four-vertex parity exclusion passed.")


if __name__ == "__main__":
    check_separators()
    check_flat_caps_counterexample()
    check_colored_faces()
    check_affine_identity()
    check_projected_fibers()
    check_defect_one()
