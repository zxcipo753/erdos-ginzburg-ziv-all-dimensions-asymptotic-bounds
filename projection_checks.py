"""Rational covering certificates and integer tests for proper charts in rank five."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import gcd


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


# The twelve integral representatives in the supplied three-dimensional verifier.
MODELS = (
    ((0,0,0),(0,1,3),(3,1,0),(3,2,3),(0,-1,0),(0,0,3)),
    ((0,0,0),(0,1,2),(4,1,0),(4,2,2),(0,-1,0),(0,0,2)),
    ((0,0,0),(0,0,1),(0,2,1),(0,2,2),(2,0,1),(2,0,2),(2,2,2),(2,2,3)),
    ((0,0,0),(2,0,0),(4,4,0),(2,4,0),(1,0,2)),
    ((0,0,0),(2,0,0),(1,2,0),(3,2,4)), ((0,0,0),(2,0,0),(3,3,0),(2,3,0),(1,0,3)),
    ((0,0,0),(1,0,0),(2,5,0),(3,0,5)), ((0,0,0),(3,0,0),(0,3,0),(0,0,3)),
    ((0,0,0),(3,0,0),(1,3,0),(2,0,3)), ((0,0,0),(4,0,0),(0,4,0),(0,0,2)),
    ((0,0,0),(4,0,0),(2,4,0),(1,0,2)), ((0,0,0),(6,0,0),(0,3,0),(0,0,2)),
)


def diff(a, b):
    return tuple(x-y for x,y in zip(a,b))


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def sites(vertices):
    facets = set()
    for a,b,c in combinations(vertices,3):
        n = cross(diff(b,a),diff(c,a))
        if not any(n):
            continue
        divisor = gcd(gcd(n[0], n[1]), n[2])
        n = tuple(x//divisor for x in n)
        vals = [dot(n,x) for x in vertices]
        for sign in (-1,1):
            h = sign*dot(n,a)
            if min(sign*v for v in vals) == h:
                facets.add((tuple(sign*x for x in n), h))
    box = product(*(range(min(v),max(v)+1) for v in zip(*vertices)))
    output = [x for x in box if all(dot(n,x) >= h for n,h in facets)]
    require(all(any(dot(n,x) == h for n,h in facets) for x in output), "model is not hollow")
    return output


def caps(points, plane_cap):
    rows = {(4,(i,)) for i in range(len(points))}
    for a,b in combinations(points,2):
        line = tuple(i for i,x in enumerate(points) if not any(cross(diff(x,a),diff(b,a))))
        if len(line)*4 > 9:
            rows.add((9,line))
    for a,b,c in combinations(points,3):
        n = cross(diff(b,a),diff(c,a))
        if any(n):
            plane = tuple(i for i,x in enumerate(points) if dot(n,diff(x,a)) == 0)
            if len(plane)*4 > plane_cap:
                rows.add((plane_cap,plane))
    return sorted(rows)


def covering_bound(n, constraints):
    # Exact simplex dictionary, adapted from the supplied hollow_tables.py.
    # Feasibility and equality of the two objectives are checked independently.
    free = list(range(n))
    basic = list(range(n,n+len(constraints)))
    rows = [[Fraction(i in ix) for i in range(n)] + [Fraction(c)] for c,ix in constraints]
    obj = [Fraction(-1)]*n + [Fraction(0)]
    while min(obj[:-1]) < 0:
        j = min((j for j in range(n) if obj[j] < 0),key=free.__getitem__)
        i = min((i for i,row in enumerate(rows) if row[j] > 0),
                key=lambda i: (rows[i][-1]/rows[i][j],basic[i]))
        scale = rows[i][j]
        rows[i][j] = Fraction(1)
        pivot = [v/scale for v in rows[i]]
        rows[i] = pivot
        for k,row in enumerate(rows + [obj]):
            if k == i or not row[j]:
                continue
            multiplier = row[j]
            row[j] = Fraction(0)
            for h,v in enumerate(pivot):
                if v:
                    row[h] -= multiplier*v
        free[j],basic[i] = basic[i],free[j]
    x, y = [0]*n, [0]*len(constraints)
    for i,row in zip(basic,rows):
        if i < n:
            x[i] = row[-1]
    for i,a in zip(free,obj):
        if i >= n:
            y[i-n] = a
    require(min(x) >= 0 and min(y) >= 0, "negative certificate")
    require(all(sum(x[i] for i in ix) <= c for c,ix in constraints), "primal infeasible")
    require(all(sum(a for a,(_,ix) in zip(y,constraints) if i in ix) >= 1 for i in range(n)),
            "dual does not cover every site")
    require(sum(x) == sum(a*c for a,(c,_) in zip(y,constraints)) == obj[-1], "duality gap")
    return obj[-1]


def nine_profiles(length):
    levels = range(length+1)
    pairs = list(combinations_with_replacement(levels,2))
    profiles = set()
    for corners in combinations_with_replacement(levels,3):
        for collapsed in (False,True):
            choices = [[b for b in pairs if sum(b) == corners[i]+corners[j]
                        and (b[0] == b[1]) == collapsed] for i,j in combinations(range(3),2)]
            for three_pairs in product(*choices):
                projected = list(corners) + [x for pair in three_pairs for x in pair]
                counts = tuple(projected.count(i) for i in levels)
                if max(counts) <= 4:
                    profiles.add(counts)
    return profiles


def low_facet_test(target):
    """Test the degree-three tetrahedron with one specified facet of mass <=20."""
    pts = sorted(sites(MODELS[7]))
    idx = {x:i for i,x in enumerate(pts)}
    units = [tuple(int(i == j) for i in range(3)) for j in range(3)]
    def add(a,b):
        return tuple(x+y for x,y in zip(a,b))
    def scale(k,a):
        return tuple(k*x for x in a)
    origin = (0,0,0)
    pairs = list(combinations(range(3),2))
    short, long = nine_profiles(2), nine_profiles(3)
    limits = {}
    for size, profiles in ((2,short),(3,long)):
        for prefix in product(range(5),repeat=size):
            allowed = [v for v in range(5) if sum(prefix)+v < 9 or
                       (sum(prefix)+v == 9 and prefix+(v,) in profiles)]
            limits[prefix] = max(allowed,default=-1)
    lines = set()
    for a,b in combinations(pts,2):
        indices = tuple(i for i,x in enumerate(pts) if not any(cross(diff(x,a),diff(b,a))))
        if len(indices) >= 3:
            lines.add(indices)
    # Every three- or four-site line is filled consecutively by convexity.
    planes = [ix for c,ix in caps(pts,(target-1)//2) if c == (target-1)//2]
    bary = [(3-sum(x),)+x for x in pts]
    facet_indices = [[i for i,b in enumerate(bary) if b[f] == 0] for f in range(4)]
    centers = [next(i for i in ix if max(bary[i]) == 1) for ix in facet_indices]
    def has_lattice_interior(f,counts):
        j,k = [axis for axis in range(4) if axis != f][:2]
        occupied = [(bary[i][j]-1,bary[i][k]-1) for i in facet_indices[f] if counts[i]]
        rays = [v for v in occupied if v != (0,0)]
        if not rays:
            return False
        for u,v in rays:
            side = [u*y-v*x for x,y in rays]
            if min(side) >= 0 or max(side) <= 0:
                return False
        if counts[centers[f]]:
            return True
        ux,uy = occupied[0]
        directions = [(x-ux,y-uy) for x,y in occupied]
        index = 0
        for (a,b),(c,d) in combinations(directions,2):
            index = gcd(index,a*d-b*c)
        require(index>0, "interior test inferred zero lattice rank")
        return all((a*uy-b*ux) % index == 0 for a,b in directions)
    crossing = [scale(3,x) for x in units]
    crossing += [add(units[i],scale(2,units[j])) for i,j in pairs]
    crossing += [add(units[j],scale(2,units[i])) for i,j in pairs]
    require(len(set(crossing)) == 9 and all(sum(x) == 3 for x in crossing), "facet endpoints")
    cover = [[scale(k,u) for k in range(4)] for u in units]
    for i,j in pairs:
        u,v = units[i],units[j]
        middle = add(u,v)
        cover.extend(([scale(2,u),middle,scale(2,v)],
                      [u,middle,add(u,scale(2,v))], [v,middle,add(v,scale(2,u))]))
    require(len(cover) == 12 and all(sum(x in line for line in cover) +
            2*int(sum(x)==3) + int(x==(1,1,1)) == 3 for x in pts),
            "the weighted low-facet cover must hit every site three times")
    guard = 152-3*target
    if guard < 0:
        return None
    def complete(counts, bounds, j, loss):
        if loss == 0 or j == len(crossing):
            if loss:
                return None
            for k in range(j,len(crossing)):
                counts[idx[crossing[k]]] = bounds[k]
            for ix in lines:
                v = tuple(counts[i] for i in ix)
                if sum(v)>9 or (sum(v)==9 and v not in (short if len(ix)==3 else long)):
                    return None
            if any(sum(counts[i] for i in ix) > (target-1)//2 for ix in planes):
                return None
            poor = [f for f,ix in enumerate(facet_indices) if sum(counts[i] for i in ix) <= 20]
            if len(poor) <= 3 and all(sum(counts[i] for i in facet_indices[f]) == 20 or
                                      has_lattice_interior(f,counts) for f in poor):
                return None
            require(sum(counts) == target and all(0 <= x <= 4 for x in counts), "integer witness")
            return tuple(counts)
        for n in range(min(loss,bounds[j])+1):
            counts[idx[crossing[j]]] = bounds[j]-n
            answer = complete(counts,bounds,j+1,loss-n)
            if answer is not None:
                return answer
        return None
    for paired in combinations_with_replacement(product(range(5),repeat=2),3):
        u,v = zip(*paired)
        for corner in range(5):
            edge_bounds = [limits[corner,u[i],v[i]] for i in range(3)]
            if min(edge_bounds) < 0:
                continue
            edge_loss = sum(9-corner-u[i]-v[i]-edge_bounds[i] for i in range(3))
            if edge_loss > guard:
                continue
            mixed_options = []
            for i,j in pairs:
                options = []
                for w in range(5):
                    off_line = (v[i],w,v[j])
                    if sum(off_line)>9 or (sum(off_line)==9 and off_line not in short):
                        continue
                    left,right = limits[u[i],w],limits[u[j],w]
                    if min(left,right)<0:
                        continue
                    loss = (9-sum(off_line))+(9-u[i]-w-left)+(9-u[j]-w-right)
                    if edge_loss+loss <= guard:
                        options.append((w,left,right,loss))
                mixed_options.append(options)
            for triple in product(*mixed_options):
                mixed,left,right,cost = zip(*triple)
                spent = edge_loss+sum(cost)
                if spent>guard:
                    continue
                face_mass = target-corner-sum(u)-sum(v)-sum(mixed)
                if not 0 <= face_mass <= 20:
                    continue
                bounds = edge_bounds+list(left)+list(right)
                for center in range(5):
                    loss = sum(bounds)+center-face_mass
                    if loss<0 or spent+2*(20-face_mass)+4-center+loss>guard:
                        continue
                    counts = [0]*len(pts)
                    counts[idx[origin]] = corner
                    counts[idx[(1,1,1)]] = center
                    for i in range(3):
                        counts[idx[units[i]]] = u[i]
                        counts[idx[scale(2,units[i])]] = v[i]
                    for (i,j),w in zip(pairs,mixed):
                        counts[idx[add(units[i],units[j])]] = w
                    answer = complete(counts,bounds,0,loss)
                    if answer is not None:
                        return answer
    return None


def triangle_profiles():
    survivors = set()
    for a in combinations_with_replacement(range(10),3):
        for m in product(range(10),repeat=3):
            n = sum(a)+sum(m)
            if not 43 <= n <= 47:
                continue
            sides = [sum(a)-a[i]+m[i] for i in range(3)]
            if 2*max(sides) >= n:
                continue
            for i,population in enumerate(sides):
                endpoints = [a[j] for j in range(3) if i != j]
                if population < 20 and not (population == 19 and min(endpoints) >= 5):
                    survivors.add(n)
                    break
    require(survivors == {43}, "triangular projected profiles")
    print("Triangular proper base: only mass 43 survives the necessary tests in 43..47.")


if __name__ == "__main__":
    grid = [sites(v) for v in MODELS]
    require(list(map(len,grid)) == [14,14,14,18,10,14,12,20,14,22,18,23],
            "model lattice counts")
    expected_maxima = {
        33: (Fraction(54, 1), Fraction(533, 10)),
        26: (Fraction(54, 1), Fraction(99, 2)),
        24: (Fraction(158, 3), Fraction(95, 2)),
        23: (Fraction(154, 3), Fraction(93, 2)),
    }
    for cap in (33,26,24,23):
        values = [covering_bound(len(q),caps(q,cap)) for q in grid]
        tet_opt = values[7]
        other_opt = max(v for i,v in enumerate(values) if i != 7)
        require((tet_opt, other_opt) == expected_maxima[cap],
                f"exact table maxima mismatch at plane cap {cap}")
        print(f"Plane cap {cap}: " + ", ".join(map(str,values)), flush=True)
    triangle_profiles()
    for n in range(50,46,-1):
        require(low_facet_test(n) is None, f"unresolved projected tetrahedron of mass {n}")
        print(f"No unresolved tetrahedral profile at mass {n}.",flush=True)
    # Verify a residual arithmetic profile by the same flat and nine-site tests.
    points = sorted(grid[7])
    weights = (0,3,3,0,3,3,3,3,2,0,2,3,3,3,3,3,3,3,3,0)
    require(sum(weights) == 46 and all(sum(weights[i] for i in ix) <= cap
            for cap,ix in caps(points,22)), "residual 46-site flat caps")
    profiles = {3:nine_profiles(2),4:nine_profiles(3)}
    for c,ix in caps(points,22):
        if c == 9 and sum(weights[i] for i in ix) == 9:
            require(tuple(weights[i] for i in ix) in profiles[len(ix)], "residual nine profile")
    bary = [(3-sum(x),)+x for x in points]
    require([sum(w for b,w in zip(bary,weights) if b[f]==0) for f in range(4)] == [20]*4,
            "residual facet populations")
    print("A mass-46 arithmetic profile has four 20-site facets and satisfies all tested local caps.")
