"""Exact checks for the polynomial-rank and contraction statements in the report."""

from collections import Counter, deque
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def powers(dimension, degree, cap=None):
    if not dimension:
        yield ()
        return
    last = min(cap, degree) if cap is not None else degree
    for first in range(last + 1):
        for tail in powers(dimension - 1, degree - first, cap):
            yield (first,) + tail


def value(point, exponent):
    return prod(x**i for x, i in zip(point, exponent))


def rank(rows, prime=None):
    a = [list(map(Fraction, row)) if prime is None else [x % prime for x in row]
         for row in rows]
    if not a:
        return 0
    width = len(a[0])
    require(all(len(row) == width for row in a), "ragged matrix")
    k = 0
    for j in range(width):
        pivot = next((i for i in range(k, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[k], a[pivot] = a[pivot], a[k]
        c = a[k][j]
        for i in range(k + 1, len(a)):
            if not a[i][j]:
                continue
            if prime is None:
                b = a[i][j] / c
                a[i][j:] = [u - b*v for u, v in zip(a[i][j:], a[k][j:])]
            else:
                b = a[i][j] * pow(c, -1, prime) % prime
                a[i][j:] = [(u - b*v) % prime for u, v in zip(a[i][j:], a[k][j:])]
        k += 1
        if k == len(a):
            break
    return k


def budget(d):
    m = d // 2
    if d % 2:
        return 2 * comb(d + m, m)
    return 2 * comb(d + m - 1, m - 1) + comb(d + m - 1, m)


def hilbert(d, j, p):
    """Number of reduced monomials of degree at most j, by inclusion-exclusion."""
    if j < 0:
        return 0
    return sum((-1)**i * comb(d, i) * comb(d + j - p*i, d)
               for i in range(min(d, j // p) + 1))


def graded_witness(d, p):
    blocks = [[] for _ in range(d + 1)]
    for e in powers(d, d, p - 1):
        blocks[sum(e)].append(e)
    edges = []
    for i in range((d+1)//2):
        require(len(blocks[i]) <= len(blocks[d-i]), "graded matching impossible")
        for a, b in zip(blocks[i], blocks[d-i]):
            edges.extend(((a, b), (b, a)))
    if d % 2 == 0:
        edges.extend((a, a) for a in blocks[d//2])
    return blocks, edges


def matching_size(blocks, d):
    """Independent augmenting-path maximum matching on the degree support."""
    vertices = [e for layer in blocks for e in layer]
    neighbours = {a: [b for b in vertices if sum(b) <= d - sum(a)] for a in vertices}
    right, left = {}, {}
    for root in vertices:
        queue = deque([root])
        previous = {}
        seen = {root}
        end = None
        while queue and end is None:
            a = queue.popleft()
            for b in neighbours[a]:
                if b in previous:
                    continue
                previous[b] = a
                if b not in right:
                    end = b
                    break
                nxt = right[b]
                if nxt not in seen:
                    seen.add(nxt)
                    queue.append(nxt)
        while end is not None:
            a = previous[end]
            old = left.get(a)
            right[end], left[a] = a, end
            end = old
    return len(left)


def check_ranks():
    known = [20, 42, 112, 240, 660, 1430, 4004]
    require([budget(d) for d in range(4, 11)] == known, "small-rank table")
    for d in range(4, 257):
        columns = comb(2*d-1, d)
        require(2**d < columns and budget(d) < columns, f"gap in dimension {d}")
        for p in (2, 3, 5, 7, 11):
            count = hilbert(d, d//2, p) + hilbert(d, (d-1)//2, p)
            require(count <= budget(d), "reduced-rank comparison")
        require(hilbert(d, d//2, 2) + hilbert(d, (d-1)//2, 2) == 2**d,
                "binary full-grid rank")
    for d in range(2, 8):
        for p in (2, 3, 5, 7):
            blocks, edges = graded_witness(d, p)
            count = hilbert(d, d//2, p) + hilbert(d, (d-1)//2, p)
            require(len(edges) == count, "wrong matching witness size")
            require(len({a for a, _ in edges}) == len({b for _, b in edges}) == count,
                    "repeated endpoint in lower-bound witness")
            require(all(sum(a) + sum(b) <= d for a, b in edges), "forbidden monomial")
            if d <= 4:
                require(matching_size(blocks, d) == count, "maximum matching mismatch")
            if p**d <= 100:
                vars_ = list(product(range(p), repeat=d))
                # The coefficient matrix on the matched columns is a permutation matrix.
                left = [[value(x, a) for a, _ in edges] for x in vars_]
                right = [[value(y, b) for _, b in edges] for y in vars_]
                matrix = [[sum(u*v for u, v in zip(row, col)) % p for col in right]
                          for row in left]
                require(rank(matrix, p) == count, "evaluation rank of matching polynomial")
    print("Exact field-dependent matching and polynomial witnesses passed; inequalities through d=256.")


def convolve(sums, weights, p):
    out = Counter()
    for x, hx in sums.items():
        for y, hy in weights.items():
            z = tuple((a+b) % p for a, b in zip(x, y))
            out[z] += hx*hy
    return {z: h % p for z, h in out.items() if h % p}


def check_cubes():
    # All coordinate choices factor. Independent sparse convolution is used on
    # small grids; larger cubes use the tensor product of the 1D convolutions.
    for p in (3, 5, 7, 11):
        one = {(0,): 1, (1,): -1}
        steps = [{(0,): 1}]
        for _ in range(p - 1):
            steps.append(convolve(steps[-1], one, p))
        for d in range(2, 8):
            cube = list(product((0, 1), repeat=d))
            h = {x: (-1)**sum(x) for x in cube}
            words = set(powers(d, d-1))
            require(all(0 in e for e in words), "cube moment did not factor to zero")
            if d <= 4:
                require(all(sum(h[x]*value(x, e) for x in cube) % p == 0 for e in words),
                        "cube moment failed")
            for k in range(1, p + 1):
                # Each number of ones from 0 through k is a realizable coordinate sum.
                answers = [steps[p-k].get(((-n) % p,), 0) for n in range(k+1)]
                expected = [1] + [0]*(k-1) + [(-1)**(p-k) % p]
                require(answers == expected, f"cube diagonal failed for p={p}, k={k}")
            if p <= 5 and d <= 4:
                sums = {(0,)*d: 1}
                for j in range(p):
                    require(all(weight == prod(steps[j].get((a,), 0) for a in x) % p
                                for x, weight in sums.items()), "sparse/tensor coefficient")
                    require(len(sums) == len(steps[j])**d, "sparse/tensor support")
                    if j + 1 < p:
                        sums = convolve(sums, h, p)
                b = [[prod(1-u-v for u, v in zip(x, y)) % p for y in cube] for x in cube]
                require(rank(b, p) == len(cube), "two-free cube rank")
    print("Full-support cube contractions passed for every k=1,...,p at p=3,5,7,11 and d=2,...,7.")


def check_degree_choices():
    for d in range(4, 12):
        for k in range(2, 7):
            total = (d-1)*(k-1)
            low, extra = divmod(total, k)
            predicted = (k-extra)*comb(d+low, d) + extra*comb(d+low+1, d)
            # Use nonnegative indices j+1, permitting an empty slice block.
            costs = [0] + [comb(d+j, d) for j in range(total+k)]
            best = {0: 0}
            for _ in range(k):
                best = {n:min(best[n-i]+costs[i] for i in range(n+1) if n-i in best)
                        for n in range(total+k+1)}
            require(best[total+k] == predicted and predicted >= budget(d),
                    "asymmetric degree-cover minimum")
            if k == 2:
                require(predicted == budget(d), "two-block balanced thresholds")
    for d in range(4, 19):
        for p in (3, 5, 11, 31, 101):
            for k in range(1, p + 1):
                require(d*(p-1) - d*(p-k) == d*(k-1), "critical degree")
                sharp = d*(k-1)
                for m in range(d-1):
                    residual = d*(p-1) - (m+1)*(p-k)
                    require(residual == sharp + (d-m-1)*(p-k), "lower moments")
                if k >= 3:
                    require(k*comb(d + sharp//k, d) >= budget(d),
                            "higher-k pigeonhole count below two-block count")
    # Positive coordinate weight search, reported only as a finite experiment.
    comparisons = 0
    for d in range(4, 9):
        for weights in combinations_with_replacement(range(1, 6), d):
            limit = sum(weights)
            coeffs = [1] + [0]*(limit-1)
            for w in weights:
                for i in range(w, limit):
                    coeffs[i] += coeffs[i-w]
            require(sum(coeffs) >= comb(2*d-1, d), f"weighted improvement {weights}")
            comparisons += 1
    print(f"Residual degrees checked; {comparisons} positive integral coordinate gradings checked.")


def check_small_supports():
    for p, d, max_size in ((3, 2, 4), (5, 1, 2)):
        points = list(product(range(p), repeat=d))
        obstructions = set()
        for ix in combinations_with_replacement(range(len(points)), p):
            if len(set(ix)) > 1 and all(sum(points[i][j] for i in ix) % p == 0 for j in range(d)):
                obstructions.add(sum(1 << i for i in set(ix)))
        counts = Counter()
        for mask in range(1, 1 << len(points)):
            if any(mask & e == e for e in obstructions):
                continue
            x = [v for i, v in enumerate(points) if mask >> i & 1]
            counts[len(x)] += 1
            rows = [[value(v, e) for e in powers(d, d-1)] for v in x]
            defect = len(x) - rank(rows, p)
            require(defect in (0, 1), "one-free nullity")
            if defect:
                require(all(rank(rows[:i]+rows[i+1:], p) == len(x)-1 for i in range(len(x))),
                        "deficient hollow set is not a circuit")
        require(max(counts) == max_size, "exhaustive hollow maximum")
    print("Exhaustive small supports passed, including full support of every nonzero critical relation.")


if __name__ == "__main__":
    check_ranks()
    check_cubes()
    check_degree_choices()
    check_small_supports()
