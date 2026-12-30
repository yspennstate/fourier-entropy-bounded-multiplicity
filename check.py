"""Test the bounds for bounded-multiplicity covers and for conjunctions of clauses on random examples.

Points of the cube are bit masks. Run: python check.py
"""
import math
import random

import numpy as np


def walsh(values):
    """Fourier coefficients of a function given by its values: out[s] = mean of g(x) (-1)^{s.x}."""
    out = np.array(values, dtype=float)
    step = 1
    while step < len(out):
        for start in range(0, len(out), 2 * step):
            a = out[start:start + step].copy()
            b = out[start + step:start + 2 * step].copy()
            out[start:start + step] = a + b
            out[start + step:start + 2 * step] = a - b
        step *= 2
    return out / len(out)


def quantities(inside, n):
    """t, H(R) and the mean number of exits c of the event given by a 0/1 list."""
    p = sum(inside) / len(inside)
    law = walsh(inside) ** 2 / p
    entropy = float(-sum(v * math.log2(v) for v in law if v > 1e-18))
    points = [x for x in range(len(inside)) if inside[x]]
    exits = sum(1 for x in points for i in range(n) if not inside[x ^ (1 << i)]) / len(points)
    return -math.log2(p), entropy, exits


def random_cube(rng, n):
    fixed = rng.sample(range(n), rng.randint(1, n))
    return sum(1 << i for i in fixed), sum(rng.getrandbits(1) << i for i in fixed)


def check_overlap(trials=4000, seed=1):
    rng = random.Random(seed)
    worst = 0.0
    for _ in range(trials):
        n = rng.randint(2, 8)
        cubes = [random_cube(rng, n) for _ in range(rng.randint(1, 10))]
        weights = [rng.choice((1.0, 1.0, 2.0, 3.5)) for _ in cubes]
        g = [sum(w for (mask, value), w in zip(cubes, weights) if x & mask == value) for x in range(1 << n)]
        low = min(v for v in g if v > 0)
        g = [v / low for v in g]
        inside = [1 if v > 0 else 0 for v in g]
        if all(inside):
            continue
        t, entropy, _ = quantities(inside, n)
        big_b = max(g)
        norm = float(np.abs(walsh(g)).sum())
        if big_b <= 1 + 1e-12:
            bound = 2 * math.log2(norm)
        else:
            sigma = math.acosh(1 + 2 * norm / (big_b + 1))
            bound = (4 * sigma * (1 + math.sqrt(big_b)) + 8) / math.log(2)
        assert entropy - t <= bound + 1e-9, (n, cubes, weights)
        values = sorted({round(v, 9) for v in g if v > 0})
        assert entropy - t <= 2 * sum(math.log2(1 + norm / v) for v in values) + 1e-9
        worst = max(worst, (entropy - t) / bound if bound > 0 else 0.0)
    return worst


def check_clauses(trials=20000, seed=2):
    rng = random.Random(seed)
    smallest = float("inf")
    for _ in range(trials):
        n = rng.randint(2, 8)
        m = rng.randint(1, 7)
        width = rng.choice((1, 2, 3, n))
        clauses = []
        for _ in range(m):
            chosen = rng.sample(range(n), rng.randint(1, min(width, n)))
            clauses.append([(i, rng.getrandbits(1)) for i in chosen])
        inside = [int(all(any(x >> i & 1 == want for i, want in clause) for clause in clauses)) for x in range(1 << n)]
        if not any(inside) or all(inside):
            continue
        t, entropy, c = quantities(inside, n)
        assert t - 1e-9 <= c <= m + 1e-9
        assert t - 1e-9 <= entropy <= c + 7 * (m - c) + 1e-9, (n, clauses)
        sign = walsh([-1 if v else 1 for v in inside]) ** 2
        h_sign = float(-sum(v * math.log2(v) for v in sign if v > 1e-18))
        influence = float(sum(v * bin(s).count("1") for s, v in enumerate(sign)))
        slack = 4 + 14 * (m - t) / t - h_sign / influence
        assert slack >= -1e-9, (n, clauses)
        smallest = min(smallest, slack)
    return smallest


if __name__ == "__main__":
    print("covers: largest ratio of H(R)-t to the bound: %.4f" % check_overlap())
    print("clauses: smallest slack in H/I <= 4 + 14(m-t)/t: %.4f" % check_clauses())
