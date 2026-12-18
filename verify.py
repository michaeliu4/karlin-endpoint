#!/usr/bin/env python3
"""Exact arithmetic companion for the Karlin endpoint manuscript.

Run python3 verify.py data.txt in the repository or, from the paper source
directory, python3 anc/verify.py karlin.tex.
Python 3.9 or later, standard library only. Reads one UTF-8 text file and writes
only to stdout/stderr. No TeX execution, network access, or output files.
See README.md for the checks and source-format conventions.
"""

import argparse
from fractions import Fraction as R
from functools import lru_cache
from itertools import permutations
import math as m
from math import factorial, prod, comb
from pathlib import Path
import re

F = fac = fact = factorial


def check_finite_degrees(source):
    """Reconstruct Chebyshev roots and check 495 pairs and 112 sign brackets."""
    tex = source.split("\\appendix")[1].split("\\section*")[0]

    def extractnumbers(s):
        return list(
            map(
                int,
                re.findall(
                    "\\d+",
                    s.replace("\\begin{tabular}[t]{@{}l@{}}", "").split("[2pt]")[0],
                ),
            )
        )

    short = [
        extractnumbers(line.split("&", 1)[1])
        for line in tex.splitlines()
        if line.startswith("\\(100")
    ]
    assert len(short) == 2 and all((len(l) == 5 for l in short))
    rows = [extractnumbers(l) for l in tex.splitlines() if re.match("^\\d+ & ", l)]
    assert len(rows) == 50

    def poly(p, t):
        y = 0
        for c in p[::-1]:
            y = y * t + c
        return y

    def polyd(p):
        return [(i + 1) * v for i, v in enumerate(p[1:])]

    def T(n):
        a, b = ([1], [0, 1])
        for j in range(n - 1):
            a, b = (b, [x - z for x, z in zip([0] + [2 * v for v in b], a + [0, 0])])
        return b

    def cut(br, p):
        """Isolate roots on the 10^-8 grid using derivative interlacing."""
        g = 10**8
        h = [c * g ** (len(p) - j - 1) for j, c in enumerate(p)]
        xx = [-g] + [b[0] for b in br] + [g]
        intervals = []
        for u, v in zip(xx, xx[1:]):
            su = poly(h, u)
            assert su * poly(h, v) < 0
            while v > u + 1:
                m = (u + v) // 2
                sm = poly(h, m)
                if not sm:
                    u = v = m
                    break
                if sm * su > 0:
                    u = m
                else:
                    v = m
            intervals.append((u, v))
        assert len(intervals) == len(p) - 1
        return intervals

    nchecks = 0
    nbr = 0
    winners = []
    for n in range(5, 35):
        if n < 10:
            c, w = (R(a[n - 5], 100) for a in short)
            assert (
                c > w > 1
                and 2 * (w - 1) ** (n - 1) > w ** (n - 1)
                and (2 * (c - 1) ** n < c**n)
            )
            lo, hi = (-(w ** (n - 1)), 0)
            knots = [1]
            brs = []
        else:
            nn, e, l, h, z, *bins = rows[n - 10 + 25]
            n2, *indices, end = rows[n - 10]
            assert nn == n == n2
            lo, hi = (-l * 10**z, h * 10**z)
            knots = [1] + [R(v, 10**e) for v in bins]
            eps = R(1, 10**5)
            brs = [v * eps for v in indices]
            c = end * eps
            assert (
                len(brs) == len(knots)
                and lo < 0 <= hi
                and all((x < y for x, y in zip(knots, knots[1:] + [brs[0]])))
            )

        def H(x, j):
            return (
                2 * sum(((-1) ** i * (x - k) ** j for i, k in enumerate(knots))) - x**j
            )

        for j, y in enumerate(brs):
            assert y + eps < (brs + [c])[j + 1]
            assert (-1) ** j * H(y, n - 1) < 0 < (-1) ** j * H(y + eps, n - 1)
            rad = sum((comb(n, v) * eps**v * abs(H(y, n - v)) for v in range(1, n + 1)))
            assert lo < H(y, n) - rad <= H(y, n) + rad < hi
            nbr += 1
        assert lo < H(c, n) < hi
        polys = [T(n)]
        for _ in range(n):
            polys.append(polyd(polys[-1]))
        roots = []
        for k in range(n - 2, 0, -1):
            A, B, Bp = polys[k : k + 3]
            roots = cut(roots, B)
            if k > n - 3:
                continue
            nchecks += 1
            g = 10**8
            r = R(3 * k * k, 10 * n * n) if k > 1 else R(0)
            y = 1 - r - R(47, 10 * n * n)
            q = n - k
            assert r**k * sum(A) * factorial(q - 1) < factorial(n - 1)
            wide = max((c2[1] - c1[0] for c1, c2 in zip(roots, roots[1:])))
            C = (
                (max((abs(poly(A, R(x, g))) for x, _ in roots)) + R(sum(B), g))
                / sum(A)
                / (1 - R(wide, 2 * g)) ** k
            )
            assert y * g <= roots[-1][0] or y * g > roots[-1][1]
            V = (
                0
                if y * g <= roots[-1][0]
                else (poly(B, y) ** 2 / poly(Bp, y) - poly(A, y)) / sum(A)
            )
            Jn = (
                R(2 * factorial(n), factorial(q)) * abs(H(c, q)) / (hi - lo) / sum(A)
            ) ** n * ((hi - lo) * 2 ** (n - 2)) ** k
            P = prod((R(2 * n - 2 * i + 1, 2 * n - i) for i in range(1, q + 1)))
            assert Jn == (abs(H(c, q)) / P) ** n / (2 ** (n - 2) * (hi - lo)) ** q
            assert 0 <= V and max(C, V) ** n < Jn
            if (n, k) == (10, 7):
                assert max(C, V) < R(".322") and Jn > R(".594")**10
            ratio = max(C, V) ** n / Jn
            if not winners or ratio ** winners[-1][1] > winners[-1][0] ** n:
                winners.append((ratio, n, k))
    r, n, k = winners[-1]
    assert (nchecks, nbr, n, k) == (495, 112, 9, 6)
    assert R(".724536") ** n < r < R(".724537") ** n
    print(
        "PASS: 495 finite pairs, 112 brackets; maximum ratio at (9, 6) lies between 0.724536 and 0.724537.",
        flush=True,
    )


def check_angular_intervals(source):
    """Check 105 angular intervals (two polynomials each) with exact Bernstein coefficients."""
    rows = source.split("\\begin{array}{*{10}{r}}")[1].split("\\end{array}")[0]
    a = list(map(int, re.findall("\\d{5}", rows)))
    edges = [
        0,
        2,
        4,
        6,
        8,
        *range(10, 41),
        *range(44, 81, 4),
        *range(90, 161, 10),
        *range(200, 401, 40),
        None,
    ]
    assert len(a) == 60 == len(edges) - 1
    F = m.factorial

    def scale(X, c):
        return [u * c for u in X]

    def plus(*xs):
        return [sum((p[i] for p in xs if i < len(p))) for i in range(max(map(len, xs)))]

    def mul(*xs):
        z = [R(1)]
        for x in xs:
            y = [0] * (len(z) + len(x) - 1)
            for j, u in enumerate(z):
                if u:
                    for k, v in enumerate(x):
                        if v:
                            y[j + k] += u * v
            z = y
        return z

    def bern(Y, left, right, M):
        """Minimum degree-M Bernstein coefficient on [left, right]."""
        nd = m.lcm(*[c.denominator for c in Y])
        g = m.lcm(left.denominator, right.denominator)
        u, v = (int(left * g), int(right * g))
        res = [0] * (M + 1)
        for i, c in enumerate(Y):
            if not c:
                continue
            d = int(c * nd) * g ** (M - i)
            for j in range(i + 1):
                v0 = d * m.comb(i, j) * u ** (i - j) * v**j
                for q in range(M - i + 1):
                    res[q + j] += v0 * m.comb(M - i, q)
        return min((R(t, m.comb(M, i)) for i, t in enumerate(res))) / (nd * g**M)

    E = [R(2**i, F(i)) for i in range(11)]
    lo = plus(E, [-R("1e-7")])
    hi = plus(E, [R("1e-7")])

    def X(j):
        return -R("0.5") if j is None else R(400 - j * j, 2 * (400 + j * j))

    def cosh(t):
        return sum((t**i / F(i) for i in range(0, 9, 2)))

    def sinh(t):
        return sum((t**i / F(i) for i in range(1, 8, 2)))

    total = 0
    mins = []
    names = []
    for j, b in enumerate(a):
        l, r = edges[j : j + 2]
        A = R(b, 100000)
        assert R(".525") <= A < R(".659")
        w = R(20, l) if r is None else R(20 * (r - l), 400 + l * r)
        frac = R(100, 157) * (w - w**3 / 3 + w**5 / 5)
        total += m.ceil(
            frac * 10**6 / sum(((106 * (R(".659") - A)) ** k / F(k) for k in range(15)))
        )
        H = R(1, 2)
        cases = (
            [(X(r), H, [H**2 - X(r) ** 2])]
            if r is not None and r <= 20
            else [(X(r), X(l), [H**2, 0, -1]), (X(l), H, [H**2 - X(l) ** 2])]
        )
        for x, y, Z in cases:
            cm = plus(*(scale(mul(*[Z] * i), R((-4) ** i, F(2 * i))) for i in range(6)))
            P = plus(mul(hi, hi), scale(mul(cm, lo), -2), [1])
            Q = plus(mul(lo, lo), scale(mul(cm, lo), 11), [R(121, 4)])
            d = plus([0, 0, 0, R(1, 10)], scale([0] + Z, -R(3, 10)))
            M = plus(
                [cosh(A) - R("2.5e-8")],
                scale(d, sinh(A)),
                scale(mul(d, d), cosh(A - R(".025")) / 2),
            )
            J = plus(mul(M, M, Q), scale(P, -1), [-R(169, 4)])
            K = plus(mul(J, J), scale(P, -169))
            names.append((j + 1, l, r))
            mins.append((bern(J, x, y, 32), bern(K, x, y, 64)))
    base = [min(t) * 10**6 // 1 for t in zip(*mins)]
    assert [
        names[min(range(len(mins)), key=lambda i: mins[i][col])][1:] for col in (0, 1)
    ] == [(400, None), (38, 39)]
    assert len(mins) == 105 and base == [8219616, 2935] and (total == 347392)
    print(
        "PASS: 105 angular intervals (two polynomials each); scaled minima [8219616, 2935]; total 347392.",
        flush=True,
    )


def check_small_orders(source):
    """Reconstruct eleven coefficient polynomials and compare the small orders."""
    # Signs in the angular reach estimate (6.4). Accumulate the first
    # j+1 coefficients of T_i(x+z), whose z^j coefficient is T_i^(j)(x)/j!.
    for j, x, angle in [(11, R('0.906'), R('15.3')), (12, R('0.891'), R('16.5'))]:
        prev = [R(1)] + [R(0)] * j
        curr = [x, R(1)] + [R(0)] * (j-1)
        for i in range(1, 35):
            prev, curr = curr, [
                2*x*curr[t] + (2*curr[t-1] if t else 0) - prev[t]
                for t in range(j+1)
            ]
        z = angle/35
        assert curr[j] < 0 and 1 - z**2/2 + z**4/24 < x
    print("PASS: both derivative signs at n=35 and both cosine comparisons.", flush=True)

    block = source[
        source.index("In increasing order of") : source.index("Let \\(S_k=\\sum")
    ]
    limits = list(map(R, re.findall("\\d+\\.\\d+", block)))
    assert len(limits) == 10
    e = R(1, 1225)
    crit = []
    v = [R(0)]
    for j in range(1, 12):
        v.append(
            (
                R(2 ** (j + 1), fac(j))
                - sum((v[i] * R(2 ** (j - i), fac(j - i)) for i in range(j)))
            )
            * R(2, 13)
        )
    d = lambda j: prod(range(1, 2 * j + 1, 2))

    def pmvals(k, m):
        T0 = [R(1)] + [R(0)] * k
        T1 = [R(1)] + [-z for z in v[1 : k + 1]]
        Q = T1[:]
        for i in range(1, m):
            T0, T1 = (
                T1,
                [
                    2 * sum((T1[l] * Q[h - l] for l in range(h + 1))) - T0[h]
                    for h in range(k + 1)
                ],
            )
        A = T1 if m else T0
        return (
            (-R(13, 8)) ** k
            * d(k)
            * fac(k)
            * sum((A[k - 3 * j] * (-R(m, 10)) ** j / fac(j) for j in range(1 + k // 3)))
        )

    def restore(k):
        """Interpolate the coefficient polynomial in the Newton basis."""
        vals = [pmvals(k, m) for m in range(2 * k + 2)]
        c = [R(0)] * (2 * k + 1)
        basis = [1]
        for j in range(2 * k + 1):
            for i, z in enumerate(basis):
                c[i] += vals[0] * z / fac(j)
            vals = [y - x for x, y in zip(vals, vals[1:])]
            basis = [x - j * y for x, y in zip([0] + basis, basis + [0])]
        assert vals == [0] and c[-1] == 1 and (c[-2] == 0)
        return c

    for k in range(1, 12):
        B = R(".8") * R(".767") ** k if k <= 10 else R(".04618")
        crit.append(R("1.15") ** k * 3 / ((2 * k + 1) * (k + 3) * B))
        c = restore(k)
        S = sum((i * i for i in range(k)))
        V = sum((i * i * j * j for i in range(k) for j in range(i)))
        if k < 11:
            val = (
                2 * k * R("0.33") ** 2
                + sum(
                    (
                        max(0, -p) * R(106) ** (i + 2 - 2 * k)
                        for i, p in enumerate(c[:-2])
                    )
                )
                / 9
            )
            assert val < limits[k - 1]
            assert 1 - limits[k - 1] * e > R("0.999") * (1 - S * e + V * e * e)
        else:
            assert (
                c[20] == -R(11935, 4)
                and c[19] == 0
                and (c[18] == R(47265141, 16))
                and (c[17] > 0)
            )
            tail = sum((max(0, -p) * R(106) ** (i - 18) for i, p in enumerate(c[:17])))
            assert tail < 109299 and c[18] - tail > 2840000 and ((S, V) == (385, 61446))
            assert (
                R(11935, 4) / R("3.006") ** 2 + 22 * R(".3295") ** 2 < 333
                and R(2840000) / R("3.035") ** 4 > 33450
            )
            assert 12 - 12596 * e - 2457840 * e * e > 0
    assert max(crit) == crit[10] and max(crit) < R(".939")
    print(
        "PASS: 11 coefficient reconstructions and 11 small-order comparisons; maximum < 0.939.",
        flush=True,
    )


def check_determinants(source):
    """Use outward-rounded polynomial balls and compare all 33 appendix entries."""
    D = 10
    H = 10**125

    def up(r, s=H):
        return -(-r // s)

    class Ball:
        """Polynomial in [0,1], with integer coefficients/H and error r/H.

        Products retain degree at most D; discarded coefficients and all
        downward-rounding errors are added to the uniform error radius.
        """

        def __init__(self, v=0, u=None, rad=0):
            if u is not None:
                self.a = u
                self.r = rad
            else:
                x = R(v) * H
                z = int(x // 1)
                self.a = (z,)
                self.r = 0 if x == z else 1
            self.L = sum((abs(a) for a in self.a))

        def inflate(self, n):
            return Ball(u=self.a, rad=self.r + 10 ** (125 - n))

        def __neg__(self):
            return Ball(u=tuple((-x for x in self.a)), rad=self.r)

        def __add__(self, g):
            if not isinstance(g, Ball):
                g = Ball(g)
            a = self.a
            b = g.a
            return Ball(
                u=tuple((x + y for x, y in zip(a, b))) + a[len(b) :] + b[len(a) :],
                rad=self.r + g.r,
            )

        __radd__ = __add__

        def __sub__(self, g):
            return self + -g

        def __rsub__(self, g):
            return -self + g

        def __mul__(self, g):
            if not isinstance(g, Ball):
                g = Ball(g)
            w = self.r * g.L + g.r * self.L + self.r * g.r
            c = [0] * (len(self.a) + len(g.a) - 1)
            for i, x in enumerate(self.a):
                for j, y in enumerate(g.a):
                    c[i + j] += x * y
            w += sum((abs(z) for z in c[D + 1 :])) + sum((z % H for z in c[: D + 1]))
            return Ball(u=tuple((z // H for z in c[: D + 1])), rad=up(w))

        __rmul__ = __mul__

        def __pow__(self, n):
            assert n >= 0
            r = Ball(1)
            for i in range(n):
                r = r * self
            return r

        def bernmin(self):
            return (
                min(
                    (
                        sum(
                            (
                                x * R(comb(i, j), comb(D, j))
                                for j, x in enumerate(self.a)
                                if j <= i
                            )
                        )
                        - self.r
                        for i in range(D + 1)
                    )
                )
                / H
            )

    def det(rows):
        n = len(rows)
        return sum(
            (
                (-1) ** sum((x > y for j, y in enumerate(c) for x in c[:j]))
                * prod((rows[i][j] for i, j in enumerate(c)))
                for c in permutations(range(n))
            )
        )

    def atanbounds(b):
        v = sum((R((-1) ** j, (2 * j + 1) * b ** (2 * j + 1)) for j in range(32)))
        return (v, v + R(1, 65 * b**65))

    l5, u5 = atanbounds(5)
    l239, u239 = atanbounds(239)
    lo = 16 * l5 - 4 * u239
    hi = 16 * u5 - 4 * l239
    pi2 = R(re.search("9\\.86960\\d+", source)[0])
    assert pi2 - R("1e-20") < lo**2 < hi**2 < pi2 + R("1e-20")
    d = [prod(range(1, 2 * j + 1, 2)) for j in range(50)]
    assert R(8**20, fact(20) * 1225**9) < R("1e-27")
    assert R(32**27 * 100, fact(27) * d[27] * 97) < R("1e-21")
    ep = Ball(R(1, 1225)) * Ball(u=(0, H))

    def abscissa(w):
        return sum(
            ((-w) ** (r + 1) * ep**r * R(1, fact(2 * r + 2)) for r in range(9))
        ).inflate(27)

    Z = [abscissa(Ball(R(x) ** 2)) for x in ("7.25", "7.95")]
    U = [abscissa(Ball(pi2).inflate(20) * v * v) for v in (1, 2)]
    p = [Ball(1)]
    for i in range(45):
        p.append(p[-1] * (1 - i * i * ep))
    zp = [[z**i for i in range(27)] for z in Z]
    upow = [[u**i for i in range(27)] for u in U]

    @lru_cache(None)
    def A(j, h):
        return sum(
            (p[j + i] * zp[h][i] * R(d[j], d[j + i] * fact(i)) for i in range(27))
        ).inflate(21)

    @lru_cache(None)
    def G(j, h, v):
        return sum(
            (
                p[j + r + 2]
                * R(d[j], d[j + r + 2] * fact(j + r + 1))
                * sum(
                    (
                        fact(j + i) // fact(i) * zp[h][i] * upow[v][r - i]
                        for i in range(r + 1)
                    )
                )
                for r in range(27)
            )
        ).inflate(21)

    @lru_cache(None)
    def row(j, h):
        z = 2 + ep * Z[h]
        return (
            [z * A(j + 1, h) * R(1, 2 * j + 1) + ep * j * A(j, h)]
            + [
                z * G(j, h, v) + (ep * j * (2 * j - 1) * G(j - 1, h, v) if j else 0)
                for v in (0, 1)
            ]
            + [((-1 if h == 0 else 1) if j == 0 else 0) - A(j, h)]
        )

    vals = []
    for k in range(1, 12):
        rows = [row(0, 0), row(0, 1), row(k + 1, 0)]
        neg = -det([a[:3] for a in rows])
        num = -det(rows + [row(k, 0)])
        lim = R(".8") * R(".767") ** k if k <= 10 else R(".04618")
        test = neg * lim * p[k] - num * (1 + ep * Z[0] * R(1, 2)) ** k
        vals.append([b.bernmin() for b in (neg, num, test)])
    low = [min(c) for c in zip(*vals)]
    mins = [int(v * 10**12 // 1) for v in low]
    assert mins == [1639022, 89667, 31] and low[2] > R("3e-11")
    rows = (
        source.split("\\begin{array}{r*{11}{r}}")[1]
        .split("\\end{array}")[0]
        .split("\\midrule")[1]
        .strip()
        .split("\\bottomrule")[0]
    )
    nr = [
        list(map(int, line.strip().split("&")[1:]))
        for line in rows.split("\\\\")
        if line.strip()
    ]
    assert nr == [[int(y * 10**12 // 1) for y in v] for v in zip(*vals)]
    print(
        "PASS: 33 appendix bounds; scaled determinant minima [1639022, 89667, 31]; margin > 3e-11.",
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tex", type=Path, help="data.txt or the full karlin.tex manuscript")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions are required: run without -O/-OO or PYTHONOPTIMIZE.")
    data = args.tex.read_bytes()
    source = data.decode("utf-8")
    print(f"Source: {args.tex.resolve()}", flush=True)
    for check in (
        check_finite_degrees,
        check_angular_intervals,
        check_small_orders,
        check_determinants,
    ):
        print(f"Running {check.__name__} ...", flush=True)
        check(source)
    print("PASS: all four arithmetic checks for Sections 5 and 6.")


if __name__ == "__main__":
    main()
