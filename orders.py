"""Check the ten rows in Section 3 and the cubic estimates in Section 4.
The infinite ranges use the monotonicity arguments in the paper."""

from collections import defaultdict
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


rows = [
    (1, 2, 2, F(3, 4), F(3, 8), F(11, 12)),
    (1, 3, 3, F(3, 4), F(12, 25), F(3, 4)),
    (1, 4, 4, F(1), F(11, 20), F(7, 10)),
    (1, 5, 5, F(1), F(3, 5), F(5, 8)),
    (1, 6, 7, F(1), F(5, 8), F(3, 5)),
    (1, 8, None, F(1), F(2, 3), F(23, 48)),
    (2, 3, 3, F(1, 2), F(0), F(1, 4)),
    (2, 4, 6, F(3, 4), F(3, 10), F(19, 100)),
    (2, 7, 13, F(17, 20), F(7, 16), F(5, 33)),
    (2, 14, None, F(1), F(68, 125), F(623, 5000)),
]
for q, lo, hi, u, g, B in rows:
    k = lo - q
    # gamma_q**(q*k) = (1/2)**(q*k)*(2-q/n)**k/n**q.
    assert g ** (q * k) <= F(1, 2) ** (q * k) * (2 - F(q, lo)) ** k / F(lo) ** q
    for n in range(lo, (hi or lo) + 1):
        k = n - q
        first = F(factorial(k), 2**q * factorial(n)) / u**k
        v = F(1, 3) if k == 1 else F(1, 2 * (k + 1))
        moment = max(u - g, F(0)) ** 2 + u * u * v
        if q == 1:
            assert B >= first and (B - first) ** 2 >= moment
        else:
            assert first + moment / 2 <= B
    if hi is None:
        assert B < F(1, 2) ** q / factorial(q)
    else:
        assert (B * factorial(q)) ** hi < F(2) ** (-q * hi + 2 * q)
    print(f'top row q={q}, n={lo}..{hi or "infinity"}: PASS')

# Additional printed estimates used for the q=2 rows.
assert F(20, 17) ** 11 < 6
assert F(6, 168) + (F(17, 20) - F(7, 16)) ** 2 / 2 + F(17, 20) ** 2 / 24 < F(5, 33)
assert F(1, 728) + F(57, 125) ** 2 / 2 + F(1, 52) < F(623, 5000)

# Cubic collar at n=35; n*(4/5)**(n-3) decreases thereafter.
assert F(4 * 35, 3) * F(4, 5) ** 32 < 1
assert F(4, 5) * F(36, 35) < 1
assert F(3 * (35 - 4), 4 * 35) >= F(1, 2)

# Cubic outer region, max y=3/5, max lambda=3/68.
y = F(3, 5)
lam = F(3, 68)
assert (y**3 / 2 + lam**2 / (6 * y)) / 6 < F(1, 48)
# Cubic central region at n=35; all summands decrease thereafter.
assert F(1, 8 * 35 * 34 * 33) + F(1, 4 * 34) + F(1, 4 * 33) < F(1, 48)

# n=4: 2/[3(sqrt(6)-1)]<1/2 iff 7/3<sqrt(6).
assert F(7, 3) ** 2 < 6
# sqrt(2)/3<1/2, and 1/2<1/sqrt(2).
assert F(2, 9) < F(1, 4) < F(1, 2)
print("cubic comparisons, including n=4 and n=35: PASS")

# Cubic comparison in (4.3). Keys are powers of y and lambda.
# Multiply 6(B^2/B'-A) by 6y, where 6A=y^3-lambda*y and B=A'.
# This clears all denominators and gives (6B)^2-6y(6A).
six_A = {(3, 0): 1, (1, 1): -1}
six_B = {(i-1, j): i*v for (i, j), v in six_A.items()}
cleared = defaultdict(int)
for (i, j), v in six_B.items():
    for (u, t), w in six_B.items():
        cleared[i+u, j+t] += v*w
for (i, j), v in six_A.items():
    cleared[i+1, j] -= 6*v
assert {k: v for k, v in cleared.items() if v} == {(4, 0): 3, (0, 2): 1}
print('cubic identity in y and lambda: PASS')
