"""Check rounded bounds in Section 8 with outward dyadic intervals.
Only the display of interval endpoints uses floating point."""

from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

D = 2**160


def dn(x):
    return F((x * D).numerator // (x * D).denominator, D)


def up(x):
    return -dn(-x)


class I:
    def __init__(self, x, y=None):
        if isinstance(x, I):
            self.lo, self.hi = x.lo, x.hi
            return
        self.lo = F(str(x))
        self.hi = F(str(y)) if y is not None else self.lo

    def __add__(a, b):
        b = I(b)
        return box(a.lo + b.lo, a.hi + b.hi)

    __radd__ = __add__

    def __neg__(a):
        return box(-a.hi, -a.lo)

    def __sub__(a, b):
        return a + -I(b)

    def __rsub__(a, b):
        return I(b) + -a

    def __mul__(a, b):
        b = I(b)
        v = [x * y for x in (a.lo, a.hi) for y in (b.lo, b.hi)]
        return box(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(a, b):
        b = I(b)
        assert b.lo * b.hi > 0
        return a * box(1 / b.hi, 1 / b.lo)

    def __rtruediv__(a, b):
        return I(b) / a

    def __pow__(a, n):
        if not isinstance(n, int):
            return exp(log(a) * I(n))
        if n < 0:
            return 1 / a ** (-n)
        v = I(1)
        while n:
            if n % 2:
                v = v * a
            a = a * a
            n //= 2
        return v

    def __repr__(a):
        return f"[{float(a.lo):.14g}, {float(a.hi):.14g}]"


def box(a, b):
    r = object.__new__(I)
    r.lo = dn(a)
    r.hi = up(b)
    return r


# Series for log(x) on [1,2], with the positive remainder bounded geometrically.
def lnunit(x):
    v = (x - 1) / (x + 1)
    s = I(0)
    for i in range(70):
        s += 2 * v ** (2 * i + 1) / (2 * i + 1)
    return box(s.lo, (s + 2 * v**141 / (141 * (1 - v * v))).hi)


LN2 = lnunit(I(2))


def logsingle(x):
    e = 0
    while x < 1:
        x *= 2
        e -= 1
    while x > 2:
        x /= 2
        e += 1
    return lnunit(I(x)) + e * LN2


def log(x):
    x = I(x)
    assert x.lo > 0
    return box(logsingle(x.lo).lo, logsingle(x.hi).hi)


# Reduce to [0,1], then undo the scaling by repeated squaring.
def expsingle(x):
    if x < 0:
        return 1 / expsingle(-x)
    h = 0
    while x > 1:
        x /= 2
        h += 1
    t = I(x)
    s = I(1)
    term = I(1)
    for j in range(1, 91):
        term = term * t / j
        s += term
    # For 0<=x<=1 tail <= 3/91! (since e<3).
    s = box(s.lo, s.hi + F(3, factorial(91)))
    for _ in range(h):
        s = s * s
    return s


def exp(x):
    x = I(x)
    return box(expsingle(x.lo).lo, expsingle(x.hi).hi)


def power(x, p):
    return exp(log(I(x)) * I(p))


def sq(x):
    return power(x, F(1, 2))


pi = I("3.141592", "3.141593")
checks = 0


def lt(name, x, y):
    global checks
    x, y = I(x), I(y)
    assert x.hi < y.lo, (name, x, y)
    checks += 1
    print(name, x, "<", y)


def gt(name, x, y):
    lt(name, y, x)


def atan_fraction(x, N):
    s = sum(((-1) ** i * x ** (2 * i + 1) / F(2 * i + 1) for i in range(N)), F(0))
    t = (-1) ** N * x ** (2 * N + 1) / F(2 * N + 1)
    return box(min(s, s + t), max(s, s + t))


# Machin identity: pi/4=4 atan(1/5)-atan(1/239).
mp = 16 * atan_fraction(F(1, 5), 80) - 4 * atan_fraction(F(1, 239), 20)
gt("pi lower via Machin", mp, "3.141592")
lt("pi upper via Machin", mp, "3.141593")
lt("sin1 a", sq(I(".75") ** 2 + I(".75") / 35), ".765")
gt("sin1 c", sq(1 - I(".765") ** 2), ".644")
lt(
    "sin1 delta",
    I("1.826") * power(".765", F(1, 3)) / (power(35, F(2, 3)) * power(".644", F(1, 3))),
    ".19",
)
lam = I("2.3") / power(2, F(1, 3))
gt("lambda lower", lam, "1.825")
lt("lambda upper", lam, "1.826")
gt("35^(2/3)", power(35, F(2, 3)), "10.69")
gt(
    "sin1 gain",
    I("1.825") * power(".644", F(2, 3)) * (1 - I(".19") ** 2 / 6)
    - I("1.826") ** 2
    * power(".765", F(4, 3))
    / (I("2") * I("10.69") * power(".644", F(2, 3))),
    "1.2",
)
gt("sin2 w cube", I(3) / 4 * (5 - I("6.25") / 35), I("1.53") ** 3)
lt("sin2 delta", I("1.826") / sq(I("1.53") * 35), ".252")
gt(
    "sin2 gain",
    I("1.825") * I("1.53") * (1 - I(".252") ** 2 / 6)
    - I("1.826") ** 2 / (2 * I("1.53")),
    "1.67",
)
gt("p-j lower at j=27", sq(27 * 28) - 27, ".47")
gt("s/n lower", 2 / exp(1), ".735")
lt("s/n upper", 2 / exp(1) * exp((log(pi * 35 / 2) / 2 + I(1) / 420) / 35), ".78")
gt("contact coefficient", 3 * pi * 11 / (4 * 12), "2.09")
gt(
    "collar trigonometric coefficient",
    I(".735") * (I("2.09") ** 2 / 2 - I("2.09") ** 4 / 24),
    1,
)
for b, z, k in [(".5", ".5", 12), (".65", ".35", 18), (".75", ".25", 23)]:
    gt("collar " + b, 4 / (exp(2) * (1 + I(b) / 2)) * power(z, F(1, k)), ".37")
gt("upper collar", 4 / exp(2) * power(F(4, 35), F(1, 31)), ".50")
lt("Delta constant", (log(pi) - 1) / 2, ".0731")
gt("K-Delta constant", log(4 / pi), ".24")
lt("Delta global", I(".0731") * 2 / (3 * sq(3)), ".029")
lt("central Stirling error", I(1) / 288 + I(1) / 216, ".01")

# Each row lists a,b,k_min,J0,xi,k/h,H,R0 and the upper bound for V/M.
rows = [
    ("0", ".37", 12, ".33", ".89", I(2), "1.15", ".212", ".83"),
    (".37", ".50", 13, "1", ".79", I(13) / 6, "1.11", ".125", ".49"),
    (".50", ".65", 18, "1.19", ".64", I(117) / 28, "1.87", ".079", ".49"),
    (".65", ".75", 23, "1.36", ".50", I(27) / 4, "2.41", ".066", ".54"),
]
for num, (a, b, k, J, xi, kh, H, R, V) in enumerate(rows):
    a, b, J, xi, H, R, V = map(I, (a, b, J, xi, H, R, V))
    U = 1 + I("1.2") * power(k, F(-2, 3))
    lt(
        f"row {num} J",
        -log(2 * (1 - a * a)) / 2 + I(1) / 144 - a / 2 * log(35 * pi / 2),
        -J,
    )
    gt(f"row {num} xi", sq(1 - b * b * U * U), xi)
    lt(
        f"row {num} H",
        kh * U * U * (1 - a * a) / ((1 + xi) * sq(I("2.4") - power(k, F(-1, 3)))),
        H,
    )
    val = (
        I("3.2")
        * sq(2 * pi * k)
        * sq(2)
        * exp(I(".02") - J)
        / power(1 - b * b, F(1, 4))
        * U ** (-k)
        * exp(-I(".24") * (1 - b * b) * k)
    )
    lt(f"row {num} R", val, R)
    lt(f"row {num} V", R * (I("1.25") + H * power(k, F(1, 3))), V)
    lt(f"row {num} derivative dominance", I(5) / (6 * k), I(".24") * (1 - b * b))
    if num:
        w = I(".37") * (1 + a) / (I(".78") * (2 + I(3) / k))
        g = [".143", ".110", ".085"][num - 1]
        gt(f"row {num} G/n", -(1 - b) * log(1 - w) - I(".029"), g)
        lt(
            f"row {num} outer ratio",
            I("3.2") * I("1.22") * sq(pi * 35) * exp(I(".01") - J - I(g) * 35),
            [".11", ".27", ".55"][num - 1],
        )
gt("J monotonicity", log(35 * pi / 2) / 2, I(12) / 7)
gt(
    "small-alpha G coefficient",
    (1 - I(".37") ** 2) * (1 / (I(".78") * I("2.25")) - I(".0731")),
    ".428",
)
lt(
    "small-alpha outer ratio",
    I("3.2") * I("1.22") * sq(2 * pi * 12) * exp(I(".01") - I(".33") - I(".428") * 12),
    ".15",
)
lt("r ratio", (1 + I(2) / 25) * I(9) / 8, "1.22")
lt("upper cosine condition", pi * pi / 32, ".31")
gt("upper endpoint constant", 2 / (pi * I(".78")), ".816")
for v, nu, bnd in [
    (3, I(3) / 35, ".026"),
    (8, I(8) / 35, ".034"),
    (9, I(1) / 4, ".044"),
]:
    val = (
        power(2 / (nu * (1 - nu)), F(1, 4))
        * exp(I(1) / (24 * v) + I(1) / (48 * 27) - 2)
        * power(exp(1) * nu / (2 * (1 - nu)), F(v, 2))
        / I(".816") ** v
    )
    lt(f"upper tau v={v}", val, bnd)
lt("upper tau tail base", sq(exp(1) / 6) / I(".816"), 1)
lt(
    "upper central ratio",
    I("3.2") * I(".044") * (I(5) / 3 + I(28) / (9 * I(".816"))),
    ".78",
)
lt("upper t", 1 - I(".50") * I(".75") / (I(".78") * (1 + I(".75") / 2)), ".651")
lt(
    "q=8 outer",
    I("3.2") * (I(".044") + I(56) / 42 * (I(".651") / I(".816")) ** 8),
    ".85",
)
for q, b in [(4, ".414"), (7, ".572")]:
    lt("root bound " + str(q), sq(1 - I((35 - q) * (34 - q)) / (34 * 33)), b)
for q, b, target in [(4, ".414", ".74"), (5, ".572", ".69")]:
    y = I(".651")
    b = I(b)
    lt(
        "small-q bound " + str(q),
        I("3.2")
        * y ** (q - 2)
        * (y * y + b * b)
        / (I(".816") ** q * (q - 1) * (1 - b * b)),
        target,
    )
print("PASS", checks, "strict rational interval comparisons")
