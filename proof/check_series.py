"""Independent check, without any differential equation: expand the closed
forms H1 and F as power series with exact rational coefficients and compare
them with Pi_n = 4^n p_n/(2n+1)! and Q_n = 4^n q_n/(2n+1)!.
We use arctan(r1) - pi/4 = arctan((r1 - 1)/(r1 + 1)), so pi never appears."""
from fractions import Fraction as Fr
from sequences import normalised

N = 45


def mul(a, b):
    return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(N)]


def add(*xs):
    return [sum(x[k] for x in xs) for k in range(N)]


def sc(c, a):
    return [c * x for x in a]


def const(c):
    return [Fr(c)] + [Fr(0)] * (N - 1)


def inv(a):
    r = [Fr(0)] * N
    r[0] = 1 / a[0]
    for k in range(1, N):
        r[k] = -sum(a[i] * r[k - i] for i in range(1, k + 1)) / a[0]
    return r


def power(a, alpha):
    """a^alpha for a series with a[0] = 1 (from a r' = alpha a' r)."""
    assert a[0] == 1
    r = [Fr(1)] + [Fr(0)] * (N - 1)
    for k in range(1, N):
        lhs = sum(a[i] * (k - i) * r[k - i] for i in range(1, k + 1))
        rhs = alpha * sum(i * a[i] * r[k - i] for i in range(1, k + 1))
        r[k] = (rhs - lhs) / k
    return r


def compose(coef, w):
    """sum_k coef(k) w^k for a series w with w[0] = 0."""
    res, p = [Fr(0)] * N, const(1)
    for k in range(N):
        if k:
            p = mul(p, w)
        if coef(k):
            res = add(res, sc(coef(k), p))
    return res


z = [Fr(0), Fr(1)] + [Fr(0)] * (N - 2)
s = power(add(const(1), sc(-8, z)), Fr(1, 2))
r1 = power(mul(add(const(3), sc(-1, s)), inv(add(const(1), s))), Fr(1, 2))
s5inv = inv(mul(mul(mul(s, s), mul(s, s)), s))
H1 = mul(mul(sc(Fr(1, 2), add(const(9), sc(6, s), sc(-1, mul(s, s)))), s5inv), r1)
t = mul(add(r1, const(-1)), inv(add(r1, const(1))))
atan_t = compose(lambda k: Fr((-1) ** ((k - 1) // 2), k) if k % 2 else 0, t)
r2, r3 = mul(r1, r1), mul(mul(r1, r1), r1)
rho = mul(add(sc(7, r3), sc(15, r1)),
          inv(add(sc(7, mul(r2, r2)), sc(18, r2), const(3))))
w = mul(add(const(1), sc(-1, s)), inv(add(const(3), s)))
at_sqrt = compose(lambda k: Fr((-1) ** k, 2 * k + 1), w)
E = add(sc(-1, at_sqrt),
        mul(add(const(7), sc(15, w)),
            inv(add(const(7), sc(18, w), sc(3, mul(w, w))))))
F = add(sc(4, mul(H1, add(atan_t, rho, const(Fr(-3, 4))))),
        mul(sc(2, mul(add(mul(s, s), sc(6, s), const(-9)), s5inv)), E))
Pi, Q = normalised(N - 1)
print(f"H1 = sum Pi_n z^n exactly for n < {N}:", H1 == Pi)
print(f"F  = sum Q_n  z^n exactly for n < {N}:", F == Q)
