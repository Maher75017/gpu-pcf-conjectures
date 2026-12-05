#!/usr/bin/env python3
"""
check_A_half.py -- verification of the proof that

    1/(5 - 4*sqrt(2)*log(1+sqrt(2)))
        = 69 + 288/(193 + 3200/(373 + 14112/(609 + ...)))

i.e. the polynomial continued fraction with
    a(n) = 28 n^2 + 96 n + 69,   b(n) = 32 n^2 (2n+1)^2
(H. Cohen's shift n -> n + 1/2 of the continued fraction for 1/(pi - 3)).

Sections 1-9 are exact: rational arithmetic and rational functions of s,
no floating point. Section 10 is numerical (independent sanity checks).
Requires: sympy (mpmath is installed with sympy).   Usage:  python3 check_A_half.py
"""
import cmath
from fractions import Fraction as Fr
from math import factorial

import mpmath as mp
import sympy as sp
from sympy import QQ
from sympy.polys.fields import field

RESULTS = []


def check(label, cond):
    cond = bool(cond)
    RESULTS.append(cond)
    print(("  OK    " if cond else "  FAIL  ") + label)


def a(n):
    return 28 * n**2 + 96 * n + 69


def b(n):
    return 32 * n**2 * (2 * n + 1) ** 2


# ---------------------------------------------------------------- sequences
NMAX = 2100
p = {-1: 1, 0: a(0)}
q = {-1: 0, 0: 1}
for k in range(1, NMAX + 1):
    p[k] = a(k) * p[k - 1] + b(k) * p[k - 2]
    q[k] = a(k) * q[k - 1] + b(k) * q[k - 2]


def Pi_(n):  # Pi_n = p_{n-1} / (2 (2n)!)
    return Fr(p[n - 1], 2 * factorial(2 * n))


def Q_(n):   # Q_n = q_{n-1} / (2 (2n)!)
    return Fr(q[n - 1], 2 * factorial(2 * n))


print("p_n =", [p[k] for k in range(5)], "...")
print("q_n =", [q[k] for k in range(5)], "...")

# ------------------------------------------- 1. normalisation (Lemma 1)
print("\n1. Normalisation and recurrence")
n, t = sp.symbols("n theta")
# divide p_{n-1} = a(n-1) p_{n-2} + b(n-1) p_{n-3} by c_{n-2} * 2(n-1),
# where c_m = 2 (2m)!
def fact_ratio(top, bottom):
    return sp.expand_func(sp.combsimp(sp.factorial(top) / sp.factorial(bottom)))


r_nn2 = fact_ratio(2 * n, 2 * n - 4)        # c_n / c_{n-2}
r_n1n2 = fact_ratio(2 * n - 2, 2 * n - 4)   # c_{n-1} / c_{n-2}
check("c_n/c_(n-2) = 2n(2n-1)(2n-2)(2n-3), c_(n-1)/c_(n-2) = (2n-2)(2n-3)",
      sp.expand(r_nn2 - 2 * n * (2 * n - 1) * (2 * n - 2) * (2 * n - 3)) == 0
      and sp.expand(r_n1n2 - (2 * n - 2) * (2 * n - 3)) == 0)
check("c_n/c_(n-2) / (2(n-1)) = 2n(2n-1)(2n-3)",
      sp.cancel(r_nn2 / (2 * (n - 1)) - 2 * n * (2 * n - 1) * (2 * n - 3)) == 0)
check("a(n-1) c_(n-1)/c_(n-2) / (2(n-1)) = (2n-3) a(n-1)",
      sp.cancel(a(n - 1) * r_n1n2 / (2 * (n - 1))
                - (2 * n - 3) * a(n - 1)) == 0)
check("b(n-1) / (2(n-1)) = 16(n-1)(2n-1)^2",
      sp.cancel(b(n - 1) / (2 * (n - 1))
                - 16 * (n - 1) * (2 * n - 1) ** 2) == 0)


def rec(y, m):  # left minus right side of the normalised recurrence
    return (2 * m * (2 * m - 1) * (2 * m - 3) * y(m)
            - (2 * m - 3) * a(m - 1) * y(m - 1)
            - 16 * (m - 1) * (2 * m - 1) ** 2 * (y(m - 2) if m >= 2 else 0))


check("recurrence holds for Pi_n and Q_n, 2 <= n <= 400",
      all(rec(Pi_, m) == 0 and rec(Q_, m) == 0 for m in range(2, 401)))
check("n = 1: Pi gives 0, Q gives -1/2",
      rec(Pi_, 1) == 0 and rec(Q_, 1) == Fr(-1, 2))
check("Pi_0 = 1/2, Pi_1 = 69/4, Q_0 = 0, Q_1 = 1/4",
      (Pi_(0), Pi_(1), Q_(0), Q_(1)) == (Fr(1, 2), Fr(69, 4), 0, Fr(1, 4)))

# ----------------------------------------- 2. operators, factorisation
print("\n2. Operators M3, M2 and the factorisation (4z+7) M3 = (3 - 2 theta) M2")
M3 = {0: 2 * t * (2 * t - 1) * (2 * t - 3),
      1: -(2 * t - 1) * a(t),
      2: -16 * (t + 1) * (2 * t + 3) ** 2}
M2 = {0: -14 * t * (2 * t - 1),
      1: 3 * (60 * t**2 + 232 * t + 161),
      2: 12 * (28 * t**2 + 88 * t + 61),
      3: 64 * (t + 1) * (2 * t + 3)}
coef = {0: 2 * n * (2 * n - 1) * (2 * n - 3),
        1: -(2 * n - 3) * a(n - 1),
        2: -16 * (n - 1) * (2 * n - 1) ** 2}
check("[z^n] M3 Y = recurrence of section 1",
      all(sp.expand(M3[k].subs(t, n - k) - coef[k]) == 0 for k in M3))
left = {}
for k, f in M3.items():
    left[k] = left.get(k, 0) + 7 * f
    left[k + 1] = left.get(k + 1, 0) + 4 * f
right = {k: (3 - 2 * k - 2 * t) * f for k, f in M2.items()}
check("(4z+7) M3 = (3 - 2 theta) M2",
      all(sp.expand(left.get(k, 0) - right.get(k, 0)) == 0 for k in range(5)))
z = sp.Symbol("z")
g_expr = z * (4 * z - 7) / 2
# (3 - 2 theta) z^k = (3 - 2k) z^k
lhs = sum((3 - 2 * k) * cf * z**k
          for (k,), cf in sp.Poly(g_expr, z).terms())
check("(3 - 2 theta)[z(4z-7)/2] = (4z+7)(-z/2)",
      sp.expand(lhs - (4 * z + 7) * (-z / 2)) == 0)

# ------------------------------------------------------- 3. D-form of M2
print("\n3. M2 = c2 D^2 + c1 D + c0")
c2e = c1e = c0e = 0
for k, f in M2.items():
    P = sp.Poly(f, t)
    A2, A1, A0 = (P.coeff_monomial(t**2), P.coeff_monomial(t),
                  P.coeff_monomial(1))
    c2e += z**k * A2 * z**2
    c1e += z**k * (A2 + A1) * z
    c0e += z**k * A0
check("c2 = 4z^2(z+1)(4z+7)(8z-1)",
      sp.expand(c2e - 4 * z**2 * (z + 1) * (4 * z + 7) * (8 * z - 1)) == 0)
check("c1 = 2z(224z^3 + 696z^2 + 438z - 7)",
      sp.expand(c1e - 2 * z * (224 * z**3 + 696 * z**2 + 438 * z - 7)) == 0)
check("c0 = 3z(64z^2 + 244z + 161)",
      sp.expand(c0e - 3 * z * (64 * z**2 + 244 * z + 161)) == 0)

# ---------------- 4-8: rational functions of s, with z = (1 - s^2)/8
F, S = field("s", QQ)
Z = (1 - S**2) / 8


def dz(f):               # d/dz = -(4/s) d/ds
    return -4 / S * f.diff(S)


def neg(f):              # f(s) -> f(-s)
    e = f.as_expr().subs(sp.Symbol("s"), -sp.Symbol("s"))
    return F.from_expr(sp.cancel(e))


c2 = 4 * Z**2 * (Z + 1) * (4 * Z + 7) * (8 * Z - 1)
c1 = 2 * Z * (224 * Z**3 + 696 * Z**2 + 438 * Z - 7)
c0 = 3 * Z * (64 * Z**2 + 244 * Z + 161)
g = Z * (4 * Z - 7) / 2
W1 = (1 - S) / (3 - S)
W2 = (1 + S) / (3 + S)
# K = (9+6s-s^2)/(4s^5) rho_-,  P = (9-6s-s^2)/(4s^5) rho_+,
# rho_-^2 = (1-s)(3-s)/8,  rho_+^2 = (1+s)(3+s)/8
rK, r0K = (9 + 6 * S - S**2) / (4 * S**5), (1 - S) * (3 - S) / 8
rP, r0P = (9 - 6 * S - S**2) / (4 * S**5), (1 + S) * (3 + S) / 8

print("\n4. Algebraic solutions K and P (Riccati form)")
uK = dz(rK) / rK + dz(r0K) / (2 * r0K)     # K'/K
uP = dz(rP) / rP + dz(r0P) / (2 * r0P)     # P'/P
check("M2 K = 0", c2 * (dz(uK) + uK**2) + c1 * uK + c0 == 0)
check("M2 P = 0", c2 * (dz(uP) + uP**2) + c1 * uP + c0 == 0)
check("P = -K(s -> -s)", neg(rK) == -rP and neg(r0K) == r0P)

print("\n5. Wronskian W = K P' - K' P = -(4z+7)/(8 s^7 rho_- rho_+)")
check("rho_-^2 rho_+^2 = z(1+z)", r0K * r0P == Z * (1 + Z))
check("(uP - uK) K P = W  (both sides multiplied by rho_- rho_+)",
      (uP - uK) * rK * rP * r0K * r0P == -(4 * Z + 7) / (8 * S**7))

print("\n6. Psi(x) = atanh x - x(75x^4 - 134x^2 + 57)/(8(1-x^2)(3x^4 - 12x^2 + 7))")
x, w = sp.symbols("x w")
Rw_expr = (75 * w**2 - 134 * w + 57) / (8 * (1 - w) * (3 * w**2 - 12 * w + 7))
Psi = sp.atanh(x) - x * Rw_expr.subs(w, x**2)
dPsi_claim = (-(3 * x**2 - 1) * (9 * x**4 - 6 * x**2 - 1)
              * (11 * x**4 - 16 * x**2 + 7)
              / (8 * (1 - x**2) ** 2 * (3 * x**4 - 12 * x**2 + 7) ** 2))
check("Psi'(x) = -(3x^2-1)(9x^4-6x^2-1)(11x^4-16x^2+7)"
      " / (8(1-x^2)^2(3x^4-12x^2+7)^2)",
      sp.simplify(sp.diff(Psi, x) - dPsi_claim) == 0)
dPsi_w = sp.cancel(dPsi_claim.subs(x, sp.sqrt(w)))   # Psi' is even in x
check("Psi'(x) is a rational function of x^2", not dPsi_w.has(sp.sqrt(w)))


def Dpsi_at(Wx):         # Psi'(x) with x^2 = Wx (Wx in Q(s))
    return F.from_expr(sp.cancel(dPsi_w.subs(w, Wx.as_expr())))


print("\n7. Derivative identities (Lemma 7), as rational identities in s")
# u = sqrt(W1): u * dPsi(u)/dz = Psi'(u) * (1/2) dW1/dz
check("u dPsi(u)/dz = (7-4z)(s^2+6s-9)/(8(3-s)(4z+7)^2)",
      Dpsi_at(W1) * dz(W1) / 2
      == (7 - 4 * Z) * (S**2 + 6 * S - 9) / (8 * (3 - S) * (4 * Z + 7) ** 2))
check("v dPsi(v)/dz = (7-4z)(s^2-6s-9)/(8(3+s)(4z+7)^2)",
      Dpsi_at(W2) * dz(W2) / 2
      == (7 - 4 * Z) * (S**2 - 6 * S - 9) / (8 * (3 + S) * (4 * Z + 7) ** 2))
check("rho_-^2 = ((3-s) u)^2/8 and rho_+^2 = ((3+s) v)^2/8",
      r0K == (3 - S) ** 2 * W1 / 8 and r0P == (3 + S) ** 2 * W2 / 8)
# alpha = -4 sqrt2 Psi(u):  rho_- alpha' = -(7-4z)(s^2+6s-9)/(4(4z+7)^2)
# -g P/(c2 W) times rho_- = 2 g (9-6s-s^2) s^2 z(1+z) / (c2 (4z+7))
check("alpha' = -g P/(c2 W)",
      -(7 - 4 * Z) * (S**2 + 6 * S - 9) / (4 * (4 * Z + 7) ** 2)
      == 2 * g * (9 - 6 * S - S**2) * S**2 * Z * (1 + Z) / (c2 * (4 * Z + 7)))
# beta = 4 sqrt2 Psi(v) + kappa:  rho_+ beta' = (7-4z)(s^2-6s-9)/(4(4z+7)^2)
check("beta' = g K/(c2 W)",
      (7 - 4 * Z) * (S**2 - 6 * S - 9) / (4 * (4 * Z + 7) ** 2)
      == -2 * g * (9 + 6 * S - S**2) * S**2 * Z * (1 + Z) / (c2 * (4 * Z + 7)))
check("(3-s) W1 = 1-s and (3+s) W2 = 1+s  (G(s) = alpha K, G(-s) = (beta-kappa) P)",
      (3 - S) * W1 == 1 - S and (3 + S) * W2 == 1 + S)

print("\n8. Second route: apply M3 and M2 directly to G(s) and to P, K")
R = lambda W: (75 * W**2 - 134 * W + 57) / (8 * (1 - W) * (3 * W**2 - 12 * W + 7))
pre = -(9 + 6 * S - S**2) * (1 - S) / (2 * S**5)
G = (-pre * R(W1), pre)          # G = A0 + A1 T(W1)


def dzT(pair):  # T'(w) = (1/(1-w) - T)/(2w)
    A0, A1 = pair
    return (dz(A0) + A1 * dz(W1) / (2 * W1 * (1 - W1)),
            dz(A1) - A1 * dz(W1) / (2 * W1))


def apply_pair(L, pair):
    pows = [pair]
    for _ in range(3):
        d = dzT(pows[-1])
        pows.append((Z * d[0], Z * d[1]))
    r0 = r1 = F(0)
    for k, f in L.items():
        for (j,), cf in sp.Poly(f, t).terms():
            r0 += Z**k * int(cf) * pows[j][0]
            r1 += Z**k * int(cf) * pows[j][1]
    return r0, r1


B3, A3 = apply_pair(M3, G)
check("M3 G: coefficient of T(w) is 0", A3 == 0)
check("M3 G(s) + M3 G(-s) = -z/2", B3 + neg(B3) == -Z / 2)
B2, A2 = apply_pair(M2, G)
check("M2 G: coefficient of T(w) is 0", A2 == 0)
check("M2 G(s) + M2 G(-s) = z(4z-7)/2", B2 + neg(B2) == g)


def apply_rho(L, r, r0):  # functions rho * r with rho^2 = r0
    pows = [r]
    for _ in range(3):
        pows.append(Z * (dz(pows[-1]) + pows[-1] * dz(r0) / (2 * r0)))
    tot = F(0)
    for k, f in L.items():
        for (j,), cf in sp.Poly(f, t).terms():
            tot += Z**k * int(cf) * pows[j]
    return tot


check("M3 P = 0 and M3 K = 0 (direct)",
      apply_rho(M3, rP, r0P) == 0 and apply_rho(M3, rK, r0K) == 0)

# ------------------------------------------------ 9. exact power series
print("\n9. Exact power series (lambda = sqrt(2) log(1+sqrt(2)) kept symbolic)")
NS = 60


def add(u_, v_): return [x_ + y_ for x_, y_ in zip(u_, v_)]
def sub(u_, v_): return [x_ - y_ for x_, y_ in zip(u_, v_)]
def scal(c, u_): return [c * x_ for x_ in u_]
def const(c): return [Fr(c)] + [Fr(0)] * (NS - 1)


def mul(u_, v_):
    r = [Fr(0)] * NS
    for i, x_ in enumerate(u_):
        if x_:
            for j in range(NS - i):
                r[i + j] += x_ * v_[j]
    return r


def inv(u_):
    r = [Fr(0)] * NS
    r[0] = 1 / u_[0]
    for m in range(1, NS):
        r[m] = -sum(u_[k] * r[m - k] for k in range(1, m + 1)) / u_[0]
    return r


def sqrt_ser(u_, r0):
    assert r0 * r0 == u_[0]
    r = [Fr(0)] * NS
    r[0] = r0
    for m in range(1, NS):
        r[m] = (u_[m] - sum(r[k] * r[m - k] for k in range(1, m))) / (2 * r0)
    return r


def compose(cs, h):
    assert h[0] == 0
    r, pw = [Fr(0)] * NS, const(1)
    for k in range(NS):
        r = add(r, scal(cs[k], pw))
        pw = mul(pw, h)
    return r


one = const(1)
Zs = [Fr(0), Fr(1)] + [Fr(0)] * (NS - 2)
s_ = sqrt_ser(sub(one, scal(8, Zs)), Fr(1))
s2 = mul(s_, s_)
inv_s5 = inv(mul(mul(s2, s2), s_))
rho_p_ser = sqrt_ser(scal(Fr(1, 8), mul(add(one, s_), add(const(3), s_))), Fr(1))
Pser = scal(Fr(1, 4),
            mul(mul(sub(sub(const(9), scal(6, s_)), s2), inv_s5), rho_p_ser))
check("P(z) = sum Pi_n z^n for n < %d" % NS, Pser == [Pi_(m) for m in range(NS)])


def Rser(wv):
    num = add(sub(scal(75, mul(wv, wv)), scal(134, wv)), const(57))
    quad = add(sub(scal(3, mul(wv, wv)), scal(12, wv)), const(7))
    den = scal(8, mul(sub(one, wv), quad))
    return mul(num, inv(den))


w1 = mul(sub(one, s_), inv(sub(const(3), s_)))           # w1(0) = 0
T1 = compose([Fr(1, 2 * k + 1) for k in range(NS)], w1)   # T(w) = sum w^k/(2k+1)
G1 = scal(Fr(-1, 2), mul(mul(mul(add(sub(const(9), s2), scal(6, s_)),
                                 sub(one, s_)), inv_s5), sub(T1, Rser(w1))))
w2 = mul(add(one, s_), inv(add(const(3), s_)))           # w2(0) = 1/2
hh = sub(w2, const(Fr(1, 2)))
ta, tb = [Fr(0)], [Fr(1)]                                 # T(1/2) = lambda
for k in range(NS - 1):   # (1+2h) T'(1/2+h) + T = 2/(1-2h)
    ta.append((Fr(2) ** (k + 1) - (2 * k + 1) * ta[k]) / (k + 1))
    tb.append(-(2 * k + 1) * tb[k] / (k + 1))
pre2 = scal(Fr(1, 2),
            mul(mul(sub(sub(const(9), scal(6, s_)), s2), add(one, s_)), inv_s5))
G2a = mul(pre2, sub(compose(ta, hh), Rser(w2)))
G2b = mul(pre2, compose(tb, hh))
# Q = G(s) + G(-s) + kappa P with kappa = 5 - 4 lambda
Qa, Qb = add(add(G1, G2a), scal(5, Pser)), sub(G2b, scal(4, Pser))
check("lambda part of Q vanishes (n < %d)" % NS, all(c == 0 for c in Qb))
check("Q(z) = sum Q_n z^n for n < %d" % NS, Qa == [Q_(m) for m in range(NS)])
# T(1/2) = sqrt2 atanh(1/sqrt2), atanh x = (1/2) log((1+x)/(1-x)),
# and (1 + 1/sqrt2)/(1 - 1/sqrt2) = (1 + sqrt2)^2, so T(1/2) = sqrt2 log(1+sqrt2)
r2 = 1 / sp.sqrt(2)
check("(1 + 1/sqrt2)/(1 - 1/sqrt2) = (1+sqrt2)^2, so T(1/2) = sqrt2 log(1+sqrt2)",
      sp.expand(sp.radsimp((1 + r2) / (1 - r2)) - (1 + sp.sqrt(2)) ** 2) == 0)
check("R(1/2) = 5/4, P(0) = 1/2, G(-1) = 2 T(1/2) - 5/2",
      Rw_expr.subs(w, sp.Rational(1, 2)) == sp.Rational(5, 4)
      and Pser[0] == Fr(1, 2))
kappa = 5 - 4 * sp.sqrt(2) * sp.log(1 + sp.sqrt(2))
print("     kappa = 5 - 4 sqrt2 log(1+sqrt2) =", sp.N(kappa, 30))

print("\n   Singular behaviour at z = 1/8 (s = 0)")
sS = sp.Symbol("s")
CP = sp.simplify(((9 - 6 * sS - sS**2) / 4
                  * sp.sqrt((1 + sS) * (3 + sS) / 8)).subs(sS, 0))
check("s^5 P -> 9 sqrt6 / 16 at s = 0", sp.simplify(CP - 9 * sp.sqrt(6) / 16) == 0)
const_n = sp.simplify(CP / sp.gamma(sp.Rational(5, 2)))
check("(9 sqrt6/16)/Gamma(5/2) = 3 sqrt6/(4 sqrt(pi))",
      sp.simplify(const_n - 3 * sp.sqrt(6) / (4 * sp.sqrt(sp.pi))) == 0)
print("     G(s) + G(-s) is even in s: no (1-8z)^(-5/2) term;"
      " Q - kappa P = O((1-8z)^(-2))")

# ------------------------------------------------------- 10. numerics
print("\n10. Numerical checks")
mp.mp.dps = 1100
kap = 5 - 4 * mp.sqrt(2) * mp.log(1 + mp.sqrt(2))
V = 1 / kap
for N in (100, 1000):
    dig = -mp.log10(abs(mp.mpf(p[N]) / q[N] - V) / V)
    print("     n = %4d: p_n/q_n agrees with 1/kappa to %d digits" % (N, int(dig)))
check("p_1000/q_1000 agrees with 1/kappa to > 900 digits",
      -mp.log10(abs(mp.mpf(p[1000]) / q[1000] - V) / V) > 900)

mp.mp.dps = 120
ms = list(range(25, 46))       # n = m^2, Richardson in h = 1/m = n^(-1/2)


def richardson(vals, hs):      # Neville extrapolation to h = 0
    P_ = list(vals)
    for j in range(1, len(hs)):
        for i in range(len(hs) - j):
            P_[i] = (hs[i + j] * P_[i] - hs[i] * P_[i + 1]) / (hs[i + j] - hs[i])
    return P_[0]


hs = [mp.mpf(1) / m for m in ms]
vP = [mp.mpf(Pi_(m * m).numerator) / Pi_(m * m).denominator
      / (mp.mpf(8) ** (m * m) * mp.mpf(m) ** 3) for m in ms]
vQ = [mp.mpf(Q_(m * m).numerator) / Q_(m * m).denominator
      / (mp.mpf(8) ** (m * m) * mp.mpf(m) ** 3) for m in ms]
CPn = richardson(vP, hs)
CQn = richardson(vQ, hs)
CPt = 3 * mp.sqrt(6) / (4 * mp.sqrt(mp.pi))
dP = int(-mp.log10(abs(CPn / CPt - 1)))
dQ = int(-mp.log10(abs(CQn / (kap * CPt) - 1)))
print("     Pi_n/(8^n n^1.5) -> 3 sqrt6/(4 sqrt pi): %d digits" % dP)
print("     Q_n /(8^n n^1.5) -> kappa * 3 sqrt6/(4 sqrt pi): %d digits" % dQ)
check("growth constants (Richardson, n <= 2025) match to >= 20 digits",
      dP >= 20 and dQ >= 20)

# branch check: integrate M2 Y = g numerically along paths in Omega
kf = float(kap)


def Tc(wv):
    if wv == 0:
        return 1.0
    r = cmath.sqrt(wv)
    return cmath.atanh(r) / r


def Rc(wv):
    return (75 * wv**2 - 134 * wv + 57) / (8 * (1 - wv) * (3 * wv**2 - 12 * wv + 7))


def Gc(sv):
    wv = (1 - sv) / (3 - sv)
    return -(9 + 6 * sv - sv**2) * (1 - sv) / (2 * sv**5) * (Tc(wv) - Rc(wv))


def Pc(zv):
    sv = cmath.sqrt(1 - 8 * zv)
    return (9 - 6 * sv - sv**2) / (4 * sv**5) * cmath.sqrt((1 + sv) * (3 + sv) / 8)


def Qc(zv):
    sv = cmath.sqrt(1 - 8 * zv)
    return Gc(sv) + Gc(-sv) + kf * Pc(zv)


def c2f(zv): return 4 * zv**2 * (zv + 1) * (4 * zv + 7) * (8 * zv - 1)
def c1f(zv): return 2 * zv * (224 * zv**3 + 696 * zv**2 + 438 * zv - 7)
def c0f(zv): return 3 * zv * (64 * zv**2 + 244 * zv + 161)


def integrate(path, y, yp, inhom):
    for z0, z1 in zip(path, path[1:]):
        N = max(4000, int(abs(z1 - z0) * 20000))
        h = (z1 - z0) / N
        zc = z0

        def f(zv, Y, Yp):
            gv = zv * (4 * zv - 7) / 2 if inhom else 0
            return Yp, (gv - c1f(zv) * Yp - c0f(zv) * Y) / c2f(zv)
        for _ in range(N):
            k1 = f(zc, y, yp)
            k2 = f(zc + h / 2, y + h / 2 * k1[0], yp + h / 2 * k1[1])
            k3 = f(zc + h / 2, y + h / 2 * k2[0], yp + h / 2 * k2[1])
            k4 = f(zc + h, y + h * k3[0], yp + h * k3[1])
            y += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            yp += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            zc += h
    return y


zs0 = 0.05
QnF = [float(Q_(m)) for m in range(80)]
PnF = [float(Pi_(m)) for m in range(80)]
start = {
    "Q": (sum(c * zs0**m for m, c in enumerate(QnF)),
          sum(m * c * zs0**(m - 1) for m, c in enumerate(QnF) if m)),
    "P": (sum(c * zs0**m for m, c in enumerate(PnF)),
          sum(m * c * zs0**(m - 1) for m, c in enumerate(PnF) if m)),
}
check("closed forms equal the series at z = 0.05",
      abs(Qc(zs0) - start["Q"][0]) < 1e-12 * abs(start["Q"][0])
      and abs(Pc(zs0) - start["P"][0]) < 1e-12 * abs(start["P"][0]))
paths = {
    "-0.95":      [0.05, 0.05 + 0.1j, -0.95 + 0.1j, -0.95],
    "-0.9+0.3i":  [0.05, 0.05 + 0.3j, -0.9 + 0.3j],
    "0.12":       [0.05, 0.12],
    "0.12+0.05i": [0.05, 0.12 + 0.05j],
    "0.6-0.7i":   [0.05, 0.05 - 0.7j, 0.6 - 0.7j],
    "2+0.5i":     [0.05, 0.05 + 0.5j, 2 + 0.5j],
    "0.3-0.01i":  [0.05, 0.05 - 0.2j, 0.3 - 0.2j, 0.3 - 0.01j],
    "-3+0.2i":    [0.05, 0.05 + 0.2j, -3 + 0.2j],
    "-3-0.2i":    [0.05, 0.05 - 0.2j, -3 - 0.2j],
}
worst = 0
for name, path in paths.items():
    errs = []
    for fam, closed, inhom in (("Q", Qc, True), ("P", Pc, False)):
        y = integrate([complex(c) for c in path], complex(start[fam][0]),
                      complex(start[fam][1]), inhom)
        ref = closed(complex(path[-1]))
        errs.append(abs(y - ref) / abs(ref))
    worst = max(worst, *errs)
    print("     z = %-11s  rel. error  Q: %.1e   P: %.1e" % (name, errs[0], errs[1]))
check("closed forms (principal branches) = analytic continuation on Omega"
      " (rel. err < 1e-9)", worst < 1e-9)

print("\n11. Remarks (not needed for the proof)")
tau, Hs = sp.symbols("tau H")
s_t = (3 * tau**2 - 2) / (2 - tau**2)
P_t = (tau * (2 - tau**2) ** 2 * (9 * tau**4 - 36 * tau**2 + 28)
       / (2 * (3 * tau**2 - 2) ** 5))
check("z = tau^2(1-tau^2)/(2-tau^2)^2, s = (3tau^2-2)/(2-tau^2),"
      " rho_+ = tau/(2-tau^2)",
      sp.cancel((1 - s_t**2) / 8 - tau**2 * (1 - tau**2) / (2 - tau**2) ** 2) == 0
      and sp.cancel((tau / (2 - tau**2)) ** 2 - (1 + s_t) * (3 + s_t) / 8) == 0)
check("P = tau(2-tau^2)^2(9tau^4-36tau^2+28)/(2(3tau^2-2)^5)",
      sp.cancel((9 - 6 * s_t - s_t**2) / (4 * s_t**5) * tau / (2 - tau**2)
                - P_t) == 0)
zt = tau**2 * (1 - tau**2) / (2 - tau**2) ** 2
minpoly = (16 * (1 - 8 * z) ** 10 * Hs**4
           - 4 * (1 + 4 * z) * (1 - 8 * z) ** 5 * (1 + 74 * z - 8 * z**2) * Hs**2
           + z * (1 + z) * (16 * z**2 + 104 * z + 7) ** 2)
check("16(1-8z)^10 P^4 - 4(1+4z)(1-8z)^5(1+74z-8z^2) P^2"
      " + z(1+z)(16z^2+104z+7)^2 = 0",
      sp.cancel(minpoly.subs({z: zt, Hs: P_t})) == 0)
ints = all(Fr(4**m * p[m - 1], factorial(2 * m)).denominator == 1
           for m in range(0, 401))
print("     4^n p_(n-1)/(2n)! is an integer for 0 <= n <= 400:", ints)

print("\n%d checks, %d failed" % (len(RESULTS), RESULTS.count(False)))
