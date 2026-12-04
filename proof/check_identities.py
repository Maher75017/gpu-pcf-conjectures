"""Exact checks (SymPy, no floating point) of the identities used in the proof
that 1/(pi - 3) = 7 + 2/(31 + 72/(69 + ...)).
Lemma numbers refer to the note note/EL_HMISSI_proof_pi.pdf."""
import sympy as sp

z, s, x, u = sp.symbols('z s x u')
th = sp.Symbol('th')


def op(terms):
    """Operator sum z^k P_k(theta), returned as coefficients of D^j."""
    res = {}
    for k, P in terms:
        for (deg,), c in sp.Poly(sp.expand(P), th).terms():
            for j in range(deg + 1):       # theta^deg = sum S(deg,j) z^j D^j
                S = sp.functions.combinatorial.numbers.stirling(deg, j)
                res[j] = sp.expand(res.get(j, 0) + c * S * z ** (j + k))
    return [res.get(j, 0) for j in range(max(res) + 1)]


def compose(L, M):
    """Coefficients of the operator L o M (apply M first)."""
    res = [0] * (len(L) + len(M) - 1)
    for i, f in enumerate(L):
        for j, g in enumerate(M):
            for k in range(i + 1):
                res[j + k] += f * sp.binomial(i, k) * sp.diff(g, z, i - k)
    return [sp.expand(c) for c in res]


L2 = op([(0, -7 * th * (2 * th + 1)), (1, 6 * (15 * th**2 + 73 * th + 73)),
         (2, 24 * (7 * th**2 + 29 * th + 28)), (3, 32 * (th + 2) * (2 * th + 3))])
L3 = op([(0, th * (th - 1) * (2 * th + 1)),
         (1, -2 * th * (7 * th**2 + 31 * th + 31)),
         (2, -8 * (th + 2)**2 * (2 * th + 3))])
c2, c1, c0 = L2[2], L2[1], L2[0]

# Lemma 4: (4z + 7) L3 = (1 - theta) L2
lhs = [sp.expand((4 * z + 7) * c) for c in L3]
rhs = compose([1, -z], L2)
print("Lemma 4  (4z+7) L3 = (1-theta) L2 :",
      all(sp.expand(p - q) == 0 for p, q in zip(lhs, rhs)))

# Lemma 7: Riccati identity for u1 = H1'/H1 (and u2 = u1(-s))
zs = (1 - s**2) / 8
dsdz = -4 / s
u1 = 4 * (3 * s**4 - 32 * s**3 + 6 * s**2 + 180 * s + 135) / (
    s**2 * (s - 3) * (s + 1) * (s**2 - 6 * s - 9))
A1 = (9 + 6 * s - s**2) / (2 * s**5)
logd = dsdz * (sp.diff(A1, s) / A1 - 2 / ((3 - s) * (1 + s)))
print("Lemma 7  u1 is the log-derivative of H1 :",
      sp.simplify(logd - u1) == 0)
for name, uu in (("u1", u1), ("u2", u1.subs(s, -s))):
    ric = (c2.subs(z, zs) * (dsdz * sp.diff(uu, s) + uu**2)
           + c1.subs(z, zs) * uu + c0.subs(z, zs))
    print(f"Lemma 7  Riccati identity for {name} :", sp.simplify(ric) == 0)

# Lemma 8: Wronskian W = H1 H2 (u2 - u1) = (4z+7) r1 r2 / (2 z (1+z) s^7)
A2 = (s**2 + 6 * s - 9) / (2 * s**5)
W_over_r1r2 = A1 * A2 * (u1.subs(s, -s) - u1)
target = (4 * zs + 7) / (2 * zs * (1 + zs) * s**7)
print("Lemma 8  Wronskian :", sp.simplify(W_over_r1r2 - target) == 0)

# Lemma 12: Phi' and the two derivative identities
rho = (7 * x**3 + 15 * x) / (7 * x**4 + 18 * x**2 + 3)
dPhi = 1 / (1 + x**2) + sp.diff(rho, x)
dPhi_claim = 2 * (x**2 - 3) * (7 * x**4 + 6 * x**2 - 9) / (
    (x**2 + 1) * (7 * x**4 + 18 * x**2 + 3)**2)
print("Lemma 12 Phi'(x) :", sp.simplify(dPhi - dPhi_claim) == 0)
for sign, Hother in ((1, A2), (-1, A1)):
    # x = r1 (sign = 1) or r2 (sign = -1); x^2 = (3 - sign s)/(1 + sign s)
    x2 = (3 - sign * s) / (1 + sign * s)
    dlogx = sp.diff(sp.log(x2), s) / 2 * dsdz           # (dx/dz)/x
    left = dPhi_claim.subs(x**2, x2).subs(x, sp.sqrt(x2)) * x2 * dlogx
    # left = x * d/dz Phi(x); the claim is d/dz Phi(x) = -sign z H_other/(c2 W)
    # with H_other/(c2 W) = A_other * x_other / (c2 * Wr * x * x_other)
    right = -sign * zs * Hother / (c2.subs(z, zs) * W_over_r1r2)
    print(f"Lemma 12 identity for r{1 if sign == 1 else 2} :",
          sp.simplify(left - right) == 0)

# Proposition 15 by a second route: R(r1) + R(r2) = z
Zu = (u**2 - 1) / (u**2 + 1)**2
dz = sp.diff(Zu, u)
Dz = lambda f: sp.diff(f, u) / dz
su = (3 - u**2) / (1 + u**2)
Phi = sp.atan(u) + rho.subs(x, u)


def L2_extra(H):
    """L2(H Phi(u)) - Phi(u) L2(H), a rational function of u."""
    P1 = Dz(Phi)
    return sp.cancel(c2.subs(z, Zu) * (H * Dz(P1) + 2 * Dz(H) * P1)
                     + c1.subs(z, Zu) * H * P1)


R1 = L2_extra((9 + 6 * su - su**2) / (2 * su**5) * u)       # branch r1 = u
R2 = L2_extra((su**2 - 6 * su - 9) / (2 * (-su)**5) * u)    # branch r2 = u
w = sp.Symbol('w', positive=True)
even = lambda R: sp.cancel(R.subs(u, sp.sqrt(w)))
tot = (even(R1).subs(w, (3 - s) / (1 + s))
       + even(R2).subs(w, (3 + s) / (1 - s)))
print("Prop. 15 R(r1) + R(r2) = z :", sp.simplify(tot - zs) == 0)

# Propositions 9 and 17: expansions at z = 0 (z = v^2)
v = sp.Symbol('v', positive=True)
sz = sp.sqrt(1 - 8 * v**2)
r1 = sp.sqrt((3 - sz) / (1 + sz))
wz = (1 - sz) / (3 + sz)
H1 = (9 + 6 * sz - sz**2) / (2 * sz**5) * r1
E = (-sp.atan(sp.sqrt(wz)) / sp.sqrt(wz)
     + (7 + 15 * wz) / (7 + 18 * wz + 3 * wz**2))
F = (4 * H1 * (sp.atan((r1 - 1) / (r1 + 1)) + rho.subs(x, r1)
              - sp.Rational(3, 4))
     + 2 * (sz**2 + 6 * sz - 9) / sz**5 * E)
for name, f in (("Prop. 9  H1 =", H1), ("Prop. 17 F  =", F)):
    ser = sp.series(f, v, 0, 5).removeO().subs(v, sp.sqrt(z))
    print(name, sp.expand(ser))
