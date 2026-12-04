"""Independent check of L3 F = 0, without the factorisation of Lemma 4 and
without variation of constants. L3 comes directly from the recurrence of the
continued fraction. Each part of F is handled in its own rational variable:
t = r1 for H1 Phi(r1), tau = r2 for H2 Phi(r2), with z = (u^2-1)/(u^2+1)^2."""
import sympy as sp

u, s, w = sp.symbols('u s w', positive=True)
Zu = (u**2 - 1) / (u**2 + 1)**2
dz = sp.diff(Zu, u)


def theta(f):
    return sp.together(Zu * sp.diff(f, u) / dz)


def L3(f):
    t1 = theta(f)
    t2 = theta(t1)
    t3 = theta(t2)
    P0 = 2 * t3 - t2 - t1                          # th(th-1)(2th+1)
    P1 = 14 * t3 + 62 * t2 + 62 * t1               # 2th(7th^2+31th+31)
    P2 = 16 * t3 + 88 * t2 + 160 * t1 + 96 * f     # 8(th+2)^2(2th+3)
    return sp.together(P0 - Zu * P1 - Zu**2 * P2)


su = (3 - u**2) / (1 + u**2)                       # s on the branch r1 = u
H1 = (9 + 6 * su - su**2) / (2 * su**5) * u
H2 = ((-su)**2 + 6 * (-su) - 9) / (2 * (-su)**5) * u   # branch r2 = u, s = -su
Phi = sp.atan(u) + (7 * u**3 + 15 * u) / (7 * u**4 + 18 * u**2 + 3)
print("L3 H1 = 0 :", sp.simplify(L3(H1)) == 0)
print("L3 H2 = 0 :", sp.simplify(L3(H2)) == 0)
S1 = sp.cancel(sp.expand(L3(H1 * Phi) - Phi * L3(H1)))
S2 = sp.cancel(sp.expand(L3(H2 * Phi) - Phi * L3(H2)))
even = lambda R: sp.cancel(R.subs(u, sp.sqrt(w)))
tot = (even(S1).subs(w, (3 - s) / (1 + s)) + even(S2).subs(w, (3 + s) / (1 - s)))
print("L3 F = 4 (S(r1) + S'(r2)) = 0 :", sp.simplify(tot) == 0)
