"""Numerical checks (not part of the proof).
1. Branches: integrate L3 y = 0 from z = 0.05 along paths in
   Omega = C minus ((-inf, -1] and [1/8, +inf)) and compare with the closed
   forms H1 and F evaluated with principal branches.
2. Constants: Richardson extrapolation of Pi_n/(8^n n^(3/2)) and
   Q_n/(8^n n^(3/2)), computed from the recurrence only.
Needs numpy, scipy and mpmath."""
import mpmath as mp
from scipy.integrate import solve_ivp
from sequences import pq

mp.mp.dps = 60
N0 = 400
p, q = pq(N0)
fac = [mp.factorial(2 * n + 1) / mp.mpf(4) ** n for n in range(N0 + 1)]
Pi = [mp.mpf(p[n]) / fac[n] for n in range(N0 + 1)]
Q = [mp.mpf(q[n]) / fac[n] for n in range(N0 + 1)]


def start(c, z0):
    """y, y', y'' at z0 from the power series."""
    y0 = sum(c[n] * z0**n for n in range(N0))
    y1 = sum(n * c[n] * z0**(n - 1) for n in range(1, N0))
    y2 = sum(n * (n - 1) * c[n] * z0**(n - 2) for n in range(2, N0))
    return [complex(y0), complex(y1), complex(y2)]


def coeffs(z):
    """L3 = d3 D^3 + d2 D^2 + d1 D + d0 (theta^3 = z^3D^3 + 3z^2D^2 + zD)."""
    def conv(a3, a2, a1, a0):
        return (a3 * z**3, (3 * a3 + a2) * z**2, (a3 + a2 + a1) * z, a0)
    k0, k1, k2 = conv(2, -1, -1, 0), conv(14, 62, 62, 0), conv(16, 88, 160, 96)
    return [k0[i] - z * k1[i] - z * z * k2[i] for i in range(4)]


def rhs(tau, Y, za, zb):
    z = za + tau * (zb - za)
    d3, d2, d1, d0 = coeffs(z)
    y3 = -(d2 * Y[2] + d1 * Y[1] + d0 * Y[0]) / d3
    return [(zb - za) * Y[1], (zb - za) * Y[2], (zb - za) * y3]


def follow(Y, path):
    for za, zb in zip(path[:-1], path[1:]):
        sol = solve_ivp(rhs, (0, 1), Y, args=(za, zb), method='DOP853',
                        rtol=1e-12, atol=1e-14)
        Y = sol.y[:, -1]
    return Y[0]


def closed(z):
    z = mp.mpc(z)
    s = mp.sqrt(1 - 8 * z)
    r1 = mp.sqrt((3 - s) / (1 + s))
    w = (1 - s) / (3 + s)
    H1 = (9 + 6 * s - s**2) / (2 * s**5) * r1
    Phi = mp.atan(r1) + (7 * r1**3 + 15 * r1) / (7 * r1**4 + 18 * r1**2 + 3)
    E = (-mp.atan(mp.sqrt(w)) / mp.sqrt(w)
         + (7 + 15 * w) / (7 + 18 * w + 3 * w**2))
    F = 4 * H1 * (Phi - (3 + mp.pi) / 4) + 2 * (s**2 + 6 * s - 9) / s**5 * E
    return complex(H1), complex(F)


z0 = 0.05
YP, YQ = start(Pi, mp.mpf(z0)), start(Q, mp.mpf(z0))
paths = [[z0, 0.05 + 0.1j, -0.5 + 0.1j, -0.5],
         [z0, 0.05 + 0.1j, -0.95 + 0.1j, -0.95],
         [z0, 0.05 + 0.1j, -0.9 + 0.3j], [z0, 0.05 - 0.1j, -0.5 - 0.4j],
         [z0, 0.3j], [z0, 0.12 + 0.05j], [z0, 0.124],
         [z0, 0.05 + 0.3j, 0.5 + 0.5j],
         [z0, 0.05 - 0.3j, 0.6 - 0.7j], [z0, 0.03 + 0.05j, -0.03 + 0.05j, -0.03]]
worst = 0
for path in paths:
    cP, cQ = closed(path[-1])
    eP = abs(follow(YP, path) - cP) / abs(cP)
    eQ = abs(follow(YQ, path) - cQ) / abs(cQ)
    worst = max(worst, eP, eQ)
    print(f"z = {path[-1]!s:12}  rel. error H1 {eP:.1e}   F {eQ:.1e}")
print(f"worst relative error: {worst:.1e}")

mp.mp.dps = 300
N = 2000
p, q = pq(N)
fac = [mp.factorial(2 * n + 1) / mp.mpf(4) ** n for n in range(N + 1)]


def richardson(seq, m0, order):
    """Extrapolation in m = sqrt(n): expansion in powers of n^(-1/2)."""
    return sum(seq(m0 + k) * mp.mpf(m0 + k) ** order * (-1) ** (k + order)
               / (mp.factorial(k) * mp.factorial(order - k))
               for k in range(order + 1))


def scaled(c):
    def f(m):
        n = m * m
        return mp.mpf(c[n]) / fac[n] / (mp.mpf(8) ** n * mp.mpf(n) ** 1.5)
    return f


cP, cQ = richardson(scaled(p), 20, 20), richardson(scaled(q), 20, 20)
k = 6 * mp.sqrt(3) / mp.sqrt(mp.pi)
print("constant for p:", mp.nstr(cP, 25), "  6 sqrt(3)/sqrt(pi):", mp.nstr(k, 25))
print("constant for q:", mp.nstr(cQ, 25), "  (pi-3) 6 sqrt(3)/sqrt(pi):",
      mp.nstr((mp.pi - 3) * k, 25))
print("ratio - (pi - 3):", mp.nstr(cQ / cP - (mp.pi - 3), 5))
