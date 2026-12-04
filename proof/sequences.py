"""Numerators p_n and denominators q_n of the continued fraction
a(n) = 7n^2 + 17n + 7, b(n) = 2n^2 (2n - 1)^2, and their normalised forms
Pi_n = 4^n p_n / (2n+1)!, Q_n = 4^n q_n / (2n+1)!."""
from fractions import Fraction
from math import factorial


def a(n):
    return 7 * n * n + 17 * n + 7


def b(n):
    return 2 * n * n * (2 * n - 1) ** 2


def pq(N):
    """Return the lists p[0..N] and q[0..N] (exact integers)."""
    p, q = [1, 7], [0, 1]            # indices -1 and 0
    for n in range(1, N + 1):
        p.append(a(n) * p[-1] + b(n) * p[-2])
        q.append(a(n) * q[-1] + b(n) * q[-2])
    return p[1:], q[1:]


def normalised(N):
    """Return Pi[0..N] and Q[0..N] as exact fractions."""
    p, q = pq(N)
    c = [Fraction(factorial(2 * n + 1), 4 ** n) for n in range(N + 1)]
    return [p[n] / c[n] for n in range(N + 1)], [q[n] / c[n] for n in range(N + 1)]
