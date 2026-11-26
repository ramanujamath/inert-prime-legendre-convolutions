"""
ilib.py -- shared routines for the verification of
"Inert-prime convolutions of quadratic characters and the exceptional level-11 identity".
Everything is computed from scratch: divisor sums by sieves, character sums h_chi, theta series of
binary forms by direct enumeration, Eisenstein series, exact products by FFT (with an exactness check).
"""
from fractions import Fraction
from math import isqrt, gcd
import numpy as np


def legendre(a, p):
    a, p = int(a), int(p)
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def primes_upto(N):
    s = np.ones(N + 1, dtype=bool); s[:2] = False
    for i in range(2, isqrt(N) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def sigma_sieve(N):
    s = np.zeros(N + 1, dtype=np.int64)
    for d in range(1, N + 1):
        s[d::d] += d
    return s


def hchi_sieve(N, chi):
    """h_chi(n) = sum_{r | n} chi(r) for 1 <= n <= N, chi given as a function on integers (int values)."""
    h = np.zeros(N + 1, dtype=np.int64)
    for r in range(1, N + 1):
        c = chi(r)
        if c:
            h[r::r] += c
    return h


def hd(N, d):
    tab = [legendre(r, d) for r in range(d)]
    return hchi_sieve(N, lambda r: tab[r % d])


def shift(a, s, N):
    """series a(q^s) truncated to degree N"""
    out = np.zeros(N + 1, dtype=a.dtype)
    out[0::s] = a[: N // s + 1]
    return out


def mul(a, b, N):
    """exact product of two integer series (FFT, verified integral)."""
    a = np.asarray(a[: N + 1], dtype=np.float64); b = np.asarray(b[: N + 1], dtype=np.float64)
    size = 1 << (2 * N + 1).bit_length()
    c = np.fft.irfft(np.fft.rfft(a, size) * np.fft.rfft(b, size), size)[: N + 1]
    r = np.rint(c)
    assert np.max(np.abs(c - r)) < 0.05, "FFT product not exact"
    assert np.max(np.abs(r)) < 2 ** 52
    return r.astype(np.int64)


def binary_theta(N, a, b, c):
    """r(n) = #{(x,y) in Z^2 : a x^2 + b x y + c y^2 = n}, n <= N, for a positive definite form."""
    r = np.zeros(N + 1, dtype=np.int64)
    D = 4 * a * c - b * b
    ymax = isqrt(4 * a * N // D) + 1
    for y in range(-ymax, ymax + 1):
        # a x^2 + b y x + c y^2 <= N
        disc = b * b * y * y - 4 * a * (c * y * y - N)
        if disc < 0:
            continue
        s = isqrt(disc)
        x0 = (-b * y - s) // (2 * a) - 1
        x1 = (-b * y + s) // (2 * a) + 1
        xs = np.arange(x0, x1 + 1)
        v = a * xs * xs + b * y * xs + c * y * y
        v = v[(v >= 0) & (v <= N)]
        np.add.at(r, v, 1)
    return r


def eis_A(N, d, ell):
    """A_{d,ell}(n) = sigma(n) - ell sigma(n/ell) + d sigma(n/d) - d ell sigma(n/(d ell))."""
    s = sigma_sieve(N)
    A = s.copy()
    A -= ell * shift(s, ell, N)
    A += d * shift(s, d, N)
    A -= d * ell * shift(s, d * ell, N)
    A[0] = 0
    return A


def gamma0_index(N):
    idx, n, p = N, N, 2
    ps = []
    while p * p <= n:
        if n % p == 0:
            ps.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        ps.append(n)
    for p in ps:
        idx = idx * (p + 1) // p
    return idx


def genus_X0(N):
    """genus of X_0(N) (standard formula)."""
    mu = gamma0_index(N)
    def nu2():
        if N % 4 == 0:
            return 0
        out = 1
        for p in set(prime_factors(N)):
            out *= 1 + legendre(-1, p) if p != 2 else 1
        return out
    def nu3():
        if N % 9 == 0:
            return 0
        out = 1
        for p in set(prime_factors(N)):
            out *= 0 if p == 2 else (1 + (legendre(-3, p) if p != 3 else 0))
        return out
    from math import gcd as g
    cusps = sum(phi(g(dd, N // dd)) for dd in divisors(N))
    return 1 + Fraction(mu, 12) - Fraction(nu2(), 4) - Fraction(nu3(), 3) - Fraction(cusps, 2)


def prime_factors(n):
    out, p = [], 2
    while p * p <= n:
        while n % p == 0:
            out.append(p); n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def phi(n):
    out = n
    for p in set(prime_factors(n)):
        out = out // p * (p - 1)
    return out


def hilbert(a, b, p):
    """Hilbert symbol (a,b)_p for nonzero integers a, b; p = 0 means the real place."""
    if p == 0:
        return -1 if (a < 0 and b < 0) else 1
    def split(x):
        v = 0
        while x % p == 0:
            x //= p; v += 1
        return v, x
    al, u = split(a); be, v = split(b)
    if p != 2:
        e = (p - 1) // 2
        s = (-1) ** (al * be * e)
        return s * legendre(u, p) ** be * legendre(v, p) ** al
    eps = lambda x: ((x - 1) // 2) % 2
    om = lambda x: ((x * x - 1) // 8) % 2
    return (-1) ** ((eps(u) * eps(v) + al * om(v) + be * om(u)) % 2)


class Report:
    def __init__(self, name):
        self.name, self.ok, self.fail = name, 0, 0
        print(f"== {name} ==")

    def check(self, cond, msg):
        if cond:
            self.ok += 1; print(f"  [ok]   {msg}")
        else:
            self.fail += 1; print(f"  [FAIL] {msg}")

    def info(self, msg):
        print(f"  [info] {msg}")

    def done(self):
        print(f"-- {self.name}: {self.ok} passed, {self.fail} failed")
        return self.fail == 0
