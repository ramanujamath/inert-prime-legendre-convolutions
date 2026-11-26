"""
check_level11.py -- Sections 1-6: the level-11 convolution.

  * r_Q(n) = 2 h(n) for Q = x^2 + xy + 3y^2 (direct enumeration);
  * the theta identity Theta(t)Theta(2t) = (-E2 + 2E2(2t) - 11E2(11t) + 22E2(22t))/12 (exact, far beyond
    the Sturm bound 6) and its first coefficients;
  * Theorem 1.1 (all-integer identity) for all n <= N, with C(n) by FFT and, for n <= 3000, by brute force;
    the prime formula (1.1);
  * Lambert-series form; multiplicativity of D and H; H(n) = h(n / 2^{v_2(n)});
  * Theorem 1.2 (hidden multiplicativity) for all coprime m, n with mn <= N2; the zero set;
  * the prime-factorization formula and its corollaries;
  * Theorem 1.3 (inert-prime invariance) for many characters, including complex ones;
  * Section 6: Delta = H/2 = r_Q(odd part)/4; the Bernays constant; Euler-factor identities for the
    moment Dirichlet series; numerical sanity of the asymptotics (diagnostic only).
"""
from fractions import Fraction
from math import gcd, log, sqrt, pi, isqrt
import cmath
import numpy as np
import ilib as I

R = I.Report("level-11 convolution (Sections 1-6)")
N = 400_000
chi = lambda n: I.legendre(n, 11)
h = I.hd(N, 11)
sig = I.sigma_sieve(N)
rQ = I.binary_theta(N, 1, 1, 3)
R.check(rQ[0] == 1 and np.array_equal(rQ[1:], 2 * h[1:]), f"r_Q(n) = 2h(n) for 1 <= n <= {N} (Q = x^2+xy+3y^2)")
Theta = rQ
lhs = I.mul(Theta, I.shift(Theta, 2, N), N)
E = np.zeros(N + 1, dtype=np.int64)
D = sig - 2 * I.shift(sig, 2, N) + 11 * I.shift(sig, 11, N) - 22 * I.shift(sig, 22, N)
D[0] = 0
rhs = 2 * D; rhs[0] = 1
R.check(np.array_equal(lhs, rhs), f"Theorem 4.1: Theta(t)Theta(2t) = (-E2 + 2E2(2t) - 11E2(11t) + 22E2(22t))/12 through q^{N} (Sturm bound 6)")
R.check(list(lhs[:7]) == [1, 2, 2, 8, 2, 12, 8], "first coefficients 1, 2, 2, 8, 2, 12, 8")
R.check(I.gamma0_index(22) == 36, "[SL2(Z):Gamma0(22)] = 36, Sturm bound 6")
# C(n)
hh = h.copy(); hh[0] = 0
C = I.mul(hh, I.shift(hh, 2, N), N)    # sum_{a + 2b = n, a,b >= 1} h(a) h(b)
def Cbrute(n, ell=2, hv=h):
    return sum(int(hv[j]) * int(hv[n - ell * j]) for j in range(1, (n - 1) // ell + 1))
R.check(all(Cbrute(n) == C[n] for n in range(1, 3001)), "C(n) by FFT agrees with the defining sum for n <= 3000")
H = h + I.shift(h, 2, N); H[0] = 0
R.check(np.array_equal((2 * C)[1:], (D - H)[1:]), f"Theorem 1.1: 2C(n) = D(n) - h(n) - h(n/2) for all n <= {N}")
ps = I.primes_upto(N)
R.check(all(2 * C[p] == p - chi(p) for p in ps if p not in (2, 11)), "(1.1): C(p) = (p - (p/11))/2 for all primes p <= N, p != 2, 11")
# Lambert form is the q-series identity just checked; multiplicativity
def mult_ok(f, M):
    for m in range(2, M):
        for n in range(2, M // m + 1):
            if gcd(m, n) == 1 and m * n <= M and f[m * n] != f[m] * f[n]:
                return False
    return True
M2 = 6000
R.check(mult_ok(D, M2) and mult_ok(H, M2), f"D and H are multiplicative (all coprime m, n with mn <= {M2})")
v2odd = np.array([n >> ((n & -n).bit_length() - 1) if n else 0 for n in range(N + 1)])
R.check(np.array_equal(H[1:], h[v2odd[1:]]), "H(n) = h(n / 2^{v_2(n)})")
ok = all(C[m * n] == H[m] * C[n] + H[n] * C[m] + 2 * C[m] * C[n]
         for m in range(1, M2) for n in range(1, M2 // m + 1) if gcd(m, n) == 1 and m * n <= M2)
R.check(ok, f"Theorem 1.2 (6): C(mn) = H(m)C(n) + H(n)C(m) + 2C(m)C(n) for coprime mn <= {M2}")
zeros = [n for n in range(1, N + 1) if C[n] == 0]
R.check(zeros == [2 ** r for r in range(0, 19) if 2 ** r <= N], f"Theorem 1.2 (7): C(n) = 0 exactly for n = 2^r (n <= {N})")
R.check(all(C[(2 ** r) * n] == C[n] for n in range(1, N // 2 + 1) for r in (1,) ) and
        all(C[(2 ** r) * n] == C[n] for n in range(1, 3000) for r in range(2, 7) if (2 ** r) * n <= N),
        "(3.2): C(2^r n) = C(n)")
# factorization formula
def Cformula(n):
    a = 0
    while n % 2 == 0:
        n //= 2; a += 1
    b = 0
    while n % 11 == 0:
        n //= 11; b += 1
    f11 = 1 + 2 * sum(11 ** j for j in range(1, b + 1))
    prodD, prodH = 1, 1
    for p in set(I.prime_factors(n)):
        e = 0
        while n % p == 0:
            n //= p; e += 1
        prodD *= (p ** (e + 1) - 1) // (p - 1)
        c = chi(p)
        prodH *= (e + 1) if c == 1 else (1 if e % 2 == 0 else 0)
    return Fraction(f11 * prodD - prodH, 2)
R.check(all(Cformula(n) == C[n] for n in range(1, 20001)), "Theorem 5.2: prime-factorization formula for n <= 20000")
R.check(all(C[11 ** r] == sum(11 ** j for j in range(1, r + 1)) for r in range(0, 6) if 11 ** r <= N), "C(11^r) = 11 + ... + 11^r")
sqf = [n for n in range(1, 20001) if n % 2 and n % 11 and all(n % (p * p) for p in range(3, isqrt(n) + 1))]
ok = all(2 * C[n] == np.prod([p + 1 for p in set(I.prime_factors(n))]) - np.prod([1 + chi(p) for p in set(I.prime_factors(n))]) for n in sqf)
ok2 = all(2 * C[n] == sig[n] for n in sqf if any(chi(p) == -1 for p in I.prime_factors(n)))
R.check(ok and ok2, "Corollary 5.4 (squarefree arguments) for n <= 20000")

# ---------------------------------------------------------- Theorem 1.3 for general characters
def char_table(q):
    """all Dirichlet characters mod q (complex values), via a generator of (Z/qZ)^* for q prime or q = 4, 8 handled separately"""
    out = []
    if q in (4,):
        out.append(lambda n: [0, 1, 0, -1][n % 4])
        return out
    if q == 8:
        for s1 in (1, -1):
            for s2 in (1, -1):
                val = {1: 1, 3: s1, 5: s2, 7: s1 * s2}
                out.append(lambda n, val=val: val.get(n % 8, 0))
        return out
    g = next(x for x in range(2, q) if all(pow(x, (q - 1) // r, q) != 1 for r in set(I.prime_factors(q - 1))))
    logs = {pow(g, k, q): k for k in range(q - 1)}
    for j in range(q - 1):
        out.append(lambda n, j=j: 0 if n % q == 0 else cmath.exp(2j * cmath.pi * j * logs[n % q] / (q - 1)))
    return out
tested = 0; ok = True
NN = 1500
for q in (3, 4, 5, 7, 8, 11, 13):
    for ch in char_table(q):
        for ell in I.primes_upto(40):
            ell = int(ell)
            if q % ell == 0 or abs(ch(ell) + 1) > 1e-9:
                continue
            hv = [0] * (NN + 1)
            for r in range(1, NN + 1):
                c = ch(r)
                if c != 0:
                    for m in range(r, NN + 1, r):
                        hv[m] += c
            Cv = lambda n: sum(hv[j] * hv[n - ell * j] for j in range(1, (n - 1) // ell + 1))
            for n in range(1, NN // ell + 1, 7):
                if abs(Cv(ell * n) - Cv(n)) > 1e-6:
                    ok = False
            tested += 1
R.check(ok and tested > 20, f"Theorem 1.3: C_(chi,ell)(ell n) = C_(chi,ell)(n) for {tested} (character, inert prime) pairs, incl. complex characters")

# ---------------------------------------------------------- Section 6
Delta2 = H  # 2 Delta
odd = v2odd
R.check(np.array_equal(2 * H[1:], rQ[odd[1:]]), "Delta(n) = H(n)/2 = r_Q(odd part)/4")
# Bernays constant
P = 1.0
for p in I.primes_upto(10_000_000):
    if chi(int(p)) == -1:
        P *= 1.0 / (1.0 - 1.0 / (float(p) ** 2))
B11 = sqrt(sqrt(11) / 10 * P)
R.check(abs(B11 - 0.677388018) < 2e-9, f"B_11 = (sqrt(11)/10 prod_inert (1-p^-2)^-1)^(1/2) = {B11:.9f}")
R.check(Fraction(1 - Fraction(1, 4), 1 - Fraction(1, 2)) == Fraction(3, 2) and (1 - Fraction(1, 4)) * (1 - Fraction(1, 11)) == Fraction(15, 22),
        "constants 3/2 and 15/22")
# Euler factors of the moment series: check local identities as power series in X
def series(fn, L=40):
    return [Fraction(fn(r)) for r in range(L)]
def mulS(a, b):
    out = [Fraction(0)] * len(a)
    for i, x in enumerate(a):
        for j in range(len(a) - i):
            out[i + j] += x * b[j]
    return out
def geo(c, k, L=40):   # (1 - c X^k)^{-1}
    return [Fraction(c) ** (r // k) if r % k == 0 else Fraction(0) for r in range(L)]
def powS(a, e):
    out = [Fraction(1)] + [Fraction(0)] * (len(a) - 1)
    for _ in range(e):
        out = mulS(out, a)
    return out
def inv1m(c, k, L=40):  # (1 - c X^k)
    out = [Fraction(0)] * L; out[0] = Fraction(1); out[k] = Fraction(-c); return out
ok = True
for k in range(1, 6):
    A = 2 ** (k - 1)
    Gs = mulS(series(lambda r: (r + 1) ** k), powS(inv1m(1, 1), 2 * A))            # split: S_k(X)(1-X)^{2A}
    Gi = mulS([Fraction(1 - r % 2) for r in range(40)], powS(inv1m(1, 2), A))     # inert: (1-X^2)^{A-1}
    ok &= Gs[1] == 0 and Gi[1] == 0 and Gi == powS(inv1m(1, 2), A - 1)
R.check(ok, "Theorem 6.3: for k = 1..5 the split and inert local factors of G_k have no X^1 term (abs. convergence for Re s > 1/2)")
# Proposition 6.2: local factors of sum H(n)^2 n^-s against zeta(s)^2 L(s,chi)^2 (1+2^-s) / (zeta(2s)(1+11^-s))
one = [Fraction(1)] + [Fraction(0)] * 39
def rhs62(kind):
    z2 = powS(geo(1, 1), 2)                     # zeta(s)^2 local factor
    zinv2s = inv1m(1, 2)                         # 1/zeta(2s) local factor
    if kind == "split":
        Lf = powS(geo(1, 1), 2)
        return mulS(mulS(z2, Lf), zinv2s)
    if kind == "inert":
        Lf = powS(geo(-1, 1), 2)
        return mulS(mulS(z2, Lf), zinv2s)
    if kind == "2":                              # inert prime 2, times (1 + X)
        Lf = powS(geo(-1, 1), 2)
        return mulS(mulS(mulS(z2, Lf), zinv2s), [Fraction(1), Fraction(1)] + [Fraction(0)] * 38)
    if kind == "11":                             # chi(11) = 0, divided by (1 + X)
        return mulS(mulS(z2, zinv2s), geo(-1, 1))
lhs62 = {"split": series(lambda r: (r + 1) ** 2), "inert": [Fraction(1 - r % 2) for r in range(40)],
         "2": [Fraction(1)] * 40, "11": [Fraction(1)] * 40}
R.check(all(lhs62[kd] == rhs62(kd) for kd in lhs62), "Prop 6.2: Euler factors of sum H(n)^2 n^-s agree at split, inert, 2 and 11")
R.check(Fraction(3, 2) / Fraction(12, 11) * Fraction(1, 11) * 6 == Fraction(3, 4),
        "Prop 6.2: L(1,chi)^2 (3/2) / (zeta(2) (12/11)) = 3/4 with L(1,chi) = pi/sqrt(11)")
# numerical sanity of the asymptotics (diagnostic, not proofs)
x = N
cnt = int((H[1:] > 0).sum())
R.info(f"N_Delta(x)/(1.5 B11 x/sqrt(log x)) at x = {x}: {cnt / (1.5 * B11 * x / sqrt(log(x))):.4f} (tends to 1 slowly)")
R.info(f"sum Delta(n) / (3 pi x /(4 sqrt 11)) at x = {x}: {H[1:].sum() / 2 / (3 * pi * x / (4 * sqrt(11))):.4f}")
R.info(f"sum Delta(n)^2 / (3/16 x log x) at x = {x}: {(H[1:].astype(float) ** 2).sum() / 4 / (3 / 16 * x * log(x)):.4f} (second-order terms are O(x))")
import sys
sys.exit(0 if R.done() else 1)
