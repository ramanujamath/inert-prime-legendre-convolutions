"""
check_fluctuations.py -- Section 8: the cuspidal obstructions G_{d,ell} = Theta_d(t)Theta_d(ell t) - E_{d,ell}.

Without using any external database:
  * dimensions of S_2(Gamma0(N)) (genus of X_0(N)) for N = 21, 38, 57, 86;
  * (7,3) and (19,2): G/kappa (kappa = 1/2, 4/5) has the printed q-expansion, is multiplicative and
    satisfies the Hecke recurrences, i.e. it is a normalized Hecke eigenform;
  * (19,3): the decomposition G = 16/15 f_b + 1/3 f_c is reconstructed from T(2); f_b, f_c have the printed
    expansions and are normalized eigenforms;
  * (43,2): the decomposition into a Galois-conjugate pair over Q(sqrt 5) is reconstructed from T(3);
    G = 4/11 Tr(gamma f) with gamma = (7 + 6 beta)/5, beta = (1+sqrt5)/2; the printed expansion of
    g = Tr(gamma f); Tr(gamma) = 4, N(gamma) = 11/5, Tr(gamma^2) = 58/5;
  * the coefficient formulas (8.2)/(8.6) for C_{d,ell}(p) and C_{d,ell}(p^r) via the Hecke recurrence;
  * variances 1/64, 1/25, 281/3600, 58/605 (exact arithmetic);
  * diagnostic: empirical prime mean/variance/sign balance up to 10^6, and the Catalan moments.
"""
from fractions import Fraction
from math import sqrt, isqrt
import numpy as np
import ilib as I

R = I.Report("prime fluctuations (Section 8)")
for Nl, g in [(21, 1), (38, 4), (57, 5), (86, 10)]:
    R.check(I.genus_X0(Nl) == g, f"dim S_2(Gamma0({Nl})) = genus X_0({Nl}) = {g}")
NN = 1_000_000


def G_series(d, l, N):
    a = (d + 1) // 4
    h = I.hd(N, d); h[0] = 0
    Th = 2 * h; Th[0] = 1                       # Theta_d = 1 + 2 sum h_d(n) q^n (class number one, d > 3)
    Phi = I.mul(Th, I.shift(Th, l, N), N)
    M = (l - 1) * (d + 1)
    A = I.eis_A(N, d, l)
    MG = M * Phi - 24 * A; MG[0] = 0
    C = I.mul(h, I.shift(h, l, N), N)          # C_{d,ell}(n) = sum h(j) h(n - ell j)
    return MG, M, h, C


def is_eigen(f, N, level, nmax=2000):
    """normalized (f[1]=1) and multiplicative with Hecke recurrences at good primes (weight 2)."""
    if f[1] != 1:
        return False
    for m in range(2, nmax):
        for n in range(2, nmax // m + 1):
            from math import gcd
            if gcd(m, n) == 1 and f[m * n] != f[m] * f[n]:
                return False
    for p in I.primes_upto(int(sqrt(nmax)) + 1):
        p = int(p)
        if level % p:
            pk = p * p
            while pk * p <= nmax:
                if f[pk * p] != f[p] * f[pk] - p * f[pk // p]:
                    return False
                pk *= p
        else:
            if f[p * p] != f[p] ** 2:
                return False
    return True


# ---------------- (7,3) and (19,2)
for (d, l, kappa, printed) in [(7, 3, Fraction(1, 2), [1, -1, 1, -1, -2]), (19, 2, Fraction(4, 5), [1, 1, -1, 1, -4, -1, 3, 1, -2, -4])]:
    MG, M, h, C = G_series(d, l, NN)
    f = [Fraction(int(x), M) / kappa for x in MG[:3001]]
    R.check(all(x.denominator == 1 for x in f) and [int(x) for x in f[1:len(printed) + 1]] == printed,
            f"({d},{l}): G/kappa (kappa = {kappa}) is integral with expansion {printed[:6]}... as printed")
    fi = [int(x) for x in f]
    R.check(is_eigen(fi, 3000, d * l), f"({d},{l}): G/kappa is a normalized Hecke eigenform (multiplicative, Hecke recurrences) through q^3000")
    # coefficient formula (8.2) at all good primes and prime powers p^r with p^r <= NN
    ok = True
    fl = [Fraction(int(x), M) / kappa for x in MG]
    for p in I.primes_upto(NN):
        p = int(p)
        if (d * l) % p == 0:
            continue
        lhs = Fraction(int(C[p]))
        rhs = Fraction(6 * (p + 1), M) - Fraction(1 + I.legendre(p, d), 2) + kappa / 4 * fl[p]
        ok &= lhs == rhs
    R.check(ok, f"({d},{l}): C(p) = 6(p+1)/M - (1 + (p/d))/2 + (kappa/4) a_f(p) for all good p <= {NN}")
    # empirical statistics (diagnostic)
    X = np.array([float(kappa) / 4 * float(fl[int(p)]) / sqrt(p) for p in I.primes_upto(NN) if (d * l) % int(p)])
    R.info(f"({d},{l}): primes <= 10^6: mean {X.mean():+.4f}, variance {X.var():.5f} (limit {float(kappa ** 2 / 16):.5f}), "
           f"positive share {(X > 0).mean():.3f}, max |X| {np.abs(X).max():.4f} <= {float(abs(kappa)) / 2}")
    R.check(np.abs(X).max() <= float(abs(kappa)) / 2 + 1e-12, f"({d},{l}): |X(p)| <= |kappa|/2 (Deligne bound) for all good p <= 10^6")
    R.check(kappa ** 2 / 16 == {(7, 3): Fraction(1, 64), (19, 2): Fraction(1, 25)}[(d, l)], f"({d},{l}): variance kappa^2/16 = {kappa ** 2 / 16}")

# ---------------- (19,3): two rational eigenforms
d, l = 19, 3
MG, M, h, C = G_series(d, l, 20000)
G = [Fraction(int(x), M) for x in MG]
T2G = [G[2 * n] + (2 * G[n // 2] if n % 2 == 0 else 0) for n in range(len(G) // 2)]
# eigenvalues -2 (f_b) and 1 (f_c): f_b part = (T2 G - G)/(-3), f_c part = (T2 G + 2G)/3
Pb = [(T2G[n] - G[n]) / (-3) for n in range(len(T2G))]
Pc = [(T2G[n] + 2 * G[n]) / 3 for n in range(len(T2G))]
kb, kc = Pb[1], Pc[1]
fb = [x / kb for x in Pb]; fc = [x / kc for x in Pc]
R.check((kb, kc) == (Fraction(16, 15), Fraction(1, 3)), f"(19,3): G = {kb} f_b + {kc} f_c (T(2)-eigenvalues -2 and 1)")
R.check([int(x) for x in fb[1:14]] == [1, -2, 1, 2, 1, -2, 3, 0, 1, -2, -3, 2, -6] and
        [int(x) for x in fc[1:14]] == [1, 1, 1, -1, -2, 1, 0, -3, 1, -2, 0, -1, 6], "(19,3): f_b and f_c have the printed expansions through q^13")
R.check(all(x.denominator == 1 for x in fb[:5000] + fc[:5000]) and is_eigen([int(x) for x in fb], 5000, 57) and is_eigen([int(x) for x in fc], 5000, 57),
        "(19,3): f_b and f_c are integral normalized Hecke eigenforms through q^5000")
R.check([int(5 * x) for x in G[1:14]] == [7, -9, 7, 9, 2, -9, 16, -5, 7, -14, -16, 9, -22], "(19,3): printed expansion of Theta19(t)Theta19(3t) - E_19,3")
R.check((kb ** 2 + kc ** 2) / 16 == Fraction(281, 3600), "(19,3): variance (kappa_b^2 + kappa_c^2)/16 = 281/3600")

# ---------------- (43,2): a Galois-conjugate pair over Q(sqrt5)
class Q5:
    """a + b*beta with beta^2 = beta + 1, a, b in Q"""
    def __init__(s, a, b=0):
        s.a, s.b = Fraction(a), Fraction(b)
    def __add__(s, o): o = o if isinstance(o, Q5) else Q5(o); return Q5(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, Q5) else Q5(o); return Q5(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return Q5(o) - s
    def __mul__(s, o):
        o = o if isinstance(o, Q5) else Q5(o)
        return Q5(s.a * o.a + s.b * o.b, s.a * o.b + s.b * o.a + s.b * o.b)
    __rmul__ = __mul__
    def conj(s): return Q5(s.a + s.b, -s.b)          # beta -> 1 - beta
    def norm(s): return (s * s.conj()).a
    def tr(s): return (s + s.conj()).a
    def inv(s):
        n = s.norm(); c = s.conj(); return Q5(c.a / n, c.b / n)
    def __truediv__(s, o): o = o if isinstance(o, Q5) else Q5(o); return s * o.inv()
    def __eq__(s, o): o = o if isinstance(o, Q5) else Q5(o); return s.a == o.a and s.b == o.b
    def __repr__(s): return f"{s.a}+{s.b}b"
d, l = 43, 2
MG, M, h, C = G_series(d, l, 9000)
G = [Fraction(int(x), M) for x in MG]
T3G = [G[3 * n] + (3 * G[n // 3] if n % 3 == 0 else 0) for n in range(len(G) // 3)]
T9G = [T3G[3 * n] + (3 * T3G[n // 3] if n % 3 == 0 else 0) for n in range(len(T3G) // 3)]
# minimal polynomial of T3 on span(G, T3 G): T9G = s T3G - p G
i, j = next((i, j) for i in range(1, 30) for j in range(i + 1, 30) if T3G[i] * G[j] - T3G[j] * G[i] != 0)
det = T3G[i] * G[j] - T3G[j] * G[i]
x = (T9G[i] * G[j] - T9G[j] * G[i]) / det
y = (T3G[i] * T9G[j] - T3G[j] * T9G[i]) / det
R.check(all(T9G[n] == x * T3G[n] + y * G[n] for n in range(len(T9G))), f"(43,2): T(3) satisfies X^2 - ({x})X - ({y}) on span(G, T3 G)")
# roots of X^2 - x X - y in Q(sqrt5): discriminant x^2 + 4y
disc = x * x + 4 * y
R.check(disc > 0 and Fraction(isqrt(disc.numerator // 5) ** 2 * 5, 1) == disc.numerator and disc.denominator == 1 and disc.numerator % 5 == 0,
        f"(43,2): the T(3) eigenvalues generate Q(sqrt 5) (discriminant {disc})")
s5 = isqrt(disc.numerator // 5)       # sqrt(disc) = s5 * sqrt5, sqrt5 = 2 beta - 1
lam = Q5(x / 2 - Fraction(s5, 2), s5)  # (x + s5 sqrt5)/2 = x/2 + s5(2beta - 1)/2
lamc = lam.conj()
Pf = [(Q5(T3G[n]) - lamc * Q5(G[n])) / (lam - lamc) for n in range(len(T3G))]   # = kappa f
kap = Pf[1]
f = [p / kap for p in Pf]
gamma = Q5(Fraction(7, 5), Fraction(6, 5))
eta = Q5(Fraction(4, 11)) * gamma
R.check(kap == eta or kap.conj() == eta, f"(43,2): G = Tr(eta f) with eta = (4/11) gamma, gamma = (7+6 beta)/5")
if kap.conj() == eta:
    f = [c.conj() for c in f]
gser = [(gamma * c).tr() for c in f]
printed = [4, 4, 5, 4, -9, 5, -12, 4, -3, -9, 4, 5, 12, -12, -14, 4, -5, -3, 25, -9, -26, 4]
R.check([int(v) for v in gser[1:23]] == printed, "(43,2): g = Tr(gamma f) has the printed expansion through q^22 (Sturm bound 22)")
R.check(all(G[n] == Fraction(4, 11) * gser[n] for n in range(1, len(gser))), f"(43,2): G = (4/11) g through q^{len(gser) - 1}")
ok = all(c.a.denominator == 1 and c.b.denominator == 1 for c in f[:2000])
fm = f
from math import gcd
for m in range(2, 300):
    for n in range(2, 300 // m + 1):
        if gcd(m, n) == 1:
            ok &= fm[m * n] == fm[m] * fm[n]
R.check(ok and f[1] == Q5(1), "(43,2): f has coefficients in Z[beta] and is multiplicative (normalized eigenform)")
R.check(gamma.tr() == 4 and gamma.norm() == Fraction(11, 5) and (gamma * gamma).tr() == Fraction(58, 5)
        and Fraction(1, 16) * Fraction(16, 121) * Fraction(58, 5) == Fraction(58, 605), "(43,2): Tr gamma = 4, N gamma = 11/5, Tr gamma^2 = 58/5, variance 58/605")
R.check(I.gamma0_index(86) == 132 and 2 * 132 // 12 == 22 and I.gamma0_index(57) * 2 // 12 == 13 and I.gamma0_index(38) * 2 // 12 == 10 and I.gamma0_index(21) * 2 // 12 == 5,
        "Sturm bounds 5, 10, 13, 22 at levels 21, 38, 57, 86")
# Catalan moments of the semicircle (one-form case): E[(kappa/2 cos t)^{2m}] = C_m (kappa/4)^{2m}
from math import comb
import math
ok = True
for m in range(1, 6):
    # (1/pi) int_0^pi cos^{2k} = binom(2k,k)/4^k, so (2/pi) int cos^{2m} sin^2 = C_m / 4^m
    val = 2 * (Fraction(comb(2 * m, m), 4 ** m) - Fraction(comb(2 * m + 2, m + 1), 4 ** (m + 1)))   # (2/pi) int cos^2m - cos^2m+2
    ok &= val == Fraction(comb(2 * m, m), (m + 1) * 4 ** m)
R.check(ok, "semicircle moments: E[cos^{2m}] = C_m / 4^m, hence E[X^{2m}] = C_m (kappa/4)^{2m}")
import sys
sys.exit(0 if R.done() else 1)
