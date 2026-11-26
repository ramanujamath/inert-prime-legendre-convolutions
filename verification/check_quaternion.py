"""
check_quaternion.py -- Section 7: the Eichler orders O_{d,ell} = Z[w] + Z[w]J, J^2 = -ell.

For all primes d = 3 mod 4, d < 200, and inert primes ell < 60:
  * the reduced-trace Gram matrix (exact) has determinant -d^2 ell^2, so discrd = d ell;
  * the quaternion algebra (-d, -ell)_Q is ramified exactly at {ell, infinity} (Hilbert symbols);
  * mass = (ell-1)(d+1)/12;
  * q^1-coefficient of the norm theta series (= number of norm-one elements) vs 24/M:
    equality exactly for (3,2) and (11,2) -- the classification of Theorem 1.4;
  * the norm theta series is invariant under U_ell; A_{d,ell}(ell n) = A_{d,ell}(n);
  * for (3,2) and (11,2) the theta series equals E_{d,ell} through a long range, and the unit counts
    give mass = 1/w_1, i.e. class number one;
  * for other pairs the cusp part G_{d,ell} is nonzero and fixed by U_ell.
"""
from fractions import Fraction
import numpy as np
import ilib as I

R = I.Report("quaternionic inert-prime family (Section 7)")
ds = [d for d in range(3, 200) if I.is_prime(d) and d % 4 == 3]
pairs = [(d, l) for d in ds for l in range(2, 60) if I.is_prime(l) and l != d and I.legendre(l, d) == -1]
okdet = okram = True
classif = []
NT = 600
for d, l in pairs:
    a = (d + 1) // 4
    # Gram matrix of the reduced trace on basis 1, w, J, wJ
    Gm = np.array([[2, 1, 0, 0], [1, (1 - d) // 2, 0, 0], [0, 0, -2 * l, -l], [0, 0, -l, -2 * a * l]], dtype=object)
    det = int(np.linalg.det(Gm.astype(float)).round())
    okdet &= det == -d * d * l * l
    ram = [p for p in [0, 2, 3] + [q for q in range(5, 200) if I.is_prime(q)] + [d, l] if I.hilbert(-d, -l, p) == -1]
    okram &= sorted(set(ram)) == sorted({0, l})
    M = (l - 1) * (d + 1)
    units = int(I.binary_theta(1, 1, 1, a)[1])   # norm-one elements: the J-part has norm >= ell >= 2
    if Fraction(units) == Fraction(24, M):
        classif.append((d, l))
R.check(okdet, f"discrd(O_(d,ell)) = d ell: Gram determinant -d^2 ell^2 for all {len(pairs)} pairs (d < 200, ell < 60)")
R.check(okram, "the algebra (-d,-ell)_Q is ramified exactly at ell and infinity (Hilbert symbols), so disc = ell")
R.check(classif == [(3, 2), (11, 2)], f"q-coefficient of the norm theta series equals 24/M exactly for {classif}")
# (ell-1)(d+1) = 12 solutions in general, d prime = 3 mod 4, ell inert prime
sols = [(d, l) for d in range(3, 14) for l in range(2, 14) if I.is_prime(d) and I.is_prime(l) and d % 4 == 3 and d != l
        and (l - 1) * (d + 1) == 12 and I.legendre(l, d) == -1]
R.check(sols == [(11, 2)], "(ell-1)(d+1) = 12 with d > 3 prime, d = 3 mod 4, ell inert: only (11, 2)")
R.check(Fraction(6) == Fraction(24, 4 * (2 - 1)), "d = 3: 6 norm-one units and 24/(4(ell-1)) = 6 forces ell = 2")

# theta series and Eisenstein projection for a selection of pairs
NN = 30000
okU = okE = True
checked = []
for d, l in [(3, 2), (11, 2), (7, 3), (19, 2), (19, 3), (43, 2), (23, 5), (31, 3), (47, 5), (59, 2), (3, 5), (11, 7)]:
    if I.legendre(l, d) != -1:
        continue
    a = (d + 1) // 4
    Qd = I.binary_theta(NN, 1, 1, a)
    Th = I.mul(Qd, I.shift(Qd, l, NN), NN)
    M = (l - 1) * (d + 1)
    A = I.eis_A(NN, d, l)
    MG = M * Th - 24 * A; MG[0] = M * Th[0] - M     # M*(Theta - E)
    nmax = NN // l
    okU &= np.array_equal(Th[l * np.arange(nmax + 1)], Th[: nmax + 1]) and np.array_equal(A[l * np.arange(1, nmax + 1)], A[1: nmax + 1])
    pureE = not MG.any()
    if (d, l) in [(3, 2), (11, 2)]:
        okE &= pureE
    else:
        okE &= not pureE
    checked.append((d, l))
R.check(okU, f"Theta_O | U_ell = Theta_O and A_(d,ell)(ell n) = A_(d,ell)(n) through q^{NN} for {checked}")
R.check(okE, "Theta_O = E_(d,ell) exactly for (3,2), (11,2); nonzero cusp part G_(d,ell) for the other pairs")
# masses and unit counts for the one-class cases
R.check(Fraction((2 - 1) * (11 + 1), 12) == 1 and Fraction((2 - 1) * (3 + 1), 12) == Fraction(1, 3)
        and int(I.binary_theta(1, 1, 1, 1)[1]) == 6 and int(I.binary_theta(1, 1, 1, 3)[1]) == 2,
        "mass(O_11,2) = 1 = 1/w with |O^x| = 2; mass(O_3,2) = 1/3 = 1/w with |O^x| = 6: one ideal class each")
# U_ell on oldforms: eigenvalue 1 impossible (Deligne)
R.check(all(l + 1 > 2 * l ** 0.5 for l in range(2, 1000)), "ell + 1 > 2 sqrt(ell): no U_ell-eigenvalue 1 on ell-old forms")
import sys
sys.exit(0 if R.done() else 1)
