# Inert-prime convolutions of quadratic characters

Manuscript and verification code for *Inert-prime convolutions of quadratic characters and the
exceptional level-11 identity*.

Let h(n) = Σ_{r|n} (r/11) and C(n) = Σ_{2j<n} h(j)h(n−2j). The paper shows that the prime identity
C(p) = (p − (p/11))/2 of Yathirajsharma–Srinivas is the prime case of an identity valid for every n:

  2C(n) = σ(n) − 2σ(n/2) + 11σ(n/11) − 22σ(n/22) − h(n) − h(n/2).

It also proves:
* multiplicative structure for C(n), a closed formula from the factorization of n, and that
  C(n) = 0 exactly at powers of 2;
* inert-prime invariance C_{χ,ℓ}(ℓn) = C_{χ,ℓ}(n) whenever χ(ℓ) = −1;
* a family of Eichler orders whose norm theta series is purely Eisenstein only for (d,ℓ) = (3,2) and (11,2);
* Sato–Tate and Rankin–Selberg laws for the cuspidal error, with examples at levels 21, 38, 57 and 86.

## Layout

```
manuscript/main.tex, sections/   rewritten manuscript (latexmk -pdf main.tex)
manuscript/main.pdf              compiled manuscript
manuscript/original/             the submitted draft
verification/ilib.py             sieves, binary theta series, Eisenstein series, Hilbert symbols, genus of X0(N)
verification/check_*.py          the checks (see Section 10 of the manuscript)
verification/run_all.py          runs everything; logs in verification/logs/
AUDIT.md                         audit of the draft and summary of changes
```

## Reproducing the computations

Requirements: Python ≥ 3.9 and numpy.

```
cd verification && python3 run_all.py    # about 15 seconds
```

Last run: 59 checks passed, 0 failed.
