# Audit of "Inert-prime convolutions of quadratic characters and the exceptional level-11 identity"

Draft audited: `manuscript/original/inert_prime_legendre_convolutions_submission.pdf` (23 pages).
Rewrite: `manuscript/main.tex` (12 pages).

## 1. Summary

* **The mathematics holds up.** No mathematical error was found.
* **Every finite claim was recomputed independently, and every one reproduces.** That is 59 checks with
  0 failures (`verification/logs/SUMMARY.txt`). This includes every q-expansion, decomposition
  coefficient and variance in Section 8, reconstructed without the LMFDB.
* **The boxes are gone.** The draft used `\boxed` on about 25 displayed equations; the rewrite uses none.
* **The main problems were presentation:** overloaded symbols, wrong cross-reference names, and some
  objects that were used without being defined. See §3.

## 2. What was verified

| Claim | Independent result |
|---|---|
| r_Q(n) = 2h(n) for Q = x² + xy + 3y² | enumeration, n ≤ 4·10⁵ |
| Thm 4.1: Θ(τ)Θ(2τ) = (−E₂ + 2E₂(2τ) − 11E₂(11τ) + 22E₂(22τ))/12 | exact through q^400000 (Sturm bound 6); first coefficients as printed |
| Thm 1.1 (all n) and (1.1) (primes) | all n ≤ 4·10⁵; C(n) by FFT, cross-checked by the defining sum for n ≤ 3000 |
| Prop 5.1, Thm 1.2 (multiplicativity, zero set) | D and H multiplicative; (1.5) for all coprime mn ≤ 6000; C(n) = 0 exactly at powers of 2 up to 4·10⁵ |
| Thm 5.2, Cors 5.3–5.4 | factorization formula for n ≤ 20000 |
| Thm 1.3 (inert-prime invariance) | 72 pairs (character, inert prime), including complex characters mod 5, 7, 11, 13 |
| §6: b₁₁ | 0.677388017… from the Euler product over inert primes < 10⁷; the remaining tail accounts for the last digit of 0.677388018 |
| §6: constants and Euler factors | 3/2, 15/22, 3/4; Euler factors of Σ H(n)²n⁻ˢ at split, inert, 2, 11; the moment factors G_k have no X¹ term (k ≤ 5); first-moment ratio 1.0000 at x = 4·10⁵ |
| Prop 7.1 | Gram determinant −d²ℓ² for all 204 pairs with d < 200, ℓ < 60; Hilbert symbols show (−d, −ℓ) ramifies exactly at {ℓ, ∞} |
| Thm 1.4 | q-coefficient equality holds only for (3,2) and (11,2); Θ_O = E_{d,ℓ} exactly for these two; nonzero cusp part in 10 other cases; masses and unit counts |
| Prop 7.3 | Θ_O \| U_ℓ = Θ_O and A(ℓn) = A(n) for 12 pairs |
| §8 dimensions | dim S₂(Γ₀(N)) = 1, 4, 5, 10 for N = 21, 38, 57, 86 (genus formula) |
| Prop 8.2 | G/κ is integral with the printed expansions and is a normalized Hecke eigenform through q³⁰⁰⁰; (8.2) holds at every good prime ≤ 10⁶; \|X(p)\| ≤ \|κ\|/2; empirical variance 0.01560 against 1/64 and 0.04005 against 1/25 |
| Prop 8.4 (now 8.5) | f_b, f_c reconstructed from T(2) (eigenvalues −2, 1); κ = 16/15, 1/3; printed expansions; eigenforms through q⁵⁰⁰⁰; variance 281/3600 |
| Prop 8.6 | T(3) satisfies X² − X − 1 on span(G, T₃G), so the coefficient field is Q(√5); G = (4/11)Tr(γf) with γ = (7+6β)/5; printed g through q²²; Tr γ = 4, N γ = 11/5, variance 58/605 |
| Catalan moments (8.x) | semicircle moments C_m/4^m |

## 3. Problems fixed in the rewrite

**Boxed equations.** All `\boxed` displays were removed.

**Wrong names in cross-references.** The draft called every result "theorem", in lowercase. For
example "theorem 3.1" is Lemma 3.1, "theorem 5.1" and "theorem 7.2" are propositions, and
"theorem 5.3" (Remark 8.7) and "theorem 8.5" are corollaries. The rewrite uses correctly named,
capitalized references throughout.

**Symbol clashes.** The draft used:
- C(−11) for the Bernays constant next to C(n); now b₁₁.
- η(p,e) for a local factor and η ∈ K in Cor 8.5; the first is now H(p^e), the second μ.
- A(τ) = 2E₂(2τ) − E₂(τ), A_{d,ℓ}(n) and A_k; now 𝒜, A_{d,ℓ} and a_k.
- G_{d,ℓ} next to G_k(s); now 𝒢_k.
- S(q) and L(q) as Lambert series next to S_k(X), S₂ and L(s,χ); now ℒ_σ, ℒ_h and P_k.
- h(−d) for the class number next to h(n) and h_d(n); now kept apart explicitly.
- Θ for three different theta series; now Θ_d and Φ_{d,ℓ}.
- χ fixed as (·/11) in §2 but a general character in Thm 1.3; now χ₁₁ versus χ.
- B_{d,ℓ} for the algebra next to 𝔅₁₁.

**Missing or implicit definitions.**
- C_{d,ℓ} is used throughout §8 but was never defined. It is now defined in §2 as C_{χ_d,ℓ}.
- The draft redefined G_{d,ℓ} in §8 after Prop 7.3; it is now defined once, as Φ_{d,ℓ} − E_{d,ℓ}.
- The class-number-one hypothesis behind Θ_d = 1 + 2Σh_d qⁿ is now stated with the list
  d ∈ {7, 11, 19, 43, 67, 163}, and the d = 3 case (r₃ = 6h₃) is noted.
- The facts used (Sturm, newform and Atkin–Lehner facts, Deligne, Sato–Tate, Rankin–Selberg,
  Selberg–Delange) are collected as (F1)–(F5) in §2.

**Smaller points.**
- "Natural density 1/2" for the sign of X(p) is a relative density among primes; this is now said.
- Prop 7.1's ramification argument now also covers the prime 2 when ℓ ≠ 2 (via Hilbert reciprocity),
  which the draft omitted.
- The data-availability statement now points to `verification/`.

## 4. Points for the author

1. **LMFDB labels.** I could not access the LMFDB from this environment. All five forms were
   reconstructed independently: their q-expansions match the draft exactly, and they are normalized
   Hecke eigenforms. Please confirm that the labels (21.2.a.a, 38.2.a.b, 57.2.a.b, 57.2.a.c,
   86.2.a.b) and the non-CM statements match the database.
2. **Voight citations.** Prop 7.2 relies on the Brandt-matrix normalization in Voight's book (§41.1,
   §41.4, Ch. 26). The statements are standard, but please check the section numbers against the
   published edition.
3. **AI-use statement.** The draft has no AI-use statement. If AI tools were used (including this
   rewrite and the verification code), your target journal may require one.

## 5. Draft → rewrite map

The numbering is unchanged except in §8: draft Prop 8.4 (level 57) is now Prop 8.5, and draft Cor 8.5
(trace orbits) is now Cor 8.4. Draft §2.2 (Sturm) became fact (F1), and draft §9 is now §9 plus a new
§10 on the computations.
