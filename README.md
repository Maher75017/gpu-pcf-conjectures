# gpu-pcf-conjectures

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.24485588-blue.svg)](https://doi.org/10.5281/zenodo.24485588)

DOI for all versions (always the latest): [10.5281/zenodo.24485588](https://doi.org/10.5281/zenodo.24485588). Version 2.1.0 (proof of A½): [10.5281/zenodo.24855092](https://doi.org/10.5281/zenodo.24855092). Version 2.0.0 (proof of A): [10.5281/zenodo.24847539](https://doi.org/10.5281/zenodo.24847539). Version 1.3.1: [10.5281/zenodo.24840622](https://doi.org/10.5281/zenodo.24840622). Version 1.3.0: [10.5281/zenodo.24839169](https://doi.org/10.5281/zenodo.24839169). Version 1.2.0: [10.5281/zenodo.24644845](https://doi.org/10.5281/zenodo.24644845). Version 1.1.0: [10.5281/zenodo.24633640](https://doi.org/10.5281/zenodo.24633640). Version 1.0.0: [10.5281/zenodo.24485589](https://doi.org/10.5281/zenodo.24485589).

**A is proved (4 December 2026).** 1/(π − 3) = 7 + 2/(31 + 72/(69 + 450/(121 + ⋯))) is now a theorem: see [Proof of A](#proof-of-a-4-december-2026). The proof also has its own record, as a preprint: [10.5281/zenodo.24855297](https://doi.org/10.5281/zenodo.24855297).

**A½ is proved (5 December 2026).** Henri Cohen's shift of A, 1/(5 − 4√2 · log(1 + √2)) = 69 + 288/(193 + 3200/(373 + ⋯)), is also a theorem, by the same method: see [below](#the-shifted-fraction-of-henri-cohen-proved-5-december-2026).

Three polynomial continued fractions found by a GPU search, each matching a closed form to about 220 digits, and not found in the references and database we checked. All three are now proved.

**Update (28 November 2026).** B and B' are now **proved**: they are the cases k = 2 and k = 3 of an infinite family that comes from Euler's continued fraction of a simple series (see [below](#update-b-and-b-are-proved-an-infinite-family)). A, for 1/(π − 3), does not have this structure; it was proved on 4 December 2026 by another method (see [below](#proof-of-a-4-december-2026)). Question on MathOverflow: [Are these continued fractions known?](https://mathoverflow.net/questions/518279)

**Note on the conjecture (4 December 2026, before the proof).** A short note on A (statement, evidence to 912 digits after 1,000 terms, novelty checks, the proved family behind B and B'): [note/EL_HMISSI_conjecture_pi_note.pdf](note/EL_HMISSI_conjecture_pi_note.pdf), LaTeX source in [note/note_pi.tex](note/note_pi.tex). French version: [note/EL_HMISSI_conjecture_pi_note_fr.pdf](note/EL_HMISSI_conjecture_pi_note_fr.pdf) ([note/note_pi_fr.tex](note/note_pi_fr.tex)).

Author: Maher EL HMISSI ([Maher75017](https://github.com/Maher75017)), November 2026. Search code and analysis written with the help of Claude (Anthropic). Français : [README.fr.md](README.fr.md).

Convention (same as the Ramanujan Machine and LIReC): V = a(0) + b(1)/(a(1) + b(2)/(a(2) + b(3)/(a(3) + ...))).

## The three formulas

| | a(n) | b(n) | Value | Status |
| --- | --- | --- | --- | --- |
| **A** | 7n² + 17n + 7 | 2n²(2n − 1)² | 1 / (π − 3) | proved (4 December 2026) |
| **B** | 10n² + 11n + 4 | −4n²(2n − 1)² | 2 / (3 ln 3 − 4 ln 2) = 2 / ln(27/16) | proved (family, k = 2) |
| **B'** | 20n² + 26n + 9 | −9n²(2n − 1)² | 3 / (10 ln 2 − 6 ln 3) = 3 / ln(1024/729) | proved (family, k = 3) |

`python3 verifier_formules.py` (needs `mpmath`) evaluates each fraction with exact integers to 1,500 and 3,000 terms: all three agree with the closed form to 219–220 digits, and the two depths agree with each other.

**Correction.** We first wrote that none of them is a classical series in disguise, because the denominators q(n) of the convergents have large prime factors. That test was incomplete: for B and B' it is the numerators p(n) that have only small prime factors, the signature of Euler's continued fraction of a series, and this is how they are proved below. For A, both p(n) and q(n) have large prime factors (p(3) = 3² · 5 · 7 · 6,311; q(3) = 3 · 93,827).

## Proof of A (4 December 2026)

A is proved: p(n)/q(n) → 1/(π − 3). Proof: [note/EL_HMISSI_proof_pi.pdf](note/EL_HMISSI_proof_pi.pdf) (9 pages, LaTeX source [note/proof_pi.tex](note/proof_pi.tex)); French version: [note/EL_HMISSI_proof_pi_fr.pdf](note/EL_HMISSI_proof_pi_fr.pdf) ([note/proof_pi_fr.tex](note/proof_pi_fr.tex)). Standalone preprint record (both PDFs): [10.5281/zenodo.24855297](https://doi.org/10.5281/zenodo.24855297).

The proof has five steps (θ = z d/dz):

1. Π(n) = 4ⁿ p(n)/(2n + 1)! and Q(n) = 4ⁿ q(n)/(2n + 1)! satisfy a recurrence that is a third-order differential equation L₃Y = 0 for their generating functions.
2. L₃ factors: (4z + 7) L₃ = (1 − θ) L₂, with L₂ of order 2.
3. With s = √(1 − 8z), the generating function of Π(n) is the algebraic function (9 + 6s − s²)/(2s⁵) · √((3 − s)/(1 + s)).
4. The generating function of Q(n) follows by variation of constants, with Φ(x) = arctan x + (7x³ + 15x)/(7x⁴ + 18x² + 3). π enters through arctan 1 = π/4 and arctan(+∞) = π/2 at z = 0.
5. Near z = 1/8 both behave like a constant times (1 − 8z)^(−5/2), with constants 9√3/2 and (9√3/2)(π − 3). Singularity analysis (Flajolet–Odlyzko) gives p(n)/q(n) → 1/(π − 3).

The checks are in [proof/](proof/):

- `check_identities.py`: every identity of the note, in exact arithmetic (SymPy);
- `check_series.py`: the closed forms reproduce Π(n) and Q(n) exactly for n ≤ 44, without any differential equation;
- `check_direct_L3.py`: L₃F = 0 directly, without the factorisation;
- `check_numerics.py`: branches (numerical integration) and the two constants, computed from the sequences alone (needs scipy).

Observed but not needed for the proof: Π(n) = 7, 146, 2082, 25244, … are integers (checked for n ≤ 400). The computations and part of the analysis were done with the help of Claude (Anthropic).

## Update: B and B' are proved (an infinite family)

For every real k > 1,

- a(n) = 2(k² + 1)n² + (3k² − 1)n + k², b(n) = −k²n²(2n − 1)², a(0) = k²,
- V = k / L_k, with L_k = (k − 1) ln(k − 1) + (k + 1) ln(k + 1) − 2k ln k = Σ_{m≥1} 1 / (m(2m − 1) k^(2m−1)).

k = 2 gives B (L₂ = ln(27/16)), k = 3 gives B' (L₃ = ln(1024/729)), k = 4 gives 4 / ln(84375/65536) with a(n) = 34n² + 47n + 16, and so on.

**Proof.** The terms t_m = 1 / (m(2m − 1)k^(2m−1)) of the series have ratio r_m = t_(m+1)/t_m = m(2m − 1) / (k²(m + 1)(2m + 1)). Euler's continued fraction gives S = t₁ / (1 − r₁/(1 + r₁ − r₂/(1 + r₂ − ⋯))) with t₁ = 1/k, so V = k/S = k²(1 − r₁/(1 + r₁ − ⋯)). The equivalence transformation with c_n = k²(n + 1)(2n + 1) turns this into a(n) = c_n(1 + r_n) and b(n) = −r_n c_(n−1) c_n, which are the polynomials above, with a(0) = c₀ = k². The series converges for k > 1, and the continued fraction gains about log₁₀(k²) digits per term (for k = 1 it still tends to 1/ln 4, slowly).

`python3 verifier_famille.py` (< 1 s) checks the value to about 128 digits for k = 2 … 100 and for k = 5/2, √2 and π, the Euler structure in exact arithmetic for k = 2 … 20 and n ≤ 200, and the series.

**What this means.** B and B' are elementary consequences of a classical method (Euler, 1748): they are not new in a deep sense, and we had not spotted the family behind them before this update. A does not fit: it has no polynomial tails of degree 2, the numerators p(n) of its convergents have large prime factors (largest: 73, 347, 6,311, 27,953, … against 3, 5, 7, 7, … for B), and no combination u·p(n) + v·q(n) with |u|, |v| ≤ 12 has only small prime factors. A was the open question; it is proved by another method (see [Proof of A](#proof-of-a-4-december-2026)). The family and its identification with Euler's continued fraction were found with the help of Claude.

## The shifted fraction of Henri Cohen (proved 5 December 2026)

On MathOverflow (28 November 2026), Henri Cohen confirmed that he does not know A, and pointed out that the now standard shift n → n + 1/2 turns A into a continued fraction for log(1+√2)/√2. With integer coefficients:

| | a(n) | b(n) | Value | Status |
| --- | --- | --- | --- | --- |
| **A½** | 28n² + 96n + 69 | 32n²(2n + 1)² | 1 / (5 − 4√2 · log(1 + √2)) | proved (5 December 2026); A shifted, suggested by H. Cohen |

It agrees with the closed form to 218 digits (`verifier_formules.py`), and it is proved by the method of the proof of A: [note/EL_HMISSI_proof_log.pdf](note/EL_HMISSI_proof_log.pdf) (9 pages, LaTeX source [note/proof_log.tex](note/proof_log.tex)); French version: [note/EL_HMISSI_proof_log_fr.pdf](note/EL_HMISSI_proof_log_fr.pdf) ([note/proof_log_fr.tex](note/proof_log_fr.tex)).

In short (s = √(1 − 8z), κ = 5 − 4√2 · log(1 + √2)):

1. Π(n) = p(n − 1)/(2 · (2n)!) has the algebraic generating function (9 − 6s − s²)/(4s⁵) · √((1 + s)(3 + s)/8). It is the other algebraic solution of the equation of A, the one with exponent −1/2 at z = 0: the shift n → n + 1/2 selects it.
2. The generating function of Q(n) = q(n − 1)/(2 · (2n)!) follows by variation of constants, with artanh in place of arctan. log(1 + √2) enters at z = 0, through artanh(1/√2) = log(1 + √2).
3. At z = 1/8, the difference between the two generating functions, Q − κP, is even in s: the whole (1 − 8z)^(−5/2) term of Q is κ times that of P. Singularity analysis gives p(n)/q(n) → 1/κ.

[proof/check_A_half.py](proof/check_A_half.py) (SymPy, about 10 s) checks every identity of the note in exact arithmetic, including a second route without variation of constants and the exact series for n < 60, and adds numerical checks (912 digits at n = 1000, branches, growth constants): 45 checks.

## Figures

How the proofs of A and A½ work:

```mermaid
%%{init: {"flowchart": {"wrappingWidth": 520}}}%%
flowchart TD
    R["p(n), q(n): three-term recurrence"] --> N["Normalise<br/>A: 4ⁿ p(n)/(2n+1)!   ·   A½: p(n−1)/(2·(2n)!)"]
    N --> E["Linear differential equation for the generating functions,<br/>which factorises into an operator of order 2"]
    E --> G1["Numerators: explicit algebraic function of s = √(1 − 8z)"]
    E --> G2["Denominators: variation of constants<br/>arctan for A, artanh for A½"]
    G1 --> S["Only singularity on the circle |z| = 1/8: z = 1/8<br/>(Flajolet–Odlyzko transfer)"]
    G2 --> S
    S --> L["A: p(n)/q(n) → 1/(π − 3)<br/>A½: p(n)/q(n) → 1/(5 − 4√2 log(1+√2))"]
```

![Figure 1](figures/fig1_generating_function_3d.png)

**Figure 1.** Formula A: the generating function G(z) = Σ 4ⁿ p(n)/(2n+1)! zⁿ of the normalised numerators (closed form from the proof), shown as log₁₀ |G(z)| over the complex plane. On the circle of convergence |z| = 1/8 (dashed) it blows up only at z = 1/8, like (1 − 8z)^(−5/2); comparing the constant in front of this term with the one for the denominators gives π − 3.

![Figure 2](figures/fig2_phase_portraits.png)

**Figure 2.** Phase portraits of the generating functions of the normalised numerators, (a) for A and (b) for A½: the colour is arg G(z), the thin lines are level curves of |G(z)|. Both are analytic in the disc |z| < 1/8, and their dominant singularity is z = 1/8. For A there is a second branch point, at z = −1.

![Figure 3](figures/fig3_convergence.png)

**Figure 3.** Correct digits of the limit after n terms. Each term adds a fixed number of digits: log₁₀ 8 for A and A½, log₁₀ 4 for B, log₁₀ 9 for B′. This number is log₁₀ of the ratio of the two roots of t² = αt + β, where a(n) ≈ αn² and b(n) ≈ βn⁴.

![Figure 4](figures/fig4_large_prime_factors.png)

**Figure 4.** Digits of the numerator p(n) that remain after removing all its prime factors below 10⁴. For B and B′ nothing remains (0 for every n ≤ 60): their numerators are products of small primes, the signature of Euler's continued fraction of a series. For A and A½ it grows roughly linearly with n: their numerators have large prime factors, so they are not of this type, which is why another method was needed.

Figures and diagram: Maher EL HMISSI. `python3 figures/make_figures.py` (numpy, matplotlib, mpmath, a few seconds) redraws the four figures.

## Novelty checks (and their limits)

- **Henri Cohen, "Parametric continued fractions for π², ζ(3), and other constants" (arXiv 2304.11727)**, the reference list of low-degree families: A, B and B' are not in it. Its author confirmed on MathOverflow (28 November 2026) that he does not know A. The paper gives no explicit continued fraction for π (only a mention of parametric families) and none for log(a/b).
- **The Ramanujan Machine paper (Raayoni et al., Nature 2021; arXiv 1907.00205)**: not among its conjectures.
- **LIReC, the Ramanujan Machine public database** (827 continued fractions, queried on 24 November 2026 with `search/check_lirec.py`):
  - same canonical form: A, B, B' **absent**; positive controls (their 8/π² conjecture and Apéry's ζ(3) fraction) **present**;
  - any stored fraction whose limit is (p + qV)/(r + sV), integers up to 1,000: **none** for B and B'. For A, 24 stored fractions qualify, but only because they are other formulas for π and 1/(π − 3) is a Möbius transform of π.
- LIReC canonical forms (top, bottom): A `[[8,-8,2,0,0],[49,140,79,-30,-21]]`; B `[[-16,16,-4,0,0],[100,20,-29,-3,12]]`; B' `[[-36,36,-9,0,0],[400,240,-124,-48,27]]`.

**Limits.** The public LIReC database is a selection, and the literature on continued fractions is large. Absence from these sources is evidence, not proof, that the formulas are new. Corrections and references are welcome. Update: B and B' were later proved through Euler's continued fraction (see above); A was proved on 4 December 2026, and A½ on 5 December 2026 (see above).

## How they were found

| Run | Space | Hardware, time | Outcome |
| --- | --- | --- | --- |
| 1 `cf.cu` | 6,933,454,848 fractions, a(n) of degree ≤ 3, 8 shapes of b(n) | RTX 5090, 36.8 s | 11 exact formulas, all known (Apéry, Ramanujan Machine, Zagier) or rescaled copies |
| 2 `cf2.cu` | 2,147,483,648 "balanced" degree-5 fractions aimed at ζ(5) | RTX 5090, 9.3 s | no formula for ζ(5), Catalan, γ or ζ(2) in this family; ζ(3) formulas known |
| 3 `cf3.cu` | 5,618,466,816 fractions with an alternating term E(−1)ⁿn² | RTX 5090, 34.3 s | only the known E = 0 formulas |
| 4 `cf4.cu` | run 1's space against 20 constants | RTX 5090, 36.8 s | 48 exact formulas: mostly classical (a common factor (n+1)² hiding Euler/Gauss fractions, Apéry, Ramanujan Machine, Zagier, rescaled copies), plus **A**, first seen here |
| 5 `combi.py` | 168,001 degree-2 fractions, limits tested against pairs of constants by PSLQ | 16 CPU threads, 47 min | known formulas (8/π² of the Ramanujan Machine, 18/π² of Cohen §7, 24/π²), **A** again, and **B** |
| 6 `famille.py` | 65,945,600 fractions of B's shape, limits tested for exp(m/V) rational | CPU, minutes | **B'**. We first wrote "no other member of this shape": **wrong**. k = 4, 5, … of the family are in this space, but the detection step (a double-precision test that exp(m/V) is a simple fraction, m ∈ {1, 2, 3, 4, 6}) missed them: precision for k = 4, m = 5 not tried for k = 5, fractions too large for k ≥ 6 |

Every run had a positive control (known formulas planted in the search space, e.g. Apéry's 6/ζ(3) = 5 − 1⁶/(117 − 2⁶/(535 − …))) and a negative control (random constants in the same identification table): positive controls always found, negative controls never confirmed. A 10-digit match only counts after an exact-integer recomputation agrees to at least 50 digits (80 for run 6, 200+ for the final check).

Negative results are part of the record: no "Apéry-like" balanced degree-5 formula for ζ(5) with coefficients up to (255, 511, 64) and |c| ≤ 32 (run 2).

## Reproduce

```sh
python3 verifier_formules.py     # the three formulas, ~1 s
python3 verifier_famille.py      # the family behind B and B', < 1 s
cd proof
python3 check_identities.py      # exact identities of the proof (SymPy), minutes
python3 check_series.py          # exact series, n <= 44
python3 check_direct_L3.py       # L3 F = 0 directly
python3 check_numerics.py        # branches and constants (scipy, mpmath)
python3 check_A_half.py          # proof of A-half (SymPy), ~10 s
cd ..
python3 figures/make_figures.py  # the four figures, a few seconds
cd search
# run 1 (GPU)
nvcc -O3 -arch=native -o cf cf.cu && ./cf && python3 verif.py hits.txt
python3 combi.py 10 20 10 8      # run 5 (multi-core CPU)
python3 famille.py 80 160 80 64  # run 6 (~8 GB RAM)
pip install "psycopg[binary]" psycopg2-binary sqlalchemy gmpy2 sympy mpmath
pip install --no-deps git+https://github.com/RamanujanMachine/LIReC.git
python3 check_lirec.py           # database check
```
Run 3 needs `-DA3N=41 -DA2N=64 -DA1N=41 -DA0N=12` at compile time. Script messages are in French.

## History

- **24 November 2026**: version 1.0.0, the three formulas A, B and B', checked to about 220 digits ([10.5281/zenodo.24485589](https://doi.org/10.5281/zenodo.24485589)).
- **28 November 2026**: question posted on [MathOverflow](https://mathoverflow.net/questions/518279).
- **28 November 2026**: B and B' proved. They are the cases k = 2 and k = 3 of an infinite family given by Euler's continued fraction. Two errors of version 1.0.0 are corrected. Version 1.1.0 ([10.5281/zenodo.24633640](https://doi.org/10.5281/zenodo.24633640)).
- **28 November 2026**: Henri Cohen writes in a [comment](https://mathoverflow.net/questions/518279#comment1354704_518279) that he does not know A, and suggests the shift n → n + 1/2, which gives A½. A½ is added to the repository.
- **29 November 2026**: version 1.2.0 ([10.5281/zenodo.24644845](https://doi.org/10.5281/zenodo.24644845)), with A½, this history and the citation below.
- **4 December 2026**: version 1.3.0 ([10.5281/zenodo.24839169](https://doi.org/10.5281/zenodo.24839169)), with a short note in PDF on A ([note/](note/)).
- **4 December 2026**: version 1.3.1 ([10.5281/zenodo.24840622](https://doi.org/10.5281/zenodo.24840622)), with a French version of the note.
- **4 December 2026**: A proved. Version 2.0.0 ([10.5281/zenodo.24847539](https://doi.org/10.5281/zenodo.24847539)), with the proof in English and French ([note/](note/)) and its checks ([proof/](proof/)).
- **5 December 2026**: A½, the shift of A suggested by Henri Cohen, proved by the same method. Version 2.1.0 ([10.5281/zenodo.24855092](https://doi.org/10.5281/zenodo.24855092)), with the proof in English and French ([note/](note/)) and its checks ([proof/check_A_half.py](proof/check_A_half.py)).
- **5 December 2026**: the proof of A also gets its own Zenodo record, as a preprint with both PDFs ([10.5281/zenodo.24855297](https://doi.org/10.5281/zenodo.24855297)).
- **5 December 2026**: [figures](#figures) of the generating functions, the convergence and the prime factors, and a diagram of the proof.

## How to cite

Maher EL HMISSI, *gpu-pcf-conjectures: three continued fractions found by GPU search, all three proved*, Zenodo, 2026, [doi:10.5281/zenodo.24485588](https://doi.org/10.5281/zenodo.24485588) (all versions).

The **Cite this repository** button, at the top right of this page, gives the same reference in APA and BibTeX formats.

## See also

[exact-exp32](https://github.com/Maher75017/exact-exp32) (correctly rounded exponentials checked on all 2^32 inputs) and [tt-erf-fp32](https://github.com/Maher75017/tt-erf-fp32) (FP32 erf for the Tenstorrent SFPU): the same approach of exhaustive search with explicit controls.

## License

MIT (see `LICENSE`).
