# Proof of Conjecture 4.5 of Höngesberg–Konvalinka–Linusson (`arXiv:2610.07442`)

[![Verify Proof and Build Preprint](https://github.com/hapybeing/asr-312-conjecture-proof/actions/workflows/verify.yml/badge.svg)](https://github.com/hapybeing/asr-312-conjecture-proof/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24681932.svg)](https://doi.org/10.5281/zenodo.24681932)

This repository contains a complete, self-contained proof and independent Python/SymPy + first-principles verification of **Conjecture 4.5** of Hans Höngesberg, Matjaž Konvalinka, and Svante Linusson, *"Pattern avoidance in alternating sign rectangles I: Extended avoidance"* ([`arXiv:2610.07442`](https://arxiv.org/abs/2610.07442), October 5, 2026).

## Main Result

Let $S_{r,k,d}^{312}$ denote the number of $r \times k$ alternating sign rectangles (ASRs) with $d$ nonempty rows that extendably avoid the pattern $312$. Using the standard integer binomial convention $(1+z)^n = \sum_{m \ge 0} \binom{n}{m} z^m$ for all $n \in \mathbb{Z}$, we prove that for all integers $0 \le d \le r, k$:

$$S_{r,k,d}^{312} = \sum_{i=1}^{d} 2^{i-1} \binom{k}{i} \left(\binom{r-2}{d-i} - 2\binom{r-2}{d-i-2}\right) + \binom{r}{d} + \sum_{i \ge 0} C_{2i} \binom{r-1+2i}{d-1-2i} + 2 \sum_{i=1}^{d} (-1)^i \binom{r}{d-i}.$$

### Proof Overview
1. **Generating function in $d$ (Lemma 1):** Summing the conjectured formula over $d \ge 0$ collapses to
   $$\Phi_{r,k}(z) = (1+z)^{r-2}\left[\frac{1-2z^2}{2}(1+2z)^k + \frac{3+2z-\sqrt{1-4z-4z^2}}{4}\right].$$
2. **Lagrange–Bürmann inversion along invariant diagonals $(p,q)=(r-d, k-d)$ (Lemma 2):** The Lagrange Jacobian $\frac{(1+z)(1+2z)}{1-2z^2}$ cancels the $(1-2z^2)$ factor identically, while the substitution $z_2(t) = \frac{t}{1-t}$ transforms $\sqrt{1-4z-4z^2}$ into the Schröder discriminant $\frac{\sqrt{1-6t+t^2}}{1-t}$, yielding
   $$G_{p,q}(t) := \sum_{d \ge 0} F(d+p, d+q, d)\,t^d = \frac{1}{2}\left(\frac{S(t)+1}{2}\right)^{p-1} S(t)^{q+1} + \frac{1 + t S(t)}{2(1-t)^p}.$$
3. **Recurrence verification:** Base cases, Proposition 4.2 ($p=0, q\ge 1$), Proposition 4.3 ($p\ge 1, q=0$), and Theorem 4.4 ($p, q \ge 1$) of `arXiv:2610.07442` all reduce directly to the single Schröder quadratic identity $t S(t)^2 + (t-1)S(t) + 1 = 0$.

### Bonus Corollaries
- **Exact trivariate generating function ($t = xyz$):**
  $$\sum_{\substack{r,k,d \ge 0 \\ d \le r,k}} S_{r,k,d}^{312}\, x^r y^k z^d = \frac{1+tS(t)}{2}\left(\frac{1}{\left(1 - x\frac{S(t)+1}{2}\right)(1 - yS(t))} + \frac{1-t}{(1-t-x)(1-y)}\right).$$
- **Row-complete slices:** For every $m \ge 0$, $\sum_{r \ge 0} S_{r,r+m,r}^{312}\, t^r = \frac{1+tS(t)}{2}\big(S(t)^m + 1\big)$, unifying [OEIS A006318](https://oeis.org/A006318) ($m=0, 1$) and [OEIS A268208](https://oeis.org/A268208) ($m=2$).

## Repository Contents

- `proof_asr312_conj45.tex` — Publication-grade LaTeX preprint (compiles cleanly with `pdflatex` and `lualatex`; compiled PDF attached to [Release v1.0.0](https://github.com/hapybeing/asr-312-conjecture-proof/releases/tag/v1.0.0)).
- `verify_asr312.py` — Independent Python/SymPy symbolic verification + 3,311-triple recurrence check + first-principles backtracking enumeration of $312$-avoiding ASMs/ASRs.
- `.github/workflows/verify.yml` — GitHub Actions CI running `verify_asr312.py` and building `proof_asr312_conj45.pdf`.
- `.zenodo.json` & `CITATION.cff` — Metadata for Zenodo DOI archiving and citation.
- `OEIS_SUBMISSION.txt` — Pure-ASCII submission snippets for OEIS A268208 and author correspondence.

## Reproducing the Verification

```bash
pip install sympy
python3 verify_asr312.py
```

## Citation

Gaurang Kumar (2026). *Proof of the Closed-Form Enumeration Conjecture for Extendably 312-Avoiding Alternating Sign Rectangles*. Zenodo. Concept DOI: [10.5281/zenodo.24681932](https://doi.org/10.5281/zenodo.24681932) (v1.0.0: [10.5281/zenodo.24681933](https://doi.org/10.5281/zenodo.24681933)).

## License

Code is released under the MIT License (`LICENSE`). The LaTeX preprint is licensed under CC BY 4.0.
