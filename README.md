# Erdős Problem #220 — Explicit Universal Constant ($C = 85$), Stretched-Exponential Tail Bounds, Sharp Asymptotics, and Breakdown of Exponential Moments

Erdős Problem #220 ($S_2(n) \ll n^2/\phi(n)$ for all $n \ge 1$) was solved affirmatively by Montgomery and Vaughan (1986) via exponential sums, with implied constants that are not computed. This repository presents a completely elementary, exponential-sum-free proof of four quantitative and structural results:

- **Theorem 1:** Uniform exponential-plus-stretched-exponential empty-window tail bounds valid for all $n \ge 1$ ($N(n; h)/n \le e^{-0.20 h\delta(n)} + e^{-2}/h^2$ for $h \ge 10^{20}$; $e^{-0.20 h\delta(n)} + 8 e^{-0.019 h^{1/18}}$ for $h \ge 10^{80}$; sharp rate $e^{-(1-\epsilon)h\delta(n)} + e^{-c(\epsilon) h^{\kappa(\epsilon)}}$ for every $\epsilon \in (0, 1/2)$).
- **Theorem 2:** Explicit universal constant $S_2(n) \le F_2(n) \le 85\, n^2/\phi(n)$ for every integer $n \ge 1$ (plus explicit $C(\gamma)$ for all $\gamma \ge 1$).
- **Theorem 3:** Sharp asymptotic constant $\lim_{\delta(n) \to 0} \frac{\phi(n)^{\gamma-1}}{n^\gamma} S_\gamma(n) = \Gamma(\gamma+1)$ for all real $\gamma \ge 1$ and $\mathrm{Exp}(1)$ limiting law.
- **Theorem 4:** Failure of naive negative correlation on primorials and breakdown of the exponential MGF of normalized gaps strictly below the $\mathrm{Exp}(1)$ radius at every $\theta > e^\gamma/2 \approx 0.8905$ (contrasting with rough moduli $p_{\min}(n) > \omega(n)$, where the MGF stays finite on $(0, 1)$).

## Files and Reproduction

- `PROOF.md`: Complete, self-contained mathematical proof of Theorems 1–4.
- `body.md`: Concise submission summary (< 6,000 characters).
- `verify_primary.py` and `verify_independent.py`: Two independent Python 3 verification suites (exact `Fraction` + 50-digit `Decimal` vs. trial-division + 50-digit outward-rounded interval arithmetic, with positive and negative controls), run together via `sh run_all.sh` (< 1 s).
- `NOTES.md`: Prior-art log and scope/limits notes.

## Use of AI

This repository — including all proofs in `PROOF.md`, summaries, and both Python verification scripts — was written by Google Gemini in Antigravity at Daniel Seijo's request, independently verified with Python scripts, and has not been reviewed by a human mathematician. Corrections requested by the Erdős Problem a Day review were made on 30 December 2026 with Claude Opus 5.6.
