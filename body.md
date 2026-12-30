**Status note:** Erdős Problem #220 ($S_2(n) \ll n^2/\phi(n)$ for all $n \ge 1$) was already solved affirmatively by Montgomery and Vaughan (1986) using high central moments and exponential sums, without explicit constants. This note gives a completely elementary, exponential-sum-free proof of four quantitative and structural theorems for reduced-residue gaps: the first explicit universal constant $C = 85$ for all $n \ge 1$, a uniform exponential-plus-stretched-exponential empty-window tail bound, the sharp asymptotic constant $\Gamma(\gamma+1)$ for all $\gamma \ge 1$, and the breakdown of exponential moments for primorials strictly below the $\mathrm{Exp}(1)$ radius at $\theta > e^\gamma/2$.

## Statement

For $n \ge 2$, let $1 = a_1 < \dots < a_{\phi(n)} = n - 1$ be the reduced residues mod $n$ ($a_{\phi(n)+1} = n + 1$), $d_k = a_{k+1} - a_k$, $\delta(n) = \phi(n)/n$, $S_\gamma(n) = \sum_{k=1}^{\phi(n)-1} d_k^\gamma$, $F_\gamma(n) = \sum_{k=1}^{\phi(n)} d_k^\gamma = S_\gamma(n) + 2^\gamma$, and $N(n; h) = \#\{x \in \mathbb{Z}/n\mathbb{Z} : \gcd(x+j, n) > 1\ \forall\, 1 \le j \le h\}$.

## Known

- Hooley (1963, 1965): $F_\gamma(n) \ll_\gamma n^\gamma/\phi(n)^{\gamma-1}$ for $1 \le \gamma < 2$; $F_2(n) \ll n\log\log n$; limiting exponential distribution.
- Hausman–Shapiro (1973): exact variance divisor formula for totatives in intervals of length $h$.
- Montgomery–Vaughan (1986, *Ann. Math.*): $S_\gamma(n) \ll_\gamma n^\gamma/\phi(n)^{\gamma-1}$ for all $\gamma \ge 1$ via exponential sums ($N(n;h)/n \ll_k (h\delta)^{-k/2}$, constants not computed); formalized existentially in Lean 4 (`plby/lean-proofs`).
- Recent Dec 2026 works: `xiao-qiu-qiu/reduced-residues-poisson-lean` (TV bound to Poisson that degenerates for $H \ge p_{\max}$), Keraitis (Edgeworth expansions), Nouar (4th-moment asymptotics), Wakid (mixed gap products), Balsa (`bhidf1`, ratio records up to $1{,}021{,}020$), and Ameztoy (`ky67my`, exact $S_2(n)$ identities for two rough families). None gives an explicit universal constant $C$, uniform stretched-exponential tail bounds, or the MGF breakdown at $\theta > e^\gamma/2$.

## Result

All four theorems are proved from first principles (zero exponential/character sums, zero large sieve, zero black-box sieves; only Theorem 4 uses PNT and Mertens' third theorem):

1. **Theorem 1 (Uniform Exponential + Stretched-Exponential Tail Bound):**
   - *(Explicit, hand + finite primes $\le 15{,}000$):* For every $n \ge 1$ and $h \ge 10^{20}$, $N(n; h)/n \le \exp(-0.20\, h\delta(n)) + e^{-2}/h^2$; and for every $h \ge 10^{80}$, $N(n; h)/n \le \exp(-0.20\, h\delta(n)) + 8\exp(-0.019\, h^{1/18})$.
   - *(Sharp rate, pure hand):* For every $\epsilon \in (0, 1/2)$, there exist computable $\kappa(\epsilon), c(\epsilon) > 0, H(\epsilon)$ such that for all $n \ge 1, h \ge H(\epsilon)$, $N(n; h)/n \le \exp(-(1-\epsilon)h\delta(n)) + \exp(-c(\epsilon) h^{\kappa(\epsilon)})$.
2. **Theorem 2 (Explicit Universal Constant $C = 85$ for #220 & All $\gamma \ge 1$):** For every integer $n \ge 1$,
   $$S_2(n) \le F_2(n) \le 85\,\frac{n^2}{\phi(n)},$$
   and Theorem 1(1) gives an explicit $C(\gamma)$ for every real $\gamma \ge 1$.
3. **Theorem 3 (Sharp Asymptotic Constant $\Gamma(\gamma+1)$):** Along any sequence with $\delta(n) \to 0$, $N(n; \lfloor t/\delta(n) \rfloor)/n \to e^{-t}$, $\frac{1}{\phi(n)}\#\{k : d_k > t/\delta(n)\} \to e^{-t}$, and $\frac{\phi(n)^{\gamma-1}}{n^\gamma} S_\gamma(n) \to \Gamma(\gamma+1)$ for every $\gamma \ge 1$ (so any universal constant satisfies $C \ge 2$).
4. **Theorem 4 (Failure of Negative Correlation & MGF Breakdown at $\theta > e^\gamma/2$):** For primorials $P_k = \prod_{i=1}^k p_i$ and any $h_k$ with $h_k/(\log p_k)^2 \to \infty$, $\log h_k/\log p_k \to 0$:
   - $N(P_k; h_k)/P_k \ge \exp(-(e^\gamma/2 + o(1)) h_k \delta_k)$ (with $e^\gamma/2 \approx 0.8905 < 1$), so $N(P_k; h_k) > P_k(1-\delta_k)^{h_k}$ eventually;
   - For every $\theta > e^\gamma/2$, $\lim_{k\to\infty} \frac{1}{\phi(P_k)}\sum_{j=1}^{\phi(P_k)} \exp(\theta \delta_k d_j) = +\infty$, strictly below the $\mathrm{Exp}(1)$ radius $\theta = 1$;
   - Conversely, for every rough modulus with $p_{\min}(n) > \omega(n)$, $N(n; h) \le n(1-\delta(n))^h$ for all $h \ge 1$, $F_2(n) \le (2-\delta(n))n^2/\phi(n)$, and the exponential MGF is $\le (1-\theta)^{-1}$ for all $\theta \in (0, 1)$.

## Method

Factor squarefree $n = s_0 w_1 \cdots w_K v$ by prime-size shells ($p \le y_0$, geometric shells $a_j < p \le a_j^\rho$, and rough primes $p > h$). Base primes $s_0$ are controlled deterministically by a self-contained multi-block Bonferroni (dyadic Brun) sieve; intermediate shells $w_j$ concentrate via a Bennett martingale lower tail (Lemma 6.1); rough primes $v$ satisfy exact Negative Association (Lemma 3.1). Combining Theorem 1(1) ($h > 10^{20}$) with Chebyshev's variance bound ($h \le 10^{20}$) and concave maximization of $(1-\delta)\log(10^{20}\delta)$ yields $C < 84.74 < 85$. Theorem 3 and Theorem 4 use a coupon-collector Poissonization lower bound (Lemma 8.1) and exact residue pinning $X \equiv 0 \pmod{\prod_{p \le \sqrt{h_k}} p}$.

## How to check

Run `sh run_all.sh` (< 1 s, zero `assert`s). `verify_primary.py` (stdlib `Fraction` + 50-digit `Decimal`, Eratosthenes sieve) and `verify_independent.py` (trial-division primes + 50-digit outward-rounded interval arithmetic via `mpmath.iv` or pure-stdlib `Decimal` intervals) independently certify all prime sums up to $15{,}000$, Regimes 1–3, $C < 85$, Theorem 4 survivor identities, and positive/negative controls.

## What is not ours

Erdős #220's qualitative resolution (Montgomery–Vaughan 1986), Hooley's results, Hausman–Shapiro's variance formula, and PNT/Mertens' third theorem (Theorem 4).

## Status

Partial quantitative/structural result next to solved Erdős #220: proved by hand + finite prime arithmetic $\le 15{,}000$; independently verified in Python; not human-refereed.
