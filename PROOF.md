# Explicit Universal Constant, Stretched-Exponential Tail Bounds, Sharp Asymptotics, and Breakdown of Exponential Moments for Gaps Between Reduced Residues (Erdős Problem #220)

## 1. Statement of the Problem and Summary of Results

For an integer $n \ge 2$, let
$$1 = a_1 < a_2 < \cdots < a_{\phi(n)} = n - 1$$
be the reduced residues (totatives) modulo $n$, i.e., the integers $1 \le m < n$ with $\gcd(m, n) = 1$. Set $a_{\phi(n)+1} = n + 1$ so that the cyclic gaps are $d_k = a_{k+1} - a_k$ ($1 \le k \le \phi(n)$), with wrap-around gap $d_{\phi(n)} = 2$ for every $n \ge 2$. Write $\delta(n) := \phi(n)/n \in (0, 1]$ and, for any real $\gamma \ge 1$, define the non-cyclic and cyclic gap power sums
$$S_\gamma(n) := \sum_{k=1}^{\phi(n)-1} (a_{k+1} - a_k)^\gamma, \qquad F_\gamma(n) := \sum_{k=1}^{\phi(n)} (a_{k+1} - a_k)^\gamma,$$
with the convention $S_\gamma(1) = S_\gamma(2) = 0$ and $F_\gamma(1) = 1$, so $F_\gamma(n) = S_\gamma(n) + 2^\gamma$ for all $n \ge 2$. Also define the normalized moment ratio
$$R_\gamma(n) := \frac{\phi(n)^{\gamma - 1}}{n^\gamma} F_\gamma(n) = \frac{\delta(n)^{\gamma - 1}}{n} F_\gamma(n)$$
and, for every integer $h \ge 1$, the empty-window count
$$N(n; h) := \#\bigl\{x \in \mathbb{Z}/n\mathbb{Z} : \gcd(x + j, n) > 1 \text{ for all } 1 \le j \le h\bigr\}.$$

**Erdős Problem #220** (posed by Erdős in 1940 and cataloged as Problem B40 in Guy's collection) asks whether $S_2(n) \ll n^2/\phi(n)$ for all $n \ge 1$. **The printed problem was solved affirmatively by Montgomery and Vaughan (1986)**, who proved that $S_\gamma(n) \ll_\gamma n^\gamma/\phi(n)^{\gamma-1}$ for every real $\gamma \ge 1$.

### What Was Known (Opened Sources)

- **Hooley (1963, 1965)** proved $F_\gamma(n) \ll_\gamma n^\gamma/\phi(n)^{\gamma-1}$ for $1 \le \gamma < 2$, proved $F_2(n) \ll n \log\log n$, and studied the limiting exponential distribution of normalized gaps.
- **Hausman and Shapiro (1973)** derived the explicit divisor formula for the variance of the number of reduced residues in an interval of length $h$.
- **Montgomery and Vaughan (1986)** (*Ann. of Math.* 123, 311–333) proved Erdős Problem #220 for every $\gamma \ge 1$ via high central moments $M_k(q, h)$ and exponential sums, yielding polynomial tail decay $N(n; h)/n \ll_k (h\delta)^{-k/2}$ with implied constants that are not computed. A Lean 4 formalization of the existential bound $\exists C > 0$ was completed in `plby/lean-proofs` (`https://github.com/plby/lean-proofs/blob/main/src/latest/ErdosProblems/Erdos220.lean`).
- **Aryan (2013/2014)** (`https://arxiv.org/abs/1302.2296`) extended Montgomery–Vaughan's method to $k$-tuples of reduced residues.
- **Banks, Ford, and Tao (2023/2025)** (`https://arxiv.org/abs/1908.08613`) analyzed maximal gaps in a random prime-sieve model connected to Granville's constant $2e^{-\gamma}$.
- **Bloom and Kuperberg (2025/2026)** (`https://arxiv.org/abs/2312.09021`) proved near-optimal upper bounds for odd moments $M_k(q, h)$ of reduced residues in short intervals.
- Recent December 2026 preprints/repositories treat complementary directions: `xiao-qiu-qiu/reduced-residues-poisson-lean` (`https://github.com/xiao-qiu-qiu/reduced-residues-poisson-lean`) proves total variation bounds $d_{\mathrm{TV}}(X_H, \mathrm{Pois}(\lambda)) \le 4 a \min(1, \lambda)$ with $a = \prod_{p\mid Q, p > H}(1 - 1/p)$ (which degenerates to $a = 1$ for $H \ge p_{\max}(Q)$ and cannot be summed over $H$ to recover Erdős #220); Keraitis (`https://doi.org/10.5281/zenodo.25292739`) studies lattice Edgeworth expansions modulo the primorial up to $h$; Nouar (`https://doi.org/10.5281/zenodo.25109588`, `https://github.com/nouar-nour-eddine/fourth-moment-lean4`) proves fourth-moment asymptotics for short-interval counts; Wakid (`https://doi.org/10.5281/zenodo.25539728`) establishes mixed gap-product asymptotics at lag $h$ for primorials; Balsa (`bhidf1`, `https://github.com/davidbp87-droid/erdos-220-totative-gap-ratio-records-1021020`) computed ratio records up to $1{,}021{,}020$; and Ameztoy (`ky67my`) proved exact $S_2(n)$ identities for two rough families.

None of these works establishes an explicit universal constant $C$ in Erdős Problem #220, a uniform exponential-plus-stretched-exponential empty-window upper bound valid for all $n$ and $h$ without exponential sums, or the breakdown of the exponential moment generating function of normalized gaps at $\theta > e^\gamma/2$.

### Main Results of This Work

All four theorems below are proved completely from first principles (zero exponential sums, zero character sums, zero large sieve, and zero black-box sieve theorems). Only Theorem 4 invokes the classical Prime Number Theorem and Mertens' third theorem to evaluate the exact asymptotic constant $e^\gamma/2$.

**Theorem 1 (Uniform Exponential-plus-Stretched-Exponential Tail Bound).**
1. *(Explicit version, proved by hand + finite prime arithmetic up to $15{,}000$)*: For every integer $n \ge 1$ and every integer $h \ge 10^{20}$,
   $$\frac{N(n; h)}{n} \le \exp\bigl(-0.20\, h\,\delta(n)\bigr) + \frac{e^{-2}}{h^2}.$$
   Moreover, for every integer $n \ge 1$ and every integer $h \ge 10^{80}$,
   $$\frac{N(n; h)}{n} \le \exp\bigl(-0.20\, h\,\delta(n)\bigr) + 8\exp\bigl(-0.019\, h^{1/18}\bigr).$$
2. *(Sharp-rate version, proved by hand)*: For every $\epsilon \in (0, 1/2)$, there exist constants $\kappa(\epsilon) > 0$, $c(\epsilon) > 0$, and $H(\epsilon) \ge 1$, computable in principle from the proof but not evaluated here, such that for every integer $n \ge 1$ and every integer $h \ge H(\epsilon)$,
   $$\frac{N(n; h)}{n} \le \exp\bigl(-(1 - \epsilon)\, h\,\delta(n)\bigr) + \exp\bigl(-c(\epsilon)\, h^{\kappa(\epsilon)}\bigr).$$

**Theorem 2 (Explicit Universal Constant for Erdős Problem #220 and All $\gamma \ge 1$).**
*(Proved by hand + finite prime arithmetic up to $15{,}000$)*: For every integer $n \ge 1$,
$$\sum_{k=1}^{\phi(n)-1} (a_{k+1} - a_k)^2 \le \sum_{k=1}^{\phi(n)} (a_{k+1} - a_k)^2 \le 85\,\frac{n^2}{\phi(n)}.$$
More generally, for every real $\gamma \ge 1$, Theorem 1(1) yields an explicit constant $C(\gamma) > 0$ such that $S_\gamma(n) \le F_\gamma(n) \le C(\gamma)\, n^\gamma/\phi(n)^{\gamma-1}$ for all $n \ge 1$.

**Theorem 3 (Sharp Asymptotic Constant $\Gamma(\gamma+1)$ and Exponential Limiting Law).**
*(Proved by hand)*: Along any sequence of integers $n$ with $\delta(n) = \phi(n)/n \to 0$:
1. For every real $t > 0$,
   $$\lim_{\delta(n) \to 0} \frac{N(n; \lfloor t/\delta(n) \rfloor)}{n} = e^{-t} \qquad\text{and}\qquad \lim_{\delta(n) \to 0} \frac{1}{\phi(n)}\#\left\{1 \le k \le \phi(n) : d_k > \frac{t}{\delta(n)}\right\} = e^{-t}.$$
2. For every real $\gamma \ge 1$,
   $$\lim_{\delta(n) \to 0} \frac{\phi(n)^{\gamma - 1}}{n^\gamma} S_\gamma(n) = \lim_{\delta(n) \to 0} \frac{\phi(n)^{\gamma - 1}}{n^\gamma} F_\gamma(n) = \Gamma(\gamma + 1).$$
In particular, any universal constant $C$ in Erdős Problem #220 satisfies $C \ge 2$.

**Theorem 4 (Failure of Negative Correlation and Breakdown of Exponential Moments at $\theta > e^\gamma/2$).**
*(Proved by hand)*: Let $P_k = \prod_{i=1}^k p_i$ be the $k$-th primorial, $\delta_k = \phi(P_k)/P_k$, and let $\gamma = 0.5772156649\ldots$ denote the Euler–Mascheroni constant (so $e^\gamma/2 = 0.8905362089\ldots < 1$).
1. For every sequence of integers $h_k$ satisfying $h_k / (\log p_k)^2 \to \infty$ and $\log h_k / \log p_k \to 0$ (for example $h_k = \lfloor (\log p_k)^3 \rfloor$),
   $$\frac{N(P_k; h_k)}{P_k} \ge \exp\left(-\left(\frac{e^\gamma}{2} + o(1)\right) h_k \delta_k\right) \qquad (k \to \infty).$$
   In particular, for all sufficiently large $k$, $N(P_k; h_k) > P_k (1 - \delta_k)^{h_k}$, so the naive negative-correlation inequality $N(n; h) \le n(1 - \delta(n))^h$ fails for large primorials.
2. Although every polynomial moment of $\delta(n) d_k$ converges to that of $\mathrm{Exp}(1)$ (Theorem 3), the exponential moment generating function diverges strictly below the $\mathrm{Exp}(1)$ radius of convergence $\theta = 1$: for every real $\theta > e^\gamma/2$,
   $$\lim_{k \to \infty} \frac{1}{\phi(P_k)} \sum_{j=1}^{\phi(P_k)} \exp\bigl(\theta\, \delta(P_k)\, d_j\bigr) = +\infty.$$
3. By contrast (for squarefree $n$ of this kind the bound on $F_2$ below also follows from the exact formula for $S_2(n)$ in Ameztoy's note `ky67my` of 28 December 2026), for every rough modulus $n \ge 2$ whose least prime factor satisfies $p_{\min}(n) > \omega(n)$, one has $N(n; h) \le n(1-\delta(n))^h$ for all $h \ge 1$, $F_2(n) \le (2 - \delta(n)) n^2/\phi(n)$, and
   $$\frac{1}{\phi(n)} \sum_{j=1}^{\phi(n)} \exp\bigl(\theta\, \delta(n)\, d_j\bigr) \le \frac{1}{1 - \theta} < \infty \qquad \text{for every } \theta \in (0, 1).$$

---

## 2. Exact Reductions and Layer-Cake Identities

**Lemma 1.1 (Radical reduction).**
*For every integer $n \ge 2$, let $r = \mathrm{rad}(n) = \prod_{p \mid n} p$ be its squarefree kernel. Then $\delta(n) = \delta(r)$, $N(n; h)/n = N(r; h)/r$ for all $h \ge 1$, and $F_\gamma(n)/n = F_\gamma(r)/r$ and $R_\gamma(n) = R_\gamma(r)$ for all $\gamma \ge 1$.*

*Proof.* Since $\gcd(m, n) = 1 \iff \gcd(m, r) = 1$, the indicator $\mathbf{1}_{\gcd(m, n) = 1}$ is $r$-periodic. Thus the cyclic gap multiset of $n$ consists of $n/r$ exact copies of the cyclic gap multiset of $r$, and every empty window modulo $r$ lifts to $n/r$ empty windows modulo $n$. Dividing by $n$ gives all stated equalities. $\square$

By Lemma 1.1, to prove Theorems 1 and 2 for all $n \ge 2$ it suffices to consider **squarefree** integers $n \ge 2$ (and check $n = 1$ trivially).

**Lemma 1.2 (Layer-cake identities for $F_\gamma$ and the exponential MGF).**
*Let $n \ge 2$. Then:*
1. *For every integer $h \ge 1$, $N(n; h) = \sum_{k=1}^{\phi(n)} \max(d_k - h, 0)$.*
2. *For every real $\gamma \ge 1$, setting $\Delta^2_\gamma(h) := (h+1)^\gamma - 2h^\gamma + (h-1)^\gamma \ge 0$,*
   $$F_\gamma(n) = n + \sum_{h=1}^{\infty} \Delta^2_\gamma(h)\, N(n; h).$$
   *In particular, $F_2(n) = n + 2 \sum_{h=1}^{\infty} N(n; h)$.*
3. *For every real $x > 1$,*
   $$\sum_{k=1}^{\phi(n)} x^{d_k} = \phi(n) + (x - 1) n + (x - 1)^2 \sum_{h=1}^{\infty} x^{h-1} N(n; h).$$

*Proof.*
(1) Partition $\mathbb{Z}/n\mathbb{Z}$ into the $\phi(n)$ half-open cyclic intervals $[a_k, a_{k+1})$ of lengths $d_k$. For $x \in [a_k, a_{k+1})$, the window $\{x+1, \dots, x+h\}$ contains no totative if and only if $x + h < a_{k+1}$, i.e., $a_k \le x \le a_{k+1} - h - 1$. The number of such integers $x$ is $\max(d_k - h, 0)$. Summing over $k$ yields (1).

(2) For any integer $d \ge 1$, we claim $d^\gamma = d + \sum_{h=1}^{d-1} \Delta^2_\gamma(h)(d - h)$. At $d = 1$ both sides equal $1$. Passing from $d$ to $d + 1$, the increment of the right-hand side is
$$1 + \sum_{h=1}^{d} \Delta^2_\gamma(h) = 1 + \bigl((d+1)^\gamma - d^\gamma - (1^\gamma - 0^\gamma)\bigr) = (d+1)^\gamma - d^\gamma,$$
establishing the claim by induction. Summing over $d = d_k$ ($1 \le k \le \phi(n)$), using $\sum d_k = n$ and (1), yields (2). Convexity of $t \mapsto t^\gamma$ on $[0, \infty)$ gives $\Delta^2_\gamma(h) \ge 0$. For $\gamma = 2$, $\Delta^2_2(h) = 2$.

(3) Similarly, $x^d = 1 + (x-1)d + (x-1)^2 \sum_{h=1}^{d-1} x^{h-1}(d - h)$ holds at $d = 1$, and its increment from $d$ to $d+1$ is $(x-1) + (x-1)^2 \sum_{h=1}^d x^{h-1} = (x-1) + (x-1)(x^d - 1) = x^{d+1} - x^d$. Summing over $d = d_k$ gives (3). $\square$

---

## 3. Exact Variance Bound and Chebyshev Estimate

Let $n \ge 2$ be squarefree, let $X \in \mathbb{Z}/n\mathbb{Z}$ be uniformly random, and let $X_h := \sum_{j=1}^h \mathbf{1}_{\gcd(X+j, n) = 1}$ be the number of totatives in $(X, X+h]$, so $\mathbb{E}[X_h] = h \delta(n)$ and $N(n; h)/n = \mathbb{P}(X_h = 0)$.

**Lemma 2.1 (Variance formula and upper bound; cf. Hausman–Shapiro 1973, Montgomery–Vaughan 1986).**
*For every squarefree $n \ge 2$ and every integer $h \ge 1$, with $h_m := (h \bmod m)\bigl(m - (h \bmod m)\bigr)$,*
$$\mathrm{Var}(X_h) = \delta(n)^2 \sum_{m \mid n} \frac{h_m}{\phi(m)^2} \prod_{p \mid (n/m)} \left(1 - \frac{1}{(p-1)^2}\right) \le h\,\delta(n)\bigl(1 - \delta(n)\bigr).$$

*Proof.* Write $e(t) := e^{2\pi i t}$. The indicator $\mathbf{1}_{\gcd(m, n) = 1}$ has the exact finite Fourier expansion
$$\mathbf{1}_{\gcd(m, n) = 1} = \sum_{d \mid \gcd(m, n)} \mu(d) = \sum_{d \mid n} \frac{\mu(d)}{d} \sum_{b=0}^{d-1} e\!\left(\frac{bm}{d}\right) = \delta(n) \sum_{r \mid n} \frac{\mu(r)}{\phi(r)} \sum_{\substack{1 \le a \le r \\ (a, r) = 1}} e\!\left(\frac{am}{r}\right),$$
since grouping reduced fractions $a/r = b/d$ gives $\sum_{r \mid d \mid n} \mu(d)/d = \frac{\mu(r)}{r} \prod_{p \mid (n/r)} (1 - 1/p) = \delta(n) \mu(r)/\phi(r)$. Subtracting the $r = 1$ term $\delta(n)$, summing $m = X + 1, \dots, X + h$, and applying Parseval's identity over $X \in \mathbb{Z}/n\mathbb{Z}$ (the frequencies $a/r$ with $r \mid n$, $1 \le a \le r$, $(a, r) = 1$ are pairwise distinct mod $1$), we obtain
$$\mathrm{Var}(X_h) = \delta(n)^2 \sum_{\substack{r \mid n \\ r > 1}} \frac{1}{\phi(r)^2} g_h(r), \qquad g_h(r) := \sum_{\substack{1 \le a \le r \\ (a, r) = 1}} \left|\sum_{j=1}^h e\!\left(\frac{aj}{r}\right)\right|^2.$$
For any divisor $m \mid n$, write $h = q m + s$ with $0 \le s < m$. By Parseval modulo $m$,
$$\sum_{a=0}^{m-1} \left|\sum_{j=1}^h e\!\left(\frac{aj}{m}\right)\right|^2 = m\bigl(s(q+1)^2 + (m-s)q^2\bigr) = h^2 + s(m - s) = h^2 + h_m.$$
Removing $a = 0$ (which contributes $h^2$) gives $\sum_{r \mid m,\, r > 1} g_h(r) = h_m$ (note $h_1 = 0$). By Möbius inversion, $g_h(r) = \sum_{m \mid r} \mu(r/m) h_m$ for all $r \mid n$ (including $r = 1$, where both sides are $0$). Substituting into the variance formula and interchanging summations (using $\phi(m k) = \phi(m)\phi(k)$ since $n$ is squarefree) yields
$$\mathrm{Var}(X_h) = \delta(n)^2 \sum_{m \mid n} \frac{h_m}{\phi(m)^2} \sum_{k \mid (n/m)} \frac{\mu(k)}{\phi(k)^2} = \delta(n)^2 \sum_{m \mid n} \frac{h_m}{\phi(m)^2} \prod_{p \mid (n/m)} \left(1 - \frac{1}{(p-1)^2}\right).$$
Notice that every factor $1 - (p-1)^{-2}$ is nonnegative ($0$ for $p = 2$, strictly positive for $p \ge 3$). Hence every coefficient of $h_m$ is nonnegative. Moreover, for every $m \ge 2$ and $h \ge 1$, we claim $h_m \le h (m - 1) = h \cdot (1)_m$:
- If $h < m$, then $s = h$, so $h_m = h(m - h) \le h(m - 1)$.
- If $h \ge m$, then $h_m = s(m - s) \le m^2/4 \le m(m - 1) \le h(m - 1)$ (since $m \ge 2 \implies 3m \ge 4$).

And for $m = 1$, $h_1 = 0 = h \cdot (1)_1$. Comparing term-by-term with $h = 1$ gives
$$\mathrm{Var}(X_h) \le h\,\mathrm{Var}(X_1) = h\,\delta(n)\bigl(1 - \delta(n)\bigr). \qquad \square$$

**Corollary 2.2 (Chebyshev empty-window bound).**
*For every integer $n \ge 1$ and every integer $h \ge 1$,*
$$\frac{N(n; h)}{n} \le \min\left(1 - \delta(n),\ \frac{1 - \delta(n)}{h\,\delta(n)}\right).$$

*Proof.* For $n = 1$, $N(1; h) = 0$ and $\delta(1) = 1$, so both sides equal $0$. For $n \ge 2$, by Lemma 1.1 assume $n$ is squarefree. Trivially $\{X_h = 0\} \subseteq \{X_1 = 0\}$, so $\mathbb{P}(X_h = 0) \le 1 - \delta(n)$. By Chebyshev's inequality and Lemma 2.1,
$$\mathbb{P}(X_h = 0) \le \mathbb{P}\bigl(|X_h - h\delta(n)| \ge h\delta(n)\bigr) \le \frac{\mathrm{Var}(X_h)}{(h\delta(n))^2} \le \frac{1 - \delta(n)}{h\delta(n)}. \qquad \square$$

---

## 4. Negative Association for Rough Primes ($p > h$)

We say that a real random vector $\mathbf{W} = (W_1, \dots, W_m)$ is **negatively associated (NA)** if for every pair of disjoint index sets $I, J \subseteq \{1, \dots, m\}$ and all coordinatewise nondecreasing bounded functions $f: \mathbb{R}^{|I|} \to \mathbb{R}$ and $g: \mathbb{R}^{|J|} \to \mathbb{R}$,
$$\mathbb{E}\bigl[f(\mathbf{W}_I)\, g(\mathbf{W}_J)\bigr] \le \mathbb{E}\bigl[f(\mathbf{W}_I)\bigr]\,\mathbb{E}\bigl[g(\mathbf{W}_J)\bigr].$$

**Lemma 3.1 (Negative association for primes exceeding $h$).**
*Let $h \ge 1$, let $A \subseteq \{1, \dots, h\}$ be any subset of cardinality $u = |A|$, and let $v \ge 1$ be any squarefree integer all of whose prime factors satisfy $p > h$. For $Y$ uniform in $\mathbb{Z}/v\mathbb{Z}$,*
$$\mathbb{P}_{Y \bmod v}\Bigl(\forall j \in A,\ \gcd(Y + j, v) > 1\Bigr) \le \left(1 - \frac{\phi(v)}{v}\right)^u \le \exp\left(-u\,\frac{\phi(v)}{v}\right).$$

*Proof.* If $u = 0$ both sides equal $1$. If $v = 1$ and $u \ge 1$, the probability is $0 \le 0^u \le e^{-u}$. Assume $u \ge 1$ and $v = p_1 \cdots p_r$ ($r \ge 1$) with $p_i > h$. By the Chinese Remainder Theorem (CRT), the residues $Y \bmod p_i$ ($1 \le i \le r$) are mutually independent and uniform on $\mathbb{Z}/p_i\mathbb{Z}$. For each $i \in \{1, \dots, r\}$ and $j \in A$, set $Z_j^{(i)} := \mathbf{1}_{p_i \mid Y + j} \in \{0, 1\}$.

1. *Each vector $\mathbf{Z}^{(i)} = (Z_j^{(i)})_{j \in A}$ is NA:* Because $A \subseteq \{1, \dots, h\}$ and $p_i > h$, distinct elements of $A$ lie in distinct residue classes modulo $p_i$, so $\sum_{j \in A} Z_j^{(i)} \le 1$ deterministically. For disjoint $I, J \subseteq A$ and nondecreasing $f, g$, define $\tilde f = f - f(\mathbf{0}) \ge 0$ and $\tilde g = g - g(\mathbf{0}) \ge 0$. Whenever $\tilde f(\mathbf{Z}_I^{(i)}) > 0$, some coordinate in $I$ equals $1$, forcing $\mathbf{Z}_J^{(i)} = \mathbf{0}$ and hence $\tilde g(\mathbf{Z}_J^{(i)}) = 0$. Thus $\tilde f(\mathbf{Z}_I^{(i)})\tilde g(\mathbf{Z}_J^{(i)}) = 0$ identically, so
   $$\mathrm{Cov}\bigl(f(\mathbf{Z}_I^{(i)}), g(\mathbf{Z}_J^{(i)})\bigr) = \mathbb{E}[\tilde f \tilde g] - \mathbb{E}[\tilde f]\mathbb{E}[\tilde g] = -\mathbb{E}[\tilde f]\mathbb{E}[\tilde g] \le 0.$$

2. *Independent unions preserve NA:* If $\mathbf{X}$ and $\mathbf{Y}$ are independent NA vectors, then $(\mathbf{X}, \mathbf{Y})$ is NA. Indeed, for disjoint $I = I_1 \cup I_2$ and $J = J_1 \cup J_2$ and nondecreasing $f, g$, conditioning on $\mathbf{Y}$ and applying NA of $\mathbf{X}$ yields
   $$\mathbb{E}\bigl[f(\mathbf{X}_{I_1}, \mathbf{Y}_{I_2})\, g(\mathbf{X}_{J_1}, \mathbf{Y}_{J_2}) \mid \mathbf{Y}\bigr] \le F(\mathbf{Y}_{I_2})\, G(\mathbf{Y}_{J_2}),$$
   where $F(\mathbf{y}_{I_2}) := \mathbb{E}_{\mathbf{X}}[f(\mathbf{X}_{I_1}, \mathbf{y}_{I_2})]$ and $G(\mathbf{y}_{J_2}) := \mathbb{E}_{\mathbf{X}}[g(\mathbf{X}_{J_1}, \mathbf{y}_{J_2})]$ remain coordinatewise nondecreasing in $\mathbf{y}$. Taking $\mathbb{E}_{\mathbf{Y}}$ and applying NA of $\mathbf{Y}$ gives $\mathbb{E}[fg] \le \mathbb{E}[F]\mathbb{E}[G] = \mathbb{E}[f]\mathbb{E}[g]$. By induction on $r$, the joint array $(\mathbf{Z}^{(1)}, \dots, \mathbf{Z}^{(r)})$ is NA.

3. *Disjoint nondecreasing functions preserve NA:* For each $j \in A$, let $M_j := \max_{1 \le i \le r} Z_j^{(i)} = \mathbf{1}_{\gcd(Y+j, v) > 1}$. Each $M_j$ is a nondecreasing function of the $j$-th column $(Z_j^{(1)}, \dots, Z_j^{(r)})$, and these columns are pairwise disjoint across $j \in A$. Hence $(M_j)_{j \in A}$ is NA.

Finally, by induction on $|A| = u$ (splitting $A$ into $A \setminus \{j_0\}$ and $\{j_0\}$, noting that $\prod_{j \in A \setminus \{j_0\}} M_j \ge 0$ and $M_{j_0}$ are nondecreasing),
$$\mathbb{P}\Bigl(\forall j \in A,\ \gcd(Y+j, v) > 1\Bigr) = \mathbb{E}\left[\prod_{j \in A} M_j\right] \le \prod_{j \in A} \mathbb{E}[M_j] = \left(1 - \prod_{i=1}^r \left(1 - \frac{1}{p_i}\right)\right)^u = \left(1 - \frac{\phi(v)}{v}\right)^u.$$
Since $1 - t \le e^{-t}$ for all $t \in \mathbb{R}$, the second inequality follows immediately. $\square$

**Corollary 3.2 (Rough moduli).**
*For every integer $n \ge 2$ and every $1 \le h < p_{\min}(n)$, we have $N(n; h) \le n(1 - \delta(n))^h$. If $n \ge 2$ satisfies $p_{\min}(n) > \omega(n)$, then $N(n; h) \le n(1 - \delta(n))^h$ holds for every $h \ge 1$, whence:*
1. $F_2(n) \le \bigl(2 - \delta(n)\bigr) n^2/\phi(n)$;
2. *for every $\theta \in (0, 1)$,*
   $$\frac{1}{\phi(n)} \sum_{k=1}^{\phi(n)} \exp\bigl(\theta\,\delta(n)\, d_k\bigr) \le \frac{1}{1 - \theta}.$$

*Proof.* Apply Lemma 3.1 to $v = \mathrm{rad}(n)$ and $A = \{1, \dots, h\}$ whenever $h < p_{\min}(n)$. If $p_{\min}(n) > \omega(n)$, then in any block of $\omega(n) + 1$ consecutive integers each prime dividing $n$ divides at most one integer, so at least one integer in the block is coprime to $n$; hence $N(n; h) = 0 \le n(1-\delta(n))^h$ for all $h \ge \omega(n) + 1$ as well.

By Lemma 1.2(2), $F_2(n) \le n + 2n \sum_{h=1}^\infty (1 - \delta)^h = n(1 + 2(1-\delta)/\delta) = (2 - \delta) n^2/\phi(n)$. For (2), set $x = e^{\theta \delta}$ with $\theta \in (0, 1)$. Since $1 - \delta \le e^{-\delta}$, we have $(1-\delta) x \le e^{-(1-\theta)\delta} < 1$. Substituting $N(n; h) \le n(1-\delta)^h$ into Lemma 1.2(3) gives
$$\frac{1}{\phi(n)} \sum_{k=1}^{\phi(n)} x^{d_k} \le 1 + \frac{x-1}{\delta} + \frac{(x-1)^2 (1-\delta)}{\delta(1 - (1-\delta)x)} = 1 + \frac{x - 1}{1 - (1-\delta)x} = \frac{\delta x}{1 - (1-\delta)x} = \frac{\delta}{e^{-\theta\delta} - (1-\delta)}.$$
Since $e^{-\theta \delta} \ge 1 - \theta \delta$, the denominator is at least $(1 - \theta)\delta$, proving (2). $\square$

---

## 5. Self-Contained Explicit Chebyshev and Mertens Estimates

To avoid relying on any external prime-number tables or unverified explicit constants, we prove all required prime-sum inequalities directly from scratch.

**Lemma 4.1 (Chebyshev upper bound).**
*For every real $x \ge 1$, $\vartheta(x) := \sum_{p \le x} \log p \le (\log 4)\, x$.*

*Proof.* By induction on $n = \lfloor x \rfloor$. For $n = 1, 2$, $\vartheta(1) = 0 \le \log 4$ and $\vartheta(2) = \log 2 \le 2\log 4$. For even $n = 2m \ge 4$, $\vartheta(2m) = \vartheta(2m-1) \le (2m-1)\log 4 < 2m \log 4$. For odd $n = 2m+1$ ($m \ge 1$), every prime $p \in (m+1, 2m+1]$ divides $\binom{2m+1}{m}$, and $\binom{2m+1}{m} = \binom{2m+1}{m+1} \le \frac{1}{2}\sum_{k=0}^{2m+1} \binom{2m+1}{k} = 4^m$. Hence $\vartheta(2m+1) - \vartheta(m+1) \le \log\binom{2m+1}{m} \le m\log 4$, and the induction hypothesis at $m+1$ gives $\vartheta(2m+1) \le (2m+1)\log 4$. $\square$

**Lemma 4.2 (Factorial integral bounds).**
*For every integer $n \ge 1$, $n\log n - n + 1 \le \log(n!) \le n\log n - n + \log n + 1$.*

*Proof.* Since $t \mapsto \log t$ is increasing on $[1, \infty)$, $\int_1^n \log t\,dt \le \sum_{k=2}^n \log k \le \log n + \int_1^n \log t\,dt$, and $\int_1^n \log t\,dt = n\log n - n + 1$. $\square$

**Lemma 4.3 (Explicit Mertens' first theorem).**
*For every real $x \ge 100$,*
$$\log x - 1.80 \le \sum_{p \le x} \frac{\log p}{p} \le \log x + 0.45.$$

*Proof.* Set $n = \lfloor x \rfloor \ge 100$. By Legendre's formula, $\log(n!) = \sum_{p \le n} (\sum_{k \ge 1} \lfloor n/p^k \rfloor) \log p$.
- *Upper bound:* Retaining only $k = 1$ and using $\lfloor n/p \rfloor > n/p - 1$ gives $\log(n!) \ge n \sum_{p \le n} \frac{\log p}{p} - \vartheta(n)$. Dividing by $n$ and applying Lemmas 4.1 and 4.2 yields
  $$\sum_{p \le x} \frac{\log p}{p} \le \log n - 1 + \frac{\log n + 1}{n} + \log 4 \le \log x + (\log 4 - 1) + \frac{\log 100 + 1}{100} < \log x + 0.4424 < \log x + 0.45.$$
- *Lower bound:* Using $\sum_{k \ge 1} \lfloor n/p^k \rfloor \le \frac{n}{p-1} = \frac{n}{p} + \frac{n}{p(p-1)}$ gives $\sum_{p \le n} \frac{\log p}{p} \ge \frac{\log(n!)}{n} - \sum_{p \ge 2} \frac{\log p}{p(p-1)}$. Split the tail at $p = 200$: direct exact-interval evaluation over the $46$ primes $p \le 200$ (verified by both scripts) gives $\sum_{p \le 200} \frac{\log p}{p(p-1)} < 0.7508$, and since $t \mapsto \frac{\log t}{t(t-1)}$ is decreasing on $t \ge 3$,
  $$\sum_{p > 200} \frac{\log p}{p(p-1)} \le \int_{200}^{\infty} \frac{\log t}{t(t-1)}\,dt \le \frac{200}{199}\int_{200}^\infty \frac{\log t}{t^2}\,dt = \frac{\log 200 + 1}{199} < 0.0317.$$
  Hence $\sum_{p \ge 2} \frac{\log p}{p(p-1)} < 0.7825$. Since $n > x - 1 \ge 99$, $\log n = \log x + \log(n/x) \ge \log x - \frac{1}{99}$. By Lemma 4.2, $\frac{\log(n!)}{n} \ge \log n - 1 \ge \log x - 1 - \frac{1}{99}$. Thus
  $$\sum_{p \le x} \frac{\log p}{p} \ge \log x - 1 - \frac{1}{99} - 0.7825 > \log x - 1.7926 > \log x - 1.80. \qquad \square$$

**Lemma 4.4 (Explicit Mertens' second theorem, reciprocal squares, and Euler products).**
1. *For all real $100 \le a < b$,*
   $$\left|\sum_{a < p \le b} \frac{1}{p} - \log\left(\frac{\log b}{\log a}\right)\right| \le \frac{2.25}{\log a}.$$
2. *For all real $y \ge 1000$,*
   $$\sum_{p > y} \frac{1}{p^2} \le \frac{3.0}{y \log y} \qquad\text{and}\qquad \sum_{p > y} \frac{1}{p(p-1)} \le \frac{3.1}{y \log y}.$$
3. *For all real $1000 \le a < b$,*
   $$\prod_{a < p \le b} \left(1 - \frac{1}{p}\right) \ge \frac{\log a}{\log b}\exp\left(-\frac{2.25}{\log a} - \frac{3.1}{a \log a}\right).$$
4. *For all real $y \ge 10{,}000$,*
   $$\prod_{p \le y} \left(1 - \frac{1}{p}\right) \ge \frac{0.43}{\log y}.$$

*Proof.*
(1) Put $S(t) := \sum_{p \le t} \frac{\log p}{p} = \log t + R(t)$, where $-1.80 \le R(t) \le 0.45$ for all $t \ge 100$ by Lemma 4.3. By exact Abel summation (comparing the coefficient of each prime $p \le b$ on both sides),
$$\sum_{a < p \le b} \frac{1}{p} = \frac{S(b)}{\log b} - \frac{S(a)}{\log a} + \int_a^b \frac{S(t)}{t (\log t)^2}\,dt = \log\!\left(\frac{\log b}{\log a}\right) + \frac{R(b)}{\log b} - \frac{R(a)}{\log a} + \int_a^b \frac{R(t)}{t(\log t)^2}\,dt.$$
Since $\int_a^b \frac{dt}{t(\log t)^2} = \frac{1}{\log a} - \frac{1}{\log b}$, the error is at most $\frac{0.45}{\log b} + \frac{1.80}{\log a} + 0.45\bigl(\frac{1}{\log a} - \frac{1}{\log b}\bigr) = \frac{2.25}{\log a}$, and at least $-\frac{1.80}{\log b} - \frac{0.45}{\log a} - 1.80\bigl(\frac{1}{\log a} - \frac{1}{\log b}\bigr) = -\frac{2.25}{\log a}$.

(2) By Abel summation on $\vartheta(t)$ for $Y > y$,
$$\sum_{y < p \le Y} \frac{1}{p^2} = \frac{\vartheta(Y)}{Y^2 \log Y} - \frac{\vartheta(y)}{y^2 \log y} + \int_y^Y \vartheta(t)\frac{2\log t + 1}{t^3(\log t)^2}\,dt.$$
Letting $Y \to \infty$ and applying Lemma 4.1 ($\vartheta(t) \le (\log 4)t$) yields
$$\sum_{p > y} \frac{1}{p^2} \le (\log 4)\frac{2 + 1/\log y}{\log y} \int_y^\infty \frac{dt}{t^2} = \frac{(\log 4)(2 + 1/\log y)}{y \log y}.$$
For $y \ge 1000$, $(\log 4)(2 + 1/\log 1000) < 2.974 < 3.0$. Since $p > 1000 \implies \frac{1}{p(p-1)} \le \frac{1001}{1000}\frac{1}{p^2}$, the second inequality follows with $3.0 \times 1.001 < 3.1$.

(3) Using $-\log(1 - x) = \sum_{k=1}^\infty \frac{x^k}{k} \le x + \frac{x^2}{1-x}$ at $x = 1/p$ gives $\log(1 - 1/p) \ge -\frac{1}{p} - \frac{1}{p(p-1)}$. Summing over $a < p \le b$ and applying (1) and (2) proves (3).

(4) Direct exact rational computation over the $1{,}229$ primes $p \le 10{,}000$ (verified in both scripts) gives $\prod_{p \le 10000}(1 - 1/p) = 0.0608846\ldots > 0.06088$. For $y = 10{,}000$, $0.06088 \log(10000) > 0.56 > 0.43$. For $y > 10{,}000$, multiplying by (3) with $a = 10{,}000$, $b = y$ gives
$$\prod_{p \le y}\left(1 - \frac{1}{p}\right) \ge \frac{0.06088 \log(10000) \exp\bigl(-2.25/\log 10000 - 3.1/(10000\log 10000)\bigr)}{\log y} > \frac{0.439}{\log y} > \frac{0.43}{\log y}. \qquad \square$$

---

## 6. Multi-Block Bonferroni (Dyadic Brun) Lower and Upper Sieves

**Lemma 5.1 (Multi-block Bonferroni sieve).**
*Let $s_0 = P_1 P_2 \cdots P_R$ be a factorization of a squarefree integer $s_0 \ge 1$ into pairwise coprime integers $P_j = \prod_{p \in Q_j} p$ ($1 \le j \le R$), and set $\delta_0 := \prod_{p \mid s_0}(1 - 1/p)$. Fix integers $b_1, \dots, b_R \ge 1$, and mark a subset $\mathcal{E} \subseteq \{1, \dots, R\}$ of blocks as "exact" (where no truncation is applied; for $j \notin \mathcal{E}$ truncate at $2 b_j$). For each $j \notin \mathcal{E}$, put*
$$S_j := \sum_{p \in Q_j} \frac{1}{p}, \qquad \delta_j := \prod_{p \in Q_j}\left(1 - \frac{1}{p}\right), \qquad \tau_j := \frac{1}{\delta_j}\sum_{k = 2b_j}^{\infty} \frac{S_j^k}{k!}, \qquad T_j := \sum_{k=0}^{\min(2b_j, |Q_j|)} \binom{|Q_j|}{k},$$
*and for $j \in \mathcal{E}$ put $\tau_j := 0$ and $T_j := 2^{|Q_j|}$. Let $R_{\mathrm{ne}} := R - |\mathcal{E}|$ be the number of non-exact blocks. Then for every arithmetic progression $\mathcal{A} = \{m_1, \dots, m_N\}$ of length $N \ge 1$ whose common difference is coprime to $s_0$,*
$$N \delta_0 \left(1 - \Bigl(\sum_{r=1}^R \tau_r\Bigr)\exp\Bigl(\sum_{j=1}^R \tau_j\Bigr)\right) - (1 + R_{\mathrm{ne}})\prod_{j=1}^R T_j \;\le\; \sum_{m \in \mathcal{A}} \mathbf{1}_{\gcd(m, s_0)=1} \;\le\; N \delta_0 \prod_{j=1}^R (1 + \tau_j) + \prod_{j=1}^R T_j.$$
*Furthermore, if $Q_j \subseteq I_j$ for finite sets of primes $I_j$, then $\tau_j(Q_j) \le \tau_j(I_j)$ and $T_j(Q_j) \le T_j(I_j)$ for every $j$.*

*Proof.* For each $j \notin \mathcal{E}$ and $m \in \mathbb{Z}$, define
$$g_j^+(m) := \sum_{\substack{d_j \mid \gcd(m, P_j) \\ \omega(d_j) \le 2b_j}} \mu(d_j), \qquad g_j^-(m) := \sum_{\substack{d_j \mid \gcd(m, P_j) \\ \omega(d_j) \le 2b_j - 1}} \mu(d_j),$$
and for $j \in \mathcal{E}$ set $g_j^+(m) = g_j^-(m) := \sum_{d_j \mid \gcd(m, P_j)} \mu(d_j) = \mathbf{1}_{\gcd(m, P_j) = 1}$. Let $r = \omega(\gcd(m, P_j))$. For $r = 0$, $g_j^\pm(m) = 1$; for $1 \le r \le 2b_j - 1$, $g_j^\pm(m) = 0$; for $r \ge 2b_j$, Pascal's identity gives $\sum_{k=0}^t (-1)^k \binom{r}{k} = (-1)^t \binom{r-1}{t}$, so $g_j^+(m) = \binom{r-1}{2b_j} \ge 0$ and $g_j^-(m) = -\binom{r-1}{2b_j - 1} \le 0$. Thus $g_j^-(m) \le \mathbf{1}_{\gcd(m, P_j)=1} \le g_j^+(m)$ and $g_j^+(m) \ge 0$ everywhere, and $g_j^+(m) - g_j^-(m) = \sum_{d_j \mid \gcd(m, P_j),\, \omega(d_j)=2b_j} 1 \ge 0$ for $j \notin \mathcal{E}$ (and $0$ for $j \in \mathcal{E}$).

Write $a_j = \mathbf{1}_{\gcd(m, P_j)=1}$ and $c_j = g_j^+(m)$, so $0 \le a_j \le c_j$. Immediately $\prod_{j=1}^R a_j \le \prod_{j=1}^R c_j$. For the lower bound, telescoping gives
$$\prod_{j=1}^R c_j - \prod_{j=1}^R a_j = \sum_{r=1}^R \left(\prod_{j < r} a_j\right)(c_r - a_r)\left(\prod_{j > r} c_j\right) \le \sum_{r=1}^R \left(\prod_{j \neq r} c_j\right)(c_r - g_r^-).$$
Hence $\prod_{j=1}^R c_j - \sum_{r \notin \mathcal{E}} (\prod_{j \neq r} c_j)(g_r^+ - g_r^-) \le \mathbf{1}_{\gcd(m, s_0)=1} \le \prod_{j=1}^R c_j$.

Now sum over $m \in \mathcal{A}$. For every $d \mid s_0$, since the common difference of $\mathcal{A}$ is coprime to $s_0$, we have $\#\{m \in \mathcal{A} : d \mid m\} = N/d + \theta_d$ with $|\theta_d| < 1$. Expanding $\prod_{j=1}^R g_j^+$ yields a sum over $\prod_{j=1}^R T_j$ divisors $d = d_1 \cdots d_R$ with coefficients $\mu(d) \in \{\pm 1\}$, giving main term $N \prod_{j=1}^R \mu_j^+$ and error at most $\prod_{j=1}^R T_j$, where $\mu_j^+ := \sum_{d_j \mid P_j,\, \omega(d_j) \le 2b_j} \mu(d_j)/d_j$ (or $\delta_j$ for $j \in \mathcal{E}$). Similarly, each subtracted term ($r \notin \mathcal{E}$) has main term $N (\prod_{j \neq r} \mu_j^+)(\mu_r^+ - \mu_r^-)$ and at most $\prod_{j=1}^R T_j$ terms of modulus $1$, so the total lower-bound error is at most $(1 + R_{\mathrm{ne}})\prod_{j=1}^R T_j$.

For each $j \notin \mathcal{E}$:
- Averaging $g_j^+(m) \ge \mathbf{1}_{\gcd(m, P_j)=1}$ over $m \in \mathbb{Z}/P_j\mathbb{Z}$ gives $\mu_j^+ \ge \delta_j$.
- Since $\sum_{\omega(d)=k,\, d \mid P_j} \frac{1}{d} \le \frac{S_j^k}{k!}$, we have both $\mu_j^+ - \delta_j \le \sum_{k \ge 2b_j+1} \frac{S_j^k}{k!} \le \delta_j \tau_j$ and $\mu_j^+ - \mu_j^- = \sum_{\omega(d)=2b_j,\, d \mid P_j} \frac{1}{d} \le \frac{S_j^{2b_j}}{(2b_j)!} \le \delta_j \tau_j$.

Thus $\prod_{j=1}^R \mu_j^+ \le \delta_0 \prod_{j=1}^R (1 + \tau_j)$, and for the lower main term, using $\prod_{j=1}^R \mu_j^+ \ge \delta_0$ and $\prod_{j \neq r} (1 + \tau_j) \le \exp(\sum_{j=1}^R \tau_j)$,
$$\prod_{j=1}^R \mu_j^+ - \sum_{r=1}^R \left(\prod_{j \neq r} \mu_j^+\right)(\mu_r^+ - \mu_r^-) \ge \delta_0 \left(1 - \Bigl(\sum_{r=1}^R \tau_r\Bigr)\exp\Bigl(\sum_{j=1}^R \tau_j\Bigr)\right).$$
Finally, if $Q_j \subseteq I_j$, then $S_j(Q_j) \le S_j(I_j)$, $\delta_j(Q_j) \ge \delta_j(I_j)$, and $|Q_j| \le |I_j|$, so $\tau_j(Q_j) \le \tau_j(I_j)$ and $T_j(Q_j) \le T_j(I_j)$. $\square$

**Lemma 5.2 (Explicit fixed-block and dynamic-block sieve parameters).**
*For any squarefree integer $n \ge 1$ and cutoff $y_0$, write $s_0 = \prod_{p \mid n,\, p \le y_0} p$ and $\delta_0 = \phi(s_0)/s_0$. Then for every arithmetic progression $\mathcal{A}$ of length $N \ge 1$ with common difference coprime to $s_0$:*
1. *(Fixed $y_0 = 5{,}000$, via exact prime arithmetic up to $5{,}000$)*: Taking exact block $[2, 13]$ ($6$ primes, $T = 64$) and non-exact blocks $(13, 100]$, $(100, 1000]$, $(1000, 5000]$ with truncations $2b = (4, 2, 2)$ for the lower bound and $2b = (2, 2, 2)$ for the upper bound gives
   $$0.8059\, N\delta_0 - 2.09 \times 10^{15} \;\le\; \sum_{m \in \mathcal{A}} \mathbf{1}_{\gcd(m, s_0)=1} \;\le\; 1.3943\, N\delta_0 + 1.59 \times 10^{13}.$$
2. *(Fixed $y_0 = 15{,}000$, via exact prime arithmetic up to $15{,}000$)*: With the same blocks replacing $(1000, 5000]$ by $(1000, 15000]$,
   $$0.7265\, N\delta_0 - 2.09 \times 10^{16} \;\le\; \sum_{m \in \mathcal{A}} \mathbf{1}_{\gcd(m, s_0)=1} \;\le\; 1.4689\, N\delta_0 + 1.59 \times 10^{14}.$$
3. *(Dynamic $y_0 \ge 10{,}000$)*: Partitioning $(1, y_0]$ into the four base blocks $[2, 13]$ (exact), $(13, 100]$, $(100, 1000]$, $(1000, 10000]$ (truncations $(4,2,2)$ lower, $(2,2,2)$ upper) together with upper blocks $I_j = (z_j, z_{j-1}]$ defined top-down by $z_0 = y_0$, $z_j = \max(10000, z_{j-1}^{1/2})$ ($1 \le j \le R_0$, stopping at $z_{R_0} = 10000$) with $b_j = j + 1$ ($2b_j = 2j + 2$) gives
   $$0.594\, N\delta_0 - (4 + R_0)\cdot 1.88 \times 10^{15}\, y_0^{12} \;\le\; \sum_{m \in \mathcal{A}} \mathbf{1}_{\gcd(m, s_0)=1} \;\le\; 1.60\, N\delta_0 + 7.10 \times 10^{13}\, y_0^{12}.$$
4. *(Arbitrary tolerance $\eta \in (0, 1/2)$)*: For any $\eta \in (0, 1/2)$, choose an integer $b_0 = b_0(\eta) \ge 2$ such that taking $2b = 2b_0$ on $(13, 100]$, $(100, 1000]$, $(1000, 10000]$ and $b_j = b_0 + j$ on each upper block $I_j$ ($j \ge 1$) satisfies $\sum_{\text{all}} \tau \le \eta/2$ (possible since $S_j < 0.938$ and $\delta_j > 0.391$ uniformly on all non-exact blocks, so $\sum \tau \to 0$ super-exponentially as $b_0 \to \infty$). Then for every $y_0 \ge 10{,}000$, with $D_{\mathrm{exp}}(\eta) := \sum_{j=1}^\infty 2(b_0 + j) 2^{-(j-1)} = 4 b_0 + 8$ and an explicit constant $C_{\mathrm{bot}}(\eta)$ depending only on $b_0$,
   $$(1 - \eta)\, N\delta_0 - (4 + R_0) C_{\mathrm{bot}}(\eta)\, y_0^{4b_0+8} \;\le\; \sum_{m \in \mathcal{A}} \mathbf{1}_{\gcd(m, s_0)=1} \;\le\; (1 + \eta)\, N\delta_0 + C_{\mathrm{bot}}(\eta)\, y_0^{4b_0+8}.$$

*Proof.* Parts (1) and (2) follow immediately from Lemma 5.1 and exact prime-block sums up to $15{,}000$ (certified in 50-digit arithmetic and interval arithmetic by `verify_primary.py` and `verify_independent.py`).

For (3), on each upper block $I_j = (z_j, z_{j-1}]$ ($z_j \ge 10{,}000$, $z_{j-1} \le z_j^2$), Lemma 4.4(1) and (3) give
$$S_j \le \log 2 + \frac{2.25}{\log 10000} < 0.938, \qquad \delta_j \ge \exp\!\left(-0.938 - \frac{3.1}{10000\log 10000}\right) > 0.391.$$
With $2 b_j = 2j + 2$, using $\sum_{k \ge 2j+2} \frac{S^k}{k!} \le \frac{S^{2j+2}}{(2j+2)!} \frac{1}{1 - S/(2j+3)}$ gives $\sum_{j=1}^{R_0} \tau_j < 0.105$. Adding the base block sums ($< 0.1959$ lower, factor $1.43655\ldots < 1.437$ upper) yields $\sum \tau < 0.3009$, hence $1 - (\sum \tau)e^{\sum \tau} > 0.594$, and $\prod (1+\tau) \le 1.437\, e^{0.105} < 1.60$.

For the upper-block term counts $T_j$: since $z_{j-1} \ge 10{,}000$, at most $\lfloor z_{j-1}/2 \rfloor$ integers in $[1, z_{j-1}]$ are prime, so $m = |Q_j| \le z_{j-1}/2$. For any $r = 2b_j \ge 4$, if $m \le 1$ then $T_j \le 2 < z_{j-1}^r$, while if $m \ge 2$ then
$$T_j \le \sum_{k=0}^r \frac{m^k}{k!} \le m^r \sum_{k=0}^r \frac{1}{k!} < e \left(\frac{z_{j-1}}{2}\right)^r < z_{j-1}^r$$
since $2^r \ge 16 > e$. Multiplying across $j = 1, \dots, R_0$ (using $z_{j-1} = y_0^{2^{-(j-1)}}$) gives
$$\prod_{j=1}^{R_0} T_j \le \prod_{j=1}^{R_0} z_{j-1}^{2(j+1)} \le y_0^{\sum_{j=1}^\infty 2(j+1) 2^{-(j-1)}} = y_0^{12},$$
as $\sum_{j=1}^\infty (j+1)2^{-(j-1)} = 2\bigl(\sum_{k=1}^\infty k 2^{-(k-1)} - 1\bigr) = 2(4-1) = 6$. Multiplying by the exact base block term products ($< 1.88 \times 10^{15}$ lower and $< 7.10 \times 10^{13}$ upper) yields (3). Part (4) follows identically using $\sum_{j=1}^\infty 2(b_0 + j) 2^{-(j-1)} = 4b_0 + 8$ and $(\eta/2) e^{\eta/2} < \eta$ for $\eta \in (0, 1/2)$. $\square$

---

## 7. Bennett Martingale Concentration Across Prime Shells

**Lemma 6.1 (One-shell Bennett martingale lower tail).**
*Let $A \subseteq \{1, \dots, h\}$ be a fixed finite set of size $M \ge 1$, and let $p_1 < p_2 < \dots < p_r$ ($r \ge 0$) be distinct primes with $\delta_w := \prod_{k=1}^r (1 - 1/p_k)$. Let $R_1, \dots, R_r$ be independent uniform random variables on $\mathbb{Z}/p_k\mathbb{Z}$, and set*
$$Z := \#\bigl\{a \in A : a \not\equiv -R_k \pmod{p_k} \text{ for all } 1 \le k \le r\bigr\}.$$
*Suppose that for each $1 \le k \le r$ we have a constant $C_k > 0$ such that $\max_{u \in \mathbb{Z}/p_k\mathbb{Z}} \#\{a \in A : a \equiv u \pmod{p_k}\} \le C_k$. For any upper bounds $\bar B \ge \max_{1 \le k \le r} (C_k / \delta_w)$ and $\bar V \ge \frac{M}{\delta_w^2} \sum_{k=1}^r \frac{C_k}{p_k}$ (with $\bar B, \bar V > 0$) and any $\epsilon \in (0, 1)$,*
$$\mathbb{P}\bigl(Z \le (1 - \epsilon) M \delta_w\bigr) \le \exp\!\left(-\frac{\bar V}{\bar B^2}\,\psi\!\left(\frac{\bar B\,\epsilon M}{\bar V}\right)\right),$$
*where $\psi(u) := (1 + u)\log(1 + u) - u$.*

*Proof.* If $r = 0$, then $Z = M$ and $\delta_w = 1$, so the left-hand side is $0$. Assume $r \ge 1$. Set $A_{(0)} := A$ and recursively $A_{(k)} := \{a \in A_{(k-1)} : a \not\equiv -R_k \pmod{p_k}\}$, $Z_{(k)} := |A_{(k)}|$, $q_k := \prod_{i=1}^k (1 - 1/p_i)$ ($q_0 = 1$, $q_r = \delta_w$), and $X_k := q_k^{-1} Z_{(k)}$. Let $\mathcal{F}_k := \sigma(R_1, \dots, R_k)$ and $U_k := \#\{a \in A_{(k-1)} : a \equiv -R_k \pmod{p_k}\}$. Then $Z_{(k)} = Z_{(k-1)} - U_k$, $\mathbb{E}[U_k \mid \mathcal{F}_{k-1}] = Z_{(k-1)}/p_k$, and $0 \le U_k \le C_k$ since $A_{(k-1)} \subseteq A$.

Write $D_k := X_{k-1} - X_k = W_k - \mu_k$, where $W_k := q_k^{-1} U_k \in [0, B_k]$, $B_k := q_k^{-1} C_k$, and $\mu_k := \mathbb{E}[W_k \mid \mathcal{F}_{k-1}] = Z_{(k-1)}/(q_k p_k)$. For any $\lambda > 0$, convexity of $w \mapsto e^{\lambda w}$ on $[0, B_k]$ yields $e^{\lambda W_k} \le 1 + \frac{e^{\lambda B_k} - 1}{B_k} W_k$. Taking conditional expectations and using $1 + x \le e^x$ gives
$$\mathbb{E}\bigl[e^{\lambda D_k} \mid \mathcal{F}_{k-1}\bigr] \le e^{-\lambda \mu_k}\!\left(1 + \frac{e^{\lambda B_k} - 1}{B_k}\mu_k\right) \le \exp\!\left(\frac{\phi(\lambda B_k)}{B_k}\mu_k\right),$$
where $\phi(u) := e^u - 1 - u$. Since $q_k \ge \delta_w$ and $Z_{(k-1)} \le M$, we have $B_k \le C_k/\delta_w \le \bar B$ and $B_k \mu_k \le \frac{M C_k}{\delta_w^2 p_k}$. Because $\phi(u)/u^2 = \sum_{m=2}^\infty u^{m-2}/m!$ is strictly increasing on $(0, \infty)$,
$$\frac{\phi(\lambda B_k)}{B_k} \mu_k = \frac{\phi(\lambda B_k)}{(\lambda B_k)^2} \lambda^2 B_k \mu_k \le \frac{\phi(\lambda \bar B)}{\bar B^2} \cdot \frac{M C_k}{\delta_w^2 p_k}.$$
The right-hand side is deterministic. Iterating the tower property from $k = r$ down to $k = 1$ gives
$$\mathbb{E}\bigl[e^{\lambda(X_0 - X_r)}\bigr] \le \exp\!\left(\frac{\phi(\lambda \bar B)}{\bar B^2} \cdot \frac{M}{\delta_w^2}\sum_{k=1}^r \frac{C_k}{p_k}\right) \le \exp\!\left(\frac{\phi(\lambda \bar B)}{\bar B^2} \bar V\right).$$
Since $Z \le (1-\epsilon) M \delta_w \iff X_0 - X_r \ge \epsilon M$, Markov's inequality at $\lambda := \frac{1}{\bar B}\log\bigl(1 + \frac{\bar B \epsilon M}{\bar V}\bigr) > 0$ gives
$$\mathbb{P}\bigl(Z \le (1-\epsilon) M \delta_w\bigr) \le \exp\!\left(-\lambda \epsilon M + \frac{\phi(\lambda \bar B)}{\bar B^2} \bar V\right) = \exp\!\left(-\frac{\bar V}{\bar B^2}\,\psi\!\left(\frac{\bar B \epsilon M}{\bar V}\right)\right). \qquad \square$$

*Remark (Monotonicity and scaling).* Because $\frac{\bar V}{\bar B^2}\psi(\frac{\bar B t}{\bar V}) = \sup_{\lambda > 0} (\lambda t - \frac{\phi(\lambda \bar B)}{\bar B^2}\bar V)$ is decreasing in both $\bar B$ and $\bar V$, any further increase in $\bar B$ or $\bar V$ remains valid. In particular, if $p_k \in (a, b]$ ($a \ge 1000$), $C_k \le \alpha M / p_k$, and $\delta_w \ge d_w > 0$, then by Lemma 4.4(2) we may take $\bar B = \frac{\alpha M}{d_w a}$ and $\bar V = \frac{\alpha M^2}{d_w^2}\frac{3.0}{a \log a}$, which simplifies the exponent to
$$E = a \cdot \frac{d_w \epsilon}{\alpha} \cdot \frac{\psi(u)}{u}, \qquad u := \frac{d_w \epsilon \log a}{3.0}.$$
Moreover, $\frac{d}{du}\bigl(\frac{\psi(u)}{u}\bigr) = \frac{u - \log(1+u)}{u^2} > 0$ for all $u > 0$, so $u \mapsto \psi(u)/u$ is strictly increasing on $(0, \infty)$.

---

## 8. Proofs of Theorems 1 and 2

### Proof of Theorem 1

By Lemma 1.1, assume $n \ge 2$ is squarefree. Fix $h \ge 10^{20}$ and choose a base cutoff $y_0 \in [5000, h)$, shell ratio $\rho > 1$, and tolerances $\epsilon_1, \dots, \epsilon_K \in (0, 1)$ depending on which of three regimes $h$ lies in. Define shell endpoints $a_1 = y_0$, $a_{j+1} = \min(h, a_j^\rho)$ until $a_{K+1} = h$ (with $K \le K_{\max}$ shells), and factor
$$n = s_0 \cdot w_1 \cdots w_K \cdot v,$$
where $s_0 = \prod_{p \mid n,\, p \le y_0} p$, $w_j = \prod_{p \mid n,\, a_j < p \le a_{j+1}} p$, and $v = \prod_{p \mid n,\, p > h} p$. Write $\delta_0 = \phi(s_0)/s_0$, $\delta_{w_j} = \phi(w_j)/w_j$, $\delta_v = \phi(v)/v$, and $\Delta_j = \delta_0 \prod_{\ell=1}^j \delta_{w_\ell}$ (so $\Delta_K \delta_v = \delta(n)$).

For uniform $X \in \mathbb{Z}/n\mathbb{Z}$, let $A_0(X) := \{r \in \{1,\dots,h\} : \gcd(X+r, s_0) = 1\}$ and recursively $A_j(X) := \{r \in A_{j-1}(X) : \gcd(X+r, w_j) = 1\}$, $Z_j := |A_j(X)|$. By CRT, the residue components $X \bmod s_0$, $(X \bmod w_j)_{1 \le j \le K}$, and $X \bmod v$ are mutually independent.

Define nested good events $\mathcal{G}_0 := \{Z_0 \ge f_0 h \delta_0\}$ and $\mathcal{G}_j := \mathcal{G}_{j-1} \cap \{Z_j \ge (1 - \epsilon_j) Z_{j-1} \delta_{w_j}\}$ ($1 \le j \le K$). On $\mathcal{G}_K$, we have $Z_K \ge \gamma_0 h \Delta_K$ where $\gamma_0 := f_0 \prod_{j=1}^K (1 - \epsilon_j)$. Conditioning on $X \bmod (s_0 w_1 \cdots w_K)$ and applying Lemma 3.1 (Negative Association) to $v$ (all of whose primes exceed $h$) gives
$$\mathbb{P}(X_h = 0 \mid \mathcal{G}_K) \le \mathbb{E}\bigl[e^{-\delta_v Z_K} \mid \mathcal{G}_K\bigr] \le \exp\bigl(-\gamma_0 h \Delta_K \delta_v\bigr) = \exp\bigl(-\gamma_0 h \delta(n)\bigr).$$
Therefore, by the union bound,
$$\frac{N(n; h)}{n} = \mathbb{P}(X_h = 0) \le \exp\bigl(-\gamma_0 h \delta(n)\bigr) + \mathbb{P}(\mathcal{G}_0^c) + \sum_{j=1}^K \mathbb{P}\bigl(Z_j < (1 - \epsilon_j) Z_{j-1} \delta_{w_j} \mid \mathcal{G}_{j-1}\bigr).$$

In every regime below, Lemma 5.2 guarantees $\mathbb{P}(\mathcal{G}_0^c) = 0$ deterministically (for every $x \in \mathbb{Z}/s_0\mathbb{Z}$), and Lemma 6.1 bounds each shell probability by $\exp(-E_j)$:

- **Stage $j = 1$ ($a_1 = y_0 < p \le a_2 \le b_{\mathrm{ub}} = y_0^\rho$):** For each $p \mid w_1$ and any residue class mod $p$, the progression in $\{1, \dots, h\}$ has length $N_p \le h/p + 1$ and common difference $p$ coprime to $s_0$. By Lemma 5.2 (upper sieve), $C_p \le \mathrm{fac}_{\mathrm{hi}}(h/p + 1)\delta_0 + \mathrm{err}_{\mathrm{hi}}$. Dividing by $Z_0 \ge f_0 h \delta_0$ and using $\delta_0 \ge d_0(y_0) := \prod_{p \le y_0}(1-1/p)$ and $p \le \min(h, b_{\mathrm{ub}})$ yields $C_p / Z_0 \le \alpha_1 / p$, with
  $$\alpha_1 := \frac{\mathrm{fac}_{\mathrm{hi}}}{f_0}\Bigl(1 + \min\!\bigl(1, \tfrac{b_{\mathrm{ub}}}{h}\bigr)\Bigr) + \frac{b_{\mathrm{ub}}\,\mathrm{err}_{\mathrm{hi}}}{f_0\, h\, d_0(y_0)}.$$
- **Stages $j \ge 2$ ($a_j < p \le a_{j+1} \le b_{\mathrm{ub}, j} = a_j^\rho$):** Using the trivial bound $C_p \le \lceil h/p \rceil \le (h/p)(1 + \min(1, b_{\mathrm{ub},j}/h))$ and $Z_{j-1} \ge \mathrm{cur\_f}_j \cdot h \Delta_{j-1}$ where $\mathrm{cur\_f}_j := f_0 \prod_{\ell < j}(1 - \epsilon_\ell)$ gives $C_p / Z_{j-1} \le \alpha_j / p$, with
  $$\alpha_j := \frac{1 + \min(1, b_{\mathrm{ub},j}/h)}{\mathrm{cur\_f}_j \cdot \Delta_{j-1}^{\min}},$$
  where $\Delta_{j-1}^{\min} \le \prod_{p \le a_j}(1 - 1/p)$ is given by Lemma 4.4(3) or 4.4(4).
- **Shell density lower bound:** Since $\log a_{j+1} \le \rho \log a_j$, Lemma 4.4(3) gives $\delta_{w_j} \ge d_{w,j} := \frac{1}{\rho}\exp\bigl(-\frac{2.25}{\log a_j} - \frac{3.1}{a_j \log a_j}\bigr)$ for every $j$.

Now we verify the three regimes covering all $h \ge 10^{20}$ (all numerical constants below are certified in both `verify_primary.py` and the interval-arithmetic script `verify_independent.py`):

1. **Regime 1 ($10^{20} \le h < 10^{24}$):** Set $y_0 = 5{,}000$, $\rho = 1.48$, and $(\epsilon_1, \dots, \epsilon_5) = (0.44, 0.24, 0.08, 0.04, 0.02)$. Since $5000^{1.48^5} > 10^{24}$, we have $K \le 5$. By Lemma 5.2(1), for all $h \ge 10^{20}$, $f_0 \ge 0.8060 - \frac{2.09\times 10^{15}}{10^{20} d_0(5000)} > 0.8056$ (the sieve factor of Lemma 5.2(1) before rounding is $0.80600\ldots$, and the scripts work with the unrounded value $f_0 = 0.80575\ldots$), giving $\gamma_0 > 0.296 > 0.20$. Since $f_0$ increases and $\alpha_j$ decreases as $h$ grows across $[10^{20}, 10^{24})$, evaluating the uniform lower bounds at $h = 10^{20}$ gives $E_1 > 117.82$, $E_2 > 151.0$, $E_3 > 6525$, $E_4 > 10^7$, $E_5 > 10^{11}$. (Here and in Regime 2, $\Delta_{j-1}^{\min}$ is taken from Lemma 4.4(3) with the exact product $d_0(y_0)$. Lemma 4.4(4) gives slightly smaller values, $E_2 > 150.8$ here and $E_2 > 1277$ in Regime 2, which are also sufficient.) Meanwhile, for all $h < 10^{24}$, $2\log h + \log 5 + 2 < 114.14 < 117.82$. Thus $\sum_{j=1}^K e^{-E_j} \le 5 e^{-117.82} < e^{-2}/h^2$.

2. **Regime 2 ($10^{24} \le h < 10^{80}$):** Set $y_0 = 15{,}000$, $\rho = 1.55$, and $(\epsilon_1, \dots, \epsilon_7) = (0.44, 0.24, 0.08, 0.04, 0.02, 0.01, 0.005)$. Since $15000^{1.55^7} > 10^{80}$, we have $K \le 7$. By Lemma 5.2(2), $f_0 > 0.7265$ and $\gamma_0 > 0.263 > 0.20$ on $[10^{24}, 10^{80})$. Uniformly on $[10^{24}, 10^{80})$, $E_1 > 489.96$, $E_2 > 1319$, and $E_j > 10^5$ for $j \ge 3$, while $2\log h + \log 7 + 2 < 372.36 < 489.96$. Hence $\sum_{j=1}^K e^{-E_j} < e^{-2}/h^2$.

3. **Regime 3 ($h \ge 10^{80}$):** Set $y_0 = h^{1/18} \ge 10^{80/18} > 27{,}825.59$, $L_0 := \log y_0 = \frac{1}{18}\log h > 10.2335$, $\rho = 1.5$, and $(\epsilon_1, \dots, \epsilon_8) = (0.40, 0.25, 0.10, 0.05, 0.025, 0.0125, 0.00625, 0.003125)$. Since $1.5^7 = 17.0859\ldots < 18 < 1.5^8 = 25.6289\ldots$, there are exactly $K = 8$ shells for every $h \ge 10^{80}$. By Lemma 5.2(3) and Lemma 4.4(4) ($\delta_0 \ge 0.43/L_0$), with $4 + R_0 \le 5 + \log_2(L_0) < \log h$,
   $$\frac{(4+R_0)\cdot 1.88\times 10^{15}\, y_0^{12}}{h \delta_0} \le \frac{1.88\times 10^{15}}{18 \cdot 0.43} \frac{(\log h)^2}{h^{1/3}} < 0.001, \qquad \frac{y_0^{1.5} \cdot 7.10\times 10^{13}\, y_0^{12}}{h \delta_0} \le \frac{7.10\times 10^{13}}{18 \cdot 0.43} \frac{\log h}{h^{1/4}} < 0.001,$$
   since both $(\log h)^2/h^{1/3}$ and $\log h / h^{1/4}$ are strictly decreasing for $h \ge 10^{80}$ (as $10^{80} > e^6$). Thus $f_0 \ge 0.594 - 0.001 = 0.593$, $\gamma_0 \ge 0.593 \prod_{j=1}^8 (1 - \epsilon_j) > 0.217 > 0.20$, and $\alpha_1 < 2.71$. For every $1 \le j \le 8$, $d_{w,j} \ge \frac{2}{3}\exp(-2.25/L_0 - 3.1/(y_0 L_0)) > 0.535$, and for $j \ge 2$ Lemma 4.4(4) gives $\Delta_{j-1} \ge 0.43/\log a_j$, whence $\alpha_j \le \frac{2}{0.217 \cdot 0.43}\log a_j < 21.5 \log a_j$. Therefore, for every $1 \le j \le 8$:
   - At $j = 1$: $E_1 / y_0 \ge \frac{0.535 \cdot 0.40}{2.71} \frac{\psi(u_1)}{u_1}$ where $u_1 = \frac{0.535 \cdot 0.40 \cdot L_0}{3}$. Since $u \mapsto \psi(u)/u$ is increasing, evaluating at $L_0 = \frac{80}{18}\log 10$ gives $E_1 / y_0 > 0.0236 > 0.019$ for all $h \ge 10^{80}$.
   - At $2 \le j \le 8$: $E_j / y_0 \ge \frac{a_j}{y_0 \log a_j} \cdot \frac{0.535\,\epsilon_j}{21.5} \cdot \frac{\psi(u_j)}{u_j}$ where $\frac{a_j}{y_0 \log a_j} = \frac{\exp((1.5^{j-1} - 1)L_0)}{1.5^{j-1} L_0}$ is strictly increasing in $L_0 \ge 2$ (as $1.5^{j-1} - 1 \ge 0.5$). Evaluating at $L_0 = \frac{80}{18}\log 10$ gives $E_2 / y_0 > 0.0191 > 0.019$ and $E_j / y_0 > 7$ for all $3 \le j \le 8$.

   Thus $E_j \ge 0.019\, h^{1/18}$ for all $1 \le j \le 8$ and all $h \ge 10^{80}$. Setting $F(h) := 0.019\, h^{1/18} - 2\log h - \log 8 - 2$, we have $F'(h) = \frac{1}{h}(\frac{0.019}{18} h^{1/18} - 2) > 0$ for all $h \ge 10^{80}$ (as $\frac{0.019}{18} \cdot 27825 > 29 > 2$) and $F(10^{80}) > 528.7 - 372.6 > 156 > 0$. Hence $\sum_{j=1}^8 e^{-E_j} \le 8 e^{-0.019 h^{1/18}} < e^{-2}/h^2$ for all $h \ge 10^{80}$.

This completes the proof of Part (1) of Theorem 1.

For Part (2), fix $\epsilon \in (0, 1/2)$. Apply Lemma 5.2(4) with $\eta = \epsilon/3$, giving $D_{\mathrm{exp}} = 4 b_0(\epsilon/3) + 8$. Set $\kappa(\epsilon) := \frac{1}{D_{\mathrm{exp}} + 6} > 0$, $y_0 := h^{\kappa(\epsilon)}$, $\rho := 1.5$, $K(\epsilon) := \lceil \log(1/\kappa(\epsilon)) / \log(1.5) \rceil$, and $\epsilon_j := \frac{\epsilon}{4 \cdot 2^{j-1}}$ ($1 \le j \le K(\epsilon)$). For $h \ge H(\epsilon)$ sufficiently large, the relative errors in Lemma 5.2(4) are at most $\epsilon/6$ (as $y_0^{1.5} y_0^{D_{\mathrm{exp}}} = h^{(D_{\mathrm{exp}}+1.5)/(D_{\mathrm{exp}}+6)} \ll h/\log h$), so $f_0 \ge 1 - \epsilon/2$ and $\gamma_0 \ge (1 - \epsilon/2)\prod_{j=1}^{K(\epsilon)}(1 - \epsilon_j) \ge (1 - \epsilon/2)(1 - \sum \epsilon_j) \ge (1 - \epsilon/2)^2 > 1 - \epsilon$. Each shell $1 \le j \le K(\epsilon)$ has $E_j \ge c_1(\epsilon) y_0 = c_1(\epsilon) h^{\kappa(\epsilon)}$, so choosing $c(\epsilon) := c_1(\epsilon)/2$ and enlarging $H(\epsilon)$ so that $K(\epsilon) \le e^{c(\epsilon) H(\epsilon)^{\kappa(\epsilon)}}$ gives $\sum_{j=1}^K e^{-E_j} \le e^{-c(\epsilon) h^{\kappa(\epsilon)}}$. $\square$

### Proof of Theorem 2

For $n = 1$, $S_2(1) = 0 \le 85$. For $n = 2$, $S_2(2) = 0$ and $F_2(2) = 4 = 1 \cdot 2^2/\phi(2) \le 85 \cdot 2^2/\phi(2)$. For $n \ge 3$, $S_2(n) = F_2(n) - 4 < F_2(n)$, and $\delta := \delta(n) = \phi(n)/n \in (0, 1)$. Put $H_0 := 10^{20}$ and $\gamma_0 := 0.20$. By Lemma 1.2(2), $R_2(n) = \delta + 2\delta \sum_{h=1}^\infty \frac{N(n; h)}{n}$.

For $h > H_0$, Theorem 1(1) gives $\frac{N(n; h)}{n} \le e^{-\gamma_0 h \delta} + e^{-2}/h^2$. Using $\frac{e^{-x}}{1 - e^{-x}} = \frac{1}{e^x - 1} \le \frac{1}{x}$ for all $x > 0$ and $\sum_{h = H_0 + 1}^\infty h^{-2} \le \int_{H_0}^\infty t^{-2}\,dt = H_0^{-1}$,
$$\sum_{h = H_0 + 1}^{\infty} \frac{N(n; h)}{n} \le \frac{e^{-\gamma_0 H_0 \delta}}{\gamma_0 \delta} + \frac{e^{-2}}{H_0}.$$

We consider three cases according to the size of $H_0 \delta$:

- **Case 1 ($H_0 \delta \le 1$):** Using $N(n; h)/n \le 1 - \delta \le 1$ for $1 \le h \le H_0$ gives $\sum_{h=1}^{H_0} N(n; h)/n \le H_0 \le 1/\delta$. Hence
  $$R_2(n) \le \delta + 2\left(1 + \frac{1}{\gamma_0} + \frac{e^{-2}\delta}{H_0}\right) \le 10^{-20} + 2(1 + 5 + 10^{-40}) < 13 < 85.$$

- **Case 2 ($1 < H_0 \delta \le 50$):** Set $K_0 := \lceil 1/\delta \rceil$. Since $\delta < 1 < H_0 \delta$, we have $2 \le K_0 \le H_0$. By Corollary 2.2, $N(n; h)/n \le 1 - \delta$ for $1 \le h \le K_0$ and $N(n; h)/n \le (1-\delta)/(h\delta)$ for $K_0 + 1 \le h \le H_0$. Because $K_0 < 1/\delta + 1$ and $\sum_{h = K_0 + 1}^{H_0} \frac{1}{h} \le \int_{K_0}^{H_0} \frac{dt}{t} = \log(H_0 / K_0) \le \log(H_0 \delta)$ (as $K_0 \ge 1/\delta$),
  $$\delta \sum_{h=1}^{H_0} \frac{N(n; h)}{n} \le (1 - \delta)\bigl(1 + \delta + \log(H_0 \delta)\bigr).$$
  Since $H_0 \delta \le 50$, $\delta \le 50 \cdot 10^{-20}$ and $\log(H_0 \delta) \le \log 50 < 3.92$, so
  $$R_2(n) \le 5\times 10^{-19} + 2(1 + 5\times 10^{-19} + 3.92) + \frac{2}{0.20} + 10^{-18} < 20 < 85.$$

- **Case 3 ($H_0 \delta > 50$):** The same estimate holds on $1 \le h \le H_0$, while $\frac{2}{\gamma_0} e^{-\gamma_0 H_0 \delta} \le 10 e^{-10} < 0.0005$ and $2\delta e^{-2}/H_0 < 10^{-20}$. Writing $\delta + 2(1-\delta)(1+\delta) = 2 + \delta - 2\delta^2 \le 2.125$ for all $\delta \in \mathbb{R}$, we obtain
  $$R_2(n) \le 2.125 + 2\, q(\delta) + 0.0005 + 10^{-20}, \qquad q(\delta) := (1 - \delta)\log(H_0 \delta).$$
  On $(0, 1)$, $q'(\delta) = \frac{1}{\delta} - 1 - \log(H_0 \delta)$ and $q''(\delta) = -\frac{1}{\delta^2} - \frac{1}{\delta} < 0$, so $q$ is strictly concave with a unique maximum $\delta_* \in (0, 1)$. Direct interval evaluation gives
  $$q'\!\left(\frac{1}{44}\right) = 43 - \log\!\left(\frac{10^{20}}{44}\right) > 0.732 > 0, \qquad q'\!\left(\frac{1}{43}\right) = 42 - \log\!\left(\frac{10^{20}}{43}\right) < -0.290 < 0,$$
  so $\frac{1}{44} < \delta_* < \frac{1}{43}$. By concavity of $q$,
  $$q(\delta_*) \le q\!\left(\frac{1}{43}\right) + q'\!\left(\frac{1}{43}\right)\!\left(\delta_* - \frac{1}{43}\right) \le q\!\left(\frac{1}{43}\right) + \left(-q'\!\left(\frac{1}{43}\right)\right)\!\left(\frac{1}{43} - \frac{1}{44}\right) < 41.3072.$$
  Therefore $R_2(n) \le 2.125 + 2(41.3072) + 0.0005 + 10^{-20} < 84.74 < 85$.

For general real $\gamma \ge 1$, Lemma 1.2(2) and Theorem 1(1) yield an explicit constant $C(\gamma)$ via the exact same split at $h = H_0 = 10^{20}$ (and $h = 10^{80}$ for the stretched-exponential tail $8 e^{-0.019 h^{1/18}}$ when $\gamma > 2$), because $\sum_{h \ge 10^{80}} \Delta^2_\gamma(h) e^{-0.019 h^{1/18}} < \infty$ for every $\gamma \ge 1$. $\square$

---

## 9. Coupon-Collector Poissonization and Proofs of Theorems 3 and 4

**Lemma 8.1 (Coupon-collector Poissonization lower bound for rough primes).**
*Let $h \ge 1$, let $A \subseteq \{1, \dots, h\}$ have cardinality $M \ge 1$, and let $v = \prod_{p \mid v} p$ be a squarefree integer with every prime $p \mid v$ satisfying $p > h$. Set $\Lambda := \sum_{p \mid v} \frac{1}{p}$. For any real $\eta \in (0, \Lambda)$ satisfying $\eta M \ge 4$,*
$$\mathbb{P}_{Y \bmod v}\Bigl(\forall j \in A,\ \gcd(Y + j, v) > 1\Bigr) \ge \left(1 - \exp\!\left(-\frac{\eta^2 M}{8 \Lambda}\right)\right)\left[\bigl(1 - e^{-(\Lambda - \eta)}\bigr)^M - \exp\!\left(-\frac{\eta^2 M}{32 \Lambda}\right)\right].$$

*Proof.* Because every $p \mid v$ satisfies $p > h$, the elements of $A$ occupy $M$ distinct residue classes modulo $p$. For each $p \mid v$, let $B_p \in \{0\} \cup A$ denote the unique element $j \in A$ with $p \mid Y + j$ if one exists, and $B_p = 0$ otherwise. By CRT, the variables $(B_p)_{p \mid v}$ are mutually independent, with $\mathbb{P}(B_p = j) = 1/p$ for each $j \in A$ and $\mathbb{P}(B_p = 0) = 1 - M/p$.

Let $N := \#\{p \mid v : B_p \neq 0\} = \sum_{p \mid v} Y_p$, where $Y_p \sim \mathrm{Bernoulli}(M/p)$ are independent with $\mathbb{E}[N] = M\Lambda$. Conditional on $N = m$, the $m$ hitting primes choose bins in $A$ independently and uniformly at random! Write $p(m)$ for the probability that $m$ independent uniform draws from $A$ cover all $M$ elements of $A$; clearly $p(m)$ is nondecreasing in $m$.

Set $n_0 := \lfloor M(\Lambda - \eta/2) \rfloor$. Then $\mathbb{P}(\text{all covered}) = \sum_{m=0}^\infty \mathbb{P}(N = m) p(m) \ge \mathbb{P}(N \ge n_0)\, p(n_0)$.
- *Lower tail of $N$:* For any $s > 0$, $\mathbb{E}[e^{-s Y_p}] = 1 - \frac{M}{p}(1 - e^{-s}) \le \exp(-\frac{M}{p}(1 - e^{-s}))$. Using $1 - e^{-s} \ge s - s^2/2$ and $n_0 \le M(\Lambda - \eta/2)$ gives
  $$\mathbb{P}(N < n_0) \le e^{s M(\Lambda - \eta/2)} \mathbb{E}[e^{-s N}] \le \exp\!\left(M\bigl(-\tfrac{\eta}{2} s + \tfrac{\Lambda}{2} s^2\bigr)\right) = \exp\!\left(-\frac{\eta^2 M}{8\Lambda}\right)$$
  at $s = \eta/(2\Lambda)$.
- *Poissonization lower bound on $p(n_0)$:* Let $N^* \sim \mathrm{Poisson}(\mu^*)$ with $\mu^* := M(\Lambda - \eta)$. When $N^*$ independent uniform balls are placed into $M$ bins, the bin counts are independent $\mathrm{Poisson}(\Lambda - \eta)$ variables, so $\sum_{m=0}^\infty \mathbb{P}(N^* = m) p(m) = (1 - e^{-(\Lambda - \eta)})^M$. Since $p(m) \le p(n_0)$ for $m \le n_0$ and $p(m) \le 1$ for $m > n_0$,
  $$\bigl(1 - e^{-(\Lambda - \eta)}\bigr)^M \le \mathbb{P}(N^* \le n_0)\, p(n_0) + \mathbb{P}(N^* > n_0) \le p(n_0) + \mathbb{P}(N^* > n_0).$$
  Since $\eta M \ge 4$, $n_0 - \mu^* > \frac{\eta M}{2} - 1 \ge \frac{\eta M}{4} =: \Delta$. Applying the Poisson Chernoff bound $\mathbb{P}(N^* > \mu^* + \Delta) \le \exp(-\mu^* \psi(\Delta/\mu^*))$ together with the elementary inequality $\psi(u) \ge \frac{u^2}{2(1 + u/3)}$ for all $u \ge 0$ (checked by taking two derivatives: $\frac{d^2}{du^2}[\psi(u) - \frac{u^2}{2(1+u/3)}] = \frac{u^2/3 + u^3/27}{(1+u)(1+u/3)^3} \ge 0$) gives
  $$\mathbb{P}(N^* > n_0) \le \exp\!\left(-\frac{\Delta^2}{2(\mu^* + \Delta/3)}\right) = \exp\!\left(-\frac{\eta^2 M}{32(\Lambda - \frac{11}{12}\eta)}\right) \le \exp\!\left(-\frac{\eta^2 M}{32\Lambda}\right).$$

Combining the bounds on $\mathbb{P}(N \ge n_0)$ and $p(n_0)$ proves the lemma. $\square$

### Proof of Theorem 3

Let $n$ run through any sequence with $\delta = \delta(n) \to 0$; by Lemma 1.1 assume $n$ is squarefree.

1. *Pointwise limit of $N(n; \lfloor t/\delta \rfloor)/n$ for fixed $t > 0$:* Set $h := \lfloor t/\delta \rfloor \to \infty$.
   - *Upper bound:* For any fixed $\epsilon \in (0, 1/2)$, Theorem 1(2) yields $N(n; h)/n \le e^{-(1-\epsilon) h \delta} + e^{-c(\epsilon) h^{\kappa(\epsilon)}} \to e^{-(1-\epsilon)t}$. Letting $\epsilon \to 0^+$ gives $\limsup_{\delta \to 0} N(n; h)/n \le e^{-t}$.
   - *Lower bound:* Fix any $\epsilon \in (0, 1/4)$ and put $\epsilon' := \epsilon^2/4$. Split $n = s_{\le h} \cdot v$ where $s_{\le h} = \prod_{p \mid n,\, p \le h} p$ and $v = \prod_{p \mid n,\, p > h} p$, with densities $\Delta_K = \phi(s_{\le h})/s_{\le h}$ and $\delta_v = \phi(v)/v$ ($\Delta_K \delta_v = \delta$). Let $Z_K$ be the number of $s_{\le h}$-totatives in $(X, X+h]$, and set $Y := Z_K / (h \Delta_K) \ge 0$. Unconditionally, $\mathbb{E}[Y] = 1$. By the proof of Theorem 1(2) applied with tolerance $\epsilon'$, $\eta_h := \mathbb{P}(Y < 1 - \epsilon') \le e^{-c(\epsilon') h^{\kappa(\epsilon')}} \to 0$. Therefore, for all large $h$ (so $\eta_h \le \epsilon'$),
     $$\mathbb{E}\bigl[(Y - (1-\epsilon'))_+\bigr] = \mathbb{E}[Y] - (1-\epsilon') + \mathbb{E}\bigl[((1-\epsilon') - Y)_+\bigr] \le \epsilon' + (1-\epsilon')\eta_h \le 2\epsilon'.$$
     By Markov's inequality, $\mathbb{P}(Y > 1 + \epsilon) = \mathbb{P}\bigl((Y - (1-\epsilon'))_+ > \epsilon + \epsilon'\bigr) \le \frac{2\epsilon'}{\epsilon} = \frac{\epsilon}{2}$. Combining with $\mathbb{P}(Y < 1-\epsilon') \le \eta_h < \epsilon/2$ gives
     $$\mathbb{P}\Bigl(Z_K \in \bigl[(1-\epsilon') h \Delta_K,\ (1+\epsilon) h \Delta_K\bigr]\Bigr) \ge 1 - \epsilon.$$
     Now condition on any $A_K$ with $M := Z_K$ in this interval. By Lemma 4.4(4), $h \Delta_K \ge \frac{0.43 h}{\log h} \to \infty$, so $M \to \infty$. Since $h \delta = t + O(\delta)$, we have $\delta_v = \frac{\delta}{\Delta_K} = \frac{h \delta}{h \Delta_K} \le \frac{2 t \log h}{0.43 h} \to 0$ and $\delta_v \ge \frac{t/2}{h}$ for large $h$. Writing $\Lambda := \sum_{p \mid v} \frac{1}{p}$, Lemma 4.4(2) gives $\delta_v = e^{-\Lambda}(1 + O(1/h))$, so $\Lambda = \log(1/\delta_v) + o(1) \to \infty$ while $\Lambda \le \log(2h/t) + O(1)$. Hence $\Lambda / M \ll (\log h)^2 / h \to 0$. Applying Lemma 8.1 with fixed $\eta = \epsilon$ (so $\eta M \ge 4$ and $\eta^2 M / (32\Lambda) \to \infty$),
     $$\mathbb{P}_{Y \bmod v}\bigl(\forall j \in A_K,\ \gcd(Y+j, v) > 1\bigr) \ge (1 - o(1))\exp\!\left(-(1 + o(1)) e^\epsilon M \delta_v\right) \ge (1 - o(1)) e^{-(1 + \epsilon) e^\epsilon t}.$$
     Multiplying by $1 - \epsilon$ and letting $\delta \to 0$, then $\epsilon \to 0^+$, gives $\liminf_{\delta \to 0} N(n; h)/n \ge e^{-t}$.

2. *Gap tail distribution:* For $t > 0$, define the convex function $g_n(t) := \frac{1}{n} \sum_{k=1}^{\phi(n)} \max(d_k - t/\delta, 0)$. For every $t > 0$, $g_n(t) = N(n; \lfloor t/\delta \rfloor)/n + O(\delta) \to e^{-t}$. Notice that the negative right-derivative $-g_n'(t^+) = \frac{1}{\phi(n)} \#\{1 \le k \le \phi(n) : d_k > t/\delta\}$. By convexity of $g_n$, for any $0 < \eta < t$,
   $$\frac{g_n(t - \eta) - g_n(t)}{\eta} \ge -g_n'(t^+) \ge \frac{g_n(t) - g_n(t + \eta)}{\eta}.$$
   Taking $\delta \to 0$ and then $\eta \to 0^+$ yields $-g_n'(t^+) \to -\frac{d}{dt}(e^{-t}) = e^{-t}$.

3. *Moment convergence for every real $\gamma \ge 1$:* For $\gamma = 1$, $F_1(n) = n$ so $R_1(n) = 1 = \Gamma(2)$. For $\gamma > 1$, Lemma 1.2(2) gives
   $$R_\gamma(n) = \delta^{\gamma - 1} + \int_{\delta}^{\infty} \delta^{\gamma - 2}\Delta^2_\gamma(\lfloor t/\delta \rfloor)\, \frac{N(n; \lfloor t/\delta \rfloor)}{n}\,dt.$$
   Split the sum/integral at $h = 10^{80}$. The contribution of $1 \le h \le 10^{80}$ is at most $\delta^{\gamma - 1} \sum_{h=1}^{10^{80}} \Delta^2_\gamma(h) = O_\gamma(\delta^{\gamma-1}) \to 0$. For $h > 10^{80}$, by Theorem 1(1), $N(n; h)/n \le e^{-0.20 h\delta} + 8 e^{-0.019 h^{1/18}}$. The stretched-exponential tail contributes at most $8 \delta^{\gamma-1} \sum_{h > 10^{80}} \Delta^2_\gamma(h) e^{-0.019 h^{1/18}} = O_\gamma(\delta^{\gamma-1}) \to 0$. On the remaining integrand, $\delta^{\gamma - 2}\Delta^2_\gamma(\lfloor t/\delta \rfloor) \to \gamma(\gamma - 1) t^{\gamma - 2}$ pointwise for every $t > 0$ and is bounded by $C_\gamma' t^{\gamma - 2}$ for $t \ge 2\delta$ (by the mean value theorem, $\Delta^2_\gamma(h) = \gamma(\gamma-1)\xi_h^{\gamma-2}$ with $\xi_h \in (h-1, h+1)$). Since $t^{\gamma - 2} e^{-0.20 t} \in L^1(0, \infty)$ for $\gamma > 1$, the Dominated Convergence Theorem yields
   $$\lim_{\delta \to 0} R_\gamma(n) = \int_0^\infty \gamma(\gamma - 1) t^{\gamma - 2} e^{-t}\,dt = \gamma(\gamma - 1)\Gamma(\gamma - 1) = \Gamma(\gamma + 1).$$
   Finally, for $n \ge 3$, $\frac{\phi(n)^{\gamma-1}}{n^\gamma} S_\gamma(n) = R_\gamma(n) - \frac{2^\gamma \delta^{\gamma - 1}}{n} \to \Gamma(\gamma + 1)$. Taking $\gamma = 2$ gives $\Gamma(3) = 2$, so any universal constant $C$ in Erdős Problem #220 must satisfy $C \ge 2$. $\square$

### Proof of Theorem 4

Let $P_k = \prod_{i=1}^k p_i$, $\delta_k = \phi(P_k)/P_k$, and let $h_k$ be any sequence of positive integers satisfying $h_k / (\log p_k)^2 \to \infty$ and $\log h_k / \log p_k \to 0$. For all sufficiently large $k$, $h_k < p_k$. Factor $P_k = q_1 q_{2a} q_{2b}$, where
$$q_1 := \prod_{p \le h_k^{1/2}} p, \qquad q_{2a} := \prod_{h_k^{1/2} < p \le h_k} p, \qquad q_{2b} := \prod_{h_k < p \le p_k} p,$$
with densities $\delta_{1} = \phi(q_1)/q_1$, $\delta_{2a} = \phi(q_{2a})/q_{2a}$, $\delta_{2b} = \phi(q_{2b})/q_{2b}$. By CRT, a uniform $X \in \mathbb{Z}/P_k\mathbb{Z}$ corresponds to three independent uniform residues $(X_1, X_{2a}, X_{2b}) \in (\mathbb{Z}/q_1\mathbb{Z}) \times (\mathbb{Z}/q_{2a}\mathbb{Z}) \times (\mathbb{Z}/q_{2b}\mathbb{Z})$.

Fix any $\epsilon \in (0, 1/4)$.

1. *Fix $X_1 \equiv 0 \pmod{q_1}$:* This event has probability $1/q_1 = \exp(-\vartheta(h_k^{1/2})) \ge \exp(-(\log 4) h_k^{1/2})$ by Lemma 4.1. When $X_1 \equiv 0 \pmod{q_1}$, an integer $j \in \{1, \dots, h_k\}$ is coprime to $q_1$ if and only if $j$ has no prime factor $\le h_k^{1/2}$, which holds **if and only if** $j = 1$ or $j$ is a prime in $(h_k^{1/2}, h_k]$. Hence the survivor set $S := \{1 \le j \le h_k : \gcd(j, q_1) = 1\}$ has exact cardinality
   $$|S| = 1 + \pi(h_k) - \pi(h_k^{1/2}) = (1 + o(1))\frac{h_k}{\log h_k}$$
   by the Prime Number Theorem.

2. *Markov bound on $X_{2a} \bmod q_{2a}$:* Let $S'(X_{2a}) := \{j \in S : \gcd(X_{2a} + j, q_{2a}) = 1\}$. By linearity of expectation, $\mathbb{E}_{X_{2a}}[|S'(X_{2a})|] = |S|\,\delta_{2a}$. By Mertens' third theorem ($\prod_{p \le x}(1 - 1/p) \sim e^{-\gamma}/\log x$),
   $$\delta_{2a} = \frac{\prod_{p \le h_k}(1 - 1/p)}{\prod_{p \le h_k^{1/2}}(1 - 1/p)} = \frac{1}{2} + o(1), \qquad \delta_{2b} = \frac{\prod_{p \le p_k}(1 - 1/p)}{\prod_{p \le h_k}(1 - 1/p)} = (1 + o(1))\frac{\log h_k}{\log p_k} \to 0,$$
   and $\delta_k = (e^{-\gamma} + o(1))/\log p_k$. By Markov's inequality, setting $M_k := \lceil (1 + \epsilon)|S|\delta_{2a} \rceil = (\frac{1+\epsilon}{2} + o(1))\frac{h_k}{\log h_k}$,
   $$\mathbb{P}_{X_{2a}}\bigl(|S'(X_{2a})| \le M_k\bigr) \ge 1 - \frac{|S|\delta_{2a}}{(1+\epsilon)|S|\delta_{2a}} = \frac{\epsilon}{1 + \epsilon}.$$

3. *Padding and Coupon-Collector Poissonization on $X_{2b} \bmod q_{2b}$:* For all large $k$, $M_k \le h_k$. Condition on any $X_{2a}$ with $|S'(X_{2a})| \le M_k$, and pick any superset $\tilde S \subseteq \{1, \dots, h_k\}$ containing $S'(X_{2a})$ of exact size $|\tilde S| = M_k$. Covering all of $\tilde S$ implies covering all of $S'(X_{2a})$. Every prime $p \mid q_{2b}$ satisfies $p > h_k$, so Lemma 8.1 applies to $\tilde S$ and $v = q_{2b}$ with $\Lambda_k := \sum_{h_k < p \le p_k} \frac{1}{p} = \log(1/\delta_{2b}) + O(1/h_k) \to \infty$. Choosing fixed $\eta = \epsilon$:
   - $\eta M_k \to \infty$ (hence $\eta M_k \ge 4$ for large $k$);
   - $e^{-(\Lambda_k - \epsilon)} = (e^\epsilon + o(1))\delta_{2b} \to 0$, so $(1 - e^{-(\Lambda_k - \epsilon)})^{M_k} = \exp\bigl(-(e^\epsilon + o(1)) M_k \delta_{2b}\bigr)$;
   - comparing the Poissonization error exponent $\frac{\epsilon^2 M_k}{32 \Lambda_k}$ with $e^\epsilon M_k \delta_{2b}$, their ratio is $\frac{\epsilon^2}{32 e^\epsilon \Lambda_k \delta_{2b}} \to \infty$ because $\Lambda_k \delta_{2b} \sim \delta_{2b}\log(1/\delta_{2b}) \to 0$.

   Hence for all sufficiently large $k$, Lemma 8.1 gives
   $$\mathbb{P}_{X_{2b}}\bigl(\forall j \in \tilde S,\ \gcd(X_{2b}+j, q_{2b}) > 1\bigr) \ge \frac{1}{2}\exp\bigl(-(e^\epsilon + o(1)) M_k \delta_{2b}\bigr).$$

4. *Combine Steps 1–3:* Note that
   $$M_k \delta_{2b} = \left(\frac{1+\epsilon}{2} + o(1)\right)\frac{h_k}{\log h_k} \cdot \frac{\log h_k}{\log p_k} = \left(\frac{1+\epsilon}{2} + o(1)\right)\frac{h_k}{\log p_k} = \left(\frac{(1+\epsilon)e^\gamma}{2} + o(1)\right) h_k \delta_k,$$
   while $(\log 4) h_k^{1/2} = o(h_k / \log p_k) = o(h_k \delta_k)$ because $h_k / (\log p_k)^2 \to \infty$. Multiplying the three independent probabilities gives
   $$\frac{N(P_k; h_k)}{P_k} \ge \frac{1}{q_1} \cdot \frac{\epsilon}{1+\epsilon} \cdot \frac{1}{2}\exp\bigl(-(e^\epsilon + o(1)) M_k \delta_{2b}\bigr) = \exp\!\left(-\left(\frac{(1+\epsilon)e^\epsilon e^\gamma}{2} + o(1)\right) h_k \delta_k\right).$$
   Since $\epsilon \in (0, 1/4)$ is arbitrary, Part (1) of Theorem 4 follows. Because $\frac{e^\gamma}{2} < 0.8906 < 1$ and $(1 - \delta_k)^{h_k} \le e^{-h_k \delta_k}$, we have $N(P_k; h_k) > P_k (1 - \delta_k)^{h_k}$ for all sufficiently large $k$.

For Part (2), fix any real $\theta > e^\gamma/2$, and take $h_k := \lfloor (\log p_k)^3 \rfloor$ (which satisfies $h_k/(\log p_k)^2 \sim \log p_k \to \infty$ and $\log h_k / \log p_k \to 0$). By Lemma 1.2(3) with $x = e^{\theta \delta_k}$ (retaining only the single term $h = h_k$ and using $x - 1 \ge \theta \delta_k$),
$$\frac{1}{\phi(P_k)}\sum_{j=1}^{\phi(P_k)} e^{\theta \delta_k d_j} \ge \frac{(e^{\theta \delta_k} - 1)^2}{\phi(P_k)}\, e^{\theta \delta_k (h_k - 1)} N(P_k; h_k) \ge \theta^2 \delta_k\, e^{-\theta \delta_k} \exp\!\left(\left(\theta - \frac{e^\gamma}{2} - o(1)\right) h_k \delta_k\right).$$
Since $\theta - e^\gamma/2 > 0$, $h_k \delta_k \sim e^{-\gamma} (\log p_k)^2$, and $\delta_k \sim e^{-\gamma}/\log p_k$, the right-hand side diverges to $+\infty$ as $k \to \infty$. Part (3) is Corollary 3.2. $\square$

---

## 10. What Is Computational and Limits of the Results

- **What is proved by hand vs. computationally:**
  - All structural lemmas (Lemmas 1.1, 1.2, 2.1, 3.1, 4.1, 4.2, 5.1, 6.1, 8.1), Theorem 1(2), Theorem 3, and Theorem 4 are proved entirely by hand.
  - The explicit numerical constants in Lemmas 4.3, 4.4(4), 5.2(1)–(3), Theorem 1(1), and Theorem 2 ($C = 85$) rely on finite prime arithmetic up to $15{,}000$ ($1{,}754$ primes) and elementary transcendental function evaluations ($\log$, $\exp$). Every single finite sum, product, and inequality is verified independently by two separate Python scripts: `verify_primary.py` (exact `fractions.Fraction` + 50-digit `decimal.Decimal` with Eratosthenes sieve) and `verify_independent.py` (trial-division primality + 50-digit outward-rounded interval arithmetic `mpmath.iv`), both with positive and negative controls.
- **Limits:**
  - Erdős Problem #220 itself was already solved by Montgomery and Vaughan (1986); our contribution is an elementary, exponential-sum-free method giving the first explicit universal constant ($C = 85$), uniform stretched-exponential tail bounds, sharp $\Gamma(\gamma+1)$ asymptotics, and the MGF phase-transition breakdown at $\theta > e^\gamma/2$.
  - The constant $C = 85$ is far above the conjectured/asymptotic threshold $2$ (the largest observed $R_2(n)$ for primorials up to $P_8 = 9{,}699{,}690$ is $1.3570$, and Theorem 3 shows $C \ge 2$ is required). Closing the gap between $2$ and $85$—in particular deciding whether $F_2(n) < 2 n^2/\phi(n)$ holds for all $n \ge 1$—remains open.
  - Theorem 4 proves divergence of the normalized exponential MGF for $\theta > e^\gamma/2 \approx 0.8905$; determining the exact threshold $\theta_c \in [0, e^\gamma/2]$ (which is linked to upper bounds on Jacobsthal's function $g(P_k)$) remains open.
