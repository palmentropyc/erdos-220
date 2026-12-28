# Research Notes and Prior-Art Log — Erdős Problem #220

## 1. Status and Existing MathMining Submissions
- `python3 ops/mm.py 220`: `220 | open for partials | counted partials: 2 | set aside: 0`.
- Erdős Problem #220 ($S_2(n) \ll n^2/\phi(n)$) was proved qualitatively by Montgomery and Vaughan (1986, *Ann. of Math.* 123, 311–333) and formalized existentially in Lean 4 (`plby/lean-proofs`).
- Existing verified MM partials on #220 (both inspected via `ops/rev.py`):
  - `bhidf1` (26 Dec 2026, David Balsa): computed ratio records $R_2(k)$ up to $1{,}021{,}020$ (OEIS A322165 extension).
  - `ky67my` (28 Dec 2026, Iban Ameztoy): proved two exact closed-form $S_2(n)$ identities for squarefree $n$ whose primes all exceed $\omega(n)$ (or where $m = \omega(n)$ is prime and divides $n$ and the other primes exceed $m+1$).
- Both are cited explicitly in `PROOF.md` and `body.md` and are completely disjoint from our explicit universal constant $C = 85$, uniform stretched-exponential tail bounds, sharp $\Gamma(\gamma+1)$ asymptotics, and primorial MGF breakdown at $\theta > e^\gamma/2$.

## 2. Prior-Art Searches
- Checked Hooley (1963, 1965), Hausman–Shapiro (1973), Montgomery–Vaughan (1986), Aryan (`arXiv:1302.2296`), Banks–Ford–Tao (`arXiv:1908.08613`), Bloom–Kuperberg (`arXiv:2312.09021`), and recent Dec 2026 works (`xiao-qiu-qiu/reduced-residues-poisson-lean`, Keraitis `zenodo.25292739`, Nouar `zenodo.25109588`, Wakid `zenodo.25539728`).
- `ops/hexagrep.py`: `"totative"`, `"reduced residues"`, `"Montgomery Vaughan"`, `"Erdos 220"` -> 0 matches.
- `ops/dcs.py`: `"Montgomery Vaughan totative"` (0 hits), `"Erdos 220"` (8 hits — all accounted for above), `"reduced residues gaps"`.

## 3. Verification & Limits
- Every structural lemma and Theorems 1(2), 3, 4 are proved completely by hand; explicit numerical bounds in Lemmas 4.3, 4.4(4), 5.2(1)–(3), Theorem 1(1), and Theorem 2 ($C = 85$) use finite prime arithmetic up to $15{,}000$ ($1{,}754$ primes) certified independently by both `verify_primary.py` (exact `Fraction` + 50-digit `Decimal`) and `verify_independent.py` (trial-division primes + 50-digit outward-rounded interval arithmetic).
- Limits: $C = 85$ is far above the asymptotic lower bound $C \ge 2$; determining the exact threshold $\theta_c \in [0, e^\gamma/2]$ for primorial MGF divergence remains open. Not reviewed by a human mathematician.
