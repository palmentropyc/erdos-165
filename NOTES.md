# Research Notes — Erdős Problem #165 (Wave 3C Lane 5)

## 1. Candidate Triage (30 Dec 2026)

| Problem | Prize | `mm.py` | `status.py` | Notes |
|---|---|---|---|---|
| **#165** | $250 | open for partials (3 counted, 0 set aside) | open | $R(3, k)$ asymptotics. Best bounds $(\frac{1}{2}+o(1))\frac{k^2}{\log k} \le R(3,k) \le (1+o(1))\frac{k^2}{\log k}$. Selected. |
| #1029 | $100 | open for partials (2 counted, 2 set aside) | open | Diagonal Ramsey $R(k)/(k 2^{k/2}) \to \infty$. Two set-aside submissions already; lower prize. |
| #564 | $500 | open for partials (2 counted, 0 set aside) | solved (disproved, 2026-12-16 Alweiss) | Disproved by Ryan Alweiss / Codex ($\log\log R_3(n) = O((\log n)^3)$, Hexagon 2612.02598). |
| #1123 | $100 | open for partials (1 counted, 0 set aside) | solved (independent of ZFC) | Just–Krawczyk (1984), Farah (2000). |

## 2. Existing Submissions on #165 (`COUNTED.md` + `ops/rev.py`)

All three counted submissions on #165 address the Davies–Jenssen–Perkins–Roberts (arXiv:1606.01043) maximum-to-mean ratio $\alpha(G)/\overline{\alpha}_G(1)$:
- `da6gwv` (2026-12-23, VERIFIED): exact finite minima $m(14) = 825/566$, $m(15) = 573/395$ for triangle-free graphs.
- `9cghry` (2026-12-26, VERIFIED): $K_r$-free ($r \ge 4$) DJPR Conjecture 4 first half for $\alpha/n \ge (r+1)/(r(r+2))$ or $\Delta \le r+1$.
- `bnz5s8` (2026-12-27, VERIFIED): improved $K_r$-free ($r \ge 4$) linear bound $r(4r-3)m \le n + 4(r-1)^2 a$ giving $\alpha/n \ge (r+1)/(r^2+4r-4)$ or $\Delta \le r+3$.
- Also checked `1337isnot1337/solved-conjectures` PR #1934 (`289m < n + 208a`, density $\ge 4/35$, high-minimum-degree padding, sharp bipartite ratio $(1+2\lambda)/(2\lambda)$) and Zheng et al. (arXiv:2608.16977, App. C.3 disproof of DJPR Conjecture 2).
- Also checked our own local kit folders (`problems/166/`, `problems/183/`) to guarantee zero self-overlap.

## 3. Target Selection: Remark 8 of Buys, van den Heuvel, and Kang (arXiv:2503.10002v2)

Opening primary papers on #165:
- Davies–Jenssen–Perkins–Roberts (arXiv:1606.01043v2)
- Hefty–Horn–King–Pfender (arXiv:2510.19718v3)
- Morris survey (arXiv:2601.05221v1)
- Davies–Kang survey (arXiv:2501.03379v3)
- Buys–van den Heuvel–Kang (arXiv:2503.10002v2, Nov. 14, 2026), *Triangle-free graphs with the fewest independent sets*.

Remark 8 (p. 8) of Buys–van den Heuvel–Kang poses the explicit open question:
> Define $\tilde{g}(d) = \sup\{f(d) : f \text{ non-increasing differentiable convex satisfying } (1)\}$ and $g_\lambda(d) = \sup\{f_\lambda(d) : f_\lambda \text{ non-increasing differentiable convex satisfying } (2)\}$. Is there some $d > 0$ for which $\limsup_{\lambda \to \infty} g_\lambda(d)/\log(1+\lambda) > \tilde{g}(d)$?

## 4. Prior-Art Search Log (Before and After Result)

All queries executed on 30 Dec 2026:
1. `python3 ops/ghtree.py 165`: hits only in `MATH-PROGRAMME`, `open-math-agents` (Formal Conjectures variants), `lean-genius` (Erdos165Problem). Zero hits on Buys–van den Heuvel–Kang Remark 8.
2. `sh ops/ghprior.sh 165`: hits `f3rnandomoreno/erdos-165-triangle-free-independence-ratio-14-15` (DJPR $n=14,15$), `rexhaxyz/erdos-165-formalization`, `vibemathing/problem-um-ep-165-...`, `open-math-agents`. Zero hits on Remark 8.
3. `python3 -I ops/prior.py 'Erdős Problem 165' 'R(3,k)' 'Davies Jenssen Perkins Roberts'`: surfaced arXiv:2503.10002 itself and arXiv:2608.16977; no resolution of Remark 8. (OpenAlex returned HTTP 429.)
4. `python3 -I ops/ztitle.py 165`: DataCite returned transient HTTP 503 on `165` during first pass; targeted DataCite queries via `ops/dcs.py` succeeded below.
5. `python3 -I ops/hexagrep.py`:
   - `"R\(3, ?k\)|R\(3, ?t\)|triangle-free.*independence|Davies.*Jenssen"`: 0 matches.
   - `"Buys|2503\.10002|Shearer.*differential|fewest independent sets"`: 11 matches (independent transversals by Sinity, etc. — none on Remark 8 or (2)).
   - `"Buys|Heuvel|Remark 8|g_\\lambda|Shearer.*1983|partition function.*triangle-free"`: 17 matches (none on Remark 8 or (2)).
6. `grep -i -E "Buys|Heuvel|Shearer|165|R\(3," ops/nistal.txt`: 0 matches.
7. `sh ops/ghname.sh 'Buys Kang' '2503.10002' 'fewest independent sets' 'Shearer differential'` and `sh ops/ghname.sh 'Buys Heuvel' 'Shearer induction' 'triangle-free Lambert' 'hard-core Shearer' 'g_lambda Shearer' 'bvdhk'`:
   - Found `Antoinend/bvdhk-conjecture-12-redux` (Lean 4 proof of **Conjecture 12 redux** on occupancy, NOT Remark 8).
   - Checked branches of `Antoinend/bvdhk-conjecture-12-redux`, `f3rnandomoreno/erdos-165-triangle-free-independence-ratio-14-15`, `rexhaxyz/erdos-165-formalization`: all have only `main`.
8. `gh api -X GET search/issues`:
   - `2503.10002`: 0 hits.
   - `Buys Shearer`: unrelated software repos only.
   - `repo:1337isnot1337/solved-conjectures Buys`: PRs #2700, #2767, Issue #497 (all Conjecture 12 / Conjecture 12 redux on occupancy; none on Remark 8).
   - `repo:1337isnot1337/solved-conjectures Shearer`: PR #1038 (occupancy), PR #1919/#2823/#2978 (DJPR Conjecture 1); none on Remark 8.
   - `repo:1337isnot1337/solved-conjectures 2503.10002` and `repo:1337isnot1337/solved-conjectures "Remark 8"`: 0 relevant hits.
9. `python3 -I ops/dcs.py 'creators.name:Buys' 'descriptions.description:"2503.10002"' 'descriptions.description:"fewest independent sets"' 'descriptions.description:"Shearer"'`:
   - `"2503.10002"`: 0 records.
   - `"fewest independent sets"`: 1 record (the paper arXiv:2503.10002 itself).
   - `"Shearer"` / `creators.name:Buys`: no record addressing Remark 8 or the upper bound on $g_\lambda(d)$.

## 5. Mathematical Pitfalls Checked and Resolved

1. **Boundary differentiability at $x = 0$:** Shearer's $\tilde{g}(x) = \frac{x\log x - x + 1}{(x-1)^2}$ has $\tilde{g}'(0^+) = -\infty$, whereas Lemma 3 states "differentiable on $\mathbb{R}_{\ge 0}$". We explicitly treat both $\mathcal{F}_\lambda$ (differentiable at $0$) and $\widetilde{\mathcal{F}}_\lambda$ (continuous at $0$, differentiable on $(0, \infty)$), prove $\lim_{x \to 0^+} x f'_\lambda(x) = 0$ for all $f_\lambda \in \widetilde{\mathcal{F}}_\lambda$, and prove the tangent truncation Lemma 2(2) showing that $L\tilde{g}$ and all our bump perturbations can be truncated near $0$ into $C^1([0, \infty))$ functions in $\mathcal{F}_\lambda$ without altering their value at $d > 0$.
2. **Negative $\Delta_\lambda(x)$ in Round 1/Round 2 bootstrap:** In the localized convexity bound $a(x) \le \dots - \frac{1+\eta}{\eta}\Delta_\lambda(x)$, if $\Delta_\lambda(x) < 0$ the term $-\frac{1+\eta}{\eta}\Delta_\lambda(x)$ would be positive. We resolved this completely by integrating the Shearer identity (6) from the last zero $x_* \in [1, d]$ (when $d > 1$) or to the first zero $x^* \in [d, 1]$ (when $0 < d < 1$), where $\mu(x_*)\Delta_\lambda(x_*) = 0$ (even if $x_* = 1$, since $\mu(1) = 0$) and $\Delta_\lambda(x) \ge 0$ throughout the integration interval.
3. **Regularity of the bump response $\psi_\lambda$ across $x = 1$:** Writing $\psi_\lambda(x) = x\int_0^1 u G(1 + u(x-1))\,du$ removes the $(x-1)^{-2}$ removable singularity algebraically and yields immediate uniform $C^2$ bounds on $[a, b]$.
4. **Float64 cancellation at $L = 40$:** In exploratory float64 tests at $L = 40$, $\frac{\lambda}{1+\lambda} = 1 - e^{-40}$ rounds to $1.0$ in IEEE-754 double precision and $b(x) = 0$ incurs $\sim 10^{-15}$ cancellation. Our independent verifier `verify_independent.py` uses 50-digit `decimal.Decimal` arithmetic so all strict inequalities at $L = 20, 30, 40$ are verified with zero rounding ambiguity.

## 6. Verification Plan

- `verify_all.py` (Method 1: IEEE-754 float64, Simpson quadrature, bisection): verifies Lemmas 1–4, Theorem 1 bounds and symmetry, Theorem 2 non-asymptotic and asymptotic bounds, Theorem 3 regimes, positive controls (BvdHK Theorem 5 function for $\lambda \in \{0.1, 0.5, 1.0, 2.0\}$; tangent-truncated $L\tilde{g}_\varepsilon$; explicit bump constructions for $d \in \{0.5, 1.0, 2.0, 5.0\}$), and 5 negative controls (exceeding $f(0) > L$, non-convexity, super-Shearer $1.01 L \tilde{g}$, over-amplified bump $1.5 e^{-L\theta}$, and BvdHK Lemma 4 at $\lambda = 15 > 13.971$).
- `verify_independent.py` (Method 2: 50-digit `decimal.Decimal`, Gauss–Legendre quadrature, Newton's method): independently verifies all identities, bounds, strict $L = 20, 30, 40$ bump admissibility without float64 underflow, Theorem 3 joint regimes, and independent positive/negative controls.
- Both scripts use pure Python 3 stdlib only, zero `assert` statements, and run in well under 15 seconds total via `sh run_all.sh`.
