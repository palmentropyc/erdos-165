**Status of the printed problem:** Erdős Problem #165 ($R(3, k)$ asymptotics) remains **open**; nothing here changes any bound on $R(3, k)$. We prove a negative resolution of **Remark 8** in Buys, van den Heuvel, and Kang (`arXiv:2503.10002v2`, Nov. 2026) on whether their partition-function induction beats Shearer (1983) as $\lambda \to \infty$, plus the exact large-$\lambda$ trichotomy and joint $(\lambda, d)$ barrier.

### Statement
For $\lambda, d \ge 0$, let $F_\lambda(d) := \inf\{\frac{\log Z_G(\lambda)}{|V|} : G \text{ triangle-free},\, d(G) \le d\}$ and $\widetilde{F}_\infty(d) := \inf\{\frac{\alpha(G)}{|V|} : G \text{ triangle-free},\, d(G) \le d\}$, so $\lim_{\lambda\to\infty} F_\lambda(d)/\log(1+\lambda) = \widetilde{F}_\infty(d)$. Shearer's inequality $(1)\; 1 + (x - x^2)f'(x) \ge (x+1)f(x)$ has optimal solution $\tilde{g}(x) = \frac{x\log x - x + 1}{(x-1)^2}$ ($\tilde{g}(0)=1$, $\tilde{g}(1)=\frac{1}{2}$). Buys–van den Heuvel–Kang (Lemma 3) proved that any non-increasing differentiable convex $f_\lambda$ satisfying
$$(2)\quad \exp(-x f'_\lambda(x) - f_\lambda(x)) + \lambda\exp((x - x^2)f'_\lambda(x) - (x+1)f_\lambda(x)) \ge 1$$
obeys $F_\lambda(d) \ge f_\lambda(d)$. Let $g_\lambda(d) := \sup f_\lambda(d)$ over such $f_\lambda$ (and $\overline{g}_\lambda(d)$ allowing $f'_\lambda(0^+) = -\infty$). Remark 8 asks: *Is there some $d > 0$ with $\limsup_{\lambda\to\infty} g_\lambda(d)/\log(1+\lambda) > \tilde{g}(d)$?*

### Known
- Shearer (1983) proved $R(3, k) \le (1+o(1))k^2/\log k$ via $\alpha(G) \ge \tilde{g}(d)|V|$; Hefty–Horn–King–Pfender (`arXiv:2510.19718v3`) proved $R(3, k) \ge (\frac{1}{2}+o(1))k^2/\log k$.
- Buys–van den Heuvel–Kang (`arXiv:2503.10002v2`, Lemma 4 & Thm. 5) proved $F_\lambda(d) \ge \frac{W(\lambda d)^2 + 2W(\lambda d) - W(2\lambda)^2 - 2W(2\lambda)}{2(d-2)}$ (extended continuously at $d=2$) for $\lambda \in [0, 2]$, matching Prop. 9 ($\varphi(\lambda, d) = \frac{W(\lambda d)^2 + 2W(\lambda d)}{2d}$ for $\log\lambda \le d$), and left Remark 8 open (separate Lean work treats Conjecture 12, not Remark 8).
- Earlier #165 partials (`da6gwv`, `9cghry`, `bnz5s8`) treat the DJPR ratio $\alpha(G)/\overline{\alpha}_G(1)$, a distinct question.

### Result
Let $\theta(x) := (x\tilde{g}(x))' = \frac{x^2 - 2x\log x - 1}{(x-1)^3}$ ($\theta(0)=1$, $\theta(1)=\frac{1}{3}$). For $\lambda, x > 0$, let $u_\lambda(x) > 0$ solve $e^{-u/x} + c e^{-u} = 1$ ($c = \frac{\lambda}{1+\lambda}$), $u_\infty(x) > 0$ solve $e^{-u/x} + e^{-u} = 1$, and set $U_\lambda(0) = 0$, $U_\lambda(1) = \frac{1}{2}\log(\frac{1+2\lambda}{1+\lambda})$, $U_\lambda(d) = \frac{d}{(d-1)^2}\int_{\min(1,d)}^{\max(1,d)} \frac{|x-1|}{x^2}u_\lambda(x)\,dx$ (similarly $U_\infty$).

1. **Theorem 1 (Uniform negative answer to Remark 8, proved by hand):** For all $\lambda > 0$ and $d \ge 0$,
   $$\tilde{g}(d)\log(1+\lambda) \le g_\lambda(d) \le \overline{g}_\lambda(d) \le \tilde{g}(d)\log(1+\lambda) + U_\lambda(d),$$
   with $U_\infty(1/d) = U_\infty(d)$, $U_\lambda(d) \le U_\infty(d) \le \frac{2\sqrt{d}}{(\sqrt{d}+1)^2}\log 2 \le \frac{\log 2}{2}$, and $U_\lambda(d) \le \frac{d}{2(d-1)^2}(W(cd)^2 + 2W(cd) - W(c)^2 - 2W(c))$ ($d > 1$). Thus **Remark 8 is false at every $d > 0$**, uniformly on $[0, \infty)$:
   $$\sup_{d \ge 0}\left|\frac{g_\lambda(d)}{\log(1+\lambda)} - \tilde{g}(d)\right| \le \frac{\log 2}{2\log(1+\lambda)} \xrightarrow{\lambda\to\infty} 0.$$
2. **Theorem 2 (Strict separation & sharp large-$\lambda$ trichotomy, proved by hand):** With $L := \log(1+\lambda)$, $g_\lambda(d) > \tilde{g}(d)L$ strictly for all $\lambda, d > 0$ (and $g_\lambda(0) = L$). Whenever $\theta(\max(d,1))L - 2\sqrt{(\log 2)L} \ge \log 2$ ($\lambda \ge 1$), $\overline{g}_\lambda(d) - \tilde{g}(d)L \le 2\tilde{g}(d)(1+\lambda)^{-\theta(\max(d,1))}e^{2\sqrt{(\log 2)L}}$. As $\lambda \to \infty$ for fixed $d > 0$, both $g_\lambda(d) - \tilde{g}(d)L$ and $\overline{g}_\lambda(d) - \tilde{g}(d)L$ are asymptotic to:
   - $\frac{36 d}{(d-1)^2}\frac{(1+\lambda)^{-1/3}}{L^2}$ ($0 < d < 1$); $\frac{1}{2}(1+\lambda)^{-1/3}$ ($d = 1$); $\frac{1}{d(d-1)|\theta'(d)|}\frac{(1+\lambda)^{-\theta(d)}}{L}$ ($d > 1$).
3. **Theorem 3 (Joint $(\lambda, d)$ phase barrier, proved by hand):**
   - For $\lambda = d^{-\beta}$ ($\beta \in [0, 1)$), $g_{d^{-\beta}}(d) = (\frac{(1-\beta)^2}{2}+o(1))\frac{(\log d)^2}{d}$; for fixed $\lambda \in (0, 2]$, both $g_\lambda(d)$ and $\tilde{g}(d)L + U_\lambda(d)$ equal $\frac{(\log d)^2 - 2(\log d)\log\log d + 2(\log\lambda+1)\log d}{2d} + O_\lambda(\frac{(\log\log d)^2}{d})$.
   - For $\lambda = d^\alpha$ ($\alpha > 0$), $\overline{g}_{d^\alpha}(d) \le (\alpha + \frac{1}{2} + o(1))\frac{(\log d)^2}{d}$, strictly below Prop. 9 by $(\frac{\alpha^2}{2}+o(1))\frac{(\log d)^2}{d}$.
   - Whenever $d_k \to \infty$ with $\log(1+\lambda_k)/\log d_k \to \infty$, $\overline{g}_{\lambda_k}(d_k)/\log(1+\lambda_k) = (1+o(1))\frac{\log d_k}{d_k}$.

### Method
Convexity gives $b(x) - x a(x) = L - (f_\lambda(x) - x f'_\lambda(x)) \ge 0$, forcing $b(x) \ge -u_\lambda(x)$, which integrates via the Shearer factor $\frac{d}{dx}[\frac{(x-1)^2}{x}\Delta_\lambda(x)] = -\frac{x-1}{x^2}b(x)$ from $1$ to $d$. Theorem 2 pairs a two-round convexity bootstrap with a compact-bump perturbation and tangent truncation at $0$.

### How to check
Run `sh run_all.sh` (< 3 s, stdlib Python 3, zero `assert`). `verify_all.py` (float64/Simpson/bisection) and `verify_independent.py` (55-digit `Decimal`/8-pt Gauss–Legendre/Newton) independently verify Theorems 1–3, BvdHK Lemma 4/Thm. 5, bump constructions, and 5 negative controls.

### What is not ours
Erdős #165, Shearer (1983), Hefty–Horn–King–Pfender (2025/2026), and Buys–van den Heuvel–Kang (2026). Written by Google Gemini in Antigravity at Daniel Seijo's request, verified with Python scripts; not reviewed by a human mathematician.

### Status
Complete hand-proved resolution of BvdHK Remark 8 and exact asymptotics of Lemma 3; partial analytic barrier on Erdős #165 (remains open).
