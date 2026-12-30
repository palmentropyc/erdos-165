# Resolution of Buys–van den Heuvel–Kang Remark 8 and Exact Asymptotics of the Partition-Function Shearer Induction (Partial Result Related to Erdős Problem #165)

## 1. Context, Definitions, and Status of Erdős Problem #165

**Status of the printed problem:** Erdős Problem #165 asks for an asymptotic formula for the off-diagonal Ramsey number $R(3, k)$ as $k \to \infty$. The problem remains **open**. The current best asymptotic bounds are
$$\left(\frac{1}{2} + o(1)\right)\frac{k^2}{\log k} \le R(3, k) \le \bigl(1 + o(1)\bigr)\frac{k^2}{\log k},$$
where the upper bound is due to Shearer (1983) via an inductive bound on the independence number $\alpha(G)$ of triangle-free graphs of average degree $d$, and the lower bound is due to Hefty, Horn, King, and Pfender (arXiv:2510.19718v3, 2025/2026), improving Kim (1995), Bohman–Keevash (2021) / Fiz Pontiveros–Griffiths–Morris (2020), and Campos–Jenssen–Michelen–Sahasrabudhe (arXiv:2505.13371, 2025). **Nothing in this note changes any bound on $R(3, k)$.**

To study the number of independent sets and the independence polynomial (hard-core partition function) $Z_G(\lambda) = \sum_{I \in \mathcal{I}(G)} \lambda^{|I|}$ of triangle-free graphs $G = (V, E)$ of average degree $d$, Buys, van den Heuvel, and Kang (*Triangle-free graphs with the fewest independent sets*, arXiv:2503.10002v2, Nov. 2026) generalized Shearer's inductive method. Define the extremal parameters
$$F_\lambda(d) := \inf\left\{\frac{\log Z_G(\lambda)}{|V|} : G \text{ triangle-free},\; d(G) \le d\right\}, \qquad \widetilde{F}_\infty(d) := \inf\left\{\frac{\alpha(G)}{|V|} : G \text{ triangle-free},\; d(G) \le d\right\}.$$
By Lemma 2 of Buys–van den Heuvel–Kang,
$$\lim_{\lambda \to \infty} \frac{F_\lambda(d)}{\log(1+\lambda)} = \widetilde{F}_\infty(d) \qquad (\forall d \ge 0).$$
Shearer (1983) proved that if $f : [0, \infty) \to \mathbb{R}$ is non-increasing, differentiable, and convex, and satisfies
$$(1) \qquad 1 + (x - x^2) f'(x) \ge (x + 1) f(x) \qquad (\forall x > 0),$$
then $\widetilde{F}_\infty(d) \ge f(d)$ for all $d \ge 0$, with optimal solution
$$\tilde{g}(x) := \begin{cases} 1 & x = 0, \\ \tfrac{1}{2} & x = 1, \\ \dfrac{x \log x - x + 1}{(x-1)^2} & x \in (0,1) \cup (1,\infty). \end{cases}$$
Buys, van den Heuvel, and Kang (Lemma 3 of arXiv:2503.10002v2) proved that for any $\lambda \ge 0$, if $f_\lambda : [0, \infty) \to \mathbb{R}$ is non-increasing, differentiable, and convex, and satisfies
$$(2) \qquad \exp\bigl(-x f'_\lambda(x) - f_\lambda(x)\bigr) + \lambda \exp\bigl((x - x^2) f'_\lambda(x) - (x + 1) f_\lambda(x)\bigr) \ge 1 \qquad (\forall x \ge 0),$$
then $F_\lambda(d) \ge f_\lambda(d)$ for all $d \ge 0$. In Remark 8 (p. 8 of arXiv:2503.10002v2), noting that $d \mapsto f(d)\log(1+\lambda)$ satisfies the hypothesis of Lemma 3 whenever $f$ is non-increasing, differentiable, convex, and satisfies (1), the authors define
$$\tilde{g}(d) = \sup\{f(d) : f \text{ non-increasing differentiable convex satisfying } (1)\},$$
$$g_\lambda(d) = \sup\{f_\lambda(d) : f_\lambda \text{ non-increasing differentiable convex satisfying } (2)\},$$
and pose the following analytic open question to test whether their partition-function induction can strictly beat Shearer's induction in the independence-number limit $\lambda \to \infty$:

> **Question (Buys–van den Heuvel–Kang, Remark 8):** *Is there some $d > 0$ for which $\limsup_{\lambda \to \infty} \dfrac{g_\lambda(d)}{\log(1+\lambda)} > \tilde{g}(d)$?*

To avoid any ambiguity at the boundary $x = 0$ (since $\tilde{g}'(0^+) = -\infty$), we distinguish two function classes for each $\lambda > 0$:
- $\mathcal{F}_\lambda$: all non-increasing convex functions $f_\lambda : [0, \infty) \to \mathbb{R}$ that are differentiable on $[0, \infty)$ (with a finite right derivative at $0$) and satisfy (2) for all $x \ge 0$;
- $\widetilde{\mathcal{F}}_\lambda$: all continuous, non-increasing, convex functions $f_\lambda : [0, \infty) \to \mathbb{R}$ that are differentiable on $(0, \infty)$ and satisfy (2) for all $x > 0$.

Clearly $\mathcal{F}_\lambda \subseteq \widetilde{\mathcal{F}}_\lambda$. Write $g_\lambda(d) := \sup_{f \in \mathcal{F}_\lambda} f(d)$ and $\overline{g}_\lambda(d) := \sup_{f \in \widetilde{\mathcal{F}}_\lambda} f(d)$.

---

## 2. Main Results

Throughout, $\log$ denotes the natural logarithm, $W : [0, \infty) \to [0, \infty)$ denotes the principal branch of the Lambert $W$ function ($W(z)e^{W(z)} = z$), and we define the **Shearer slope-excess function** $\theta : [0, \infty) \to (0, 1]$ by
$$\theta(x) := \frac{d}{dx}\bigl(x\tilde{g}(x)\bigr) = \int_0^1 \frac{(1-t)^2}{(1-t+xt)^2}\,dt = \begin{cases} 1 & x = 0, \\ \tfrac{1}{3} & x = 1, \\ \dfrac{x^2 - 2x\log x - 1}{(x-1)^3} & x \in (0,1) \cup (1,\infty). \end{cases}$$

For every $\lambda > 0$ and $x > 0$, let $u_\lambda(x) > 0$ be the unique positive solution to
$$e^{-u/x} + \frac{\lambda}{1+\lambda} e^{-u} = 1,$$
and let $u_\infty(x) > 0$ be the unique positive solution to $e^{-u/x} + e^{-u} = 1$. Define $U_\lambda, U_\infty : [0, \infty) \to [0, \infty)$ by $U_\lambda(0) = U_\infty(0) = 0$, $U_\lambda(1) = \frac{1}{2}\log\bigl(\frac{1+2\lambda}{1+\lambda}\bigr)$, $U_\infty(1) = \frac{\log 2}{2}$, and for $d \in (0, 1) \cup (1, \infty)$,
$$U_\lambda(d) := \frac{d}{(d-1)^2} \int_{\min(1,d)}^{\max(1,d)} \frac{|x-1|}{x^2}\,u_\lambda(x)\,dx, \qquad U_\infty(d) := \frac{d}{(d-1)^2} \int_{\min(1,d)}^{\max(1,d)} \frac{|x-1|}{x^2}\,u_\infty(x)\,dx.$$

### Theorem 1 (Universal Non-Asymptotic Excess Bound and Uniform Negative Answer to Remark 8)
*Proved completely by hand.* For every $\lambda > 0$ and every $d \ge 0$,
$$\tilde{g}(d)\log(1+\lambda) \le g_\lambda(d) \le \overline{g}_\lambda(d) \le \tilde{g}(d)\log(1+\lambda) + U_\lambda(d).$$
Moreover, with $c := \frac{\lambda}{1+\lambda} \in (0, 1)$:
1. *(Exact symmetry and uniform closed-form bound)* $U_\infty(1/d) = U_\infty(d)$ for all $d > 0$, and for all $\lambda > 0$ and all $d \ge 0$,
   $$U_\lambda(d) \le U_\infty(d) \le \frac{2\sqrt{d}}{(\sqrt{d}+1)^2}\log 2 \le \frac{\log 2}{2},$$
   with strict inequality $U_\lambda(d) < U_\infty(d)$ whenever $d > 0$.
2. *(Sharp large-$d$ Lambert-$W$ bound)* For all $\lambda > 0$ and all $d > 1$,
   $$U_\lambda(d) \le \frac{d}{2(d-1)^2}\Bigl(W(cd)^2 + 2 W(cd) - W(c)^2 - 2 W(c)\Bigr).$$

In particular, **Remark 8 of Buys, van den Heuvel, and Kang (2026) has a negative answer at every $d > 0$**, uniformly on $[0, \infty)$:
$$\sup_{d \ge 0}\left|\frac{g_\lambda(d)}{\log(1+\lambda)} - \tilde{g}(d)\right| \le \sup_{d \ge 0}\left|\frac{\overline{g}_\lambda(d)}{\log(1+\lambda)} - \tilde{g}(d)\right| \le \frac{\log 2}{2\log(1+\lambda)} \xrightarrow{\lambda \to \infty} 0.$$

### Theorem 2 (Strict Finite-$\lambda$ Separation and Exact Large-$\lambda$ Trichotomy)
*Proved completely by hand.*
1. *(Strict separation at every finite fugacity)* For every $\lambda > 0$, we have $g_\lambda(0) = \overline{g}_\lambda(0) = \log(1+\lambda)$, whereas for every $d > 0$,
   $$g_\lambda(d) > \tilde{g}(d)\log(1+\lambda).$$
2. *(Explicit non-asymptotic power-law decay)* For every $d > 0$ and every $\lambda \ge 1$ such that $\theta(\max(d,1))\log(1+\lambda) - 2\sqrt{(\log 2)\log(1+\lambda)} \ge \log 2$,
   $$\overline{g}_\lambda(d) - \tilde{g}(d)\log(1+\lambda) \le 2\tilde{g}(d)\,(1+\lambda)^{-\theta(\max(d,1))}\exp\!\left(2\sqrt{(\log 2)\log(1+\lambda)}\right).$$
3. *(Exact sharp large-$\lambda$ asymptotics)* For every fixed $d > 0$, as $\lambda \to \infty$, both $g_\lambda(d) - \tilde{g}(d)\log(1+\lambda)$ and $\overline{g}_\lambda(d) - \tilde{g}(d)\log(1+\lambda)$ satisfy the exact asymptotic trichotomy
   $$g_\lambda(d) - \tilde{g}(d)\log(1+\lambda) \sim \overline{g}_\lambda(d) - \tilde{g}(d)\log(1+\lambda) \sim \begin{cases} \dfrac{36 d}{(d-1)^2}\cdot\dfrac{(1+\lambda)^{-1/3}}{(\log(1+\lambda))^2} & (0 < d < 1), \\[12pt] \dfrac{1}{2}(1+\lambda)^{-1/3} & (d = 1), \\[12pt] \dfrac{1}{d(d-1)|\theta'(d)|}\cdot\dfrac{(1+\lambda)^{-\theta(d)}}{\log(1+\lambda)} & (d > 1), \end{cases}$$
   where
   $$|\theta'(d)| = -\theta'(d) = 2\int_0^1 \frac{t(1-t)^2}{(1-t+dt)^3}\,dt = \frac{d^2 + 4d - 5 - 2(2d+1)\log d}{(d-1)^4} > 0.$$

### Theorem 3 (Joint $(\lambda, d) \to \infty$ Phase Structure and Barrier vs. Random Graphs)
*Proved completely by hand.*
1. *(Sub-unit fugacity: exact matching of Theorem 5 and Proposition 9)* For any fixed $\beta \in [0, 1)$, setting $\lambda = d^{-\beta}$ gives
   $$g_{d^{-\beta}}(d) = \overline{g}_{d^{-\beta}}(d) = \left(\frac{(1-\beta)^2}{2} + o(1)\right)\frac{(\log d)^2}{d} \qquad (d \to \infty).$$
   More finely, for every fixed $\lambda \in (0, 2]$ as $d \to \infty$, both $g_\lambda(d)$ (and $\overline{g}_\lambda(d)$) and the upper bound $\tilde{g}(d)\log(1+\lambda) + U_\lambda(d)$ match Buys–van den Heuvel–Kang's Lemma 4 / Theorem 5 lower bound and Proposition 9 random-graph upper bound $\varphi(\lambda, d) = \frac{W(\lambda d)^2 + 2 W(\lambda d)}{2d}$ through three asymptotic terms:
   $$g_\lambda(d) = \overline{g}_\lambda(d) + O_\lambda\!\left(\frac{(\log\log d)^2}{d}\right) = \tilde{g}(d)\log(1+\lambda) + U_\lambda(d) + O_\lambda\!\left(\frac{(\log\log d)^2}{d}\right) = \frac{(\log d)^2 - 2(\log d)\log\log d + 2(\log\lambda + 1)\log d}{2d} + O_\lambda\!\left(\frac{(\log\log d)^2}{d}\right).$$
2. *(Polynomially growing fugacity: strict barrier below Proposition 9)* For any fixed $\alpha > 0$, setting $\lambda = d^\alpha$ gives
   $$\overline{g}_{d^\alpha}(d) \le \left(\alpha + \frac{1}{2} + o(1)\right)\frac{(\log d)^2}{d} \qquad (d \to \infty),$$
   which falls strictly below the random-graph exponent $\varphi(d^\alpha, d) = \bigl(\frac{(1+\alpha)^2}{2} + o(1)\bigr)\frac{(\log d)^2}{d}$ of Buys–van den Heuvel–Kang Proposition 9 by $\bigl(\frac{\alpha^2}{2} + o(1)\bigr)\frac{(\log d)^2}{d}$.
3. *(Ramsey / Shearer regime)* Along any sequence $(\lambda_k, d_k)$ with $d_k \to \infty$ and $\frac{\log(1+\lambda_k)}{\log d_k} \to \infty$,
   $$\frac{\overline{g}_{\lambda_k}(d_k)}{\log(1+\lambda_k)} = \bigl(1 + o(1)\bigr)\tilde{g}(d_k) = \bigl(1 + o(1)\bigr)\frac{\log d_k}{d_k}.$$
   Consequently, Lemma 3 of Buys–van den Heuvel–Kang cannot improve the asymptotic constant $1$ in Shearer's bound $\alpha(G) \ge (1+o(1))\frac{\log d}{d}|V|$ (nor in $R(3, k) \le (1+o(1))\frac{k^2}{\log k}$) along any joint path with $\log\lambda \gg \log d$.

---

## 3. Preliminaries: Integral Representations and Regularity

### Lemma 1 (Integral Representations and Properties of $\tilde{g}$ and $\theta$)
For every $x \ge 0$,
$$\tilde{g}(x) = \int_0^1 \frac{1-t}{1-t+xt}\,dt, \qquad \theta(x) = \int_0^1 \frac{(1-t)^2}{(1-t+xt)^2}\,dt.$$
Consequently:
1. $\tilde{g} \in C([0, \infty)) \cap C^\infty((0, \infty))$ with $\tilde{g}(0) = 1$, $\tilde{g}(1) = \frac{1}{2}$, $\tilde{g}(1/x) = 1 - \tilde{g}(x)$ ($x > 0$), $\tilde{g}'(x) = -\int_0^1 \frac{t(1-t)}{(1-t+xt)^2}\,dt < 0$, and $\tilde{g}''(x) = 2\int_0^1 \frac{t^2(1-t)}{(1-t+xt)^3}\,dt > 0$ for all $x > 0$. Moreover, $1 + (x - x^2)\tilde{g}'(x) - (x + 1)\tilde{g}(x) = 0$ for all $x > 0$.
2. $\theta \in C([0, \infty)) \cap C^\infty((0, \infty))$ with $\theta(0) = 1$, $\theta(1) = \frac{1}{3}$, $\theta(1/x) = x\theta(x)$ ($x > 0$), $\theta'(x) = -2\int_0^1 \frac{t(1-t)^2}{(1-t+xt)^3}\,dt < 0$, and $\theta''(x) = 6\int_0^1 \frac{t^2(1-t)^2}{(1-t+xt)^4}\,dt > 0$ for all $x > 0$. In particular, $\theta$ is strictly decreasing and strictly convex on $[0, \infty)$, $\theta'(1) = -\frac{1}{6}$, and $1 - \theta(x) \ge \frac{2}{3}x$ for all $x \in [0, 1]$.
3. For all $x > 0$ and all $\eta \in (0, 1)$,
   $$\frac{\tilde{g}\bigl((1-\eta)x\bigr) - \tilde{g}(x)}{\eta x} \le \frac{-\tilde{g}'(x)}{1-\eta}.$$

*Proof.* At $x = 0$ and $x = 1$, direct evaluation gives $\int_0^1 1\,dt = 1 = \tilde{g}(0)$ and $\int_0^1 (1-t)\,dt = \frac{1}{2} = \tilde{g}(1)$. For $x \in (0,1) \cup (1,\infty)$, substituting $s = 1 - t$ yields $1 - t + xt = x - (x-1)s$ and
$$\int_0^1 \frac{s}{x - (x-1)s}\,ds = \frac{1}{x-1}\int_0^1 \left(\frac{x}{x - (x-1)s} - 1\right)ds = \frac{1}{x-1}\left(\frac{x\log x}{x-1} - 1\right) = \frac{x\log x - x + 1}{(x-1)^2} = \tilde{g}(x).$$
On any compact subinterval of $(0, \infty)$, the integrand is smooth with uniformly bounded derivatives in $x$, so differentiating under the integral sign gives the formulas for $\tilde{g}'$ and $\tilde{g}''$, establishing strict monotonicity and strict convexity. A direct algebraic check gives $\tilde{g}(1/x) = \frac{x^2 - x - x\log x}{(x-1)^2} = 1 - \tilde{g}(x)$ and
$$\frac{d}{dx}\left[\frac{(x-1)^2}{x}\tilde{g}(x)\right] = \frac{d}{dx}\left(\log x - 1 + \frac{1}{x}\right) = \frac{x - 1}{x^2}.$$
Expanding the left-hand side via the product rule gives
$$\frac{x-1}{x^2}\Bigl[(x^2 - x)\tilde{g}'(x) + (x + 1)\tilde{g}(x)\Bigr] = \frac{x-1}{x^2},$$
hence $1 + (x - x^2)\tilde{g}'(x) - (x + 1)\tilde{g}(x) = 0$ for all $x \ne 1$, and by continuity at $x = 1$ as well.

Next, for $x > 0$, differentiating $x\tilde{g}(x) = \int_0^1 \frac{x(1-t)}{1-t+xt}\,dt$ under the integral sign gives
$$\theta(x) = \frac{d}{dx}\bigl(x\tilde{g}(x)\bigr) = \int_0^1 \frac{(1-t)(1-t+xt) - xt(1-t)}{(1-t+xt)^2}\,dt = \int_0^1 \frac{(1-t)^2}{(1-t+xt)^2}\,dt.$$
Direct differentiation of $\frac{x^2\log x - x^2 + x}{(x-1)^2}$ for $x \ne 1$ produces the closed form $\theta(x) = \frac{x^2 - 2x\log x - 1}{(x-1)^3}$, and differentiating again gives
$$\theta'(x) = \frac{(2x - 2\log x - 2)(x-1) - 3(x^2 - 2x\log x - 1)}{(x-1)^4} = -\frac{x^2 + 4x - 5 - 2(2x+1)\log x}{(x-1)^4}.$$
From the integral representation, $\theta(0) = 1$, $\theta(1) = \int_0^1 (1-t)^2\,dt = \frac{1}{3}$, $\theta'(1) = -2\int_0^1 t(1-t)^2\,dt = -\frac{1}{6}$, and $\theta'(x) < 0 < \theta''(x)$ for all $x > 0$. By convexity of $\theta$ on $[0, 1]$, $\theta(x) \le (1-x)\theta(0) + x\theta(1) = 1 - \frac{2}{3}x$, so $1 - \theta(x) \ge \frac{2}{3}x$ on $[0, 1]$. Replacing $x$ by $1/x$ in the closed form gives $\theta(1/x) = x\theta(x)$.

For part 3, let $y = (1-\eta)x$ with $\eta \in (0, 1)$. For every $t \in [0, 1]$,
$$1 - t + yt = (1-\eta)(1 - t + xt) + \eta(1 - t) \ge (1-\eta)(1 - t + xt).$$
Hence
$$\frac{\tilde{g}(y) - \tilde{g}(x)}{x - y} = \int_0^1 \frac{t(1-t)}{(1-t+yt)(1-t+xt)}\,dt \le \frac{1}{1-\eta}\int_0^1 \frac{t(1-t)}{(1-t+xt)^2}\,dt = \frac{-\tilde{g}'(x)}{1-\eta}. \qquad \square$$

### Lemma 2 (Regularity, Boundary Bound at $0$, and Tangent Truncation)
Let $\lambda > 0$ and write $L := \log(1+\lambda) > 0$.
1. Every $f_\lambda \in \widetilde{\mathcal{F}}_\lambda$ belongs to $C^1((0, \infty))$ and satisfies $\lim_{x \to 0^+} x f'_\lambda(x) = 0$ and $f_\lambda(0) \le L$.
2. Suppose $f \in \widetilde{\mathcal{F}}_\lambda$ satisfies $f(0) = L$, and suppose there is $\varepsilon > 0$ such that
   $$b_f(\varepsilon) := L + (\varepsilon - \varepsilon^2)f'(\varepsilon) - (\varepsilon + 1)f(\varepsilon) = 0 \qquad \text{and} \qquad 4\varepsilon\bigl(-f'(\varepsilon)\bigr) \le f(\varepsilon) - \varepsilon f'(\varepsilon).$$
   Then the tangent-truncated function
   $$f_\varepsilon(x) := \begin{cases} f(\varepsilon) + (x - \varepsilon)f'(\varepsilon) & 0 \le x \le \varepsilon, \\ f(x) & x \ge \varepsilon \end{cases}$$
   belongs to $\mathcal{F}_\lambda$ (in particular, $f_\varepsilon \in C^1([0, \infty))$).
3. For every $\lambda > 0$ and every $d > 0$, we have $\tilde{g}(d)\log(1+\lambda) \le g_\lambda(d) \le \overline{g}_\lambda(d)$; and at $d = 0$, $g_\lambda(0) = \overline{g}_\lambda(0) = \log(1+\lambda)$.

*Proof.*
1. Since $f_\lambda$ is convex and differentiable on $(0, \infty)$, its derivative $f'_\lambda$ is non-decreasing on $(0, \infty)$. By Darboux's theorem, a derivative on an open interval has the intermediate value property and therefore cannot have jump discontinuities; hence $f'_\lambda$ is continuous on $(0, \infty)$. For every $x > 0$, monotonicity gives $x f'_\lambda(x) \le 0$, while convexity on $[0, x]$ gives $f_\lambda(0) \ge f_\lambda(x) - x f'_\lambda(x)$, so $f_\lambda(x) - f_\lambda(0) \le x f'_\lambda(x) \le 0$. Since $f_\lambda$ is continuous at $0$, the squeeze theorem gives $\lim_{x \to 0^+} x f'_\lambda(x) = 0$. Letting $x \to 0^+$ in (2) gives $(1+\lambda)e^{-f_\lambda(0)} \ge 1$, i.e., $f_\lambda(0) \le \log(1+\lambda) = L$.

2. Clearly $f_\varepsilon \in C^1([0, \infty))$ since the affine piece on $[0, \varepsilon]$ matches both the value and derivative of $f$ at $\varepsilon$. Write $m := -f'(\varepsilon) \ge 0$ and $c := f(\varepsilon) + \varepsilon m = f(\varepsilon) - \varepsilon f'(\varepsilon)$. Because $f'_\varepsilon(x) = -m \le 0$ on $[0, \varepsilon]$ and $f'_\varepsilon(x) = f'(x) \le 0$ is non-decreasing on $[\varepsilon, \infty)$ with $f'(\varepsilon) = -m$, $f_\varepsilon$ is non-increasing and convex on $[0, \infty)$. By convexity of $f$ on $[0, \varepsilon]$, $c = f(\varepsilon) - \varepsilon f'(\varepsilon) \le f(0) = L$. For $x \ge \varepsilon$, $f_\varepsilon$ coincides with $f$ and hence satisfies (2). For $x \in [0, \varepsilon]$, we compute
   $$a_\varepsilon(x) := -x f'_\varepsilon(x) - f_\varepsilon(x) = 2mx - c \ge -c \ge -L,$$
   $$b_\varepsilon(x) := L + (x - x^2)f'_\varepsilon(x) - (x+1)f_\varepsilon(x) = (L - c) - cx + 2mx^2.$$
   Note that $b_\varepsilon(\varepsilon) = b_f(\varepsilon) = 0$ and, for all $x \in [0, \varepsilon]$,
   $$b'_\varepsilon(x) = 4mx - c \le 4\varepsilon m - c \le 0$$
   by hypothesis. Hence $b_\varepsilon(x) \ge b_\varepsilon(\varepsilon) = 0$ for all $x \in [0, \varepsilon]$. Therefore, on $[0, \varepsilon]$,
   $$e^{a_\varepsilon(x)} + \lambda e^{b_\varepsilon(x) - L} = e^{a_\varepsilon(x)} + \frac{\lambda}{1+\lambda} e^{b_\varepsilon(x)} \ge e^{-L} + \frac{\lambda}{1+\lambda} = \frac{1}{1+\lambda} + \frac{\lambda}{1+\lambda} = 1,$$
   so $f_\varepsilon$ satisfies (2) on all of $[0, \infty)$, proving $f_\varepsilon \in \mathcal{F}_\lambda$.

3. First observe that $f := L\tilde{g} \in \widetilde{\mathcal{F}}_\lambda$: for all $x > 0$, $b_f(x) = 0$ by Lemma 1(1), while $a_f(x) = -L\theta(x) > -L$ by Lemma 1(2), so $e^{a_f(x)} + \frac{\lambda}{1+\lambda}e^{b_f(x)} > e^{-L} + \frac{\lambda}{1+\lambda} = 1$. Since $\lim_{\varepsilon \to 0^+} \varepsilon f'(\varepsilon) = 0$ and $\lim_{\varepsilon \to 0^+} f(\varepsilon) = L > 0$, the condition $4\varepsilon(-f'(\varepsilon)) \le f(\varepsilon) - \varepsilon f'(\varepsilon)$ holds for all sufficiently small $\varepsilon > 0$. For any $d > 0$, taking such an $\varepsilon \in (0, d)$ gives $f_\varepsilon \in \mathcal{F}_\lambda$ with $f_\varepsilon(d) = f(d) = L\tilde{g}(d)$, proving $g_\lambda(d) \ge L\tilde{g}(d)$. For $d = 0$, $g_\lambda(0) \ge f_\varepsilon(0) = f(\varepsilon) - \varepsilon f'(\varepsilon) \to L$ as $\varepsilon \to 0^+$, while part 1 gives $\overline{g}_\lambda(0) \le L$; hence $g_\lambda(0) = \overline{g}_\lambda(0) = L$. $\square$

---

## 4. Proof of Theorem 1

### Lemma 3 (Elementary Bounds on $u_\lambda$ and $u_\infty$)
Let $\lambda > 0$, $c := \frac{\lambda}{1+\lambda} \in (0, 1)$, and $x > 0$.
1. The equation $e^{-u/x} + c e^{-u} = 1$ has a unique positive root $u_\lambda(x)$, which is continuous and strictly increasing in both $x$ and $\lambda$, and satisfies $u_\lambda(x) < u_\infty(x)$ and $u_\infty(1/x) = u_\infty(x)/x$.
2. For all $t > 0$, $2^{-t} + 2^{-1/t} \le 1$, with equality if and only if $t = 1$. Consequently,
   $$u_\lambda(x) < u_\infty(x) \le \sqrt{x}\,\log 2 \qquad (\forall x > 0).$$
3. For all $x > 1$,
   $$u_\lambda(x) \le \frac{x}{x-1}\,W\bigl(c(x-1)\bigr) \le \frac{x}{x-1}\,W(cx).$$

*Proof.*
1. For fixed $x > 0$ and $c \in (0, 1]$, $\psi(u) := e^{-u/x} + c e^{-u}$ is continuous and strictly decreasing on $[0, \infty)$ with $\psi(0) = 1 + c > 1$ and $\lim_{u \to \infty} \psi(u) = 0$, so there is a unique root $u > 0$. Monotonicity and continuity in $x$ and $c$ follow immediately from strict monotonicity of $\psi$ in $u$, $x$, and $c$, and $c < 1$ implies $u_\lambda(x) < u_\infty(x)$. Replacing $(x, u)$ by $(1/x, u/x)$ leaves $e^{-u/x} + e^{-u} = 1$ invariant, so $u_\infty(1/x) = u_\infty(x)/x$.

2. By $t \leftrightarrow 1/t$ symmetry, assume $t \ge 1$. Set $h(t) := 2^{-t} + 2^{-1/t}$. Its derivative is
   $$h'(t) = (\log 2)\left(-2^{-t} + \frac{1}{t^2} 2^{-1/t}\right).$$
   Thus $h'(t) < 0$ if and only if $t^2 2^{-t} > 2^{-1/t}$, equivalently $\phi(t) := 2\log t - (t - 1/t)\log 2 > 0$. Note $\phi(1) = 0$ and
   $$t^2 \phi'(t) = -(\log 2) t^2 + 2t - \log 2.$$
   At $t = 1$, $t^2\phi'(t) = 2(1 - \log 2) > 0$, while the quadratic $-(\log 2)t^2 + 2t - \log 2$ tends to $-\infty$ as $t \to \infty$ and has a unique root in $(1, \infty)$. Therefore $\phi'(t)$ changes sign exactly once on $(1, \infty)$ (from positive to negative). Since $\phi(1) = 0$ and $\lim_{t \to \infty} \phi(t) = -\infty$, $\phi$ increases from $0$ to a positive maximum and then decreases to $-\infty$, crossing $0$ at a unique $t_0 > 1$. Hence $h$ is strictly decreasing on $[1, t_0]$ and strictly increasing on $[t_0, \infty)$. For every $t > 1$,
   $$h(t) < \max\Bigl(h(1),\; \lim_{s \to \infty} h(s)\Bigr) = \max(1, 1) = 1.$$
   Setting $t = \sqrt{x}$ gives $e^{-(\sqrt{x}\log 2)/x} + e^{-\sqrt{x}\log 2} = 2^{-1/\sqrt{x}} + 2^{-\sqrt{x}} \le 1$, so by strict decrease of $u \mapsto e^{-u/x} + e^{-u}$, we conclude $u_\lambda(x) < u_\infty(x) \le \sqrt{x}\log 2$.

3. Let $x > 1$ and $u = u_\lambda(x) > 0$. Using $e^y \ge 1 + y$ for $y = u/x > 0$ gives $1 - e^{-u/x} \ge \frac{u}{x} e^{-u/x}$. Substituting $1 - e^{-u/x} = c e^{-u}$ yields
   $$c e^{-u} \ge \frac{u}{x} e^{-u/x} \iff u e^{u(1 - 1/x)} \le cx.$$
   Multiplying both sides by $1 - \frac{1}{x} = \frac{x-1}{x} > 0$ gives
   $$\left(u\frac{x-1}{x}\right)\exp\!\left(u\frac{x-1}{x}\right) \le c(x-1).$$
   Since $W$ is strictly increasing on $[0, \infty)$, it follows that $u\frac{x-1}{x} \le W(c(x-1)) \le W(cx)$, proving part 3. $\square$

### Proof of Theorem 1
Let $\lambda > 0$, $L := \log(1+\lambda) > 0$, $c := \frac{\lambda}{1+\lambda}$, and let $f_\lambda \in \widetilde{\mathcal{F}}_\lambda$. Define for $x > 0$:
$$a(x) := -x f'_\lambda(x) - f_\lambda(x), \qquad b(x) := L + (x - x^2) f'_\lambda(x) - (x + 1) f_\lambda(x), \qquad \Delta_\lambda(x) := f_\lambda(x) - L\tilde{g}(x).$$
Notice that (2) is equivalent to
$$(3) \qquad e^{a(x)} + c\,e^{b(x)} \ge 1 \qquad (\forall x > 0).$$

**Step 1 (Algebraic convexity coupling).** For every $x > 0$, an exact cancellation gives
$$b(x) - x a(x) = \bigl[L + (x - x^2)f'_\lambda(x) - (x+1)f_\lambda(x)\bigr] - x\bigl[-x f'_\lambda(x) - f_\lambda(x)\bigr] = L - \bigl(f_\lambda(x) - x f'_\lambda(x)\bigr).$$
By convexity of $f_\lambda$ on $[0, \infty)$ and Lemma 2(1), $f_\lambda(x) - x f'_\lambda(x) \le f_\lambda(0) \le L$. Therefore
$$(4) \qquad b(x) \ge x a(x), \qquad \text{i.e.,} \qquad a(x) \le \frac{b(x)}{x} \qquad (\forall x > 0).$$

**Step 2 (Pointwise lower bound on $b(x)$).** Substituting (4) into (3) yields
$$e^{b(x)/x} + c\,e^{b(x)} \ge 1 \qquad (\forall x > 0).$$
Because $u \mapsto e^{-u/x} + c e^{-u}$ is strictly decreasing and equals $1$ at $u_\lambda(x)$, it follows that
$$(5) \qquad b(x) \ge -u_\lambda(x) \qquad (\forall x > 0).$$

**Step 3 (Shearer integrating factor).** Because $L + (x - x^2)(L\tilde{g}'(x)) - (x+1)(L\tilde{g}(x)) = 0$ by Lemma 1(1), we have
$$b(x) = (x - x^2)\Delta'_\lambda(x) - (x + 1)\Delta_\lambda(x) \qquad (\forall x > 0).$$
Set $\mu(x) := \frac{(x-1)^2}{x}$. By Lemma 2(1), $\Delta_\lambda \in C^1((0, \infty))$, so $\mu\Delta_\lambda \in C^1((0, \infty))$ and $b \in C((0, \infty))$. Differentiating $\mu(x)\Delta_\lambda(x)$ yields the exact identity
$$(6) \qquad \frac{d}{dx}\bigl[\mu(x)\Delta_\lambda(x)\bigr] = \frac{(x-1)^2}{x}\Delta'_\lambda(x) + \frac{x^2 - 1}{x^2}\Delta_\lambda(x) = -\frac{x - 1}{x^2}\,b(x) \qquad (\forall x > 0).$$

Now consider each value of $d \ge 0$:
- **$d = 0$:** By Lemma 2(1), $\Delta_\lambda(0) = f_\lambda(0) - L \le 0 = U_\lambda(0)$.
- **$d = 1$:** Evaluating $b(1) = -2\Delta_\lambda(1)$ and applying (5) gives $\Delta_\lambda(1) \le \frac{1}{2}u_\lambda(1) = \frac{1}{2}\log(1+c) = \frac{1}{2}\log\bigl(\frac{1+2\lambda}{1+\lambda}\bigr) = U_\lambda(1)$.
- **$d > 1$:** Integrating (6) from $1$ to $d$ (using $\mu(1) = 0$) and applying (5) with $\frac{x-1}{x^2} \ge 0$ on $[1, d]$ gives
  $$\frac{(d-1)^2}{d}\Delta_\lambda(d) = -\int_1^d \frac{x-1}{x^2}\,b(x)\,dx \le \int_1^d \frac{x-1}{x^2}\,u_\lambda(x)\,dx,$$
  so $\Delta_\lambda(d) \le U_\lambda(d)$.
- **$0 < d < 1$:** Integrating (6) from $d$ to $1$ (using $\mu(1) = 0$) and applying (5) with $\frac{1-x}{x^2} \ge 0$ on $[d, 1]$ gives
  $$-\frac{(d-1)^2}{d}\Delta_\lambda(d) = \int_d^1 \frac{1-x}{x^2}\,b(x)\,dx \ge -\int_d^1 \frac{1-x}{x^2}\,u_\lambda(x)\,dx,$$
  so again $\Delta_\lambda(d) \le U_\lambda(d)$.

Taking the supremum over $f_\lambda \in \widetilde{\mathcal{F}}_\lambda$ and combining with Lemma 2(3) establishes $\tilde{g}(d)L \le g_\lambda(d) \le \overline{g}_\lambda(d) \le \tilde{g}(d)L + U_\lambda(d)$ for all $d \ge 0$.

**Step 4 (Closed-form bounds and symmetry for $U_\lambda$ and $U_\infty$).** By Lemma 3(1), $u_\lambda(x) < u_\infty(x)$ for all $x > 0$, so $U_\lambda(d) < U_\infty(d)$ for all $d > 0$ (and $U_\lambda(0) = U_\infty(0) = 0$). For $d > 1$, substituting $x = 1/y$ and using $u_\infty(1/y) = u_\infty(y)/y$ gives
$$U_\infty(1/d) = \frac{1/d}{(1/d - 1)^2}\int_{1/d}^1 \frac{1-x}{x^2}u_\infty(x)\,dx = \frac{d}{(d-1)^2}\int_1^d \frac{y-1}{y^2}u_\infty(y)\,dy = U_\infty(d),$$
so $U_\infty(1/d) = U_\infty(d)$ for all $d > 0$. By Lemma 3(2), for $d > 1$,
$$U_\infty(d) \le \frac{d\log 2}{(d-1)^2}\int_1^d \frac{x-1}{x^2}\sqrt{x}\,dx = \frac{d\log 2}{(d-1)^2}\Bigl[2\sqrt{x} + \frac{2}{\sqrt{x}}\Bigr]_1^d = \frac{d\log 2}{(d-1)^2}\cdot\frac{2(\sqrt{d}-1)^2}{\sqrt{d}} = \frac{2\sqrt{d}}{(\sqrt{d}+1)^2}\log 2.$$
By the inversion symmetry $U_\infty(1/d) = U_\infty(d)$ (and noticing $\frac{2\sqrt{1/d}}{(\sqrt{1/d}+1)^2} = \frac{2\sqrt{d}}{(\sqrt{d}+1)^2}$), the same bound holds for $0 < d < 1$; it is exact at $d = 1$ and $d = 0$. Since $(\sqrt{d}+1)^2 = d + 2\sqrt{d} + 1 \ge 4\sqrt{d}$ for all $d \ge 0$, we get $\frac{2\sqrt{d}}{(\sqrt{d}+1)^2}\log 2 \le \frac{\log 2}{2}$.

Finally, for $d > 1$, Lemma 3(3) gives $\frac{x-1}{x^2} u_\lambda(x) \le \frac{W(cx)}{x}$ for all $x > 1$. Substituting $w = W(cx)$ (so $cx = w e^w$ and $\frac{dx}{x} = \frac{1+w}{w}\,dw$) gives
$$U_\lambda(d) \le \frac{d}{(d-1)^2}\int_1^d \frac{W(cx)}{x}\,dx = \frac{d}{(d-1)^2}\int_{W(c)}^{W(cd)} (1 + w)\,dw = \frac{d}{2(d-1)^2}\Bigl(W(cd)^2 + 2W(cd) - W(c)^2 - 2W(c)\Bigr).$$
Dividing $0 \le \overline{g}_\lambda(d) - \tilde{g}(d)\log(1+\lambda) \le \frac{\log 2}{2}$ by $\log(1+\lambda)$ yields the uniform negative answer to Remark 8. $\square$

---

## 5. Proof of Theorem 2

### Part 1: Strict Separation ($g_\lambda(d) > \tilde{g}(d)\log(1+\lambda)$) and Lower-Bound Construction

We construct a single parameterized family of perturbations that simultaneously proves Theorem 2(1) for every finite $\lambda > 0$ and the sharp lower bound of Theorem 2(3) as $\lambda \to \infty$.

Let $0 < a < b < \infty$ and let $\beta \in C^\infty([0, \infty))$ be a nonnegative function with $\operatorname{supp}(\beta) \subseteq [a, b]$. Define $G(t) := \beta(t)/t^2$ (also in $C^\infty([0, \infty))$ with $\operatorname{supp}(G) \subseteq [a, b]$) and set
$$(7) \qquad \psi(x) := x \int_0^1 u\,G\bigl(1 + u(x-1)\bigr)\,du \qquad (x \ge 0).$$

### Lemma 4 (Properties of the Bump Response $\psi$)
With $\psi$ defined by (7):
1. $\psi \in C^\infty([0, \infty))$, $\psi(0) = 0$, $\psi(x) \ge 0$ for all $x \ge 0$, $\psi(1) = \frac{1}{2}\beta(1)$, and for all $x \in (0, 1) \cup (1, \infty)$,
   $$\psi(x) = \frac{x}{(x-1)^2}\int_1^x \frac{t-1}{t^2}\beta(t)\,dt.$$
2. For every $x > 0$, $(x - x^2)\psi'(x) - (x + 1)\psi(x) = -\beta(x)$.
3. Outside $(a, b)$ (assuming either $1 < a < b$ or $0 < a < 1 < b$):
   - If $1 < a < b$, then $\psi \equiv 0$ on $[0, a]$, while on $[b, \infty)$, $\psi(x) = C_+\frac{x}{(x-1)^2}$ with $C_+ := \int_a^b \frac{t-1}{t^2}\beta(t)\,dt \ge 0$, so $\psi'(x) = -C_+\frac{x+1}{(x-1)^3} \le 0$, $\psi''(x) = C_+\frac{2x+4}{(x-1)^4} \ge 0$, and $-(x\psi(x))' = C_+\frac{2x}{(x-1)^3} \ge 0$.
   - If $0 < a < 1 < b$, then on $[0, a]$, $\psi(x) = C_-\frac{x}{(1-x)^2}$ with $C_- := \int_a^1 \frac{1-t}{t^2}\beta(t)\,dt \ge 0$, so $\psi'(x) = C_-\frac{1+x}{(1-x)^3}$, $\psi''(x) = C_-\frac{4+2x}{(1-x)^4} \ge 0$, and $(x\psi(x))' = C_-\frac{2x}{(1-x)^3}$; while on $[b, \infty)$, $\psi(x) = C_+\frac{x}{(x-1)^2}$ with $C_+ := \int_1^b \frac{t-1}{t^2}\beta(t)\,dt \ge 0$, satisfying the same sign properties as above.
4. On any compact interval $[p, q] \subset (0, \infty)$:
   $$|\psi(x)| \le \frac{q}{2}\|G\|_\infty, \qquad |\psi'(x)| \le \frac{1}{2}\|G\|_\infty + \frac{q}{3}\|G'\|_\infty, \qquad |\psi''(x)| \le \frac{2}{3}\|G'\|_\infty + \frac{q}{4}\|G''\|_\infty.$$

*Proof.* Since $G \in C^\infty$ is compactly supported in $[a, b] \subset (0, \infty)$, $1 + u(x-1)$ stays inside a compact subset of $(0, \infty)$ whenever $G(1 + u(x-1)) \ne 0$, so $\psi \in C^\infty([0, \infty))$ and differentiating (7) under the integral sign gives
$$\psi'(x) = \int_0^1 u\,G\bigl(1+u(x-1)\bigr)\,du + x\int_0^1 u^2\,G'\bigl(1+u(x-1)\bigr)\,du,$$
$$\psi''(x) = 2\int_0^1 u^2\,G'\bigl(1+u(x-1)\bigr)\,du + x\int_0^1 u^3\,G''\bigl(1+u(x-1)\bigr)\,du,$$
which immediately yields part 4 (using $\int_0^1 u^k\,du = \frac{1}{k+1}$). At $x = 1$, $\psi(1) = G(1)\int_0^1 u\,du = \frac{1}{2}\beta(1)$. For $x \ne 1$, substituting $t = 1 + u(x-1)$ in (7) gives $\psi(x) = \frac{x}{(x-1)^2}\int_1^x \frac{t-1}{t^2}\beta(t)\,dt$. Notice that when $0 < x < 1$, $\int_1^x \frac{t-1}{t^2}\beta(t)\,dt = \int_x^1 \frac{1-t}{t^2}\beta(t)\,dt \ge 0$, so $\psi(x) \ge 0$ everywhere and $\psi(0) = 0$.

For part 2, for all $x \ne 1$ we have $\frac{d}{dx}\bigl[\frac{(x-1)^2}{x}\psi(x)\bigr] = \frac{x-1}{x^2}\beta(x)$; comparing with (6) gives $(x - x^2)\psi'(x) - (x+1)\psi(x) = -\beta(x)$ for $x \ne 1$, and continuity gives it at $x = 1$ (where $-2\psi(1) = -\beta(1)$). Part 3 is direct differentiation of $\frac{x}{(x-1)^2}$ and $\frac{x^2}{(x-1)^2}$. $\square$

*Proof of Theorem 2(1).* Fix $\lambda > 0$ (so $L = \log(1+\lambda) > 0$) and $d > 0$. Choose $0 < a < b < \infty$ and a nontrivial nonnegative $\beta_0 \in C^\infty$ with $\operatorname{supp}(\beta_0) \subseteq [a, b]$ as follows:
- If $d > 1$, take $1 < a < d < b$ with $\beta_0 > 0$ on $(a, b)$.
- If $0 < d \le 1$, take $0 < a < d \le 1 < b$ with $\beta_0 > 0$ on $(a, b)$.

Let $\psi_0$ be the response (7) to $\beta_0$; by Lemma 4(1), $\psi_0(d) > 0$. For $\kappa > 0$, set $f_\kappa(x) := L\tilde{g}(x) + \kappa \psi_0(x)$.
- **On $[b, \infty)$:** By Lemma 4(3), $\psi'_0 \le 0 \le \psi''_0$, $b_{f_\kappa}(x) = 0$, and $a_{f_\kappa}(x) = -L\theta(x) - \kappa(x\psi_0(x))' \ge -L\theta(x) > -L$, so $f_\kappa$ is strictly decreasing, strictly convex, and satisfies (2) for every $\kappa > 0$.
- **On $(0, a]$:** If $d > 1$, then $\psi_0 \equiv 0$ on $[0, a]$ and $f_\kappa = L\tilde{g}$ satisfies all conditions. If $0 < d \le 1$, then on $(0, a]$ we have $b_{f_\kappa}(x) = 0$, $\psi''_0(x) \ge 0$, $\psi'_0(x) \le C_-\frac{1+a}{(1-a)^3}$ while $\tilde{g}'(x) \le \tilde{g}'(a) < 0$, and by Lemma 1(2) and Lemma 4(3),
  $$a_{f_\kappa}(x) + L = L\bigl(1 - \theta(x)\bigr) - \kappa C_-\frac{2x}{(1-x)^3} \ge x\left(\frac{2}{3}L - \frac{2\kappa C_-}{(1-a)^3}\right) \ge 0$$
  for all sufficiently small $\kappa > 0$. Thus $f'_\kappa < 0 < f''_\kappa$ and (2) holds on $(0, a]$ for all small $\kappa > 0$.
- **On $[a, b]$:** Since $\tilde{g}' \le -c_1 < 0$ and $\tilde{g}'' \ge c_2 > 0$ on $[a, b]$ (by Lemma 1(1)), $f'_\kappa < 0 < f''_\kappa$ on $[a, b]$ for all small $\kappa > 0$. Moreover, $\theta(x) \le \theta(a) < 1$ on $[a, b]$, so at $\kappa = 0$ the left-hand side of (2) is
  $$e^{-L\theta(x)} + \frac{\lambda}{1+\lambda} \ge 1 + \bigl(e^{-L\theta(a)} - e^{-L}\bigr) > 1$$
  uniformly on $[a, b]$. By continuity in $\kappa$, (2) continues to hold on $[a, b]$ for all sufficiently small $\kappa > 0$.

Fix such a $\kappa > 0$. Then $f_\kappa \in \widetilde{\mathcal{F}}_\lambda$, $f_\kappa(0) = L$, and $b_{f_\kappa}(x) = 0$ for all $x \in (0, a]$. Applying Lemma 2(2) at a sufficiently small $\varepsilon \in (0, \min(a, d))$ produces a function $(f_\kappa)_\varepsilon \in \mathcal{F}_\lambda$ with $(f_\kappa)_\varepsilon(d) = f_\kappa(d) = L\tilde{g}(d) + \kappa\psi_0(d) > L\tilde{g}(d)$. Together with Lemma 2(3) at $d = 0$, this proves Theorem 2(1). $\square$

### Part 2: Non-Asymptotic Round-1 Decay Bound (Theorem 2(2))

Let $f_\lambda \in \widetilde{\mathcal{F}}_\lambda$, $\lambda \ge 1$, $L = \log(1+\lambda) \ge \log 2$, and $\Delta_\lambda(x) = f_\lambda(x) - L\tilde{g}(x)$.

**Key Convexity Estimate (Localized $a(x)$ Bound).** Suppose $x > 0$ satisfies $\Delta_\lambda(x) \ge 0$, and let $\eta \in (0, \frac{1}{2}]$, $y := (1-\eta)x \in [\frac{x}{2}, x)$. Convexity of $f_\lambda$ gives $-f'_\lambda(x) \le \frac{f_\lambda(y) - f_\lambda(x)}{\eta x}$, so
$$a(x) = -x f'_\lambda(x) - f_\lambda(x) \le \frac{f_\lambda(y) - (1+\eta)f_\lambda(x)}{\eta} = L\left(\frac{\tilde{g}(y) - \tilde{g}(x)}{\eta} - \tilde{g}(x)\right) + \frac{\Delta_\lambda(y) - (1+\eta)\Delta_\lambda(x)}{\eta}.$$
Since $\Delta_\lambda(x) \ge 0$, we drop $-(1+\eta)\Delta_\lambda(x) \le 0$. Applying Lemma 1(3) and noting $-x\tilde{g}'(x) = \tilde{g}(x) - \theta(x)$ gives
$$\frac{\tilde{g}(y) - \tilde{g}(x)}{\eta} - \tilde{g}(x) \le \frac{-x\tilde{g}'(x)}{1-\eta} - \tilde{g}(x) = -\theta(x) + \frac{\eta}{1-\eta}\bigl(\tilde{g}(x) - \theta(x)\bigr).$$
Because $0 < \theta(x) < \tilde{g}(x) < 1$ and $\eta \in (0, \frac{1}{2}]$ (so $\frac{1}{1-\eta} \le 2$), we obtain the **Bootstrap Inequality**:
$$(8) \qquad a(x) \le -L\theta(x) + 2\eta L + \frac{\Delta_\lambda\bigl((1-\eta)x\bigr)}{\eta} \qquad \bigl(\forall x > 0 \text{ with } \Delta_\lambda(x) \ge 0,\; \forall \eta \in (0, \tfrac{1}{2}]\bigr).$$

**Round 1.** By Theorem 1, $\Delta_\lambda((1-\eta)x) \le \frac{\log 2}{2}$ for all $x > 0$. Setting $\eta := \frac{\sqrt{\log 2}}{2\sqrt{L}}$ (which lies in $(0, \frac{1}{2}]$ since $L \ge \log 2$) in (8) gives
$$(9) \qquad a(x) \le -L\theta(x) + 2\sqrt{(\log 2)L} \qquad (\forall x > 0 \text{ with } \Delta_\lambda(x) \ge 0).$$
Now fix $d > 0$ and assume $\gamma L - 2\sqrt{(\log 2)L} \ge \log 2$, where $\gamma := \theta(\max(d, 1)) > 0$. If $\Delta_\lambda(d) \le 0$, the desired inequality is trivial, so assume $\Delta_\lambda(d) > 0$.
- **Case $d = 1$:** Here $\gamma = \frac{1}{3}$ and $\Delta_\lambda(1) > 0$. By (9), $a(1) \le -\frac{1}{3}L + 2\sqrt{(\log 2)L} \le -\log 2$, so $e^{a(1)} \le \frac{1}{2}$. From (3), $e^{-2\Delta_\lambda(1)} = e^{b(1)} \ge (1 + \frac{1}{\lambda})(1 - e^{a(1)}) \ge 1 - e^{a(1)}$. Using $-\log(1 - t) \le 2t$ for $t \in [0, \frac{1}{2}]$,
  $$\Delta_\lambda(1) \le -\frac{1}{2}\log\bigl(1 - e^{a(1)}\bigr) \le e^{a(1)} \le (1+\lambda)^{-1/3}\exp\!\left(2\sqrt{(\log 2)L}\right) = 2\tilde{g}(1)(1+\lambda)^{-\theta(1)}\exp\!\left(2\sqrt{(\log 2)L}\right).$$
- **Case $d > 1$:** Let $x_* := \sup\{x \in [1, d] : \Delta_\lambda(x) \le 0\}$, with the convention $x_* := 1$ if $\Delta_\lambda > 0$ throughout $[1, d]$. If $x_* > 1$, continuity gives $\Delta_\lambda(x_*) = 0$; if $x_* = 1$, then $\mu(1) = 0$. In either case, $\mu(x_*)\Delta_\lambda(x_*) = 0$ and $\Delta_\lambda(x) \ge 0$ for all $x \in [x_*, d]$. For every $x \in [x_*, d]$, since $\theta$ is decreasing (Lemma 1(2)), $\theta(x) \ge \theta(d) = \gamma$, so (9) gives $a(x) \le -\gamma L + 2\sqrt{(\log 2)L} \le -\log 2$, hence $e^{a(x)} \le \frac{1}{2}$ and $-b(x) \le -\log(1 - e^{a(x)}) \le 2e^{a(x)} \le 2(1+\lambda)^{-\gamma}e^{2\sqrt{(\log 2)L}}$. Integrating (6) from $x_*$ to $d$ yields
  $$\frac{(d-1)^2}{d}\Delta_\lambda(d) = \int_{x_*}^d \frac{x-1}{x^2}\bigl(-b(x)\bigr)\,dx \le 2(1+\lambda)^{-\gamma}e^{2\sqrt{(\log 2)L}}\int_1^d \frac{x-1}{x^2}\,dx.$$
  Since $\frac{d}{(d-1)^2}\int_1^d \frac{x-1}{x^2}\,dx = \frac{d}{(d-1)^2}(\log d + \frac{1}{d} - 1) = \tilde{g}(d)$, we obtain
  $$\Delta_\lambda(d) \le 2\tilde{g}(d)\,(1+\lambda)^{-\theta(d)}\exp\!\left(2\sqrt{(\log 2)L}\right).$$
- **Case $0 < d < 1$:** Let $x^* := \inf\{x \in [d, 1] : \Delta_\lambda(x) \le 0\}$, with $x^* := 1$ if $\Delta_\lambda > 0$ throughout $[d, 1]$. Then $\mu(x^*)\Delta_\lambda(x^*) = 0$ and $\Delta_\lambda(x) \ge 0$ for all $x \in [d, x^*]$. On $[d, x^*] \subseteq [d, 1]$, $\theta(x) \ge \theta(1) = \frac{1}{3} = \gamma$, so as above $-b(x) \le 2(1+\lambda)^{-1/3}e^{2\sqrt{(\log 2)L}}$. Integrating (6) from $d$ to $x^*$ yields
  $$\frac{(d-1)^2}{d}\Delta_\lambda(d) = \int_d^{x^*} \frac{1-x}{x^2}\bigl(-b(x)\bigr)\,dx \le 2(1+\lambda)^{-1/3}e^{2\sqrt{(\log 2)L}}\int_d^1 \frac{1-x}{x^2}\,dx.$$
  Since $\frac{d}{(d-1)^2}\int_d^1 \frac{1-x}{x^2}\,dx = \frac{d}{(d-1)^2}(\frac{1}{d} - 1 + \log d) = \tilde{g}(d)$, we obtain the exact same bound with $\theta(\max(d,1)) = \frac{1}{3}$.

Taking the supremum over $f_\lambda \in \widetilde{\mathcal{F}}_\lambda$ completes the proof of Theorem 2(2). $\square$

### Part 3: Sharp Large-$\lambda$ Trichotomy (Theorem 2(3))

Fix $d > 0$ and set $\gamma := \theta(\max(d, 1)) > 0$.

#### Upper Bound (Round-2 Bootstrap + Elementary Laplace Asymptotics)
Let $L = \log(1+\lambda)$ be sufficiently large that $\gamma L - 2\sqrt{(\log 2)L} \ge \frac{1}{2}\gamma L \ge \log 2$ and $\eta_L := e^{-\gamma L/4} \le \frac{1}{2}$. For every $y \in (0, \max(d, 1)]$, we have $\theta(\max(y, 1)) \ge \gamma$, so Theorem 2(2) gives
$$\Delta_\lambda(y) \le 2\tilde{g}(y)\,e^{-\gamma L + 2\sqrt{(\log 2)L}} \le 2 e^{-\gamma L / 2} \qquad (\forall y \in (0, \max(d, 1)]).$$
Now let $x \in [\min(d, 1), \max(d, 1)]$ be any point with $\Delta_\lambda(x) \ge 0$. Then $y = (1-\eta_L)x \in (0, \max(d, 1)]$, so substituting $\eta = \eta_L = e^{-\gamma L / 4}$ into the Bootstrap Inequality (8) gives
$$a(x) \le -L\theta(x) + 2 L e^{-\gamma L/4} + 2 e^{-\gamma L/4} = -L\theta(x) + \delta_L, \qquad \delta_L := 2(L+1)e^{-\gamma L/4} \to 0.$$
For large $L$, $e^{a(x)} \le e^{-\gamma L + \delta_L} \le \frac{1}{2}$ uniformly for such $x$. Using (3) and $-\log(1 - t) \le \frac{t}{1 - t}$ ($t \in [0, 1)$),
$$-b(x) \le -\log\bigl(1 - e^{a(x)}\bigr) \le \frac{e^{\delta_L}}{1 - e^{-\gamma L + \delta_L}}\,e^{-L\theta(x)} = \bigl(1 + o_d(1)\bigr)(1+\lambda)^{-\theta(x)}.$$

We now treat the three cases (assuming $\Delta_\lambda(d) > 0$, as otherwise the bound is trivial):
- **$d = 1$:** $\Delta_\lambda(1) = -\frac{1}{2}b(1) \le \bigl(\frac{1}{2} + o(1)\bigr)(1+\lambda)^{-1/3}$.
- **$d > 1$:** Integrating (6) from the last zero $x_* \in [1, d]$ to $d$ yields
  $$\Delta_\lambda(d) \le \bigl(1 + o_d(1)\bigr)\frac{d}{(d-1)^2}\int_1^d \frac{x-1}{x^2}e^{-L\theta(x)}\,dx.$$
  Substitute $s := \theta(x) - \theta(d) \in [0, \frac{1}{3} - \theta(d)]$. Because $\theta$ is $C^\infty$ and strictly decreasing with $\theta'(x) < 0$ on $[1, d]$, the inverse $x(s)$ is $C^\infty$ with $x(0) = d$, and $dx = -ds/|\theta'(x(s))|$. Defining the smooth function $\Phi(s) := \frac{x(s)-1}{x(s)^2|\theta'(x(s))|}$, which is Lipschitz with $|\Phi(s) - \Phi(0)| \le M_d s$, we obtain
  $$\int_1^d \frac{x-1}{x^2}e^{-L\theta(x)}\,dx = e^{-L\theta(d)}\int_0^{\frac{1}{3}-\theta(d)} \Phi(s)e^{-Ls}\,ds = e^{-L\theta(d)}\left(\frac{\Phi(0)}{L} + O_d\!\left(\frac{1}{L^2}\right)\right).$$
  Since $\frac{d}{(d-1)^2}\Phi(0) = \frac{1}{d(d-1)|\theta'(d)|}$, we conclude
  $$\overline{g}_\lambda(d) - \tilde{g}(d)\log(1+\lambda) \le \bigl(1 + o_d(1)\bigr)\frac{1}{d(d-1)|\theta'(d)|}\cdot\frac{(1+\lambda)^{-\theta(d)}}{\log(1+\lambda)}.$$
- **$0 < d < 1$:** Integrating (6) from $d$ to the first zero $x^* \in [d, 1]$ yields
  $$\Delta_\lambda(d) \le \bigl(1 + o_d(1)\bigr)\frac{d}{(d-1)^2}\int_d^1 \frac{1-x}{x^2}e^{-L\theta(x)}\,dx.$$
  Substitute $s := \theta(x) - \theta(1) = \theta(x) - \frac{1}{3} \in [0, \theta(d) - \frac{1}{3}]$. Then $x(s)$ is $C^\infty$ with $x(0) = 1$, $x'(0) = \frac{1}{\theta'(1)} = -6$, so $1 - x(s) = 6s + O_d(s^2)$ and $\Psi(s) := \frac{1-x(s)}{x(s)^2|\theta'(x(s))|} = 36 s + O_d(s^2)$ on $[0, \theta(d) - \frac{1}{3}]$. Therefore
  $$\int_d^1 \frac{1-x}{x^2}e^{-L\theta(x)}\,dx = e^{-L/3}\int_0^{\theta(d)-1/3} \Psi(s)e^{-Ls}\,ds = e^{-L/3}\left(\frac{36}{L^2} + O_d\!\left(\frac{1}{L^3}\right)\right),$$
  which gives
  $$\overline{g}_\lambda(d) - \tilde{g}(d)\log(1+\lambda) \le \bigl(1 + o_d(1)\bigr)\frac{36 d}{(d-1)^2}\cdot\frac{(1+\lambda)^{-1/3}}{(\log(1+\lambda))^2}.$$

#### Matching Lower Bound (Scaled Bump Construction)
Fix $d > 0$ and any $\varepsilon \in (0, \frac{1}{2})$. Choose a smooth cutoff $\chi \in C^\infty([0, \infty))$ with $0 \le \chi \le 1$ and $\operatorname{supp}(\chi) \subseteq [a, b]$ as follows:
- If $d > 1$, choose $1 < a < a_1 < d < b$ with $\chi \equiv 1$ on $[a_1, d]$.
- If $0 < d \le 1$, choose $0 < a < \min(d, \frac{1}{2}) \le 1 < b_1 < b$ with $\chi \equiv 1$ on $[\min(d, \frac{1}{2}), b_1]$.

For $L = \log(1+\lambda) > 0$, define $\beta_\lambda(t) := (1-\varepsilon)\chi(t) e^{-L\theta(t)}$, let $G_\lambda(t) := \beta_\lambda(t)/t^2$, let $\psi_\lambda$ be its response (7), and set $f_\lambda(x) := L\tilde{g}(x) + \psi_\lambda(x)$.

Since $\theta$ is $C^\infty$ and strictly positive on $[a, b]$ with $\min_{t \in [a, b]} \theta(t) = \theta(b) > 0$, differentiating $G_\lambda(t) = (1-\varepsilon)t^{-2}\chi(t)e^{-L\theta(t)}$ shows there is a constant $K = K(a, b, \chi) > 0$ independent of $L$ such that for all $L \ge 1$,
$$\|G_\lambda\|_\infty \le K e^{-L\theta(b)}, \qquad \|G'_\lambda\|_\infty \le K L e^{-L\theta(b)}, \qquad \|G''_\lambda\|_\infty \le K L^2 e^{-L\theta(b)}.$$
By Lemma 4(4), on $[a, b]$ we have $|\psi_\lambda(x)| + |\psi'_\lambda(x)| + |\psi''_\lambda(x)| \le K' L^2 e^{-L\theta(b)}$ for a constant $K'$ independent of $L$. Since $L^2 e^{-L\theta(b)} = o(L)$ and $L\tilde{g}'(x) \le -c_1 L$, $L\tilde{g}''(x) \ge c_2 L$ on $[a, b]$, for all sufficiently large $L$:
1. $f'_\lambda(x) < 0 < f''_\lambda(x)$ on $[a, b]$.
2. On $[b, \infty)$, Lemma 4(3) automatically gives $f'_\lambda < 0 < f''_\lambda$ and (2).
3. On $(0, a]$: if $d > 1$, $\psi_\lambda \equiv 0$; if $0 < d \le 1$, $C_- = \int_a^1 \frac{1-t}{t^2}\beta_\lambda(t)\,dt \le K'' e^{-L/3} = o(L)$, so Lemma 4(3) and $1 - \theta(x) \ge \frac{2}{3}x$ (Lemma 1(2)) give $f'_\lambda < 0 < f''_\lambda$ and $a_{f_\lambda}(x) \ge -L$ (hence (2)) on $(0, a]$ for all sufficiently large $L$.
4. On $[a, b]$, $b_{f_\lambda}(x) = -\beta_\lambda(x) \ge -(1-\varepsilon)e^{-L\theta(x)}$ and $a_{f_\lambda}(x) = -L\theta(x) - (x\psi_\lambda(x))' \ge -L\theta(x) - K'' L e^{-L\theta(b)}$. Using $e^{-y} \ge 1 - y$,
   $$e^{a_{f_\lambda}(x)} + \frac{\lambda}{1+\lambda} e^{b_{f_\lambda}(x)} \ge e^{-L\theta(x)}\bigl(1 - K'' L e^{-L\theta(b)}\bigr) + \bigl(1 - e^{-L}\bigr)\bigl(1 - (1-\varepsilon)e^{-L\theta(x)}\bigr)$$
   $$\ge 1 + e^{-L\theta(x)}\Bigl[\varepsilon - K'' L e^{-L\theta(b)} - e^{-L(1 - \theta(a))}\Bigr] > 1$$
   for all sufficiently large $L$, since $\theta(b) > 0$ and $1 - \theta(a) > 0$.

Thus $f_\lambda \in \widetilde{\mathcal{F}}_\lambda$ for all sufficiently large $L$. Applying tangent truncation (Lemma 2(2)) at a sufficiently small $\varepsilon_0 \in (0, \min(a, d))$ produces $(f_\lambda)_{\varepsilon_0} \in \mathcal{F}_\lambda$ with $(f_\lambda)_{\varepsilon_0}(d) = L\tilde{g}(d) + \psi_\lambda(d)$. Evaluating $\psi_\lambda(d)$:
- At $d = 1$: $\psi_\lambda(1) = \frac{1}{2}\beta_\lambda(1) = \frac{1-\varepsilon}{2}(1+\lambda)^{-1/3}$.
- For $d > 1$: since $\chi \equiv 1$ on $[a_1, d]$ and $\theta(t) > \theta(a_1) > \theta(d)$ on $[a, a_1]$, the exact same Laplace substitution $s = \theta(t) - \theta(d)$ yields
  $$\psi_\lambda(d) \ge (1-\varepsilon)\frac{d}{(d-1)^2}\int_{a_1}^d \frac{t-1}{t^2}e^{-L\theta(t)}\,dt = (1-\varepsilon)\bigl(1 + o_d(1)\bigr)\frac{1}{d(d-1)|\theta'(d)|}\cdot\frac{(1+\lambda)^{-\theta(d)}}{\log(1+\lambda)}.$$
- For $0 < d < 1$: since $\chi \equiv 1$ on $[d, 1]$, the same Laplace substitution $s = \theta(t) - \frac{1}{3}$ yields
  $$\psi_\lambda(d) = (1-\varepsilon)\frac{d}{(d-1)^2}\int_d^1 \frac{1-t}{t^2}e^{-L\theta(t)}\,dt = (1-\varepsilon)\bigl(1 + o_d(1)\bigr)\frac{36 d}{(d-1)^2}\cdot\frac{(1+\lambda)^{-1/3}}{(\log(1+\lambda))^2}.$$

Since $\varepsilon \in (0, \frac{1}{2})$ is arbitrary, the lower and upper bounds match to the exact leading constant in all three regimes. This completes the proof of Theorem 2. $\square$

---

## 6. Proof of Theorem 3

Recall the standard asymptotic expansion $W(z) = \log z - \log\log z + O\bigl(\frac{\log\log z}{\log z}\bigr)$ as $z \to \infty$ (from $W(z) = \log z - \log W(z)$).

1. **Sub-unit fugacity ($\lambda = d^{-\beta}$, $\beta \in [0, 1)$):** For all $d \ge 1$, $\lambda = d^{-\beta} \in (0, 1] \subseteq (0, 2]$, so Lemma 4 (with Theorem 5) of Buys–van den Heuvel–Kang shows that the explicit function $f_\lambda^{\mathrm{BvdHK}}(x) := \frac{W(\lambda x)^2 + 2W(\lambda x) - W(2\lambda)^2 - 2W(2\lambda)}{2(x-2)}$ (extended continuously at $x = 2$) belongs to $\mathcal{F}_\lambda$ and gives
   $$g_{d^{-\beta}}(d) \ge f_{d^{-\beta}}^{\mathrm{BvdHK}}(d) = \frac{W(d^{1-\beta})^2 + 2W(d^{1-\beta}) - W(2 d^{-\beta})^2 - 2W(2 d^{-\beta})}{2(d-2)} = \left(\frac{(1-\beta)^2}{2} + o(1)\right)\frac{(\log d)^2}{d}.$$
   On the upper side, $c = \frac{\lambda}{1+\lambda} = \Theta(d^{-\beta})$, so $cd = \Theta(d^{1-\beta})$ and $W(cd) = (1-\beta)\log d - \log\log d + O_\beta(1)$. Meanwhile $\tilde{g}(d)\log(1+d^{-\beta}) \le \frac{\log d}{d}\cdot d^{-\beta} = o\bigl(\frac{(\log d)^2}{d}\bigr)$ for $\beta > 0$ and $\tilde{g}(d)\log 2 = O\bigl(\frac{\log d}{d}\bigr)$ for $\beta = 0$. Plugging into Theorem 1(2) gives
   $$\overline{g}_{d^{-\beta}}(d) \le \tilde{g}(d)\log(1+d^{-\beta}) + \frac{d}{2(d-1)^2}\bigl(W(cd)^2 + 2W(cd)\bigr) = \left(\frac{(1-\beta)^2}{2} + o(1)\right)\frac{(\log d)^2}{d}.$$
   For fixed $\lambda \in (0, 2]$, $c = \frac{\lambda}{1+\lambda}$ is constant, so $W(cd) = \log d - \log\log d + \log\lambda - \log(1+\lambda) + O_\lambda\!\bigl(\frac{\log\log d}{\log d}\bigr)$, whence
   $$W(cd)^2 + 2W(cd) = (\log d)^2 - 2(\log d)\log\log d + 2\bigl(\log\lambda - \log(1+\lambda) + 1\bigr)\log d + O_\lambda\!\bigl((\log\log d)^2\bigr).$$
   Combining with $\tilde{g}(d)\log(1+\lambda) = \frac{\log(1+\lambda)\log d}{d} + O_\lambda(1/d)$ and $\frac{d}{2(d-1)^2} = \frac{1}{2d} + O(d^{-2})$, the $\frac{\log(1+\lambda)\log d}{d}$ terms cancel identically in the Theorem 1(2) upper bound:
   $$\tilde{g}(d)\log(1+\lambda) + U_\lambda(d) \le \frac{(\log d)^2 - 2(\log d)\log\log d + 2(\log\lambda + 1)\log d}{2d} + O_\lambda\!\left(\frac{(\log\log d)^2}{d}\right).$$
   On the lower side, Lemma 4 of Buys–van den Heuvel–Kang together with Theorem 1 gives
   $$\tilde{g}(d)\log(1+\lambda) + U_\lambda(d) \ge \overline{g}_\lambda(d) \ge g_\lambda(d) \ge f_\lambda^{\mathrm{BvdHK}}(d) = \frac{W(\lambda d)^2 + 2W(\lambda d) + O_\lambda(1)}{2(d-2)} = \frac{(\log d)^2 - 2(\log d)\log\log d + 2(\log\lambda + 1)\log d}{2d} + O_\lambda\!\left(\frac{(\log\log d)^2}{d}\right),$$
   since $W(\lambda d) = \log d - \log\log d + \log\lambda + O_\lambda(\frac{\log\log d}{\log d})$. Squeezing both sides establishes the stated three-term asymptotic equality, matching Proposition 9 ($\varphi(\lambda, d) = \frac{W(\lambda d)^2 + 2W(\lambda d)}{2d}$) through all three terms.

2. **Polynomially growing fugacity ($\lambda = d^\alpha$, $\alpha > 0$):** Here $c = \frac{d^\alpha}{1+d^\alpha} < 1$, so $W(cd) < W(d) = \log d - \log\log d + o(1)$ and $\log(1+\lambda) = \alpha\log d + o(1)$. Theorem 1(2) gives
   $$\overline{g}_{d^\alpha}(d) \le \frac{\log d + O(1)}{d}(\alpha\log d + o(1)) + \frac{d}{2(d-1)^2}\bigl(W(d)^2 + 2W(d)\bigr) = \left(\alpha + \frac{1}{2} + o(1)\right)\frac{(\log d)^2}{d}.$$
   By contrast, for $d$ large enough that $\log\lambda = \alpha\log d \le d$, Proposition 9 of Buys–van den Heuvel–Kang gives
   $$\varphi(d^\alpha, d) = \frac{W(d^{1+\alpha})^2 + 2W(d^{1+\alpha})}{2d} = \left(\frac{(1+\alpha)^2}{2} + o(1)\right)\frac{(\log d)^2}{d},$$
   exceeding our upper bound on $\overline{g}_{d^\alpha}(d)$ by $\bigl(\frac{\alpha^2}{2} + o(1)\bigr)\frac{(\log d)^2}{d}$.

3. **Ramsey / Shearer regime ($\frac{\log(1+\lambda_k)}{\log d_k} \to \infty$, $d_k \to \infty$):** By Theorem 1(2) with $c_k < 1$,
   $$0 \le \frac{\overline{g}_{\lambda_k}(d_k)}{\log(1+\lambda_k)} - \tilde{g}(d_k) \le \frac{U_{\lambda_k}(d_k)}{\log(1+\lambda_k)} \le \frac{d_k}{2(d_k-1)^2}\cdot\frac{W(d_k)^2 + 2W(d_k)}{\log(1+\lambda_k)} = O\!\left(\frac{(\log d_k)^2}{d_k\log(1+\lambda_k)}\right) = o\bigl(\tilde{g}(d_k)\bigr). \qquad \square$$

---

## 7. What Is Computational, Credits, and Limits

- **Proof status:** Theorems 1, 2, and 3 and Lemmas 1–4 are **proved completely by hand**. No step depends on numerical computation.
- **Computational verification:** Two independent pure Python 3 standard-library scripts (`verify_all.py` using IEEE-754 float64, Simpson quadrature, and bisection; `verify_independent.py` using 50-digit `decimal.Decimal` arithmetic, Gauss–Legendre / midpoint quadrature, and Newton iteration) independently verify every integral identity, closed-form inequality, explicit positive control (including Buys–van den Heuvel–Kang's Theorem 5 admissible function and our tangent-truncated bump constructions across all three regimes $d < 1$, $d = 1$, $d > 1$), and negative controls (which fail for the expected reasons).
- **What is not ours:** Erdős Problem #165; Shearer's 1983 theorem and differential inequality (1); the hard-core lower bounds of Davies, Jenssen, Perkins, and Roberts (arXiv:1606.01043); the lower bounds on $R(3, k)$ of Kim (1995), Bohman–Keevash (2021), Fiz Pontiveros–Griffiths–Morris (2020), Campos–Jenssen–Michelen–Sahasrabudhe (arXiv:2505.13371), and Hefty–Horn–King–Pfender (arXiv:2510.19718); and the partition-function induction (Lemma 3), Theorem 5, Proposition 9, and Remark 8 of Buys, van den Heuvel, and Kang (arXiv:2503.10002v2, Nov. 2026).
- **Limits:** Erdős Problem #165 remains completely open. Theorem 1 and Theorem 3(3) show that the differential-inequality induction of Buys–van den Heuvel–Kang Lemma 3 cannot improve Shearer's asymptotic upper bound on $\alpha(G)$ or $R(3, k)$; improving the upper constant $1$ in $R(3, k) \le (1+o(1))\frac{k^2}{\log k}$ requires going beyond both Shearer's induction and Lemma 3.
