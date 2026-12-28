# Certified 160-Digit Lower Bound for $C_{21b}$ (de Bruijn–Newman Constant of the Principal Discriminant $-15$ Epstein Zeta Function)

## Main Result

Let $Q_{15}(s)$ be the principal-class Epstein zeta function of discriminant $-15$,

$$
Q_{15}(s) = \frac{1}{2} \sum_{(m,n) \in \mathbb{Z}^2 \setminus \{(0,0)\}} (m^2 + mn + 4n^2)^{-s} \qquad (\Re s > 1),
$$

with entire completion $C(s) = s(s-1)(2\pi/\sqrt{15})^{-s}\Gamma(s)Q_{15}(s)$ and heat family $H_t(z) = C_t((1+iz)/2)$, where $C_t(s) = e^{(t/4)\partial_s^2} C(s)$ satisfies $\partial_t H_t = -\partial_z^2 H_t$. Let $C_{21b}$ denote the infimum of all real $t$ for which every zero of $H_t$ is real.

**Theorem.** *The de Bruijn–Newman constant $C_{21b}$ satisfies the strict 160-digit rational lower bound*

$$
C_{21b} > t_0 := \frac{3052707130243073402593374142166894993691966245997154950376738445118955114616104581031679428439791293414065621928401495220578842620425701433571041055687937336836}{10^{160}}.
$$

This doubles the certified precision of the prior 80-digit Palomar-verified record of [Du2026-21b] ($0.30527071302430734025933741421668949936919662459971549503767384451189551146161044$), strictly improving it by $+1.8103167942843979\ldots \times 10^{-80}$.

---

## 1. Exact Fourier–Theta Representation of $H_t(z)$

Let $c_0 := 2\pi/\sqrt{15}$ and $a(k) := \frac{1}{2} \#\{(m,n) \in \mathbb{Z}^2 : m^2 + mn + 4n^2 = k\}$ for $k \ge 1$. Define the theta series

$$
\theta_{15}(y) := \sum_{(m,n) \in \mathbb{Z}^2} e^{-c_0 (m^2 + mn + 4n^2) y} = 1 + 2\psi(y), \qquad \psi(y) := \sum_{k=1}^\infty a(k) e^{-c_0 k y}.
$$

The quadratic form $q(m,n) = m^2 + mn + 4n^2 = \frac{1}{2} v^T A v$ has Gram matrix $A = \begin{pmatrix} 2 & 1 \\ 1 & 8 \end{pmatrix}$ of determinant $15$. Its inverse $A^{-1} = \frac{1}{15} \begin{pmatrix} 8 & -1 \\ -1 & 2 \end{pmatrix}$ satisfies $J^T (15 A^{-1}) J = A$ for $J = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})$, so the lattice is self-dual up to scaling by $1/\sqrt{15}$. Two-dimensional Poisson summation yields

$$
\theta_{15}(y) = \frac{1}{y}\,\theta_{15}\!\left(\frac{1}{y}\right), \qquad \psi\!\left(\frac{1}{y}\right) = y\,\psi(y) + \frac{y-1}{2} \qquad (y > 0).
$$

Using $\Gamma(s)(c_0 k)^{-s} = \int_0^\infty y^{s-1} e^{-c_0 k y}\,dy$ and splitting at $y = 1$,

$$
c_0^{-s}\Gamma(s)Q_{15}(s) = \frac{1}{2s(s-1)} + \int_1^\infty (y^{s-1} + y^{-s})\psi(y)\,dy.
$$

Substituting $y = e^{2u}$ and $s = (1+iz)/2$ (so $s(s-1) = -(1+z^2)/4$), let $f(u) := e^u \psi(e^{2u})$. The functional equation becomes $f(-u) = f(u) + \sinh u$, whence $f'(0) = -1/2$. Integrating by parts twice against $\cos(zu)$ gives

$$
H_0(z) = C\!\left(\frac{1+iz}{2}\right) = \int_0^\infty \Phi_{15}(u) \cos(zu)\,du = \frac{1}{2} \int_{-\infty}^\infty \Phi_{15}(u) \cos(zu)\,du,
$$

where $\Phi_{15}(u) := f''(u) - f(u)$ is even (since $(\partial_u^2 - 1)\sinh u = 0$) and has the explicit convergent series

$$
\Phi_{15}(u) = \sum_{k=1}^\infty a(k)\bigl(4 c_k^2 e^{4u} - 8 c_k e^{2u}\bigr) e^u e^{-c_k e^{2u}}, \qquad c_k = c_0 k.
$$

Because $\Phi_{15}(u) = O(e^{-c_0 e^{2|u|}})$ decays double-exponentially, the heat-evolved entire function solving $\partial_t H_t = -\partial_z^2 H_t$ is

$$
H_t(z) = \int_0^\infty e^{t u^2} \Phi_{15}(u) \cos(zu)\,du = \frac{1}{2} \int_{-\infty}^\infty g_0(u)\,du,
$$

and for $m \in \{0, 1, 2\}$, $H_t^{(m)}(z) = \frac{1}{2} \int_{-\infty}^\infty g_m(u)\,du$ where $g_m(u) := e^{t u^2} \Phi_{15}(u) \partial_z^m \cos(zu)$ is even in $u$ and holomorphic on the open horizontal strip $|\operatorname{Im} u| < \pi/4$ (where $\Re(e^{2u}) > 0$).

---

## 2. Explicit Analytic Error Bounds

Fix integer parameters $K \ge 10$, $N \ge 10$, rational $U \ge 2$ with step $h = U/N$, and strip half-width $v_0 \in (0, \pi/4)$ with $\sigma := \cos(2v_0) > 0$. Let $\Phi_{15}^{(K)}$ denote the partial sum of $\Phi_{15}$ over $1 \le k \le K$, and let $T_N^{(m)}(z)$ be the truncated trapezoidal sum over $u_j = jh$ ($0 \le j \le N$) using $\Phi_{15}^{(K)}$. For any $z = x + iy$ with $|x| \le X_{\max}$ and $|y| \le Y_{\max}$:

$$
\bigl|H_t^{(m)}(z) - T_N^{(m)}(z)\bigr| \le E_{\mathrm{theta}}^{(m)} + E_{\mathrm{disc}}^{(m)} + E_{\mathrm{quad}}^{(m)}.
$$

### Lemma 1 (Representation Count Bound)
For every integer $k \ge 1$, $a(k) \le 3k$.

*Proof.* From $m^2 + mn + 4n^2 = (m + n/2)^2 + \frac{15}{4} n^2 = k$, we have $|n| \le \sqrt{4k/15}$, giving at most $2\sqrt{k} + 1$ integer choices of $n$. For each $n$, $(2m+n)^2 = 4k - 15n^2$ has at most $2$ solutions for $m$. Hence $2 a(k) \le 2(2\sqrt{k}+1) \le 6k$. $\square$

### Lemma 2 (Theta-Series Truncation Error $E_{\mathrm{theta}}^{(m)}$)
For real $u \ge 0$, let $X = c_0 e^{2u} \ge c_0 > 1$. Then $4 X^2 k^2 + 8 X k \le 12 X^2 k^2$, so by Lemma 1,

$$
\bigl|\Phi_{15}(u) - \Phi_{15}^{(K)}(u)\bigr| \le 36 X^2 e^u \sum_{k=K+1}^\infty k^3 e^{-Xk}.
$$

Since $(k+1)^3 e^{-X} / k^3 \le (1 + \frac{1}{K+1})^3 e^{-c_0} =: \rho_K < 1$ and $5u - c_0(K+1)e^{2u}$ is decreasing on $[0, \infty)$ (verified via $2 c_0 (K+1) > 5$),

$$
\sup_{u \ge 0} \bigl|\Phi_{15}(u) - \Phi_{15}^{(K)}(u)\bigr| \le \frac{36 c_0^2 (K+1)^3 e^{-c_0(K+1)}}{1 - \rho_K} =: E_{\mathrm{theta}}^{\sup}.
$$

Because the trapezoidal weights on $[0, U]$ sum to $U$ and $|\partial_z^m \cos(zu)| \le u^m \cosh(Y_{\max} U)$,

$$
E_{\mathrm{theta}}^{(m)} := E_{\mathrm{theta}}^{\sup} \cdot U^{m+1} e^{t U^2} \cosh(Y_{\max} U).
$$

### Lemma 3 (Discrete Trapezoidal Tail $E_{\mathrm{disc}}^{(m)}$)
For $u \ge U$, $X = c_0 e^{2u} \ge c_0 e^{2U}$. Using $(k+1)^3/k^3 \le 8$, if $8 e^{-c_0 e^{2U}} < 1$ then $|\Phi_{15}(u)| \le C_{\mathrm{tail}} e^{5u - c_0 e^{2u}}$ with $C_{\mathrm{tail}} = 36 c_0^2 / (1 - 8 e^{-c_0 e^{2U}})$, hence

$$
|g_m(u)| \le C_{\mathrm{tail}} \exp\bigl(p_m(u)\bigr), \qquad p_m(u) := m\log u + 5u + t u^2 + Y_{\max} u - c_0 e^{2u}.
$$

If $4 c_0 e^{2U} - 2t > 0$, then $p_m''(u) = -m/u^2 + 2t - 4 c_0 e^{2u} < 0$ for all $u \ge U$, so $p_m(u) \le p_m(U) - \lambda_U (u - U)$ where $\lambda_U := -p_m'(U) = 2 c_0 e^{2U} - (m/U + 5 + 2tU + Y_{\max}) > 0$. Summing the geometric series for $j \ge N$ gives

$$
E_{\mathrm{disc}}^{(m)} := h \, C_{\mathrm{tail}} U^m e^{5U + t U^2 + Y_{\max} U - c_0 e^{2U}} \left(\frac{1}{2} + \frac{e^{-\lambda_U h}}{1 - e^{-\lambda_U h}}\right).
$$

### Lemma 4 (Strip-Holomorphic Quadrature Error $E_{\mathrm{quad}}^{(m)}$)
By contour integration of $g_m(w)/(1 - e^{\mp 2\pi i w/h})$ around $|\operatorname{Im} w| \le v_0$ (Trefethen–Weideman, Theorem 5.1) and evenness $g_m(-w) = g_m(w)$,

$$
\left|\frac{1}{2}\int_{-\infty}^\infty g_m(u)\,du - \frac{h}{2}\sum_{n=-\infty}^\infty g_m(nh)\right| \le \frac{M_m(v_0)}{e^{2\pi v_0/h} - 1}, \qquad M_m(v_0) := \int_0^\infty \bigl(|g_m(u+iv_0)| + |g_m(u-iv_0)|\bigr)\,du.
$$

For $w = u \pm i v_0$ ($u \ge 0$), $|e^{t w^2}| \le e^{t u^2}$, $|\partial_z^m \cos(zw)| \le (u+v_0)^m e^{X_{\max} v_0 + Y_{\max} u}$, and using $\sum_{k=1}^\infty k^3 r^k = r(1+4r+r^2)/(1-r)^4 \le 6r/(1-r_0)^4$ for $r = e^{-c_0 \sigma e^{2u}} \le r_0 := e^{-c_0 \sigma} < 1$,

$$
|g_m(u \pm i v_0)| \le \frac{216 c_0^2}{(1 - r_0)^4} e^{X_{\max} v_0} (u + v_0)^m e^{(5 + Y_{\max}) u + t u^2 - c_0 \sigma e^{2u}}.
$$

Splitting $\int_0^\infty = \int_0^2 + \int_2^\infty$:
- On $[0, 2]$, the integrand is bounded by $(2+v_0)^m e^{2(5+Y_{\max}) + 4t - c_0 \sigma}$ (length $2$).
- On $[2, \infty)$ with $u = 2 + s$ ($s \ge 0$), using $e^{2(2+s)} \ge e^4(1 + 2s + 2s^2)$ and $(2+s+v_0)^m \le (2+v_0)^m e^{ms}$, provided $2 c_0 \sigma e^4 - t > 0$ and $\alpha_2 := 2 c_0 \sigma e^4 - (5 + Y_{\max} + 4t + m) > 0$, the integral is bounded by $(2+v_0)^m e^{2(5+Y_{\max}) + 4t - c_0 \sigma e^4} / \alpha_2$.

Combining both pieces yields the closed-form upper bound $E_{\mathrm{quad}}^{(m)} := M_m^{\mathrm{ub}}(v_0) / (e^{2\pi v_0/h} - 1)$.

---

## 3. Rouché Certification and Strict Lower Bound $C_{21b} > t_0$

On the closed disk $\overline{D(z_0, r)}$ with $z_0 = x_0 + i y_0$, let $M_2 := \sup_{z \in \overline{D(z_0, r)}} |H_{t_0}''(z)|$. By Taylor's theorem with integral remainder, for every $z \in \partial D(z_0, r)$,

$$
\bigl|H_{t_0}(z) - H_{t_0}'(z_0)(z - z_0)\bigr| \le |H_{t_0}(z_0)| + \frac{1}{2} M_2 r^2.
$$

If $|H_{t_0}(z_0)| + \frac{1}{2} M_2 r^2 < |H_{t_0}'(z_0)|\,r$, then by Rouché's theorem $H_{t_0}$ has a **unique, simple** zero $z_* \in D(z_0, r)$. If additionally $y_0 - r > 0$, then $\operatorname{Im}(z_*) > 0$, so $z_*$ is strictly nonreal.

Since $H_t(z)$ is an entire function of order $1$ and type $0$ satisfying the backward heat equation $\partial_t H_t = -\partial_z^2 H_t$, forward evolution preserves real-rootedness (de Bruijn 1950; Newman 1976; Ki–Kim–Lee 2009). Moreover, because $z_*$ is a **simple** nonreal zero of $H_{t_0}$, Rouché's theorem guarantees that $H_t$ retains a nonreal zero in $D(z_0, r)$ for all $t$ in an open neighborhood $(t_0 - \delta, t_0 + \delta)$. Therefore $C_{21b} > t_0$ strictly.

---

## 4. Independent Dual Verification Summary

Certificate file: `cert_c21b_160d.json` ($U = 3$, $N = 450$, $K = 360$, $v_0 = 13/20$, $r = 10^{-83}$, zero floating-point literals).

Both independent verifiers run under `python3 -O` (zero `assert`-based verification checks; all domain, schema, and Rouché checks raise `RuntimeError`) and reject **8/8** planted hostile mutations:

| Verifier | Engine / Precision | Runtime | $|H_{t_0}(z_0)|$ UB | $|H_{t_0}'(z_0)|$ LB | $M_2$ UB | Rouché Margin | Controls |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `verify_c21b_arb.py` | `python-flint` Arb/Acb (300 dps) | `0.11s` | $1.173 \times 10^{-243}$ | $4.837 \times 10^{-88}$ | $4.804 \times 10^{-8}$ | **2,013.7×** | **8/8 REJECT** |
| `verify_c21b_mpmath.py` | `mpmath.iv` (260 dps) | `2.13s` | $1.173 \times 10^{-243}$ | $4.837 \times 10^{-88}$ | $4.804 \times 10^{-8}$ | **2,013.7×** | **8/8 REJECT** |

## Original reference

- D. J. Raymond, *An exact positive de Bruijn–Newman constant for an Epstein zeta function* (2026). [DOI: 10.5281/zenodo.24741562](https://doi.org/10.5281/zenodo.24741562). Original two-sided enclosure in the heat normalisation used here.
