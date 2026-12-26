# Analytical Proofs, Exact Markov Operator Theory, and Forensic Audit for PC-000819

This document accompanies the **partial result** package for [PC-000819 · Physical theory for the global annual number of tropical cyclones](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000819). It proves four exact theorems characterizing the archived 16,384-row synthetic 6-basin Poisson-seed storm-growth simulation (`archive/solve.cpp`, `archive/results_0..3.json.gz`), connects them rigorously to the open problem and primary literature (Sobel et al. 2021; Emanuel 2022; Chand et al. 2022; Zhou & Lin 2024; Zhao et al. 2026), and documents exact statistical and notational catches verified directly against primary sources.

> **Honest scope statement.** Nothing below derives the absolute Earth annual tropical-cyclone count (~80–90 yr$^{-1}$) from first principles without calibration, nor solves the general coupled ocean-atmosphere-radiation problem under anthropogenic forcing. The archived model specifies an uncalibrated precursor-supply constant $p/(L_c^2 \tau)$, fixed moisture target $M_* = 0.85$, fixed shear law $S \sim \mathrm{Unif}(5, 21)\,\mathrm{m\,s^{-1}}$, and zero storm-environment feedback. Consequently this package is strictly a **partial result**.

---

## Model Definition (Archived `solve.cpp`, lines 93–114)

For basin $b \in \{0,1,2,3,4,5\}$, control indices $a = c \bmod 4 \in \{0,1,2,3\}$ ($\delta = a - 1 \in \{-1,0,1,2\}\,\mathrm{K}$), $b_{\mathrm{ctrl}} = \lfloor c/4 \rfloor \in \{0,1\}$ ($p = 0.04$ if $b_{\mathrm{ctrl}}=0$, $p = 0.07$ if $b_{\mathrm{ctrl}}=1$), and day $t \in \{0,\dots,365Y-1\}$ ($Y = 64$ in production, $Y = 1$ in quick mode):

1. **Seasonal forcing and basin area:**
   $$f_b(t) = \frac{1}{2} + \frac{1}{2}\cos\!\left(\frac{2\pi(t - 230 - 182\,\mathbf{1}_{b\ge 4})}{365}\right), \qquad A_b = \bigl(0.7 + 0.25\,(b\bmod 3)\bigr)\times 10^7\ \mathrm{km}^2.$$
   Hence $A = (7.0, 9.5, 12.0, 7.0, 9.5, 12.0)\times 10^6\ \mathrm{km}^2$ and global area $A_{\mathrm{tot}} = \sum_{b=0}^{5} A_b = 5.7\times 10^7\ \mathrm{km}^2$.

2. **Daily precursor ("seed") arrival:**
   $$K_{b,t} \sim \mathrm{Poisson}\!\bigl(\lambda_b(t; p)\bigr), \qquad \lambda_b(t; p) = \frac{A_b\, p}{L_c^2 \tau}\, f_b(t), \qquad L_c^2 \tau = 5\times 10^6\ \mathrm{km^2\,d},$$
   independent across days and basins (except for the PRNG seed collision across control cases documented in Section 5). Note that since $365$ is odd, $2(t - 230 - 182\,\mathbf{1}_{b\ge 4})$ is never an odd multiple of $365$, so
   $$\min_{t} f_b(t) = \sin^2\!\left(\frac{\pi}{730}\right) \approx 1.8520442\times 10^{-5} > 0, \qquad \max_{t} f_b(t) = 1.$$

3. **Independent single-seed discrete-time Markov chain ($j = 1,\dots,48$, $\Delta t = 0.25\ \mathrm{d}$, horizon $T = 12\ \mathrm{d}$):**
   Initialize independently $v_0 \sim \mathrm{Unif}(4,7)\ \mathrm{m\,s^{-1}}$, $M_0 \sim \mathrm{Unif}(0.5,0.9)$, quenched $S \sim \mathrm{Unif}(5,21)\ \mathrm{m\,s^{-1}}$, and $\mathrm{SST} = 26 + 3f_b(t) + \delta$ (in $^\circ\mathrm{C}$). For $j = 1,\dots,48$:
   $$M_j = \mathrm{clamp}\!\bigl(0.92\,M_{j-1} + 0.068 + 0.06\,\varepsilon_j^{(M)},\ 0,\ 1\bigr),$$
   $$v_j = v_{j-1} + 0.25\Bigl[\bigl(0.18\,(\mathrm{SST} - 25)\,M_j - 0.017\,S - 0.1\bigr)\,v_{j-1} - 0.004\,v_{j-1}^2\Bigr] + 0.7\,\varepsilon_j^{(v)},$$
   with $\varepsilon_j^{(M)}, \varepsilon_j^{(v)} \stackrel{\text{i.i.d.}}{\sim} \mathcal{N}(0,1)$. Note the **exact update order**: $M_j$ is updated *before* evaluating the drift of $v_j$. At each step $j$:
   - if $v_j > 17$: **genesis** is recorded with delay $\tau = 0.25\,j\ \mathrm{d}$ (and random loss is *not* checked on the hitting step);
   - else if $v_j < 2$ or $U_j < 0.03$ ($U_j \sim \mathrm{Unif}(0,1)$ independent): **termination** (absorption without genesis).

   If neither fires for $j = 1,\dots,48$, the seed terminates without genesis at $T = 12\ \mathrm{d}$.

---

## Theorem 1 — Exact Poisson-Thinning Factorization, Shift/Translation Invariance, and Seed-Definition Non-Identifiability

Let $P_2(f; \delta)$ denote the single-seed genesis probability over $j=1,\dots,48$, and let $W(f; \delta) = \mathbb{E}[\tau\,\mathbf{1}_{\mathrm{genesis}} \mid f, \delta]$. Define
$$\Phi(\delta) = \sum_{t=0}^{364} f_0(t)\, P_2\bigl(f_0(t); \delta\bigr), \qquad \Psi(\delta) = \sum_{t=0}^{364} f_0(t)\, W\bigl(f_0(t); \delta\bigr).$$

**Statement.**
1. *(Exact integer-shift invariance)* For every integer shift $t_0 \in \mathbb{Z}$, the multiset $\{f(t; t_0) : t = 0,\dots,364\}$ equals $\{f_0(t) : t = 0,\dots,364\}$. In particular, $\sum_{t=0}^{364} f_b(t) = 365/2 = 182.5$ identically for all $b \in \{0,\dots,5\}$, and both $\Phi(\delta)$ and $\Psi(\delta)$ are strictly identical in the NH ($b \in \{0,1,2,3\}$, $t_0 = 230$) and SH ($b \in \{4,5\}$, $t_0 = 412$) basins despite the half-day nominal discrepancy between $182$ and $365/2 = 182.5$.
2. *(Exact $(f,\delta)$ translation symmetry)* $P_2(f; \delta)$ and $W(f; \delta)$ depend on $(f,\delta)$ solely through the single scalar $x = 3f + \delta = \mathrm{SST} - 26$. In particular, $P_2(1; \delta) = P_2(0; \delta + 3)$ exactly (e.g., $P_2(1; -1) = P_2(0; +2)$).
3. *(Exact Poisson thinning and scaling laws)* Under independent seeds (exact per-run within fixed control case $c$), the annual storm count $N_{b,y}$ in basin $b$, year $y$ obeys
   $$N_{b,y} \sim \mathrm{Poisson}\!\bigl(\mu_b(\delta, p)\bigr), \qquad \mu_b(\delta, p) = \frac{A_b\, p}{5\times 10^6}\,\Phi(\delta),$$
   independently across basins $b$ and years $y$. Hence:
   - the 64-year count Fano factor satisfies $\mathrm{Fano}(64\bar{N}_b) = \mathrm{Var}(64\bar{N}_b)/\mathbb{E}[64\bar{N}_b] = 1$ identically (and likewise for the global sum $\sum_b N_{b,y}$);
   - area-normalized mean rates $\mu_b / A_b$ are identical across all 6 basins (NH and SH alike);
   - the supply-probability ratio satisfies $\mu_b(\delta, 0.07)/\mu_b(\delta, 0.04) = 7/4 = 1.75$ identically for all $b, \delta$;
   - conditional mean genesis delay $\mathbb{E}[\tau \mid \mathrm{genesis}] = \Psi(\delta)/\Phi(\delta)$ is strictly independent of basin area $A_b$, hemisphere shift $t_0$, and supply probability $p$.
4. *(Seed-definition non-identifiability, formalizing Emanuel 2022 Eq. 1)* For any constant $\kappa > 0$, rescaling $(p, P_2) \mapsto (\kappa p, P_2/\kappa)$ leaves the observable storm rate $\mu_b$ unchanged (exact degeneracy of $p$ with $L_c^2\tau$). More generally, for any intermediate lifetime-maximum-intensity (LMI) threshold $v_* \in (v_0, 17]$, writing $n_{\mathrm{tc}}(\delta) = n_s(v_*; \delta)\, P_2(v_* \to 17; \delta)$ gives the exact telescoping identity
   $$\frac{\Delta \ln n_{\mathrm{tc}}}{\Delta \ln n_{\mathrm{tc}}} = \underbrace{\frac{\Delta \ln n_s(v_*)}{\Delta \ln n_{\mathrm{tc}}}}_{F_{\mathrm{seed}}(v_*)} + \underbrace{\frac{\Delta \ln P_2(v_* \to 17)}{\Delta \ln n_{\mathrm{tc}}}}_{F_{P_2}(v_*)} = 1,$$
   with $F_{\mathrm{seed}}(17) = 1$ and $F_{P_2}(17) = 0$ identically.

**Proof.**
(1) Reduction modulo $365$ sends $t \mapsto (t - t_0) \bmod 365$, which is a bijection on $\mathbb{Z}/365\mathbb{Z}$. Since $\cos(2\pi k/365)$ is $365$-periodic, the multiset of values $\{f(t; t_0)\}$ is invariant under every $t_0 \in \mathbb{Z}$. Summing all $365$th roots of unity yields $\sum_{t=0}^{364} e^{2\pi i k/365} = 0$, so $\sum_{t=0}^{364} f_b(t) = 365/2$.
(2) In the transition kernel, $f$ and $\delta$ enter only via $\mathrm{SST} - 25 = 1 + 3f + \delta = 1 + x$.
(3) By the Poisson thinning theorem (each arrival on day $t$ independently produces a genesis event with probability $P_2(f_b(t); \delta)$), daily genesis counts $G_{b,t} \sim \mathrm{Poisson}(\lambda_b(t; p) P_2(f_b(t); \delta))$ are independent across $t$ and $b$. Summing over $t \in \{0,\dots,364\}$ yields $N_{b,y} \sim \mathrm{Poisson}(\mu_b(\delta, p))$ with $\mu_b = \frac{A_b p}{5\times 10^6}\Phi(\delta)$, from which Fano$=1$, area proportionality, ratio $0.07/0.04 = 1.75$, and invariance of $\mathbb{E}[\tau \mid \mathrm{genesis}] = \Psi(\delta)/\Phi(\delta)$ follow immediately.
(4) Follows from exact event inclusion $\{v_{\max} > 17\} \subseteq \{v_{\max} > v_*\}$ for every $v_* \le 17$, so $P(v_{\max} > 17) = P(v_{\max} > v_*)\,P(v_{\max} > 17 \mid v_{\max} > v_*)$, taking logarithms and differences across $\delta$. $\square$

### Empirical Verification on the 16,384-Row Archive (`131,072` yr/case)

- Shift-invariance floating-point check: $\sum f_{\mathrm{NH}} = 182.5$, $\sum f_{\mathrm{SH}} = 182.5 - 2.842\times 10^{-14}$, max sorted permutation difference $4.441\times 10^{-16}$.
- Exact expected annual global seeds: $83.2200$ ($p=0.04$) and $145.6350$ ($p=0.07$); archived global means fall in $[83.1698, 83.2219]$ and $[145.6201, 145.6269]$, with $\chi^2_6 \in [1.81, 6.22]$.
- Basin homogeneity across all 6 basins (df $=5$): $\chi^2_5 \in [2.64, 10.78]$ across all 8 cases; NH/SH rate ratio $\in [1.00011, 1.00366]$ ($|z| \le 2.09$).
- Global storm Fano factors: $\mathrm{Fano}_N \in [0.9403, 1.0414]$ across all 8 cases (consistent with exact $1.0$).
- Supply ratios $N(p=0.07)/N(p=0.04)$ vs. exact $1.75$: $1.75052\pm 0.00246$ ($z=+0.21$), $1.75090\pm 0.00130$ ($z=+0.69$), $1.75165\pm 0.00097$ ($z=+1.70$), $1.75075\pm 0.00084$ ($z=+0.89$) for $\delta = -1,0,1,2$; $|D(0.07)-D(0.04)| \le 0.00329\ \mathrm{d}$.
- Emanuel (2022) threshold sweep (`data/emanuel_thresholds.json`, 8,192 yr/$\delta$, fixed `splitmix64` seeds, $\delta=-1\to +2$, $\Delta\ln N_{\mathrm{tc}} = +2.1384$): $F_{\mathrm{seed}}(v_*)$ shifts monotonically from **31.2%** ($v_*=7\ \mathrm{m\,s^{-1}}$) $\to$ **53.8%** ($9$) $\to$ **68.8%** ($11$) $\to$ **80.7%** ($13$) $\to$ **90.8%** ($15$) $\to$ **100.0%** ($17$), mirroring Emanuel (2022) Fig. 2 quantitatively.

---

## Theorem 2 — Deterministic Growth-Threshold Phase Boundary, Clamped-OU Bias, and Exact 2D Feynman-Kac Operator

**Statement.**
1. *(Deterministic bifurcation and finite-horizon shear ceiling)* Neglecting noise and holding $(M, S, f, \delta)$ fixed, the wind drift obeys the logistic ODE
   $$\frac{dv}{dt} = \gamma v - c v^2, \qquad \gamma(f,\delta,M,S) = 0.18(1 + 3f + \delta)M - 0.017S - 0.1, \qquad c = 0.004.$$
   Reaching $v_{\mathrm{th}} = 17\ \mathrm{m\,s^{-1}}$ in infinite time requires $v^* = \gamma/c > 17 \iff \gamma > \gamma_\infty = 0.068\ \mathrm{d}^{-1}$, defining the exact critical shear
   $$S_{\mathrm{crit}}^{(\infty)}(f,\delta,M) = \frac{0.18(1 + 3f + \delta)M - 0.168}{0.017}.$$
   Reaching $17\ \mathrm{m\,s^{-1}}$ from $v_0 \in [4,7]$ within the finite horizon $T = 12\ \mathrm{d}$ requires $\gamma > \gamma_{12}(v_0)$, the unique solution on $(\gamma_\infty, \infty)$ of
   $$\tau_{\mathrm{det}}(v_0; \gamma) = \frac{1}{\gamma}\ln\!\left(\frac{17(\gamma - c v_0)}{v_0(\gamma - 17c)}\right) = 12.$$
   At $\delta = -1, f = 0$ ($\mathrm{SST} = 25^\circ\mathrm{C}$), $\gamma = -0.017S - 0.1 \le -0.185\ \mathrm{d}^{-1} < 0$ for *all* $(M, S) \in [0,1]\times[5,21]$: the regime is purely subcritical deterministically, so genesis occurs strictly via rare stochastic noise excursions.
2. *(Exact clamped-AR(1) moisture ergodicity and Jensen clamp bias)* The moisture chain $M_j = \mathrm{clamp}(0.92M_{j-1} + 0.068 + 0.06\varepsilon_j^{(M)}, 0, 1)$ is uniformly geometrically ergodic with exact Wasserstein-1 contraction factor $\alpha = 0.92$ (since clamping is $1$-Lipschitz), possesses a unique stationary distribution $\pi_M$ with point masses at $0$ and $1$, and satisfies $\mathbb{E}_{\pi_M}[M] < 0.85$ strictly (because the upper clamp at $1$ truncates a larger tail than the lower clamp at $0$).
3. *(Exact backward Kolmogorov / Feynman-Kac recursion)* Conditioned on $(f, \delta, S)$, define for $v \in [2,17]$, $m \in [0,1]$, and $j \in \{0,\dots,48\}$:
   $$u_j(v,m;S) = \mathbb{P}(\mathrm{genesis\ in\ }\{j+1,\dots,48\} \mid v_j=v, M_j=m, S),$$
   $$w_j(v,m;S) = \mathbb{E}[0.25(\tau/\Delta t - j)\,\mathbf{1}_{\mathrm{genesis}} \mid v_j=v, M_j=m, S].$$
   Let $q = 0.97$, $\mu_v(v, m'; S) = v + 0.25[\gamma(f,\delta,m',S)v - 0.004v^2]$, $\sigma_v = 0.7$, $\mu_M(m) = 0.92m + 0.068$, $\sigma_M = 0.06$. With terminal values $u_{48} = w_{48} = 0$, the exact backward recursion for $j = 47,\dots,0$ is:
   $$\tilde{u}_{j+1}(v, m') = \Phi_{\mathcal{N}}\!\left(\frac{\mu_v - 17}{\sigma_v}\right) + q \int_2^{17} \frac{1}{\sigma_v}\phi_{\mathcal{N}}\!\left(\frac{v' - \mu_v}{\sigma_v}\right) u_{j+1}(v', m')\,dv',$$
   $$\tilde{w}_{j+1}(v, m') = 0.25\,\tilde{u}_{j+1}(v, m') + q \int_2^{17} \frac{1}{\sigma_v}\phi_{\mathcal{N}}\!\left(\frac{v' - \mu_v}{\sigma_v}\right) w_{j+1}(v', m')\,dv',$$
   followed by applying the clamped Gaussian moisture operator $\mathcal{K}_M$ (with exact boundary atoms $\Phi_{\mathcal{N}}(-\mu_M/\sigma_M)$ at $0$ and $\Phi_{\mathcal{N}}((\mu_M-1)/\sigma_M)$ at $1$): $u_j = \mathcal{K}_M \tilde{u}_{j+1}$, $w_j = \mathcal{K}_M \tilde{w}_{j+1}$.

**Proof.**
(1) Separating variables in $\dot{v} = v(\gamma - cv)$ gives $\frac{1}{v} + \frac{c}{\gamma - cv} = \gamma\,dt$; integrating from $v_0$ to $17$ yields $\tau_{\mathrm{det}}(v_0;\gamma)$, which is strictly decreasing on $(\gamma_\infty, \infty)$ with $\lim_{\gamma\downarrow \gamma_\infty} \tau_{\mathrm{det}} = +\infty$ and $\lim_{\gamma\to\infty}\tau_{\mathrm{det}} = 0$, establishing uniqueness of $\gamma_{12}(v_0)$. At $\mathrm{SST} = 25^\circ\mathrm{C}$ and $S \ge 5$, $\gamma = -0.017S - 0.1 \le -0.185 < 0$.
(2) Under synchronous coupling with the same $\varepsilon_j^{(M)}$, $|M_j - \tilde{M}_j| \le |0.92(M_{j-1}-\tilde{M}_{j-1})| = 0.92|M_{j-1}-\tilde{M}_{j-1}|$ because $x \mapsto \mathrm{clamp}(x,0,1)$ is $1$-Lipschitz; Banach contraction in $W_1$ gives uniqueness and geometric convergence at rate $0.92$. For the mean inequality, $\mathbb{E}[M_\infty] = \mathbb{E}[0.92 M_\infty + 0.068 + 0.06 Z - R_1 + R_0]$ where $R_1 = (Y-1)_+$ and $R_0 = (-Y)_+$ are the upper/lower overshoots of $Y = 0.92 M_\infty + 0.068 + 0.06 Z$; hence $\mathbb{E}[M_\infty] = 0.85 - (\mathbb{E}[R_1] - \mathbb{E}[R_0])/0.08 < 0.85$ whenever $\mathbb{E}[R_1] > \mathbb{E}[R_0]$ (which holds strongly since $0.85$ lies only $0.15$ from $1$ versus $0.85$ from $0$).
(3) Direct application of the tower property using independence of $\varepsilon_{j+1}^{(M)}$, $\varepsilon_{j+1}^{(v)}$, and $U_{j+1}$, respecting the exact code order ($M_{j+1}$ updates before $v_{j+1}$, and `v > 17` fires before `U < 0.03`). For $w_j$, remaining delay equals $0.25$ if hitting at $j+1$ and $0.25 + w_{\mathrm{rem}}$ if continuing alive into $(v', m')$, giving the exact identity $\tilde{w}_{j+1} = 0.25\,\tilde{u}_{j+1} + q\,\mathcal{K}_v w_{j+1}$. $\square$

### Numerical Certification (`data/theory_results.json`)

- **Clamped-OU stationary distribution** (`130` nodes, max row-sum error $2.220\times 10^{-16}$): $\mathbb{E}[M_\infty] = 0.816481$ (clamp bias $-0.033519$ below $0.85$), SD $= 0.126305$ (vs. unclamped SD $= 0.153093$, tail $P(M>1) = 16.36\%$), boundary atoms $P(M_\infty=1) = 0.070439$, $P(M_\infty=0) = 1.367\times 10^{-8}$.
- **Finite-horizon thresholds**: $\gamma_\infty = 0.068\ \mathrm{d}^{-1}$; $\gamma_{12}(4.0) = 0.158432$, $\gamma_{12}(5.5) = 0.136736$, $\gamma_{12}(7.0) = 0.120881\ \mathrm{d}^{-1}$. At $M=0.85$ and peak season ($f=1$), $S_{\mathrm{crit}}^{(\infty)}$ jumps from $17.12\ \mathrm{m\,s^{-1}}$ ($\delta=-1$) to $44.12\ \mathrm{m\,s^{-1}}$ ($\delta=+2$), and the supercritical fraction of $(v_0, S)$ jumps from $50.1\%$ ($\delta=-1$) to $99.96\%$ ($\delta=0$) and $100\%$ ($\delta\ge +1$).
- **Purely subcritical noise-driven escape & exact symmetry**: At $\delta=-1, f=0$, $P_2 = 2.250\times 10^{-15}$ (mean conditional delay $4.791\ \mathrm{d}$). Exact translation symmetry $P_2(1; -1) = P_2(0; +2) = 0.16825144840748638$ holds to machine precision.
- **Spectral Gauss-Legendre Feynman-Kac vs. 16,384-row archive** (coarse-vs-fine max relative difference in $\Phi$: $2.757\times 10^{-5}$; max delay diff: $4.021\times 10^{-5}\ \mathrm{d}$):

| Case | $\delta$ (K) | $p$ | Archive $\bar{N}$ ($\pm$SE) | Exact FK $\mu$ | $z$ | Archive $D$ (d) | Exact FK $D$ (d) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | $-1$ | 0.04 | $6.0874 \pm 0.0068$ | $6.0925$ | $-0.75$ | 7.22900 | 7.22363 |
| 1 | $0$ | 0.04 | $21.7731 \pm 0.0125$ | $21.7824$ | $-0.74$ | 5.75705 | 5.75618 |
| 2 | $+1$ | 0.04 | $38.9767 \pm 0.0168$ | $39.0166$ | $-2.37$ | 4.49923 | 4.49877 |
| 3 | $+2$ | 0.04 | $51.7160 \pm 0.0196$ | $51.7363$ | $-1.04$ | 3.51736 | 3.51791 |
| 4 | $-1$ | 0.07 | $10.6561 \pm 0.0092$ | $10.6619$ | $-0.63$ | 7.22571 | 7.22363 |
| 5 | $0$ | 0.07 | $38.1225 \pm 0.0173$ | $38.1192$ | $+0.19$ | 5.75598 | 5.75618 |
| 6 | $+1$ | 0.07 | $68.2737 \pm 0.0233$ | $68.2791$ | $-0.23$ | 4.49894 | 4.49877 |
| 7 | $+2$ | 0.07 | $90.5420 \pm 0.0260$ | $90.5385$ | $+0.13$ | 3.51791 | 3.51791 |

- **Climate sensitivity gap vs. observations:** Because $M_* = 0.85$ and $S \sim \mathrm{Unif}(5,21)$ remain fixed as $\delta$ increases (omitting tropospheric saturation-deficit increases $\chi$ and circulation weakening highlighted by Emanuel 2022, Chand et al. 2022, and Zhao et al. 2026), $\Phi(\delta)$ surges monotonically by **+257.5%** ($-1\to 0\ \mathrm{K}$), **+79.1%** ($0\to +1\ \mathrm{K}$), and **+32.6%** ($+1\to +2\ \mathrm{K}$). The observed ~80–90 storms/yr is approached only at the hot, high-supply corner $(+2\ \mathrm{K}, p=0.07)$ yielding $90.54\ \mathrm{yr}^{-1}$.
- **Continuous-time $\Delta t$-refinement (`dt_refinement_d0`, $\delta=0$, exact OU sub-stepping, $K_M$ row-sum error $\le 1.25\times 10^{-12}$):** Holding continuous-time drift, diffusivities, and killing hazard $h = -\ln(0.97)/0.25 = 0.121837\ \mathrm{d}^{-1}$ fixed while scaling composite Gauss-Legendre panels with subdivision factor ($v$-panels $6,8,12$, $m$-panels $4,6,8$), we observe smooth monotone $O(\sqrt{\Delta t})$ convergence:

| Subdivisions | $\Delta t$ (d) | $\Phi(0)$ | $N_{\mathrm{glob}}(p=0.04)$ | $D$ (d) | $K_M$ row-sum err |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 (archive) | 0.2500 | 47.7681 | 21.7823 | 5.7562 | $1.25\times 10^{-12}$ |
| 2 | 0.1250 | 47.3900 | 21.6098 | 5.6558 | $2.08\times 10^{-13}$ |
| 4 | 0.0625 | 47.1509 | 21.5008 | 5.6015 | $6.41\times 10^{-13}$ |

  Notice the step-halving differences $\Delta\Phi = -0.3781$ and $-0.2391$ (ratio $0.632 \approx 1/\sqrt{2} = 0.707$), characteristic of discrete-monitoring overshoot at the absorbing lower boundary $v=2$ and upper boundary $v=17$ (a trajectory stepping below $v=2$ between discrete times is *not* absorbed at $\Delta t = 0.25\ \mathrm{d}$, inflating survival slightly relative to finer $\Delta t$).

---

## Theorem 3 — Sub-Poisson Self-Regulation, Dead-Time Suppression, and Spatiotemporal Packing Bounds

Connecting to Zhou & Lin (2024) (`10.1029/2024ef004839`, post-TC hostile environment recovery time $\tau_{\mathrm{rec}}$ and influencing radius $R_{\mathrm{inf}}$) and Emanuel (2022) Appendix B Eq. (B1) (Khairoutdinov & Emanuel 2013 equilibrium spacing $D \simeq \sqrt{\epsilon L_v q_b}/f$):

**Statement.**
1. *(Type-I serial dead-time renewal suppression)* Suppose a homogeneous Poisson stream of candidate genesis events of rate $\Lambda$ triggers a hostile wake of duration $\tau_{\mathrm{rec}}$ during which subsequent genesis in that region is blocked. The inter-event time $X = \tau_{\mathrm{rec}} + E$ with $E \sim \mathrm{Exp}(\Lambda)$ has mean $\mu_X = \tau_{\mathrm{rec}} + \Lambda^{-1}$ and variance $\sigma_X^2 = \Lambda^{-2}$. By the renewal CLT, as $T \to \infty$:
   $$\Lambda_{\mathrm{eff}} = \lim_{T\to\infty}\frac{\mathbb{E}[N(T)]}{T} = \frac{\Lambda}{1 + \Lambda \tau_{\mathrm{rec}}}, \qquad \mathrm{Fano}_\infty = \lim_{T\to\infty}\frac{\mathrm{Var}(N(T))}{\mathbb{E}[N(T)]} = \frac{\sigma_X^2}{\mu_X^2} = \frac{1}{(1 + \Lambda \tau_{\mathrm{rec}})^2} < 1.$$
   Thus negative feedback produces **strictly sub-Poisson** annual counts ($\mathrm{Fano} < 1$) and saturates at $1/\tau_{\mathrm{rec}}$ as $\Lambda \to \infty$, in stark contrast to the archived model's exact $\mathrm{Fano} = 1$ and linear divergence $\mu_b \propto p$.
2. *(Spatiotemporal packing ceiling and warming-sign reversal)* In a global MDR of area $A_{\mathrm{tot}}$ with influence area $a_{\mathrm{inf}} = \pi R_{\mathrm{inf}}^2$ and recovery time $\tau_{\mathrm{rec}}$, any non-overlapping spatiotemporal packing over a year satisfies $N_{\mathrm{pack}} \le \frac{A_{\mathrm{tot}}\cdot 365}{a_{\mathrm{inf}}\tau_{\mathrm{rec}}}$ (or half that under seasonal mean factor $\langle f\rangle = 1/2$; random sequential adsorption lowers it further by jamming factor $\approx 0.547$). Under warming, differentiating $\ln N_{\mathrm{pack}}$ yields
   $$\frac{d\ln N_{\mathrm{pack}}}{dT} = -\frac{d\ln a_{\mathrm{inf}}}{dT} - \frac{d\ln \tau_{\mathrm{rec}}}{dT}.$$
   Applying Emanuel (2022) Appendix B Eq. (B1), $a_{\mathrm{inf}} \propto D^2 \propto \epsilon L_v q_b / f^2$, Clausius-Clapeyron scaling $d\ln q_b/dT \approx +0.07\ \mathrm{K}^{-1}$ (at fixed $\epsilon, f$) implies $d\ln N_{\mathrm{pack}}/dT \approx -0.07\ \mathrm{K}^{-1}$ even *before* any lengthening of $\tau_{\mathrm{rec}}$.

**Proof.** Direct computation of $\mu_X = \tau_{\mathrm{rec}} + \Lambda^{-1}$, $\sigma_X^2 = \mathrm{Var}(E) = \Lambda^{-2}$, and the renewal asymptotic variance identity $\mathrm{Var}(N(T))/T \to \sigma_X^2 / \mu_X^3$; dividing by $\mathbb{E}[N(T)]/T \to 1/\mu_X$ gives $\mathrm{Fano}_\infty = \sigma_X^2/\mu_X^2 = (1 + \Lambda\tau_{\mathrm{rec}})^{-2}$. The packing bound follows from disjointness of excluded spacetime cylinders of volume $a_{\mathrm{inf}}\tau_{\mathrm{rec}}$ inside $A_{\mathrm{tot}}\cdot 365$. $\square$

On the PC-819 geometry ($A_{\mathrm{tot}} = 5.7\times 10^7\ \mathrm{km}^2$), taking representative $\tau_{\mathrm{rec}} = 14\text{–}21\ \mathrm{d}$ (cf. Zhou & Lin 2024 abstract: 2–3 weeks yields $\sim 100$ TCs yr$^{-1}$) and $R_{\mathrm{inf}} = 1000\ \mathrm{km}$ gives $N_{\mathrm{pack}} = 473\text{–}315\ \mathrm{yr}^{-1}$ (season-weighted $237\text{–}158\ \mathrm{yr}^{-1}$, RSA-jammed $129\text{–}86\ \mathrm{yr}^{-1}$); for $R_{\mathrm{inf}} = 1500\ \mathrm{km}$, $210\text{–}140\ \mathrm{yr}^{-1}$ (season-weighted $105\text{–}70\ \mathrm{yr}^{-1}$).

---

## Theorem 4 — Exact Asymptotic Trend-Detection Power & Emanuel (2022) Footnote 1 Audit

**Statement.** Consider annual global TC counts $Y_t$ ($t = 0,\dots,T-1$) with mean $\mu_t = \lambda_0\bigl(1 + \rho\frac{t}{T-1}\bigr)$ and variance $\mathrm{Var}(Y_t) = \mathrm{Fano}\cdot \mu_t$ (Poisson case: $\mathrm{Fano}=1$). Let $S_{tt} = \sum_{t=0}^{T-1}(t-\bar{t})^2 = \frac{T(T^2-1)}{12}$, slope $\beta = \frac{\lambda_0\rho}{T-1}$, and average mean $\bar{\mu} = \lambda_0(1 + \rho/2)$. Then the asymptotic score/Wald test for $H_0:\beta = 0$ has effective noncentrality parameter
$$z_{\mathrm{eff}} = \frac{|\beta|}{\sqrt{\mathrm{Fano}\cdot \bar{\mu}/S_{tt}}} = |\rho|\sqrt{\frac{\lambda_0}{\mathrm{Fano}\cdot(1+\rho/2)}\cdot \frac{T(T+1)}{12(T-1)}},$$
and two-sided significance-level-$\alpha$ power $\pi_2 = \Phi_{\mathcal{N}}(z_{\mathrm{eff}} - z_{1-\alpha/2}) + \Phi_{\mathcal{N}}(-z_{\mathrm{eff}} - z_{1-\alpha/2})$ (one-sided: $\pi_1 = \Phi_{\mathcal{N}}(z_{\mathrm{eff}} - z_{1-\alpha})$).

**Proof.** The linear-trend estimator $\hat{\beta} = \sum (t-\bar{t})Y_t / S_{tt}$ satisfies $\mathbb{E}[\hat{\beta}] = \beta$ and $\mathrm{Var}(\hat{\beta}) = \frac{\mathrm{Fano}}{S_{tt}^2}\sum(t-\bar{t})^2\mu_t = \frac{\mathrm{Fano}\cdot \bar{\mu}}{S_{tt}}$ exactly (since $\sum(t-\bar{t})^3 = 0$ by symmetry about $\bar{t}$!). Dividing $|\beta|$ by $\sqrt{\mathrm{Var}(\hat{\beta})}$ and substituting $S_{tt} = T(T^2-1)/12$ yields $z_{\mathrm{eff}}$ identically. $\square$

### Primary-Source Audit: Emanuel (2022) Footnote 1 & Zhao et al. (2026)

1. **Emanuel (2022) Footnote 1 (p. 3558)** states that for $\lambda_0 = 90$, $T = 41\ \mathrm{yr}$, and an imposed linear trend of $\rho = -0.08$ with Poisson noise, *"there is only a 9% chance that such a trend would be detected with a p value less than 0.05."*
   - **Exact Theorem 4 calculation** ($S_{tt} = 5740$, $\beta = -0.18\ \mathrm{yr}^{-1}$, $\mathrm{SE}(\hat{\beta}) = 0.12269\ \mathrm{yr}^{-1}$, $z_{\mathrm{eff}} = 1.4671$):
     - Two-sided $p < 0.05$ power = **31.14%** (one-sided: **42.95%**); at $\rho = -0.075$ (exact $0.5\ \mathrm{K}/2\ \mathrm{K}\times(-30\%)$), two-sided power = **27.93%**.
     - **50,000-trial exact Monte Carlo verification:** Poisson-score two-sided **31.25%**, OLS $t$-test two-sided **30.09%**, OLS one-sided **42.02%**; **10,000-trial Mann-Kendall** two-sided **28.09%**.
   - **Reconciling the 9% discrepancy:** Two alternative calculations give $\approx 9\%$: (a) a *two-sample endpoint* test comparing just a single start year $\mathrm{Poisson}(90)$ against a single end year $\mathrm{Poisson}(82.8)$ gives $z = 7.2/\sqrt{172.8} = 0.5477$, power **8.50%**; (b) a linear trend of only $\rho \approx -3.23\%$ over 41 yr gives **9.0%** two-sided power (`rho_giving_9pct_two_sided_power = -0.032279`). Under a literal 41-year linear-trend test with Poisson noise, detection power is **more than 3× higher** than 9% (still well below the conventional 80% threshold, so the qualitative conclusion—41 yr is underpowered—remains intact).
2. **Zhao et al. (2026) CMIP6 SSP5-8.5 projection ($-2\%$ to $-10\%$ by late 21st century):** Over $T = 100\ \mathrm{yr}$ under Poisson noise ($\mathrm{Fano}=1$), two-sided power is **8.61%** at $-2\%$ vs. **81.00%** at $-10\%$. For a steady $-1\%\ \mathrm{decade}^{-1}$ decline, 80% power requires **$T_{\min} = 100\ \mathrm{yr}$** ($\mathrm{Fano}=1$), dropping to **$80\ \mathrm{yr}$** ($\mathrm{Fano}=0.5$) and **$64\ \mathrm{yr}$** ($\mathrm{Fano}=0.25$) if post-TC self-regulation (Theorem 3) suppresses variance.

---

## Forensic Audit of `archive/solve.cpp` & Repaired ISO C++17 Solver

1. **Cross-case PRNG seed collision (major statistical bug):** Line 9 seeds `std::mt19937_64` with `1000003ULL * pc + rep`, omitting control index `c`. All 8 cases at the same `rep` therefore share identical initial PRNG state (and identical initial Poisson draws until variable RNG consumption per storm desynchronizes them). Across all 2,048 archived reps on basin 0, this produces spurious cross-case correlations of **+0.4703** (`c=0,1`; global **+0.4910**), **+0.4584** (`c=4,5`), **+0.4005** (`c=0,2`), and **+0.3452** (`c=0,4`, even across different $p$!), versus **−0.0203** when shifted by `rep+1`. In 1-year runs (`64` reps), correlation hits **+0.7222** (legacy) vs. **−0.1206** (fixed). Our `src/solve_fixed.cpp` fixes this via injective `splitmix64` seeding over `(pc, c, rep)` (256-rep correlations drop to **+0.0094..+0.0580**, consistent with zero).
2. **Additional defects fixed in `src/solve_fixed.cpp`:** non-portable `<bits/stdc++.h>`; OpenMP pragma warning (`-Wunknown-pragmas`) without `-fopenmp`; `-march=znver3` non-portability; unguarded `atoi(getenv("RUNS"))` NULL-dereference UB when `RUNS` is unset; unguarded `stoi`/`stod`/`argv`; silent `delayDays = 0` masking zero-storm basins (`max(1., number[i])`, replaced with JSON `null`); early division losing integer sufficient statistics (now emitted as `seedCounts`, `stormCounts`, `sumDelayDays`, `zeroStormBasins`); `setprecision(9)` truncation (upgraded to `15` in fixed mode); deadline race silently omitting rows without recording `emitted`.
3. **Bit-exact legacy replay:** In `--seed-mode legacy`, `src/solve_fixed.cpp` reproduces **256 / 256** archived 64-year trajectories (`8 cases × 32 reps`, `max_abs_seed_err = max_abs_storm_err = max_abs_delay_err = 0.0`) and compiles cleanly under `g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`.
4. **Additional verbatim primary-source notes (`data/literature_audit.json`):**
   - Emanuel (2022), p. 3565, line after Eq. (B8): prints *"substitute the resulting expression for $w_{\mathrm{rad}}$ into (B5)"* where Eq. **(B4)** is the equation for $r_o$ containing $w_{\mathrm{rad}}$ (Eq. (B5) is $w_{\mathrm{rad}}\,ds/dz = dF_{\mathrm{rad}}/dz$).
   - Emanuel (2022), p. 3560, Section 2: control threshold text states *"maximum ground-relative wind speed of at least 40 kt"*, whereas Fig. 1 caption/comparison states *"in excess of 35 kt"*.
