# Toda tori and first-order perturbation theory for Hénon–Heiles (Phases 2–3)

> **Figures (updated 2026-12-04).** The figures were moved into `figures/<folder>/`, relabelled, and some were split into several files (`<name>__<part>.png`). The current panel-by-panel reading guide is [docs/figures/02_toda_tori.md](../figures/02_toda_tori.md) and [docs/figures/03_first_order_toda.md](../figures/03_first_order_toda.md). Where this document refers to panel letters of a figure that has since been split, the figure guide is authoritative.

Scripts covered: `scripts/toda_actions.py`, `scripts/toda_J_table.py`, `scripts/resonances.py`,
`scripts/islands_compare.py`, `scripts/islands_phase.py`, `scripts/phase3_summary.py`.
Core library: `todahh/toda_torus.py`.
Figures: `figures/02_toda_tori/toda_actions.png`, `figures/03_first_order_toda/resonances_kOmega__{pendulum,zeros}.png`, `figures/03_first_order_toda/islands_compare.png`,
`figures/03_first_order_toda/islands_phase.png`, `figures/03_first_order_toda/phase3_summary.png`.

This section implements toda.pdf: write the Hénon–Heiles (HH) potential as the integrable Toda potential
plus a perturbation $\Delta$, expand $\Delta$ in the Toda angle variables, find where the perturbation is
resonant, and predict the trapped islands with a pendulum model. Then compare with the real HH surface of
section.

---

## 1. The physics

### 1.1 Toda, Hénon–Heiles and the perturbation $\Delta$

Both potentials are written in the same coordinates (`todahh/potentials.py`):

$$\Phi_{HH} = \tfrac12(x^2+y^2) + x^2y - \tfrac13 y^3,\qquad
\Phi_T = \tfrac1{24}\left[e^{2y+2\sqrt3x}+e^{2y-2\sqrt3x}+e^{-4y}\right]-\tfrac18 .$$

$\Phi_T$ is the three-particle periodic Toda lattice with the centre of mass removed. Its Taylor series up
to cubic order *is* $\Phi_{HH}$, so

$$\Delta \equiv \Phi_{HH}-\Phi_T = -\tfrac12 r^4 + O(r^5)$$

(checked numerically: $\Delta/r^4 \to -0.500$ in every direction). $\Delta<0$, so on average HH is
"softer" than Toda. Both potentials have the same symmetry: rotations by $2\pi/3$ and the reflection
$x\to-x$.

The HH Hamiltonian is therefore $H = H_T + \Delta$ with $H_T = \tfrac12 p^2 + \Phi_T$. HH escapes at
$E = 1/6$; Toda is bound at all $E$.

### 1.2 Toda is integrable: Hénon's second integral $I$

Toda has a second integral (Hénon 1974), cubic in the momenta
(`henon_integral`):

$$I = 8p_x(p_x^2-3p_y^2) + (p_x+\sqrt3 p_y)\,e^{2y-2\sqrt3x} + (p_x-\sqrt3p_y)\,e^{2y+2\sqrt3x} - 2p_x e^{-4y}.$$

$\{H_T, I\} = 0$, so every Toda orbit lies on a 2-torus labelled by $(E, I)$. $I$ is odd under
time reversal: $I>0$ and $I<0$ tori circulate in opposite senses. At fixed $E$, $I$ runs from
$-I_{max}$ (the counter-clockwise loop orbit) to $+I_{max}$ (the clockwise loop orbit). In this code
"clockwise" is defined by the section: on $x=0$, $y>0$ with $p_x>0$ the orbit moves in $+x$ above the
origin, i.e. clockwise.

### 1.3 Action–angle variables

On each torus there are actions $J_1, J_2$ ($J_k = \frac1{2\pi}\oint_{\gamma_k} \mathbf p\cdot d\mathbf q$
over two independent cycles) and conjugate angles $\theta_1,\theta_2$ that advance uniformly,
$\dot\theta = \Omega(J) = \partial H_T/\partial J$. In these variables $H_T = H_T(J)$ and the perturbation
is a Fourier series

$$\Delta(\theta, J) = \sum_{\mathbf k} h_{\mathbf k}(J)\, e^{i\mathbf k\cdot\theta},\qquad h_{-\mathbf k}=h_{\mathbf k}^*.$$

The whole programme is: compute $J$, $\Omega$ and $h_{\mathbf k}$ for Toda tori, then do perturbation
theory in $\Delta$.

The choice of cycles (the basis) is not unique: any $GL(2,\mathbb Z)$ change of basis gives equally valid
actions; frequencies and $\mathbf k$ vectors transform with it, and $\mathbf k\cdot\Omega$ is invariant.

### 1.4 The period-lattice construction (what `toda_torus.py` does)

toda.pdf proposes to compute $J$ by stepping around cuts of the torus (e.g. $dy=0$ steps), then fit
$J(H_T,I)$ with splines, and differentiate the splines to get the angle flow. The code does something
equivalent but cleaner:

* Because $H_T$ and $I$ commute, their Hamiltonian flows $\varphi^H_t$ and $\varphi^I_s$ commute, and
  together they sweep out the torus through any point $z_0$.
* The set of $(t,s)$ with $\varphi^H_t\varphi^I_s z_0 = z_0$ is a 2D lattice, the **period lattice**. A
  basis $v_k = (T_k, S_k)$ of it defines two independent cycles: flow along $I$ for "time" $S_k$, then
  along $H$ for $T_k$.
* Then, exactly:
  * $J_k = \frac1{2\pi}\left[\int_0^{T_k} 2K\,dt + \int_0^{S_k}\mathbf p\cdot\partial I/\partial\mathbf p\,ds\right]$
    ($\mathbf p\cdot\dot{\mathbf q}$ along each leg; $K$ = kinetic energy);
  * $\partial J_k/\partial E = T_k/2\pi$ and $\partial J_k/\partial I = S_k/2\pi$ (standard result for a cycle
    built from the flows of $E$ and $I$);
  * inverting this $2\times2$ Jacobian gives $\Omega_k = \partial E/\partial J_k$ and
    $\Omega^I_k = \partial I/\partial J_k$: $[\Omega, \Omega^I] = 2\pi V^{-1}$ with $V$ the matrix of
    lattice vectors;
  * the note's angle ODE $d\mathbf w/d\theta_k = [\mathbf w, J_k]$ becomes
    $(T_k X_H + S_k X_I)/2\pi$: moving in angle is just a combined flow, so the angle grid on a torus is
    two ODE integrations (`TodaTorus.grid`) and $h_{\mathbf k}$ is an FFT of $\Delta$ over that grid
    (`TodaTorus.fourier`).

Why this instead of sections and splines: no cut through the torus has to be chosen (orbits that cross a
section awkwardly, or not at all, are no problem); the derivatives $\partial J/\partial(E,I)$ are exact
rather than spline derivatives; and the angle flow needs no fitted $J(H_T,I)$. The price is finding the
lattice: near-returns of each flow to $z_0$ are refined by Gauss–Newton in $(t,s)$, combined by a
Euclid-type algorithm into a basis (`lattice_from_generators`), and on near-resonant tori, where all short
returns are multiples of one periodic orbit, rational points of the cell are tested for a finer lattice. A
fallback (`period_lattice_window`) searches short combined returns. Each torus costs ~3.5 s on one core.

Tests (`tests/test_phase2.py`, all pass): $\partial J/\partial(E,I)$ vs finite differences of $J$ between
neighbouring tori (7–9 digits); NAFF lines of $x+ip_x$ at integer combinations of $\Omega$ (1e-7–1e-10);
angles along an orbit are straight lines of slope $\Omega$ (1e-10); $h_0$ equals the time average of
$\Delta$ along an orbit (1e-7). $h_{\mathbf k}$ is converged to 10 digits on a 32×32 grid.

### 1.5 Why the note's frequency formula is wrong

toda.pdf suggests $\Omega_i = 2\delta E/(J_{i+}-J_{i-})$ from tori at $E\pm\delta E$ (at fixed $I$). That
is $\partial E/\partial J_i$ *at fixed $I$*, but $\Omega_i = \partial E/\partial J_i$ *at fixed $J_j$*.
Changing $E$ at fixed $I$ changes both actions, so the ratio mixes the two frequencies. At $E=1/12$ the
note's formula gives (1.04, 2.54) while the true $\Omega$ = (1.008, 0.088). The correct route is to invert
the full Jacobian $\partial(J_1,J_2)/\partial(E,I)$, which the period lattice gives exactly.

### 1.6 The (fast, slow) basis

`canonical_basis` picks the basis with a **fast** frequency $\Omega_1$ near 1 (the harmonic-oscillator
limit: both HH and Toda have $\omega=1$ at the origin) and a **slow** frequency $\Omega_2$ = the smallest
non-zero $|\mathbf k\cdot\Omega|$, the precession rate of the orbit's orientation. For curves across a
family of tori the basis is instead **continued** from torus to torus (`match_basis`, `continue_bases`,
or `TodaTorus(..., ref=previous)`), starting at the clockwise-loop end $u=+1$, so $J(E,I)$ is smooth. In
that continued basis:

* $J_1$ is the fast action, $\approx E/\omega$, almost constant across the family;
* $J_2 \to 0$ at the counter-clockwise loop orbit ($u=-1$) and $J_1-J_2 \to 0$ at the clockwise loop orbit
  ($u=+1$);
* $\Omega_2$ changes sign through $I=0$.

A single smooth basis cannot be "nice" at both ends: near $u=-1$ the vector that continues the fast cycle
is the loop's fast + slow combination, which is why $\Omega_1$ in `figures/02_toda_tori/toda_actions.png` (b) is ≈1.00–1.02 at
$u=+1$ but 1.06–1.17 at $u=-1$.

### 1.7 The resonant torus $I=0$ and the 3-fold symmetry

On the $I=0$ torus $\Omega_2 = 0$: every orbit on it is periodic (it includes the three straight-line
orbits through the origin). It is a 1:1 resonance in Cartesian terms. Rotating by $2\pi/3$ maps the torus
to itself and shifts the slow angle by $2\pi/3$ (it permutes the periodic orbits), and $\Delta$ is
invariant, so $h_{(0,k)}e^{2\pi i k/3} = h_{(0,k)}$: only $h_{(0,3m)}$ survive. Numerically the others
vanish to 1e-15 and $h_{(0,3)} \approx 7\times10^{-5}$ at $E=1/12$. Poincaré–Birkhoff with a
$\cos 3\theta_2$ perturbation then predicts that HH breaks the torus into **3 stable + 3 unstable** periodic
orbits: HH's stable and unstable "triple" orbits. This is the first and largest island the theory must
predict. More generally the symmetry acts on every torus as a fixed shift of the angles, so most
$h_{\mathbf k}$ vanish identically, which is why few resonances appear below.

### 1.8 First-order averaged Hamiltonian $\bar H = H_T + h_0$

To first order in $\Delta$, away from resonances the oscillating terms can be removed by a canonical
transformation, leaving

$$\bar H(J) = H_T(J) + h_0(J),\qquad \bar\Omega = \Omega + \partial h_0/\partial J .$$

$h_0$ is the orbit average of $\Delta$ on the torus. It is the same order as the resonant $h_{\mathbf k}$
and shifts the frequencies, and at these energies the shift is not small: it roughly doubles the slow
twist. An HH orbit of energy $E$ lies near the Toda torus with $\bar H = E$, i.e. Toda energy
$E_T = E - h_0(J)$ (with $h_0<0$, $E_T>E$). So the "HH energy surface" in Toda language is a curve in
$(E_T, I)$, found in `on_energy_curve`.

### 1.9 Resonance condition, pendulum model, island width

A torus is resonant with $\mathbf K$ when $\mathbf K\cdot\bar\Omega = 0$ (toda.pdf: "plot
$\mathbf k\cdot\Omega$ vs $I$ and look for zeros"; we use $\bar\Omega$, the bare-$\Omega$ curves are kept
for comparison). Near such a torus keep the resonant pair $\pm\mathbf K$:

$$H \approx \bar H(J) + 2|h_{\mathbf K}|\cos(\mathbf K\cdot\theta + \arg h_{\mathbf K}).$$

Write $J = J_r + \mathbf K p$ ($p$ is the resonant action, conjugate to $\phi=\mathbf K\cdot\theta$) and
expand $\bar H$ to second order:

$$H_{pend} = \tfrac12 G p^2 + 2|h_{\mathbf K}|\cos(\phi + \arg h_{\mathbf K}),\qquad
G = \mathbf K\cdot\frac{\partial\bar\Omega}{\partial J}\cdot\mathbf K$$

(the note's $\partial\Omega_{slow}/\partial J_{slow}$). The separatrix passes through the unstable
equilibrium; the island half-width in $p$ is

$$\Delta p = 2\sqrt{2|h_{\mathbf K}|/|G|}.$$

**Location from the phase.** With $G>0$ the stable point (island centre) is where the resonant term is at
its minimum, $\mathrm{Re}(h_{\mathbf K}e^{i\mathbf K\cdot\theta}) = -|h_{\mathbf K}|$; the X point is where
it is $+|h_{\mathbf K}|$. So the phase of $h_{\mathbf K}$ predicts *where* on the torus the stable and
unstable orbits sit, not just how wide the island is.

**From $p$ to observable coordinates.** Hénon's $I$ is a function on phase space, so it is a convenient
coordinate across the island: $\Delta I = (\mathbf K\cdot\Omega^I)\,\Delta p$. The predicted edges along the
line $y=0$ of the HH section are the HH points $(x=0,y=0,p_y)$ at energy $E$ where
$I = I_r\pm\Delta I$.

### 1.10 Loop rotation number

Orbits near a stable loop orbit wind around it on the section with rotation number $\rho$ (turns per
return). In HH, $\rho$ follows from the loop orbit's Greene residue: $R = \sin^2(\pi\rho)$
(`periodic_families_hh.txt`, Phase 1). In Toda, near the clockwise loop the vanishing action is
$J_1-J_2$, whose frequency is $\Omega_1$, while the loop itself has frequency $\Omega_1+\Omega_2$; so
$\rho = \Omega_1/(\Omega_1+\Omega_2) \equiv -\Omega_2/(\Omega_1+\Omega_2)$ (mod 1), and
$|\rho| = \Omega_2/(\Omega_1+\Omega_2)$, evaluated with $\Omega$ (bare) or $\bar\Omega$ (first order). This
is a direct test of the $h_0$ frequency shift.

### 1.11 How the HH island is measured

The triple-orbit island is bounded by the separatrix: the stable and unstable manifolds of the unstable
triple orbit (the X point at $(y_X, p_y=0)$ on the section). `islands_compare.py`:

1. Finds the X point by Newton on the section map (`find_periodic`), seeded from the Phase 1 family table.
2. Takes the unstable eigenvector of its monodromy matrix $M$ (multiplier $\lambda>1$).
3. Launches 600 seeds per branch filling one fundamental domain $[10^{-6}, 10^{-6}\lambda]$ along the
   eigenvector, and iterates them through the section (`fastint`, enough returns to grow to O(0.1) plus 12
   more). The $n$-th iterates of consecutive seeds are neighbours on the manifold, so each iterate is a
   polyline.
4. Records where these polylines cross the line $y=0$ (segments longer than 0.05 are unresolved and
   skipped). HH is reversible under $(y,p_y)\to(y,-p_y)$, which maps the unstable manifold onto the stable
   one, so the mirrored crossings are added.
5. The island edges are the crossings nearest to the centre $p_c$ from below and above.

The centre on $y=0$ is $p_c = \sqrt{2E}/2$: a straight-line orbit at 30° to the $x$ axis passes the origin
with speed $\sqrt{2E}$, so $p_y = \sqrt{2E}\sin30°$.

---

## 2. Scripts

All scripts are run from the project root with the venv interpreter: `.venv/Scripts/python scripts/<name>.py`.
(The system `python` has a newer scipy whose `RectBivariateSpline.ev` returns shape-(1,) arrays for
scalars, which breaks `resonances.py`; the venv works.)

### 2.1 `toda_actions.py` — the Toda tori across each energy surface

**Question.** What do the Toda actions and frequencies look like across an energy surface; are there
separate orbit families (separatrices), and which Toda resonances exist?

**Method.** Every torus at energy $E$ crosses the line $p_y=0$ of the section $x=0$ (section curves are
symmetric under $p_y\to-p_y$), so a 1D scan visits every torus. 160 points between the energy boundaries;
for each, `torus_on_section` builds the torus and records $I, J, \Omega, \Omega^I, V$; one Toda orbit
($t=600$) is integrated and NAFF of $x+ip_x$ gives $\omega_x$, the rate of upward $x=0$ crossings.
`continue_bases` puts all tori in one basis continued from the $I_{max}$ end. Section rotation number
$\rho = \Omega_2/\omega_x$.

**Data flow.** Writes `results/toda_tori_E<E>.npz` (keys `y, I, J, Om, OmI, V, omx, family`) for
E = 0.05, 1/12, 0.105, 0.125, 0.145, 0.163. `--plot` redraws `figures/02_toda_tori/toda_actions.png` from these in
seconds; a full rebuild is ~1000 tori (~1 core-hour; the script uses `Pool(14)`).

**Results.**
* No separatrix: one family from loop to loop. (The section's closed ovals vs C-shaped curves are only
  section geometry.)
* $J_1 \approx E/\omega$ (0.049 → 0.155 over E = 0.05 → 0.163), nearly constant across the family; $J_2$
  runs from 0 to $J_1$.
* $\rho$ is nearly linear in $I$, zero at $I=0$, $|\rho|\le 0.055$ (E=0.05) … 0.13 (E=0.163) at the loops:
  Toda's own resonances are only $1/q$ with $q\gtrsim 8$.
* HH's loop has $\rho\approx0.20$ at $E=1/12$ vs Toda's 0.085: $\Delta$ shifts the slow frequency by O(100%)
  — hence $h_0$ must be included.

### 2.2 `toda_J_table.py` — table of $J(E_T, u)$

**Question/purpose.** A lookup table so other scripts (`compare_integrals.py`) can evaluate Toda actions
at any phase-space point via $(E_T, I)$ of that point. No figure.

**Method.** 26 Toda energies $E_T$ geometrically spaced in [0.02, 0.65]; 70 tori along $p_y=0$ each; $I_{max}$
by maximising $I$ on that line; basis continued as in `toda_actions.py`; $J_1, J_2$ interpolated onto a
uniform grid $u = I/I_{max} \in[-1,1]$ (201 points). Writes `results/toda_J_table.npz`
(`E_T, U, Imax, J1, J2`). Uses `Pool(12)`; 1820 tori.

### 2.3 `resonances.py` — resonances and pendulum parameters

**Question.** Where along each HH energy surface is $\mathbf k\cdot\bar\Omega=0$ with non-zero
$h_{\mathbf k}$, and what are $|h_{\mathbf K}|$, $G$ and the island width? (toda.pdf "After checks pass".)

**Method / parameters.**
* For each HH energy $E \in \{0.03, 0.05, 1/12, 0.105, 0.125, 0.145\}$, 6 Toda-energy rows
  $E_T \in E + [-0.1, 1.0]\times\max(0.004, 0.9E^2)$ (they bracket $E-h_0$, since $|h_0|\sim E^2$);
  in each row 41 tori at $u = I/I_{max}\in[-0.97, 0.97]$ (the loop orbits themselves are degenerate),
  continued from $u=+0.97$ (`row`). $h_{\mathbf k}$ from a 64×64 FFT, stored for $|k_1|\le3$,
  $|k_2|\le30$. Rows are cached in `results/resonance_rows.pkl` (rebuild: `--recompute`, 1476 tori,
  `Pool(12)`).
* `Grid` splines every quantity in $(E_T, u)$ (bicubic). Derivatives at fixed $E$ or $I$ are formed with
  the chain rule through $I_{max}(E_T)$ (`d_EI`); $\bar\Omega = \Omega + (\partial h_0/\partial E,
  \partial h_0/\partial I)\cdot\partial(E,I)/\partial J$; the Hessian
  $\partial\bar\Omega/\partial J$ the same way. Its symmetry is a built-in check (asymmetry 3e-10 … 1e-5).
* `analyse`: on the curve $\bar H=E$ (801 points in $u$), find sign changes of $\mathbf k\cdot\bar\Omega$
  for $0\le k_1\le3$; keep those with $|h_{\mathbf K}| > 10^{-9}$ (bilinear interpolation in the node
  table); compute $G$ and $\Delta p$.
* Writes `results/resonances_E<E>.npz`: the energy curve (`us, ET, I, Om, Ob, J`) and per resonance
  `res_k, res_u, res_I, res_ET, res_hK, res_G, res_dp, res_J`.

**Run.** `.venv/Scripts/python scripts/resonances.py` (from the cache, ~25 s, rewrites npz and figure);
`--plot` skips rewriting the npz files.

**Results** (from the npz files):

| E | K = (0,3): $\lvert h_K\rvert$ | G | $\Delta p$ | other resonances ($\lvert h_K\rvert$) |
|---|---|---|---|---|
| 0.03 | 4.68e-6 | 40.4 | 9.6e-4 | – |
| 0.05 | 2.01e-5 | 39.2 | 2.0e-3 | – |
| 0.0833 | 8.25e-5 | 36.9 | 4.2e-3 | (0,6) 1.0e-8 |
| 0.105 | 1.53e-4 | 35.5 | 5.9e-3 | (0,6) 3.4e-8; (1,−4)/(1,5) at u = ±0.95, 7.5e-9 |
| 0.125 | 2.41e-4 | 34.1 | 7.5e-3 | (1,−4)/(1,5) at u = ±0.83, 2.2e-7; (0,6) 8.0e-8 |
| 0.145 | 3.51e-4 | 32.8 | 9.2e-3 | (1,−4)/(1,5) at ±0.74, 9.6e-7; (0,6) 1.6e-7; (1,−7)/(1,8) at ±0.46, 1.5e-9 |

* (0,3) at $I=0$ dominates at every E by 2–4 orders of magnitude. (0,6) is its second harmonic at the same
  torus (it reshapes the same island; it is not a separate island).
* (1,−4) [ρ = 1/5 chain about the loop] exists **only because of the $h_0$ shift**: the bare-Toda
  $\mathbf k\cdot\Omega$ never reaches zero there. Mirror pairs $(k_1,k_2)\leftrightarrow(k_1,k_1-k_2)$ sit at
  $\pm u$ with identical values.
* The $h_0$ shift of $\Omega_2$ (median along the surface) grows 0.015 → 0.060 from E = 0.03 → 0.145.
* Secondary resonances inside islands (e.g. HH's 5-island chain at E = 0.125) are not first-order
  resonances of Toda tori.

### 2.4 `islands_compare.py` — HH separatrix vs pendulum (maximum width)

**Question.** Does the pendulum predict the width and location of the HH triple-orbit island?

**Method.** Measured edges: §1.11. Predicted edges: `predicted_edges` takes the (0,3) resonance from
`resonances_E*.npz`, builds the resonant Toda torus at $E_T$ to get $\Omega^I$, sets
$\Delta I = |\mathbf K\cdot\Omega^I|\,\Delta p$, and solves $I(0,0,p_y) = I_r\pm\Delta I$ on the HH line
$y=0$ at energy $E$, one root on each side of $p_c$. This assumes the line $y=0$ crosses the island where
it is widest (the "maximum width"). Predicted X point (zeroth order): the $I=I_r$ ($=0$) point of the Toda
section line $p_y=0$ at $E_T$, $y<0$.

**Data flow.** Reads `resonances_E*.npz`, `periodic_families_hh.txt`; writes
`results/islands_compare.txt` (`E p_centre p_in_meas p_out_meas p_in_pred p_out_pred yX_HH yX_pred |h_K| G dp`)
and `results/islands_compare_manifolds.npz` (manifold points, for redrawing). Single core, ~2 min;
`--plot` redraws in seconds.

**Results.** Measured widths 0.081, 0.109, 0.152, 0.173, 0.160, 0.102 (E = 0.03 … 0.145); maximum-width
prediction 0.097, 0.130, 0.178, 0.207, 0.235, 0.262: a constant ~18% overestimate up to E = 0.105, then
the HH island shrinks while the prediction keeps growing. X point: HH −0.041 … −0.217, Toda −0.038 …
−0.159 (7% → 27% off). Unstable multiplier λ = 1.15 (E=0.03) → 5.17 (E=0.145).

### 2.5 `islands_phase.py` — full pendulum including the resonance phase

**Question.** Is the ~18% overestimate because the line $y=0$ does not sit at fixed resonant angle?
Does the phase of $h_K$ put the stable point on the line orbit?

**Method.** For 70 HH points $(0,0,p_x,p_y)$ along $y=0$ ($p_y \in [0.25p_c, \min(1.9p_c, 0.97p_{max})]$)
build the Toda torus *through the point itself*. Its angles are zero there, so the resonant term at that
point is $2\,\mathrm{Re}\,h_K$ of that torus, and

$$H_{pend} = \tfrac12 G p^2 + 2\,\mathrm{Re}\,h_K,\qquad p = (I - I_r)/|\mathbf K\cdot\Omega^I|,$$

with $G$, $I_r$, $|h_K|$ from `resonances_E*.npz` and $\mathbf K\cdot\Omega^I$ from the torus nearest $p_c$.
Inside the island iff $H_{pend} < 2|h_K|$ (separatrix level, $G>0$). Edges = first and last grid point
inside. Check of the phase: $\mathrm{Re}\,h_K/|h_K|$ at the centre should be −1.

**Data flow.** Writes `results/islands_phase_line.npz` (per-point torus data: `E, py, ok, h, OmI`),
`results/islands_phase.txt` (`E HH_in HH_out maxwidth_in maxwidth_out phase_in phase_out Re(h)/|h|_at_centre`),
`figures/03_first_order_toda/islands_phase.png`. 420 tori: ~25 min on one core, or `Pool(12)` by default; `--serial`
avoids the pool; `--plot` redraws from the line file in seconds.

**Results.**

| E | HH width | pendulum, max width | pendulum with phase | $\mathrm{Re}\,h_K/\lvert h_K\rvert$ at centre |
|---|---|---|---|---|
| 0.03 | 0.081 | 0.097 | 0.079 (−3%) | −0.9996 |
| 0.05 | 0.109 | 0.130 | 0.102 (−7%) | −0.9997 |
| 0.083 | 0.152 | 0.178 | 0.142 (−7%) | −0.9997 |
| 0.105 | 0.173 | 0.207 | 0.159 (−8%) | −0.9997 |
| 0.125 | 0.160 | 0.235 | 0.173 (+8%) | −0.9997 |
| 0.145 | 0.102 | 0.262 | 0.193 (fails) | −0.9998 |

The phase puts the stable points exactly on the three line orbits (HH's stable triple family) and the X
points between them. Using the phase removes the 18% bias; width agrees to 3–8% up to E = 0.125.

### 2.6 `phase3_summary.py` — summary figure

Reads `islands_phase.txt`, `islands_compare.txt`, `resonances_E*.npz`, `periodic_families_hh.txt`;
computes the loop rotation numbers (§1.10; Toda value extrapolated to $u=1$ by a quadratic fit to
$u>0.9$), writes `results/loop_rotation.txt` and `figures/03_first_order_toda/phase3_summary.png`. Seconds.

Loop rotation number ρ:

| E | HH | Toda | Toda + $h_0$ |
|---|---|---|---|
| 0.03 | 0.069 | 0.036 | 0.067 (−4%) |
| 0.05 | 0.116 | 0.056 | 0.108 |
| 0.083 | 0.198 | 0.085 | 0.172 |
| 0.105 | 0.258 | 0.101 | 0.211 |
| 0.125 | 0.325 | 0.115 | 0.244 (−25%) |
| 0.145 | 0.432 | 0.127 | 0.276 |

Bare Toda misses by a factor 2–3; first order gets 4% at E = 0.03, 25% at 0.125; the residual grows like
a second-order error.

---

## 3. How to read the figures

### `figures/02_toda_tori/toda_actions.png`
All six energies overlaid; line colour = energy (colourbar). Horizontal axis in (a)–(c):
$u = I/I_{max}$, the position across the torus family ($-1$ ccw loop, $+1$ cw loop), so energies share
an axis.
* **(a)** Solid: fast action $J_1$ (flat, ≈ E). Dashed: slow action $J_2$, from 0 at $u=-1$ to $J_1$ at
  $u=+1$. Smooth curves through $u=0$ = one family, no separatrix.
* **(b)** Fast frequency $\Omega_1$: ≈1 at $u=+1$, rising with E; asymmetric because the basis is continued
  from $u=+1$ (§1.6).
* **(c)** Section rotation number $\rho=\Omega_2/\omega_x$; dotted lines ±1/q. Straight lines through 0:
  the $I=0$ torus is fully resonant; the maximum $|\rho|$ (0.055–0.13) says Toda has only weak high-order
  resonances of its own.
* **(d)** Where the tori were launched: $u$ of each torus vs $y$ on the scan line $p_y=0$. Each $u$ is hit
  twice (both sides of each loop centre) except near the ends; extremes $u=\pm1$ are the loop orbits.

### `figures/03_first_order_toda/resonances_kOmega__{pendulum,zeros}.png`
* **(a)–(f)**, one per HH energy: $\mathbf k\cdot\bar\Omega$ (solid) and bare $\mathbf k\cdot\Omega$ (dashed)
  along the HH energy surface vs $u$. Line colour = $\mathbf k$ (legend). Black = $\mathbf k=(0,1)$, the slow
  frequency itself. A zero crossing is a candidate resonance; markers show the ones with
  $|h_K|>10^{-9}$ (others vanish by symmetry): circle (0,3) and small square (0,6) at $u=0$, red
  triangles (1,−4) and its mirror (1,5), orange (1,−7)/(1,8) at E = 0.145. Compare solid and dashed: the
  $h_0$ shift steepens $\bar\Omega_2$ and pulls zeros inward; dashed (1,−4) never crosses zero.
* **(g)** $|h_K|$ vs E per resonance (log). **(h)** $G$ vs E. **(i)** pendulum half-width
  $\Delta p = 2\sqrt{2|h_K|/|G|}$ in the resonant action (log). Same markers.

### `figures/03_first_order_toda/islands_compare.png`
* Six section panels $(y, p_y)$ on $x=0$, one per E. Dark dots: unstable manifold of the HH X point; light
  blue: its mirror, the stable manifold; grey curve: energy boundary. Blue filled circle: HH X point;
  red plus: its zeroth-order Toda prediction. Green star: island centre (stable triple orbit). Blue open
  circles: measured island edges on $y=0$; red crosses: predicted edges (maximum width). Panel title gives
  both widths. At E ≥ 0.105 the manifolds wind through a chaotic tangle; the edges used are still the
  nearest crossings to the centre.
* Right top: width vs E, HH (black) vs prediction (red dashed). Dotted line: stable triple orbit turns
  unstable (E ≈ 0.135, Phase 1).

### `figures/03_first_order_toda/islands_phase.png`
* Six panels, one per E: black curve = $H_{pend}/2|h_K|$ along $y=0$ vs $p_y$. Dashed red line at 1 = separatrix
  level; red-filled region below it = predicted island interior; blue band = HH island (from
  `islands_compare`); orange crosses on the line = maximum-width prediction; green dotted line = centre
  $p_c$. The minimum of the black curve lies near $p_c$ and approaches −1 there (the resonant term is
  $-2|h_K|$ at the centre, the phase check; the plotted minimum is a little above −1 because $p\neq0$
  exactly at the nearest grid point). The rise at the
  far right is where the line approaches the energy boundary.
* The island width vs E (HH, maximum-width pendulum, phase pendulum) is no longer a panel of this figure; it is
  panel (a) of `phase3_summary.png`. The values of $\mathrm{Re}\,h_K/|h_K|$ at the centre are listed in
  [docs/figures/03_first_order_toda.md](../figures/03_first_order_toda.md).
* The figure is redrawn in seconds from the cached `results/islands_phase_line.npz` with `--plot`.

### `figures/03_first_order_toda/phase3_summary.png`
* **(a)** triple-orbit island width on $y=0$ vs E: HH (black), maximum-width pendulum (orange),
  pendulum with phase (red). Agreement to 3–8% to E = 0.125; failure after the stable triple orbit turns
  unstable (dotted line).
* **(b)** rotation number about the loop orbit: HH (black, from the residue), bare Toda (blue dashed),
  Toda + $\partial h_0/\partial J$ (red). The $h_0$ shift accounts for most of the gap.
* **(c)** $y$ of the X point on $p_y=0$: HH unstable triple orbit (black) vs Toda $I=0$ point (red,
  zeroth order): 7% → 27% off.

---

## 4. Caveats

* **First order only.** $G$ is ~45% from the $h_0$ correction (bare twist 22 → 40 at E = 0.03), so it is
  not converged; widths $\propto\sqrt{|h|/G}$ come out right but libration frequencies
  $\propto\sqrt{G|h|}$ (hence residues of the stable orbits) do not. The loop rotation-number error grows
  like a second-order term.
* **The X-point position is zeroth order** (Toda's $I=0$ point), not a first-order prediction.
* **Width only along one line** ($y=0$), not island area; the line is not at fixed resonant angle, which
  is why the phase matters.
* **Grid quantisation in `islands_phase`.** "With phase" edges are the first/last of 70 grid points
  inside, so they carry a ±1 step error (~0.003 in $p_y$ at E = 0.03, ~0.006 at 0.145), i.e. a few % of
  the width — the same size as the quoted 3–8% agreement.
* **E = 0.145.** The stable triple orbit is unstable above E ≈ 0.135; the "measured" edges are the nearest
  manifold crossings in a chaotic tangle, not a clean island boundary. The pendulum cannot describe this.
* **Ends of the family.** Tori are built only for $|u|\le0.97$; loop-orbit values (§1.10) are a quadratic
  extrapolation.
* **Mapping HH points to Toda tori** uses Hénon's $I$ evaluated at the HH point (and, in
  `islands_phase`, the Toda torus through the point, i.e. at Toda energy $H_T(z) \ne E$). This is
  consistent to first order but is one of the approximations.
* **Weak loop chains** (1,−4), (1,−7) have $|h_K|\sim10^{-9}$–$10^{-6}$; comparison with HH is in
  `loop_chains.py` (not covered here): misplaced because the first-order loop rotation number is too low.
