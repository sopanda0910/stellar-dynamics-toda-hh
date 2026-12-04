# Head to head: Toda vs oscillator perturbation theory

> **Figures (updated 2026-12-04).** The figures were moved into `figures/<folder>/`, relabelled, and some were split into several files (`<name>__<part>.png`). The current panel-by-panel reading guide is [docs/figures/04_toda_vs_oscillator.md](../figures/04_toda_vs_oscillator.md). Where this document refers to panel letters of a figure that has since been split, the figure guide is authoritative.

This section covers five scripts, `scripts/toda_first_order.py`, `scripts/toda_section_nodes.py`, `scripts/compare_integrals.py`, `scripts/stability_compare.py` and `scripts/loop_chains.py`, and the five figures they make. It is the part of the project that answers its main question:

> HH can be written as an integrable system plus a perturbation in two ways. Is perturbation theory about the **Toda lattice** (HH = Toda + Δ) a better description of Hénon–Heiles than the standard **Birkhoff–Gustavson** expansion about the **harmonic oscillator** (HH = H₂ + cubic)? If so, by how much, and where?

The section runs three tests. Each is a different way for a theory to be "right":

1. **Approximate integrals.** Does the theory's second integral stay constant along true HH orbits? (`compare_integrals.py`)
2. **Periodic orbits, stability and the main island.** Does the theory get the residues of HH's period-1 orbits right, along with the width and X point of the triple-orbit island and the orbit periods? (`stability_compare.py`)
3. **Weak island chains around the loop orbit.** Does the theory predict where HH's thin high-order chains sit? (`loop_chains.py`)

Conventions are those of `PLAN.md`: $\Phi_{HH}=\tfrac12(x^2+y^2)+x^2y-\tfrac13y^3$, $\Phi_T=[e^{2y+2\sqrt3x}+e^{2y-2\sqrt3x}+e^{-4y}]/24-\tfrac18$, $\Delta=\Phi_{HH}-\Phi_T=O(r^4)$. The surface of section is $x=0,\ p_x>0$, plotted in $(y,p_y)$.

---

## 1. The two theories

### 1.1 Oscillator theory: Birkhoff–Gustavson normal form (`todahh/gustavson.py`)

Write $H = H_2 + H_3$ with $H_2=\tfrac12(p_x^2+p_y^2+x^2+y^2)$ and $H_3 = x^2y-y^3/3$. Use complex coordinates $z_j=(q_j-ip_j)/\sqrt2$, $w_j=(q_j+ip_j)/\sqrt2$, in which $H_2=z_1w_1+z_2w_2$. Both frequencies equal 1, so the unperturbed problem is the **1:1-resonant** oscillator. A monomial $z^a w^b$ satisfies $\{H_2, z^aw^b\}=i(|b|-|a|)z^aw^b$. Monomials with $|a|\ne|b|$ oscillate and can be removed. Those with $|a|=|b|$ are resonant and must stay. That set includes every 1:1-resonant term, such as $z_1^2w_2^2$.

**Lie-series normalisation.** At each degree $n=3,\dots,N$ the code picks a generator $W_n$ with $\{H_2,W_n\} = -(\text{non-resonant part of }H_n)$ and replaces $H\to \exp(L_{W_n})H$, where $L_Wf=\{f,W\}$. This is `normal_form(H, N)`. The result $K_N$ (the **normal form**) contains only resonant terms up to degree $N$. So $\{K_N,H_2\}=0$: $K_N$ is integrable with second integral $H_2$ *in the new coordinates*. Pulling $H_2$ back to the original coordinates gives **Gustavson's integral** (`gustavson_integral(N)`):
$$G_N=\exp(-L_{W_3})\cdots\exp(-L_{W_N})\,H_2,\quad\text{truncated at total degree }N.$$

- **Order N** = the highest polynomial degree kept. HH has no resonant terms of odd degree (since $|a|=|b|$ forces an even degree), so only even $N$ are meaningful: N = 4, 6, 8, 10.
- **Normal-form coordinates** $\zeta=\exp(-L_{W_3})\cdots\exp(-L_{W_N})z$ are the coordinates in which $K_N$ is the Hamiltonian (`NormalForm.coord` / `to_normal` in `stability_compare.py`). $G_N(z)=H_2(\zeta(z))$.
- **Periodic orbits of the normal form.** $K_N$ is integrable, so its periodic orbits are those of an integrable 1:1-resonant system. Its loop and triple orbits are what the oscillator theory "predicts" for HH. `stability_compare.py` finds them by integrating Hamilton's equations of $K_N$ in normal-form coordinates and running Newton on the section return map. Residues do not change under a canonical change of coordinates (Tr M of a periodic orbit's monodromy is invariant), so they can be compared directly with HH's.
- The series is **asymptotic**, not convergent. Raising N helps up to some optimal order that falls as E grows, then makes things worse.

### 1.2 Toda theory, first order (`scripts/toda_first_order.py`)

Toda is integrable, with exact action–angle variables $(J,\theta)$. Phase 2 builds these from the period lattice of the commuting flows of $H_T$ and Hénon's integral $I$ (`todahh/toda_torus.py`). In those variables, $H_{HH}=H_T(J)+\Delta(J,\theta)$ with $\Delta=\sum_k h_k(J)e^{ik\cdot\theta}$. The $h_k$ come from an FFT of Δ over a 32×32 angle grid on the torus (`TodaTorus.fourier`).

**First-order Lie transform.** The transform removes the non-resonant part of Δ to first order. Its generator is $S=\sum_{k\ne0} i\,h_k e^{ik\cdot\theta}/(k\cdot\Omega)$, and the new actions conserved to $O(\Delta^2)$ are
$$J' = J + \sum_{k\neq 0}\frac{k\,h_k}{k\cdot\Omega}\,e^{ik\cdot\theta}.$$
`first_order(z)` builds the Toda torus **through the phase-space point z itself**. That torus is the one with $z$'s Toda energy $H_T(z)=H_{HH}(z)-\Delta(z)$ and Hénon integral $I(z)$, with angles chosen so that $\theta(z)=0$. Then $e^{ik\cdot\theta}=1$ and the sum is just $\sum k h_k/(k\cdot\Omega)$, which makes $J'(z)$ a plain function on phase space. The Nyquist row and column of the FFT are dropped because they have no conjugate partner.

**Why the (0,3) resonance drops out of $J_1'$.** The basis is the canonical "fast/slow" one: $\Omega_1\approx1$, and $\Omega_2$ is the smallest frequency. In this basis the triple-orbit resonance is $K=(0,3)$, and its divisor $K\cdot\Omega=3\Omega_2$ vanishes on the resonant torus $I=0$. Its contribution to $J'$ is weighted by $k_1=0$, so it does not enter $J_1'$. It enters only $J_2'$, which diverges there, as it should. So $J_1'$ is exactly the action conserved by the first-order **(0,3)-resonant normal form** $\bar H = H_T(J)+h_0(J)+2|h_{03}|\cos(3\theta_2+\varphi)$, which depends only on $\theta_2$. Likewise $J_1$ (zeroth order) is the conserved action when Δ is dropped. This is the integral to compare with $G_N$. `first_order` also returns `mind` = $\min|k\cdot\Omega|$ over $k_1\neq0$, a small-divisor diagnostic.

**Why first order in Δ is comparable to Gustavson N = 4–6.** The Taylor series of Toda reproduces HH's quadratic and cubic terms exactly, so $\Delta=O(r^4)$. Zeroth-order Toda already contains the whole cubic problem, and more: all orders of Toda's own expansion. First order then treats the quartic and higher remainder Δ, which is the material Gustavson starts to normalise at degree 4. Toda's slow frequency is small ($\Omega_2=O(E)$, because of the 1:1 degeneracy), so slow-angle divisors cost about two powers of r. The residual error of the first-order theory then lands at about the level Gustavson removes at N≈6. This is a formal counting argument (PLAN.md), not a theorem. Part 2 bears it out empirically: $J_1'$ scores like $G_6$.

### 1.3 Pendulum predictions (Phase 3 data, `results/resonances_E*.npz`)

Near a resonance $K\cdot\bar\Omega=0$, with $\bar\Omega=\Omega+\partial h_0/\partial J$ the first-order frequencies, the averaged Hamiltonian is a pendulum:
$$H = \tfrac12 G\,p^2 + 2|h_K|\cos(K\cdot\theta+\arg h_K),\qquad G=K\cdot\frac{\partial\bar\Omega}{\partial J}\cdot K.$$
- Island half-width in action: $\delta p = 2\sqrt{2|h_K|/|G|}$ (`res_dp`).
- Small-oscillation (libration) frequency about the stable point: $\nu=\sqrt{2G|h_K|}$.
- The section map advances time by one fast period $2\pi/\bar\Omega_1$. Over that time the libration angle turns by $2\pi\nu/\bar\Omega_1$, so the rotation number is $\rho=\nu/\bar\Omega_1$. For a 2×2 symplectic map, $\mathrm{Tr}M=2\cos2\pi\rho$, so the Greene residue $R=(2-\mathrm{Tr}M)/4$ is
  - stable point (island centre, stable triple orbit): $R=\sin^2(\pi\rho)$;
  - unstable point (X point, unstable triple orbit): growth rate ν, so $\mathrm{Tr}M=2\cosh(2\pi\nu/\bar\Omega_1)$ and $R=-\sinh^2(\pi\nu/\bar\Omega_1)$.
- Residue key: $R<0$ unstable (hyperbolic), $0<R<1$ stable (elliptic), $R>1$ unstable (inverse hyperbolic, i.e. a period-doubling has happened).
- Loop orbit: $R=\sin^2(\pi\rho_{loop})$ with $\rho_{loop}$ from the Toda + $\partial h_0/\partial J$ frequencies (`results/loop_rotation.txt`, Phase 3).

---

## 2. Test 1: approximate integrals

### Question
Each theory supplies a function $F(z)$ that it claims is conserved: $G_N$, $J_1$, $J_1'$, and Hénon's $I$ for reference. On a regular HH orbit the true second integral is exactly constant, so the better theory is the one whose $F$ wobbles least along real orbits.

### The score, and why it is normalised that way
For each HH orbit (one per launch point on the section grid), $F$ is evaluated at every section crossing:
$$\text{spread}=\frac{\mathrm{std}_\text{orbit}(F)}{\text{range over regular orbits of }\langle F\rangle_\text{orbit}}\quad(0.5\text{–}99.5\%\text{ range}).$$
The numerator is how much $F$ fails to be conserved. The denominator is how much $F$ differs **between tori**, which is its resolving power. A spread of 0.01 means the wobble along one orbit is 1% of the spacing over the whole family of tori.

Why not divide by the range of *all* values of $F$ on the section? Because a badly conserved $F$ inflates that range with its own wobble, which shrinks its score and rewards it. The range of per-orbit means does not have this defect.

An orbit counts as **captured** at tolerance tol if spread < tol (0.03, 0.01, 0.003). Only HH's **regular** orbits are scored, as classified by SALI from the cached chaos maps (`results/chaosmap_hh_E*_T3000.npz`, chaotic if SALI < 1e-8). No integral can capture a chaotic orbit.

### Method and parameters
- Energies E = 1/12, 0.105, 0.125, 0.145, 0.163, chosen to span 98% → 5% regular phase space.
- 70×70 launch grid over the allowed section region. Integrated for T = 600 (≈ 95 fast periods, ~70 crossings) with the Yoshida-4 integrator `todahh/fastint.py`, dt = 0.02. Orbits with fewer than 20 crossings are ignored.
- $G_N$ is evaluated exactly as a polynomial (`PolyEval`).
- $J_1$ and $J_1'$ are too expensive to evaluate at every crossing: each needs a full Toda torus, about 1 s. They are tabulated **once** on a node grid over each section (`toda_section_nodes.py`) and then interpolated with a C¹ Clough–Tocher interpolant in $(y,p_y)$:
  - nodes: 55 columns in y across the allowed range × 39 rows in $p_y\in[-p_{max}(y),p_{max}(y)]$, so the nodes reach the zero-velocity curve (2107–2145 nodes per E; about 2067 give finite $J_1$ and about 2000 finite $J_1'$; the failures are tori where the lattice search fails, near the boundary or near resonances);
  - plus 150 random off-node test points to measure interpolation error. Median error / range is 2–3e-6 for $J_1$ and 0.6–1.3e-5 for $J_1'$, with 90th percentiles 1e-4 and 4e-4–1e-3. This is far below the spreads being compared (≥ 1e-2 median).
  - Typical size of the first-order correction: median $|\Delta J_1/J_1|$ = 4% (E = 1/12) to 8% (E = 0.163).

### Code walkthrough
| file | role |
|---|---|
| `scripts/toda_first_order.py` | `first_order(z)`: Toda torus through z → $J,\ \Omega,\ h_k$ → $J'$ (dict with J, dJ, Om, OmI, I, ET, h0, mind). |
| `scripts/toda_section_nodes.py` | Node + test grid at each E. Calls `first_order` in a multiprocessing pool. Writes `results/toda_nodes_E*.npz` (`v`, `tv` columns: J1 J2 dJ1 dJ2 Om1 Om2 I E_T h0 min\|k·Ω\|). **~54 min; cached, do not rerun.** |
| `scripts/compare_integrals.py` | `TodaNodes` (interpolant + error estimate), `methods(E)`, `crossings(E)` (integrate the grid), `regular_lookup` (SALI mask), `spreads`, `compute()` → `results/compare_integrals.txt` + `results/compare_integrals_data.npz` (per-orbit spreads, masks, section points). `plot()` makes the three figures from the saved files. |

Run: `python scripts/compare_integrals.py` (compute + plot, ~6.5 min on one core) or `python scripts/compare_integrals.py --plot` (~30 s; it rebuilds $G_8$ and the interpolants to draw the level curves).

### Figures: how to read them

**`figures/04_toda_vs_oscillator/compare_integrals_fraction.png`**
- (a) Median spread over regular orbits vs energy, log scale. **Lower = better conserved.** The x tick labels give the regular fraction of the section at each E. This panel holds the headline numbers.
- (b–d) Fraction of regular HH orbits captured at tolerance 0.03, 0.01 and 0.003. Higher = better.
- Line key: oscillator normal form N = 4, 6, 8, 10 are dashed blue (darker = higher N); Toda zeroth order $J_1$ is light red; Toda first order $J_1'$ is thick dark red; Hénon's raw $I$ is grey dotted.

**`figures/04_toda_vs_oscillator/compare_integrals_maps__{E0.083,E0.105,E0.125,E0.145,E0.163}.png`** shows where on the section each integral works, one file per HH energy. The top row is the oscillator normal form (N = 4, 6, 8, 10). The bottom row is the Toda-based integrals: plain Toda J₁, Hénon's I, first-order J₁′ about plain Toda, and first-order J₁′ about the structural member. The last of these was missing from the earlier combined figure because of a plotting bug, and is now shown. Each pixel is one HH orbit launched there, coloured by log₁₀ spread (colour bar: yellow = conserved to 1e-4, purple = wobbles as much as the spread between tori). The red line is the boundary of HH's chaotic region; inside it the colour means nothing. White is outside the energy surface. Things to look for:
- the triple-orbit islands at $(y,p_y)\approx(0,\pm0.2)$, which are bright for every theory and brightest for $J_1$ at E ≥ 0.105;
- the region around the loop orbit (right-hand oval), where $J_1$ is purple (it barely varies between those tori) and $J_1'$ is markedly better;
- the crescent at the left edge (orbits near the other loop), where all oscillator orders do well.

**`figures/04_toda_vs_oscillator/compare_integrals_sections.png`** compares each integral's level curves with the true section at E = 1/12 and 0.125. A theory's level curves are its predicted invariant curves. Black: HH section points (every 37th orbit of the launch grid). Blue: 30 equally spaced level values of $G_8$. Red: the same for $J_1'$. Only the shapes matter here; the level values themselves carry no meaning, so there is no colour bar. Both theories reproduce the loop ovals and the triple islands at E = 1/12. At 0.125, $J_1'$ places the separatrix structure differently from HH near the right-hand oval. The jagged red contours at the right edge come from interpolating near the zero-velocity curve.

### Results (`results/compare_integrals.txt`)
Median spread on regular orbits:

| integral | E=1/12 | 0.105 | 0.125 | 0.145 | 0.163 |
|---|---|---|---|---|---|
| oscillator N=4 | 0.20 | 0.22 | 0.21 | 0.23 | 0.14 |
| oscillator N=6 | 0.042 | 0.060 | 0.070 | 0.083 | 0.056 |
| oscillator N=8 | 0.018 | 0.031 | 0.034 | 0.036 | 0.017 |
| oscillator N=10 | 0.009 | 0.026 | 0.034 | 0.055 | 0.023 |
| Toda $J_1$ (0th) | 0.35 | 0.26 | 0.19 | 0.12 | 0.40 |
| Toda $J_1'$ (1st) | 0.057 | 0.069 | 0.067 | 0.064 | 0.18 |
| Hénon's $I$ (raw) | 0.044 | 0.056 | 0.052 | 0.046 | 0.046 |
| structural member $J_1'$ (1st; [better_reference](better_reference.md) §7) | 0.014 | 0.025 | 0.029 | 0.044 | 0.053 |

Fraction captured at spread < 0.03, E = 1/12: N=10 1.00, N=8 0.74, Hénon I 0.30, N=6 0.28, $J_1'$ 0.19, $J_1$ 0.14, N=4 0.04.

- **First-order Toda ≈ oscillator N = 6.** It is 2–4× worse than N = 8–10 and 3× better than N = 4.
- The asymptotic nature of the oscillator series shows up: N = 10 beats N = 8 at E = 1/12 but not at E ≥ 0.125 (0.055 vs 0.036 at 0.145).
- Inside the triple-orbit islands, zeroth-order $J_1$ is the best-conserved integral at E = 0.105 and 0.125: its lowest spreads are ~1e-4 (1st percentile 0.0014 and 0.0007, vs ≥ 0.0011 for every other integral). $J_1$ *is* the action of the (0,3)-resonant normal form, while the oscillator theory has to build that resonance from scratch. At E = 1/12, N = 10 does even better at the island centres (minimum 1.4e-5 vs 7.5e-5).
- Hénon's raw $I$, also a zeroth-order Toda integral, beats $J_1$. $J_1$ depends on the Toda energy $E-\Delta(z)$, which oscillates along an HH orbit, while $I$ does not.
- $J_1$ varies little between tori (it is the fast action ≈ E/Ω₁), so it discriminates tori weakly. That is why it looks purple almost everywhere outside the islands.
- At E = 0.163 (5% regular) $J_1'$ degrades to 0.18. Few regular orbits remain there and the small denominators grow.

---

## 3. Test 2: periodic orbits, stability, the triple-orbit island

### Question
Integrals measure average quality. Stability is a sharper test because it depends on the **twist**, the derivative of frequency with action. Does each theory give the right residues of HH's three period-1 families (loop, stable triple, unstable triple), the right size and X point of the (0,3) triple-orbit island, and the right period?

### Method
- **HH (measured):** Newton-continued periodic families from Phase 1 (`results/periodic_families_hh.txt`: family 0 loop, 1 unstable triple, 2 stable triple; E, y, p_y, T, R). The island width is measured along $y=0$ from the separatrix of the unstable triple orbit, and the X point is its crossing of $p_y=0$ (`results/islands_compare.txt`).
- **Oscillator, order N (class `NormalForm`):**
  1. Map the HH periodic orbit's point into normal-form coordinates with the same Lie series (`to_normal`), flow with $K_N$ to the section (`seed_from_hh`).
  2. Run Newton on the $K_N$ section return map (`fixed_point`; the 2×2 Jacobian by central differences, h = 1e-6, DOP853 at rtol 1e-11). The accepted orbit must have the right stability type (R < 0 for the unstable triple, R > 0 otherwise). If Newton fails, scan the symmetry line ($p_y=0$ or $y=0$) for near-fixed points (`find_orbit`).
  3. Island and X point: `g_island` finds the saddle of $G_N$ on $p_y=0$ near HH's X point and the level set $G_N=G_N(X)$ crossing $y=0$ on either side of the island centre. This uses $G_N$ on the true HH section, in the original coordinates.
  - Energies 0.02–0.1625 in steps of 0.0075, N = 4, 6, 8, 10.
- **Toda first order (`toda_predictions`):** the (0,3) resonance from `resonances_E*.npz` ($|h_K|$, $G$, $\bar\Omega_1$ at the resonant torus), with ν, ρ and R as in §1.3; period of the stable triple = $2\pi/\bar\Omega_1$. Island width: the Phase 3 pendulum separatrix evaluated with the phase of $h_{(0,3)}$ along $y=0$ (`results/islands_phase.txt`). X point: zeroth order, the point of Toda's resonant torus I = 0 on $p_y=0$.

Run: `python scripts/stability_compare.py [nproc]` (computes all N × E in a multiprocessing pool; not re-timed here) or `python scripts/stability_compare.py --plot` (seconds, from `results/stability_compare.txt` + `stability_toda_pendulum.txt`).

### Figure: `figures/04_toda_vs_oscillator/stability_compare.png`
Black = HH measured, blue = oscillator normal form (darker and longer dashes = higher N), red triangles = Toda first order. Grey bands in the residue panels mark instability (R < 0 or R > 1).
- (a) Loop-orbit residue. Toda here = $\sin^2(\pi\rho)$ from first-order frequencies. N = 4/6 overlap, as do N = 8/10.
- (b) Stable-triple residue. HH rises through R = 1 at E ≈ 0.135 (period-doubling), comes back below 1 at ≈ 0.151, and drops below 0 near 0.163. Oscillator N = 4 has R ≡ 0: its triple orbits are not isolated, so only sporadic Newton solutions exist.
- (c) Unstable-triple residue on a symlog axis (linear for |R| < 0.01, log beyond). More negative = more unstable.
- (d) Island width along y = 0 (Δp_y). The HH value at 0.145 is the remnant after the island breaks up.
- (e) y of the X point on $p_y=0$.
- (f) Period of the stable triple orbit.

### Results (`results/stability_compare.txt`, `results/stability_toda_pendulum.txt`)
| quantity | oscillator N = 8–10 | Toda 1st order |
|---|---|---|
| loop residue | tracks HH to E ≈ 0.11, then low (0.94 vs 1.18 at 0.1625) | low; ρ 25% off by E = 0.125 (0.244 vs 0.325) |
| stable-triple residue | tracks HH, slightly low; N = 10 reaches R ≈ 1 at E ≈ 0.155 (HH: 0.135) | low: HH ρ / Toda ρ = 1.17 (E = 0.03), 1.64 (1/12), 1.97 (0.105), 2.5 (0.125) |
| unstable-triple residue | almost exact | \|R\| too small (−0.20 vs −0.51 at 0.125) |
| X point | N = 8: 0% at 1/12, −5% at 0.125; N = 10: +8% (1/12) to +15% (0.125) | −7% (0.03) to −27% (0.145) |
| island width | N = 10 within 2% to E = 0.105 (+10% at 0.125); N = 8 5% (0.03) to 27% (0.105) low | −3 to −8% to E = 0.105, +8% at 0.125, fails at 0.145 |
| stable-triple period | close | short by 0.4% (0.03), 4% (1/12), 11% (0.125), 17% (0.145) |

- N = 4: no triple-orbit structure (the triple orbits are degenerate, R ≡ 0). N = 6: $G_6$ turns the stable triple orbit into a saddle with two satellite islands (PLAN.md), and the island edge finder returns values only up to E = 0.095. Those values sit far below HH (panel d).
- **Why Toda fails on stability while getting the width right.** The width goes as $\sqrt{|h|/G}$ and the libration frequency as $\sqrt{G|h|}$. The twist $G=K\cdot\partial\bar\Omega/\partial J\cdot K$ is ~45% made of the $h_0$ correction: bare Toda gives 22, Toda + $h_0$ gives 40 at E = 0.03. A first-order correction that large means G is not converged at first order. The errors in $|h|$ and G partly cancel in the width but compound in ν. A second-order Toda theory is the fair next step.
- **Asymptotic series:** N = 10 is worse than N = 8 for the X point and for stability above E ≈ 0.12.

---

## 4. Test 3: weak island chains around the loop orbit

### Question and physics
Around HH's stable loop orbit, invariant curves wind with **rotation number** ρ: the mean angle turned about the loop fixed point per section crossing, divided by 2π. ρ runs from about 0 near the X point (the triple-orbit separatrix) up to the loop orbit's own value. Wherever ρ passes a rational p/q, Poincaré–Birkhoff predicts an **island chain** of q islands. On a line through the chain's islands, ρ sits exactly at p/q over a finite interval (a **plateau**). If the line passes through the chain's X points instead, ρ **jumps** across p/q. The size of that jump (the **ρ-gap**) measures the chain's width in rotation-number units, independent of where the chain sits.

In the Toda (fast, slow) basis the loop rotation number is $\rho=\Omega_2/(\Omega_1+\Omega_2)$. A Toda resonance $K=(1,k_2)$ ($\Omega_1+k_2\Omega_2=0$) therefore sits at $\rho=1/(1-k_2)$: (1,−4) ↔ 1/5 and (1,−7) ↔ 1/8. These resonances exist only because of the $h_0$ frequency shift; bare Toda ρ never reaches 1/5 at these energies.

**The oscillator normal form predicts no chains at all.** $K_N$ keeps only 1:1-resonant terms and is integrable, so its section is foliated by smooth invariant curves. The loop region has no secondary resonances, and the predicted width of every chain is 0. Toda first order at least produces the chains whose $h_K$ is allowed by the three-fold symmetry.

### Method
- **HH:** 900 orbits launched on $p_y=0$ from just outside the X point to just inside the loop centre, integrated for T = 15000 (`rotation_numbers`). ρ is the unwrapped angle about the loop fixed point, divided by 2π × crossings. Escaped or short orbits are dropped. Plateaus are runs of ≥ 2 consecutive orbits with $|\rho-1/q|<2.5\times10^{-4}$ for q = 3…8.
- **Toda:** each point on the line → $I(z)$ → torus on the Phase 3 energy curve → ρ from bare Toda Ω and from $\bar\Omega$. The chain centre is the exact resonance $I_r$. The edges are $J_1=J_{1r}\pm\delta p$, mapped to I and then to y.
- **ρ-gap:** for HH, the jump of ρ across 1/q nearest the loop centre. For Toda, (full pendulum width in y) × $d\rho_{\bar\Omega}/dy$ at the chain.

Run: `python scripts/loop_chains.py` (integrates; T = 15000 × 900 orbits × 3 energies, roughly several minutes; not re-timed here) or `python scripts/loop_chains.py --plot` (seconds, from `results/loop_chains_E*.npz`; rewrites `results/loop_chains.txt` with identical numbers).

### Figure: `figures/04_toda_vs_oscillator/loop_chains.png`
One panel per E. The x axis is y along $p_y=0$ (left: X point; right: loop orbit). The y axis is ρ.
- Black dots: HH, one orbit each. The scatter at the left is chaotic orbits (ρ undefined).
- Blue: bare Toda ρ (zeroth order). Red: Toda + ∂h₀/∂J (first order).
- Grey bands, labelled 1/q at the top: HH plateaus, i.e. island chains the line passes through.
- Salmon bands and red ▼: Toda first-order chain (pendulum separatrix width) and its centre. The 1/8 band at 0.145 is too thin to see.
- Dotted lines: the resonant ρ = 1/q of each Toda (1, k₂) resonance. Arrows mark the HH ρ-jumps across 1/5 and 1/8.

### Results (`results/loop_chains.txt`)
| E | chain | HH location (jump) | Toda centre | HH ρ-gap | Toda ρ-gap | ratio |
|---|---|---|---|---|---|---|
| 0.105 | 1/5 (1,−4) | y = 0.066 | 0.228 | 6.5e-3 | 9.5e-4 | ×7 (⚠ the HH value here is measured through X points and is ~6× too small; through the island centres HH's width is 3.7e-2, so Toda is ~40× too narrow, see better_reference.md §6.2) |
| 0.125 | 1/5 (1,−4) | y = −0.011 | 0.141 | 3.2e-2 | 5.0e-3 | ×6 (HH jump borders the chaotic sea) |
| 0.145 | 1/8 (1,−7) | y = 0.005 | −0.020 | 3.6e-2 | 4.1e-4 | in the chaotic sea, no clean chain |
| 0.145 | 1/5 (1,−4) | — | 0.096 | (jump = sea/regular edge, 0.15) | 1.0e-2 | not comparable |

- Toda misplaces the 1/5 chain, putting it much nearer the loop orbit, because its first-order loop ρ is too low (red curve below black). It also underestimates the width by 6–7×. Part of that deficit comes from the misplacement: $|h_{(1,-4)}|$ is evaluated on a torus nearer the loop, where it is smaller.
- HH also has chains that first-order Toda does not produce:
  - 1/4 (thin; y ∈ [0.204, 0.206] at 0.105, [0.049, 0.054] at 0.125, [−0.054, −0.041] at 0.145) and 1/6 (thin, at 0.105). Their Toda harmonics (1,−3) and (1,−5) vanish by the three-fold symmetry: for $k_1=1$ only $k_2\equiv 2 \pmod 3$ survives, as in (1,−4), (1,5), (1,−7), (1,8). These chains are second-order effects.
  - 1/8, which is wide at 0.105 (y ∈ [−0.071, −0.041], 64 orbits) and present at 0.125 (y ∈ [−0.125, −0.103], next to the sea). Its harmonic (1,−7) is symmetry-*allowed*, but $|h_{(1,-7)}|$ is tiny: 1.5e-9 at E = 0.145, about 600× below $|h_{(1,-4)}|$. At 0.105 and 0.125 it falls below the $|h_K|<10^{-9}$ cutoff of `scripts/resonances.py`, so no chain is listed there. At first order it is negligible, not zero.
- Oscillator theory: zero chains, as argued above. Neither theory does well here, but Toda at least has the right mechanism.

---

## 5. Verdict
Toda wins where its own resonant structure is HH's. For the triple-orbit island, it gets the location exactly, the width to 3–8% up to E = 0.125, and conserves $J_1$ to ~1e-4 inside the island. It also beats low-order (N ≤ 6) oscillator theory. Against N = 8–10 oscillator theory it loses on integrals (2–4×), on residues and on frequencies. First order is not enough when Δ shifts the slow twist by ~100%.

## 6. Caveats
- **Asymptotic series.** The oscillator series is asymptotic: "higher N" is not uniformly better, and the optimal N falls with E.
- **First-order twist not converged.** The h₀ correction is ~45% of G, so stability predictions (ν, R, period) carry O(1) relative errors at E ≳ 0.1 even though the widths look good.
- **Interpolation.** $J_1, J_1'$ are interpolated from 2000 exact tori. The error (median ≤ 1.3e-5 of the range) is negligible for the median scores but grows near the zero-velocity curve and near resonances, where some nodes fail. Expect jagged level curves at the section edge.
- **Score definitions.** Scores depend on T = 600 and the 70×70 grid. Sticky orbits classified as regular by SALI at T = 3000 contribute large spreads. The regular/chaotic mask comes from a different grid (100² or 120²) by nearest-pixel lookup.
- **Pendulum residues.** These use the linearised libration and a single resonance. They ignore the curvature of the separatrix and second-order terms.
- **X point.** The Toda X point is zeroth order (point of I = 0), not a first-order prediction.
- **Loop chains.** The ρ-gap is only meaningful when the line $p_y=0$ crosses the chain through its X points cleanly. At E ≥ 0.125 the jumps border or sit inside the chaotic sea.
