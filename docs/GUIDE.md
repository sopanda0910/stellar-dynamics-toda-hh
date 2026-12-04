# Hénon–Heiles as a perturbed Toda lattice — project guide

This guide is the entry point. It covers:

- **§1** the question, the approach, and the answer;
- **§2** the physics needed to follow every part;
- **§3** the line of reasoning, including the dead ends and corrections;
- **§4** every figure;
- **§5** how to reproduce the results;
- **§6** the symbols;
- **§7** limitations.

For a single readable walk-through of the whole project (theory, reasoning, every figure and the results, in the order the work happened), start with [EXPLAINER.md](EXPLAINER.md).

Each part of the work has a detailed section document: physics, method and parameter choices, a code walkthrough, panel-by-panel reading guides for every figure, numbers, and caveats.

| Section document | Covers |
|---|---|
| [sections/library.md](sections/library.md) | the shared code `todahh/` and the test suite, derived module by module |
| [sections/phase1.md](sections/phase1.md) | HH basics: sections, chaos maps, periodic orbits and their stability |
| [sections/toda_phase3.md](sections/toda_phase3.md) | Toda tori (actions, angles, frequencies), first-order perturbation theory, islands |
| [sections/head_to_head.md](sections/head_to_head.md) | **the main question**: Toda vs harmonic-oscillator (Birkhoff–Gustavson) perturbation theory |
| [sections/toda_to_hh.md](sections/toda_to_hh.md) | how chaos grows along paths from Toda to HH; truncating Toda's Taylor series |
| [sections/harmonics.md](sections/harmonics.md) | which angular part of HH − Toda makes HH chaotic |
| [sections/twist.md](sections/twist.md) | what decides the chaos (frequency span vs twist vs amplitude), and a twist-corrected integrable reference |
| [sections/better_reference.md](sections/better_reference.md) | **a better integrable starting point**: structurally fitted Toda member, other integrable Toda systems, chaos-onset prediction, second-order resonant theory |
| [sections/literature.md](sections/literature.md) | prior work, what appears new, what must be cited |
| [sections/stickiness.md](sections/stickiness.md) | stickiness, Poisson statistics of the chaotic sea, real-space orbits |
| [sections/method_checks.md](sections/method_checks.md) | **methodology audit**: canonicity of the angle–action variables, the section's cycle class on each side of u = 0, h_k against orbit averages, and perturbation theory tested as an expansion in ε |

`PLAN.md` (project root) is the running lab notebook. It records results in the order they were obtained.

---

## 1. The project in one page

**Question.** The Hénon–Heiles (HH) potential is usually studied as a harmonic oscillator plus a cubic perturbation:
$$\Phi_{HH}=\tfrac12(x^2+y^2)+x^2y-\tfrac13y^3 .$$
Perturbation theory about the oscillator (the Birkhoff–Gustavson normal form) gives approximate second integrals. These fail as the energy approaches the escape energy $E=1/6$, where most of phase space is chaotic.

HH is also the cubic truncation of the **Toda lattice** potential:
$$\Phi_T=\tfrac1{24}\left[e^{2y+2\sqrt3x}+e^{2y-2\sqrt3x}+e^{-4y}\right]-\tfrac18 .$$
Toda is *integrable*: Hénon found its second integral $I$. Its Taylor series reproduces HH exactly through cubic order, so $\Delta=\Phi_{HH}-\Phi_T=O(r^4)$. The project (following the note `toda.pdf`) asks: **does treating HH as "Toda + Δ" describe it better than treating it as "oscillator + cubic"?** And does it help explain the chaos HH shows?

**Approach.**
1. **Tools for HH.** Build chaos maps, periodic orbits, residues and frequency analysis (Phase 1).
2. **Toda tori.** Construct Toda's tori exactly: actions, frequencies, angles, and the Fourier coefficients $h_k$ of Δ on each torus (Phase 2).
3. **First-order theory.** Use the Toda tori for first-order canonical perturbation theory: averaged Hamiltonian, resonances, pendulum islands (Phase 3).
4. **Head-to-head test.** Compare that theory, test by test, with the oscillator normal form of order N = 4–10.
5. **Paths from Toda to HH.** Move continuously from Toda to HH (mixing, Taylor truncation, angular harmonics) to see which ingredient of Δ creates the chaos.

**Answer.**
- **Where Toda wins.** It wins where its own resonant structure is HH's structure.
  - Toda's torus family contains an exactly resonant torus ($I=0$). By symmetry only the $3\theta_2$ harmonics of Δ act on it, so HH must break it into 3 stable + 3 unstable orbits: the triple-orbit island.
  - First-order Toda theory puts that island in exactly the right place and gets its width to 3–8% up to $E\approx0.125$.
  - Toda's zeroth-order action $J_1$ is the best-conserved quantity inside that island.
  - First-order Toda beats the oscillator theory at orders N ≤ 6.
- **Where Toda loses.** It loses to the oscillator theory at N = 8–10 on:
  - the global approximate integral (2–4× worse);
  - the residues (stability) of periodic orbits;
  - the frequencies.
  
  The reason: Δ changes Toda's slow frequency by order 100%. The first-order twist $G$ is ~45% correction, so first order is not converged, and a second-order Toda theory would be needed for a fair contest with N = 8–10.
- **Where the chaos comes from.**
  - Δ is mostly **central**: $-r^4/2-\dots$, 90–96% of $|\Delta|$.
  - Toda's quartic term cancels most of the precession that its cubic anisotropy causes. Its tori span only a narrow range of rotation numbers, too narrow for strong low-order resonances.
  - HH keeps the anisotropy but loses that $r^4/2$, so its rotation numbers reach the 1/5–1/3 resonances, which overlap ([twist](sections/twist.md)).
  - Restoring just 20–40% of Toda's quartic term removes HH's chaos at $E=0.125$.
  - Replacing a quarter of HH's central part by Toda's removes all detectable chaos even at $E=0.15$, where HH is 82% chaotic. Changing only the anisotropic parts of Δ never creates chaos in Toda.
  - Truncating Toda at order 4 ($\Phi_{HH}+r^4/2$, which is central at both small and large r) gives essentially no chaos at any energy tested up to $E=1$ (a single chaotic pixel out of 7,978, at $E=0.75$).

---

## 2. Physics primer

### 2.1 Phase space, tori and the surface of section
A 2-degree-of-freedom Hamiltonian $H=\tfrac12(p_x^2+p_y^2)+\Phi(x,y)$ moves on a 3-dimensional energy surface. If a second integral exists (integrable system), every orbit lies on a 2-torus labelled by two **actions** $J_1,J_2$, and moves with constant **frequencies** $\Omega=\partial H/\partial J$ in the conjugate **angles** θ.

We look at the **surface of section** $x=0,\ p_x>0$, plotted in $(y,p_y)$:
- a torus appears as a closed curve;
- a resonant torus ($k\cdot\Omega=0$) appears as a chain of periodic points;
- a chaotic orbit appears as a scattered cloud.

The section map is area-preserving, so area on the section is the natural measure of "how much phase space".

### 2.2 What a perturbation does (KAM, Poincaré–Birkhoff, resonance overlap)
Add a small perturbation to an integrable system:
- **Non-resonant tori** survive, slightly deformed (KAM).
- **Each resonant torus** with $k\cdot\Omega=0$ breaks into an island chain (Poincaré–Birkhoff): alternating stable (elliptic, island centre) and unstable (hyperbolic, X-point) periodic orbits.
- **Island width.** Near one resonance the dynamics is a pendulum in the resonant angle. Its width $\propto\sqrt{|h_k|/G}$ is set by the Fourier coefficient $h_k$ of the perturbation and the twist $G=k\cdot\partial\Omega/\partial J\cdot k$.
- **Where chaos starts.** Thin chaotic layers form at the separatrices. When neighbouring islands become wide enough to overlap (Chirikov), the layers merge into a large chaotic sea.
- **Stickiness.** Islands that survive inside the sea are surrounded by **cantori**, broken tori that partially trap chaotic orbits.

### 2.3 Measuring chaos and stability
- **SALI** (Smaller Alignment Index) follows two deviation vectors along an orbit.
  - On a torus they stay independent and SALI stays O(1).
  - On a chaotic orbit both align with the most unstable direction and SALI → 0 exponentially.
  - An orbit is called chaotic if SALI < 10⁻⁸ by t = 3000 (about 500 orbital periods). The **chaotic fraction** is the fraction of the section's area whose launch points are chaotic.
  - Sticky chaotic orbits can take longer than that to be detected, so the fraction depends on t, and is quoted with its t.
- **Finite-time Lyapunov exponent** χ: the growth rate of deviations. $1/\chi$ is the natural clock of the chaotic sea.
- **Greene's residue** $R=(2-\mathrm{Tr}M)/4$ of a periodic orbit, with M its monodromy (linearised return) matrix:
  - $R<0$: unstable (hyperbolic);
  - $0<R<1$: stable, with $R=\sin^2\pi\rho$ for rotation number ρ around it;
  - $R>1$: unstable after a period-doubling.

### 2.4 Toda and its tori
Toda's second integral is Hénon's cubic-in-momenta $I$. At fixed $E$ the tori form a one-parameter family in $I$, from the clockwise loop orbit to the counter-clockwise one.
- **Building a torus.** The code builds each torus without sections or fitting: the flows generated by $H$ and by $I$ commute, and the set of times $(t,s)$ that return a point to itself is a lattice. Its basis vectors give the actions, $\partial J/\partial(E,I)$ exactly, hence the frequencies, and an angle grid on which Δ is Fourier-analysed to get $h_k(J)$. This is [library §8](sections/library.md), and it corrects a frequency formula in the note.
- **Frequencies.** In the canonical (fast, slow) basis $\Omega_1\approx1$, and $\Omega_2$ is small and changes sign at $I=0$.
- **The resonant torus.** $I=0$ is an exactly resonant torus on which every orbit is periodic. By the 3-fold symmetry only $h_{(0,3m)}$ is non-zero there, so HH breaks it into the 3+3 triple orbits.

### 2.5 The two perturbation theories being compared
- **Oscillator (Birkhoff–Gustavson) theory.** $H=H_2+H_3$. Lie transforms remove all non-resonant terms degree by degree up to degree N. What remains, $K_N$, is integrable, and its second integral pulled back to the original coordinates is Gustavson's $G_N$. The series is asymptotic: raising N helps up to an optimum that falls with E.
- **Toda theory.** $H=H_T(J)+\Delta(J,\theta)$.
  - First order averages Δ: $\bar H=H_T(J)+h_0(J)$, with frequency shift $\bar\Omega=\Omega+\partial h_0/\partial J$.
  - It keeps resonant terms as pendulums, and gives improved actions $J'=J+\sum_{k\ne0}k\,h_k/(k\cdot\Omega)$.
  - Because Toda already contains all of HH's cubic structure, first order in Δ ($O(r^4)$) is formally comparable to Gustavson N ≈ 4–6.

### 2.6 Angular structure of the potentials (why "how far from Toda" is not enough)
In polar coordinates, every potential here has the 3-fold symmetry of an equilateral triangle. Its terms are therefore central ($r^n$) or harmonics $\sin3\theta,\ \cos6\theta,\dots$. Toda's Taylor series is
$$\Phi_T=\tfrac{r^2}{2}+\tfrac{r^3}{3}\sin3\theta+\tfrac{r^4}{2}+\tfrac{r^5}{3}\sin3\theta+\left(\tfrac29r^6-\tfrac1{45}r^6\cos6\theta\right)+\dots$$
Exactly, by the Jacobi–Anger expansion,
$$\Phi_T=\frac{I_0(4r)-1}8+\frac14\sum_{m\ge1}I_{3m}(4r)\cos\!\big(3m(\theta+\tfrac\pi2)\big),$$
with $I_n$ the modified Bessel functions.
- **Central terms** conserve angular momentum. They are integrable on their own, and they add twist (amplitude-dependent frequencies), which detunes resonances and suppresses chaos.
- **Anisotropic terms** couple the radial and angular motion, and they drive resonances.

So a single "distance from Toda" lumps a stabilising part with a destabilising part. That is why chaos does not depend on that distance alone ([toda_to_hh §5.5](sections/toda_to_hh.md)), and why the angular split of [harmonics](sections/harmonics.md) is the sharper test.

---

## 3. The line of reasoning, step by step

1. **HH tools (Phase 1).**
   - Chaos maps on the section give the classic regular-fraction curve: 0.99 at E = 1/12 down to 0.04 at E = 0.165. That fraction depends on integration time because of sticky orbits, so T ≥ 2000 is used and T is always quoted.
   - Period-1 orbits (the loop orbits and the stable and unstable triple orbits) are continued in E, and their residues show where each loses stability:
     - stable triple: E ≈ 0.135;
     - loop orbits: period-double at E ≈ 0.147.
   - Toda at E = 1/12 has a continuum of periodic orbits (the resonant torus) where HH has 3 stable + 3 unstable ones. This is the first thing the perturbation theory must predict.
2. **Toda tori (Phase 2).**
   - The period-lattice construction makes actions and frequencies exact to 7–9 digits.
   - Two findings shaped the rest:
     - there is no separatrix in Toda's family (one family of tori from loop to loop);
     - the note's frequency formula is wrong, because at fixed I both actions change.
3. **First-order Toda theory (Phase 3).** The averaged Hamiltonian $H_T+h_0$, resonances $K\cdot\bar\Omega=0$ and pendulum islands give:
   - **Triple-orbit island**: location exact; width to 3–8% up to E = 0.125. It fails at 0.145, where the stable triple orbit is unstable.
   - **Loop rotation number**: the $h_0$ frequency shift is essential (bare Toda is off by ×2–3), but even with it the error is 25% by E = 0.125. This was the first sign that first order is not enough.
4. **Head-to-head with the oscillator theory** (the main question; [head_to_head](sections/head_to_head.md)). There are three tests:
   - **Approximate integrals.** Each integral's wobble along regular HH orbits is measured relative to its spread between tori. Two corrections were needed for a fair test:
     - an interpolated Toda-action table biased Toda by ~2%, so Toda tori are now built exactly on a node grid on each section;
     - normalising by the range of all values rewarded badly conserved integrals, so the range of per-orbit means is used instead.
   - **Stability of periodic orbits.** The normal form's periodic orbits are found in normal-form coordinates and their residues compared with HH's. The pendulum residues are compared on the Toda side.
   - **Weak loop chains.** Toda predicts a 1/5 chain around the loop orbit that the oscillator theory cannot have. HH has it, but misplaced relative to the prediction and ~6–7× wider in rotation number.
   - **Verdict**: §1.
5. **How chaos grows from Toda to HH** ([toda_to_hh](sections/toda_to_hh.md)).
   - **Mixing path.** $\Phi_T+\lambda\Delta$: chaos appears at λ·E ≈ 0.05–0.07 and grows smoothly.
   - **Taylor truncation.** Truncating Toda at order N: N = 4 shows no chaos up to E = 1; N = 5, 6, 8 become chaotic at progressively higher E. The polar expansion (§2.6) explains this:
     - N = 4 is central at both ends;
     - odd N are unbounded (escape saddles);
     - even N ≥ 6 end in an anisotropic $\cos6\theta$ term.
   - **Fractional order.** Adding 10/20/40% of the quartic term to HH cuts its chaos at E = 0.125 from 57% to 16% / 1% / 0.
6. **Which angular part of Δ makes HH chaotic** ([harmonics](sections/harmonics.md)). Δ is split exactly into its central part, its $\sin3\theta$ part and its higher harmonics, and each is switched on in Toda or off in HH. Results:
   - **The central part decides.** Toda's confinement with HH's anisotropy shows no chaos up to E = 0.15.
   - **Weakening Toda's confinement creates chaos**: 14–32%, then the potential becomes unbound.
   - **The anisotropic parts alone do nothing** in Toda.
   - **The 6-fold and higher harmonics are secondary**: removing them takes HH from 57% to 40% chaotic at E = 0.125.
   
8. **Why the central part matters, tested** ([twist](sections/twist.md)). My first reading ("Toda's central part adds twist that detunes resonances") was tested across 96 potentials × energies and is **wrong in direction**.
   - Toda's $r^4/2$ *cancels* most of the precession that the cubic anisotropy induces ($c_4/c_3^2=4.5$ in Toda, 0 in HH). Toda's tori therefore span only a narrow range of rotation numbers (≤ 0.08–0.13), where only weak high-order resonances exist.
   - HH's span reaches 1/5–1/3, where strong low-order chains overlap. No potential with a loop rotation number below 0.19 shows chaos above 10⁻³.
   - Within the Toda family this cancellation cannot be undone: a rescaled Toda matching HH's frequencies would need 2–3.4× HH's anisotropy.
   - The integrable fix lives in action space: $H_T+h_0+\bar H_2$ (Toda's Hamiltonian plus the first- and second-order averages of Δ) halves every frequency error.
   - It does not fix the triple-orbit stability. That needs the second-order *resonant* normal form, done in step 9.
9. **A better integrable starting point** ([better_reference](sections/better_reference.md)).
   - **The usable family.** Among integrable potentials only the A₂ Toda family κΦ_T(a·x) has HH's 1:1 linear structure. All five other rank-2 affine Toda systems (obtained by folding higher-dimensional lattices) have frequency ratios 1.4–1.9 and miss HH by 13–18% of E.
   - **The structural member.** Choosing the member that fits HH's potential over the allowed region, instead of matching Taylor coefficients, cuts Toda's first-order errors 3–6×. It matches the order-10 oscillator theory on frequencies, and, at second order, gets the loop-chain widths to 15–35%.
   - **Chaos onset.** Through Chirikov overlap it predicts HH's chaos onset (E ≈ 0.10–0.11; measured 10–30% chaotic at 0.100–0.113), which neither plain Toda nor the oscillator theory can.
   - **Second order.** Second-order resonant theory explains Toda's too-weak triple resonance (|h₀₃| × 1.2–1.7, matching an independent estimate from HH's island).
   - **Where the oscillator still wins.** It keeps the edge on the triple orbits' stability, because HH's stable/unstable residue asymmetry (ratio 1.3–1.5) is beyond any pendulum model.
7. **Stickiness and statistics of the sea** ([stickiness](sections/stickiness.md)).
   - Trapping times have power-law tails at all energies.
   - Counts per cell are Poisson in the bulk of the sea but over-dispersed at island edges.
   - The rise of stickiness at E = 0.163 comes from the period-2 islands created when both loop orbits period-double. It does not come from the triple orbit, as first suspected.

**Corrections made while documenting.** The section documents list them in their "inconsistencies" sections. The ones that changed a stated result are now fixed in PLAN.md:
- **Stickiness attribution.** It was re-done with a classifier that follows period-2 island chains and time reversal.
- **The 1/8 loop chain** is not zero by symmetry at first order, only negligible.
- **The Toda triple-orbit period error** grows from 0.4% to 17% with E. It is not a flat "10–18%".
- **Several onset energies** are only bracketed, not pinned down.

---

## 4. Figure index

Figures live in `figures/<folder>/`, one folder per stage of the work and in the order of the reasoning. Each
folder has a guide in `docs/figures/<folder>.md`. A guide entry gives, for every figure:
- the exact redraw command;
- what is computed: numerical orbits or which order of perturbation theory, and which Hamiltonian;
- whether energies are HH energies E or Toda/member energies;
- how to read each panel, the key numbers, and the caveats.

The conventions are in [figures/STYLE.md](figures/STYLE.md). The overview is
[figures/README.md](figures/README.md).

| Folder | Guide | Question |
|---|---|---|
| `01_hh_phase_space` | [01](figures/01_hh_phase_space.md) | What does HH's phase space look like: chaos maps, regular fraction, periodic orbits, Toda vs HH sections? |
| `02_toda_tori` | [02](figures/02_toda_tori.md) | Toda's exact tori: actions, frequencies, angles, and the checks of the note `toda.pdf` |
| `03_first_order_toda` | [03](figures/03_first_order_toda.md) | First-order perturbation theory about Toda: resonances, the triple-orbit island as a pendulum |
| `04_toda_vs_oscillator` | [04](figures/04_toda_vs_oscillator.md) | Toda-based theory vs the oscillator normal form: integrals, residues, loop chains |
| `05_origin_of_chaos` | [05](figures/05_origin_of_chaos.md) | Where HH's chaos comes from: paths from Toda to HH, angular harmonics, twist |
| `06_structural_member` | [06](figures/06_structural_member.md) | The fitted member κΦ_T(a x) as reference: predictions, chaos onset, second order |
| `07_resonant_reference_and_layer` | [07](figures/07_resonant_reference_and_layer.md) | The integrable resonant reference H_ref and the chaotic layer from perturbation theory about it |
| `08_stickiness` | [08](figures/08_stickiness.md) | Stickiness, Poisson statistics of the sea, real-space orbits |
| `09_method_checks` | [09](figures/09_method_checks.md) | The methodology audit: ε-scaling of the theory, the section's cycle class |
| `archive_k1le3` | — | Superseded k₁ ≤ 3 versions of the `--k7` figures, kept for comparison only |

Interactive viewers:
- `explorer/index.html` (`export_explorer.py`): click on the section, see the orbit in real space.
- `explorer3d/index.html` (`orbits3d.py`): trapped and resonance-hopping orbits in 3D. Its orbits are classified
  by island chain and NAFF frequency ratio.

**Conventions used in every figure** (`todahh/plotstyle.py`, [figures/STYLE.md](figures/STYLE.md)):
- **Energy.** Always coloured on the same viridis scale (dark = low E), with a colour bar.
- **Section maps.** They show log₁₀ SALI on the magma scale: dark = chaotic, light = regular. The −8 chaos
  threshold is marked on the colour bar.
- **Section axes.** y and p_y on x = 0, p_x > 0.
- **Saving.** Scripts save via `ps.figpath(name)`. The folder of every figure is set in one table
  (`FOLDERS` in `todahh/plotstyle.py`). A figure split into several files is named `<name>__<part>.png`.

---

## 5. Reproducing

- **`--k7`.** Every perturbation-theory script accepts `--k7`: harmonics k₁ ≤ 7 instead of 3, outputs suffixed `_k7`. Use it. With k₁ ≤ 3 the second-order average misses an ε² term (`sections/method_checks.md` §6; the comparison is in `sections/better_reference.md` §9).
- **Interpreter.** Use `.venv/Scripts/python` (numpy, scipy, matplotlib, pytest). The system Python's newer SciPy changes `RectBivariateSpline.ev` and breaks `resonances.py`.
- **Tests.** `.venv/Scripts/python -m pytest tests` (25 tests, ~3 min).
- **Caches.** All expensive results are cached in `results/`.
  - Chaos maps: `chaosmap_<potential>_E<E>_n<n>_T<T>.npz`. They are reused automatically by `todahh.grid.chaos_map_cached`. The key does not include `dt`, the seed or the escape radius, so delete the file if you change those.
  - Toda tori and nodes: `toda_tori_E*.npz`, `toda_nodes_E*.npz`.
  - Long orbits: `longorbits_hh_E*.npz`.
  - Text tables: `*.txt`.
- **Redrawing a figure.** Every figure can be redrawn from saved results without recomputation:

| Script | Redraw only | Full computation |
|---|---|---|
| `phase1_demo.py`, `sos_compare.py` | default | `--recompute` (~15 min) |
| `periodic_families.py` | default | `--compute` |
| `toda_actions.py`, `resonances.py`, `islands_compare.py` | `--plot` | minutes |
| `islands_phase.py` | `--plot` | `--serial` (~30 min, one core) |
| `compare_integrals.py` | `--plot` | ~6 min |
| `toda_section_nodes.py` | (data only) | 54 min, 14 processes; do not rerun |
| `stability_compare.py`, `loop_chains.py` | `--plot` | tens of minutes (process pool) |
| `toda_to_hh.py`, `truncation_onset.py` | `--plot-only` | ~1 h each (process pool) |
| `harmonic_channels.py` | `--plot` | ~3 h (14 processes) |
| `twist_test.py` | `--plot` | ~3 min (14 processes; needs the cached chaos maps) |
| `second_order.py` | (always recomputes) | ~2 min (needs `results/resonance_rows.pkl`) |
| `method_checks.py` | `plot` (figures of folder 09, seconds) | seconds to ~1 min each; `eps` ~10–20 min (measurements cached) |
| `torus_shape.py` | `--plot` | ~10 min (14 processes); `--cal` for the calibrated island |
| `collab_checks.py` | (parts `endpoints fftres integrator`) | ~2–15 min each |
| `sos_gallery.py` | (always integrates) | ~2 min |
| `rows_k7.py` | (data only) | ~1 min (14 processes): adds k₁ ≤ 7 harmonics to the stored structural, dense and plain-Toda tori |
| `stickiness.py`, `poisson_counts.py`, `sticky_attribution.py` | default (< 1 min) | needs `make_data.py E` (~13 min per E) |
| `orbit_gallery.py` | default | `--recompute` (~1 min per E) |

---

## 6. Symbols

| Symbol | Meaning |
|---|---|
| $\Phi_{HH},\ \Phi_T$ | Hénon–Heiles and Toda potentials (§1) |
| $\Delta=\Phi_{HH}-\Phi_T$ | the perturbation, $=-r^4/2-\tfrac13r^5\sin3\theta-\dots$ |
| $E$ | energy; HH escapes above $1/6$ |
| $I$ | Hénon's second integral of Toda |
| $u=I/I_{max}$ | position across Toda's torus family at fixed E ($\pm1$ = the two loop orbits, 0 = resonant torus) |
| $J=(J_1,J_2)$, θ, Ω | Toda actions, angles, frequencies in the (fast, slow) basis |
| $h_k(J)$ | Fourier coefficient of Δ on a Toda torus; $h_0$ = torus average |
| $\bar\Omega=\Omega+\partial h_0/\partial J$ | first-order frequencies |
| $K$ | resonance vector, $K\cdot\bar\Omega=0$; (0,3) = triple orbits, (1,−4) = 1/5 loop chain |
| $G=K\cdot\partial\bar\Omega/\partial J\cdot K$ | pendulum "mass" (twist) |
| $J_1'$ | first-order improved fast action |
| $G_N$ | Gustavson's integral of order N (oscillator theory) |
| $R=(2-\mathrm{Tr}M)/4$ | Greene residue |
| ρ | rotation number (about an orbit, per section crossing) |
| SALI, χ | chaos indicator, finite-time Lyapunov exponent |
| λ | mixing strength $\Phi_T+\lambda\Delta$ (or per-channel strengths $\lambda_0,\lambda_3,\lambda_6$) |
| N | Taylor order kept in Toda's exponentials (N = 3 is HH) |
| $D_0,\ D_3,\ D_{6+}$ | central, $\sin3\theta$, and higher-harmonic parts of Δ |

---

## 7. Limitations to keep in mind

- **Finite-time classification.** "Chaotic" means SALI < 10⁻⁸ by t = 3000 on a 100²–120² grid. Sticky orbits and thin layers are undercounted, and single-pixel differences (~10⁻⁴) are noise.
- **Toda theory taken to first order, plus a second-order frequency correction only.** The second-order average $\bar H_2$ halves the frequency errors (loop rotation number, rotation profile, chain location). The second-order resonant correction $C_{(0,3)}$ is now computed (`second_order_full.py`) and passes the ε-scaling test on the island side; the loop-side second-order average needs the k₁ ≤ 7 harmonics (`sections/method_checks.md` §6).
- **Torus grids.** Lattice-basis continuation can jump at u < 0. Four row files had such nodes, and they were repaired from the mirror symmetry. Run `fix_mirror_rows.py --scan` after building any new grid.
- **The oscillator series is asymptotic.** N = 10 is worse than N = 8 above E ≈ 0.12 for some quantities, so "best oscillator order" depends on E and on the quantity.
- **Stickiness statistics** rest on 16 long orbits per energy (±0.02 on fractions).
- **The last point of the stable-triple family** (E = 0.1657) may have jumped to another branch; it is unverified.
- **Untested code.** `gustavson.py`, `grid.py` and `sea.py` have no unit tests. They are checked indirectly through results (see library §13). `TodaTorus.fourier` is now checked against orbit time averages (`method_checks.py fourier`, agreement 2e-7).
