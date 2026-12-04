# Hénon–Heiles as a perturbed Toda lattice

This document explains the whole project from the ground up:
- the physics each step needs;
- why each step was taken;
- how the code does it;
- what every figure shows;
- what the results mean.

It follows the order in which the work happened, including the wrong turns and the corrections.

**Companion documents.**
- [GUIDE.md](GUIDE.md) indexes the detailed section documents in [sections/](sections/). Those have code walkthroughs and panel-by-panel figure guides.
- [../PLAN.md](../PLAN.md) is the lab notebook, in the order results were obtained.

**Colour conventions used in every figure.**

| Colour | Meaning |
|---|---|
| black | HH itself (measured) |
| blue | oscillator normal form (Birkhoff–Gustavson) |
| red | plain Toda |
| green | structural Toda member (light: 1st order; dark: 2nd order) |
| viridis scale | energy E, always on the same scale, dark = low E |
| magma scale | log₁₀ SALI on section maps; dark = chaotic, light = regular |

Section maps always use the surface $x=0,\ p_x>0$, plotted in $(y, p_y)$.

---

## Contents

- [The answer in brief](#the-answer-in-brief)
1. [The setup: two potentials and their difference](#1-the-setup-two-potentials-and-their-difference)
2. [Physics toolkit](#2-physics-toolkit)
3. [Measuring Hénon–Heiles itself](#3-measuring-hénonheiles-itself)
4. [Building Toda's tori exactly](#4-building-todas-tori-exactly)
5. [First-order Toda perturbation theory](#5-first-order-toda-perturbation-theory)
6. [Head to head: Toda vs the oscillator](#6-head-to-head-toda-vs-the-oscillator)
7. [Where HH's chaos comes from](#7-where-hhs-chaos-comes-from)
8. [A better integrable starting point](#8-a-better-integrable-starting-point)
9. [Predicting where HH becomes chaotic](#9-predicting-where-hh-becomes-chaotic)
10. [Second-order theory about the structural member](#10-second-order-theory-about-the-structural-member)
11. [Robustness checks](#11-robustness-checks)
12. [The chaotic sea: stickiness and statistics](#12-the-chaotic-sea-stickiness-and-statistics)
13. [Corrections and dead ends](#13-corrections-and-dead-ends)
14. [What is new, and what is still open](#14-what-is-new-and-what-is-still-open)
15. [Symbols](#15-symbols)
16. [Code map and reproducing](#16-code-map-and-reproducing)

---

## The answer in brief

**The question.** The usual way to do perturbation theory for Hénon–Heiles (HH) starts from the harmonic oscillator. HH is also the cubic truncation of the integrable Toda lattice. Does starting from Toda describe HH better, and does it explain HH's chaos?

**Plain Toda: partly.**
- It gets the main island (the triple orbits) exactly right in position and to 3–8% in width.
- Everywhere else it is weaker than the oscillator theory at orders 8–10.
- The reason: the perturbation Δ = HH − Toda is formally small (fourth order in r), but it is not small where the orbits actually go.

**Why HH is chaotic.**
- Toda's quartic term $r^4/2$ cancels most of the precession that its cubic term causes. Toda's tori therefore span only a narrow range of rotation numbers.
- HH lacks that term. Its rotation numbers reach the strong 1/5, 1/4 and 1/3 resonances, which overlap and produce chaos.

**A better starting point: yes.** Use the Toda member $\kappa\Phi_T(a\mathbf x)$ that best fits HH's potential over the region the orbits fill: the "structural member". Compared with plain Toda's Taylor match, it:
- beats plain Toda 3–6× on every test;
- performs like the oscillator theory at orders 8–10;
- is the only theory that predicts HH's loop chains and the energy at which HH turns chaotic.

**How robust this is.**
- The structural member is one exactly integrable Hamiltonian, even though it is fitted energy by energy (§11).
- Its advantage over plain Toda survives ±5% changes in the fitted member.
- Its fine ranking against oscillator orders 8–10 does not: that ±5% moves it by as much as the gap between them.

---

## 1. The setup: two potentials and their difference

Both systems are a unit-mass particle moving in a plane:

$$H=\tfrac12(p_x^2+p_y^2)+\Phi(x,y).$$

**Hénon–Heiles** is a harmonic oscillator plus a cubic term:

$$\Phi_{HH}=\tfrac12(x^2+y^2)+x^2y-\tfrac13y^3 .$$

Orbits stay bounded only below the escape energy $E=1/6$.

**The Toda lattice**, written in the same coordinates, is

$$\Phi_T=\tfrac1{24}\Big[e^{2y+2\sqrt3x}+e^{2y-2\sqrt3x}+e^{-4y}\Big]-\tfrac18 .$$

Toda is **integrable**: Hénon found a second conserved quantity $I$, cubic in the momenta, besides the energy. Expanding the exponentials reproduces HH exactly up to cubic order. So the difference

$$\Delta=\Phi_{HH}-\Phi_T=O(r^4)$$

starts at fourth order. This is the premise of the note `toda.pdf`. HH = Toda + Δ has a perturbation one order higher than in the usual split HH = oscillator + cubic, so perturbation theory about Toda should, in principle, converge faster.

### 1.1 Angular structure (used throughout)

Both potentials have the symmetry of an equilateral triangle. In polar coordinates $(r,\theta)$ every term is therefore one of two kinds:
- **central**: it depends on $r$ only;
- **anisotropic**: a harmonic $\sin3\theta,\ \cos6\theta,\dots$

Toda's Taylor series is

$$\Phi_T=\tfrac{r^2}{2}+\tfrac{r^3}{3}\sin3\theta+\tfrac{r^4}{2}+\tfrac{r^5}{3}\sin3\theta+\Big(\tfrac29r^6-\tfrac1{45}r^6\cos6\theta\Big)+\dots$$

HH keeps only the first two terms. Hence

$$\Delta=-\tfrac{r^4}{2}-\tfrac{r^5}{3}\sin3\theta-\dots$$

Most of Δ, 90–96% of its size, is the central term $-r^4/2$.

The exact version comes from the Jacobi–Anger expansion of each exponential (code: `todahh/harmonics.py`):

$$\Phi_T=\frac{I_0(4r)-1}{8}+\frac14\sum_{m\ge1}I_{3m}(4r)\cos\!\big(3m(\theta+\tfrac\pi2)\big),$$

where $I_n$ are modified Bessel functions.

**Why this split matters physically.**
- **Central terms conserve angular momentum.** On their own they are integrable. They only change how the frequencies depend on the amplitude of the motion.
- **Anisotropic terms couple radial and angular motion.** They are what drives resonances.

A single "distance from Toda" lumps the two together. That is why it turned out to be a poor predictor of chaos (§7).

---

## 2. Physics toolkit

### 2.1 Tori, actions, frequencies

With two degrees of freedom, the motion at fixed energy E lives on a 3-dimensional surface in the 4-dimensional phase space.

If a second integral exists, every orbit lies on a 2-dimensional **torus**. A torus is labelled by two **actions** $J_1, J_2$. Each action is the phase-space area $\oint p\cdot dq$ enclosed by one of the torus's two independent loops, divided by 2π.

On the torus, the conjugate **angles** $\theta_1,\theta_2$ advance uniformly in time, at the **frequencies**

$$\Omega=\frac{\partial H}{\partial J}.$$

### 2.2 The surface of section

Each time an orbit crosses $x=0$ with $p_x>0$, the point $(y,p_y)$ is recorded. On this plot:
- a torus appears as a closed curve;
- a resonant torus (one whose frequencies are in rational ratio) appears as a finite chain of points;
- a chaotic orbit appears as a scattered cloud.

The map from one crossing to the next preserves area. Area on the section is therefore the natural measure of "how much phase space" something occupies.

### 2.3 What a perturbation does to a torus family

Add a small perturbation to an integrable system.

1. **Non-resonant tori survive** (KAM theorem), slightly deformed.
2. **Each resonant torus breaks into an island chain** (Poincaré–Birkhoff theorem). A resonant torus is one where $k\cdot\Omega=0$ for some integer vector $k$. Its chain alternates:
   - stable periodic orbits at the island centres;
   - unstable periodic orbits at the X-points between islands.
3. **Near one resonance, the motion is a pendulum.** Let $K$ be the resonance vector and $\psi=K\cdot\theta$ the slow angle. Then

   $$H\approx\tfrac12G\,p^2+2|h_K|\cos\psi,\qquad G=K\cdot\frac{\partial\Omega}{\partial J}\cdot K .$$

   - $h_K$ is the Fourier coefficient of the perturbation for that resonance: its "strength".
   - $G$ is the **twist**: how fast the resonance condition changes as you move off the resonant torus.
   - The island's half-width in action is $2\sqrt{2|h_K|/G}$.
   - The small-oscillation (libration) frequency inside the island is $\nu=\sqrt{2G|h_K|}$.
4. **Chaos appears when islands overlap.** Thin chaotic layers form at every separatrix (island boundary). When neighbouring islands grow wide enough to touch, the layers merge into a large chaotic sea. This is the Chirikov criterion. The overlap parameter is

   $$s=\frac{w_1+w_2}{\Delta\rho},$$

   the sum of two neighbours' half-widths divided by their separation. Large-scale chaos is expected around $s\approx2/3$ to 1.

### 2.4 Measuring chaos and stability

- **SALI (Smaller Alignment Index).** It follows two deviation vectors along an orbit.
  - On a torus they stay independent, and SALI stays of order 1.
  - On a chaotic orbit both align with the most unstable direction, and SALI → 0 exponentially.
  - The rule used here: an orbit is **chaotic** if SALI < 10⁻⁸ by t = 3000, about 500 orbital periods.
  - The **chaotic fraction** is the share of the section's area whose launch points are chaotic.
- **Greene's residue** of a periodic orbit is $R=(2-\mathrm{Tr}\,M)/4$, with $M$ the linearised return map.
  - $R<0$: unstable.
  - $0<R<1$: stable.
  - $R>1$: unstable after a period doubling.
- **Rotation number ρ.** The fraction of a full turn that a section point advances around a central orbit at each crossing.
  - For a stable periodic orbit, $R=\sin^2\pi\rho$.
  - For Toda's tori, $\rho=\Omega_2/(\Omega_1+\Omega_2)$.

---

## 3. Measuring Hénon–Heiles itself

*Phase 1. Detail: [sections/phase1.md](sections/phase1.md).*

**Why this came first.** Any perturbation theory needs a ground truth to be tested against. This phase built the tools that measure HH directly: chaos maps, periodic orbits and their residues, and frequencies.

**How the code does it.**

| Module | What it does |
|---|---|
| `todahh/fastint.py` | Integrates thousands of orbits at once with a 4th-order symplectic (Yoshida) integrator. Carries tangent vectors for SALI and the Lyapunov exponent. Locates section crossings by Hermite interpolation. |
| `todahh/grid.py` | Launches a 100²–120² grid of starting points on the section and classifies each one as regular or chaotic. Results are cached. |
| `todahh/periodic.py` | Finds periodic orbits as fixed points of the return map by Newton iteration. Computes their monodromy matrix and residue, and continues each family in energy. |

### Figures

![Toda vs HH sections](../figures/01_hh_phase_space/sos_compare.png)

**`figures/01_hh_phase_space/sos_compare.png`: Toda and HH sections side by side.**
- Toda, being integrable, shows only closed curves at every energy.
- HH at the same energies has the same overall layout at low E: two loop-orbit islands and three triple-orbit islands.
- As E rises, chaotic clouds appear in HH.

![HH chaos maps](../figures/01_hh_phase_space/chaos_maps_hh.png)

**`figures/01_hh_phase_space/chaos_maps_hh.png`: chaos maps of HH at five energies.**
- Colour is log₁₀ SALI: dark is chaotic, light is regular. The −8 threshold is marked on the colour bar.
- The chaotic sea starts as thin layers around the triple-orbit islands.
- It grows until only the loop and triple islands survive.

![Regular fraction](../figures/01_hh_phase_space/regular_fraction_hh.png)

**`figures/01_hh_phase_space/regular_fraction_hh.png`: regular fraction against energy.**
- The regular fraction falls from 0.99 at E = 1/12 to 0.04 at E = 0.165.
- Longer integration finds slightly more chaos, because sticky orbits take a long time to reveal themselves. So T ≥ 2000 is used, and T is always quoted.
- In round numbers HH is 10% chaotic at E = 0.100, 30% at E = 0.113 and 50% at E = 0.122. These are the targets for the chaos-onset prediction in §9.

![HH periodic orbits](../figures/01_hh_phase_space/periodic_orbits_hh.png)

**`figures/01_hh_phase_space/periodic_orbits_hh.png`: HH's simplest periodic orbits in real space.**
- The two loop orbits, one clockwise and one counter-clockwise.
- The stable and the unstable triple orbits, each in three symmetric copies.

![Periodic families](../figures/01_hh_phase_space/periodic_families_hh.png)

**`figures/01_hh_phase_space/periodic_families_hh.png`: each periodic family's period and residue against energy.**
- The stable triple orbit loses stability at E ≈ 0.135.
- The loop orbits period-double at E ≈ 0.147.
- These residues are what the perturbation theories must predict.

**The key observation for what follows.** At E = 1/12, Toda has a whole torus on which every orbit is periodic: the resonant torus. At the same place HH has just 3 stable and 3 unstable triple orbits. Predicting that break-up is the first test of Toda perturbation theory.

---

## 4. Building Toda's tori exactly

*Phase 2. Detail: [sections/library.md §8](sections/library.md).*

**Why.** Perturbation theory about Toda needs four things for every torus:
- its actions $J$;
- its frequencies $\Omega$;
- a grid of angles on it;
- the Fourier coefficients $h_k(J)$ of Δ on that grid.

### 4.1 The period-lattice construction (`todahh/toda_torus.py`)

Each torus is built without sections or curve fitting.

1. **Two commuting flows.** $H_T$ and $I$ Poisson-commute, so the motion they generate commutes. Flowing a point for a time $t$ under $H$ and a "time" $s$ under $I$ sweeps out the whole torus.
2. **The period lattice.** The pairs $(t,s)$ that bring the point back to itself form a 2-dimensional lattice. Pick a basis $v_k=(T_k,S_k)$ and collect it in a matrix $V$. The angles are defined so that going once around basis cycle $k$ advances $\theta_k$ by 2π.
3. **Frequencies, exactly.** $H$ and $I$ depend only on $J$, so
   $$\frac{\partial(J_1,J_2)}{\partial(E,I)}=\frac{V^{\mathsf T}}{2\pi}.$$
   Inverting this matrix gives the frequencies. No numerical derivatives are needed.
4. **Actions.** $J_k=\frac1{2\pi}\oint p\cdot dq$ along the loop "follow the $I$-flow for $S_k$, then the $H$-flow for $T_k$". The integral is carried along as an extra component of the ODE.
5. **Fourier coefficients.** Flowing along the combined field $(T_kX_H+S_kX_I)/2\pi$ gives the torus point at every grid angle. Δ is evaluated on a 32×32 grid of angles and Fourier-transformed, giving $h_k$ converged to 10 digits.

Actions and frequencies come out exact to 7–9 digits (`tests/test_phase2.py`).

### 4.2 Findings from this phase

- **The note's frequency formula is wrong.**
  - toda.pdf estimates $\Omega_i$ from neighbouring tori at fixed $I$.
  - But at fixed $I$ both actions change with energy, so that formula gives $2\pi/T_i$, not $\Omega_i$.
  - At E = 1/12 it gives (1.04, 2.54), where the true frequencies are (1.008, 0.088).
- **There is no separatrix in Toda's family.** At fixed E the tori form one continuous family. It is labelled by $u=I/I_\text{max}$ and runs:
  - from one loop orbit (u = −1),
  - through the resonant torus (u = 0),
  - to the other loop orbit (u = +1).
- **The natural basis is (fast, slow).** $\Omega_1\approx1$; $\Omega_2$ is small and changes sign at u = 0.
- **The symmetry gives a selection rule.** $h_k=0$ unless $k_2-2k_1\equiv0 \pmod 3$. The rule is linear in $k$, so it holds at every order of perturbation theory.

![Toda actions](../figures/02_toda_tori/toda_actions.png)

**`figures/02_toda_tori/toda_actions.png`: Toda's torus family.**
- Actions, frequencies and rotation number across u, at several energies (colour = E).
- The slow frequency, and with it the rotation number, passes through zero at the resonant torus u = 0.

---

## 5. First-order Toda perturbation theory

*Phase 3. Detail: [sections/toda_phase3.md](sections/toda_phase3.md).*

### 5.1 Theory

Write the Hamiltonian in Toda's action-angle variables:

$$H=H_T(J)+\Delta(J,\theta),\qquad \Delta=\sum_k h_k(J)\,e^{ik\cdot\theta}.$$

First-order perturbation theory gives three things:

1. **The averaged Hamiltonian** $\bar H=H_T+h_0$. Its frequencies are $\bar\Omega=\Omega+\partial h_0/\partial J$.
2. **Resonances**, the tori where $K\cdot\bar\Omega=0$. Each is treated as a pendulum (§2.3), with strength $|h_K|$ and twist $G$. The pendulum predicts:
   - island widths;
   - libration frequencies;
   - residues of the island-centre orbit, $R=\sin^2(\pi\rho)$;
   - residues of the X-point orbit, $R=-\sinh^2(\pi\rho)$.
3. **An improved action**, which is an approximate integral of HH:
   $$J'=J+\sum_{k\ne0}\frac{k\,h_k}{k\cdot\Omega}.$$

Two resonances dominate:
- **(0,3)** at u = 0: the triple-orbit island;
- **(1,−4)**: the 1/5 island chain around the loop orbit.

**Code.**
- `scripts/resonances.py` builds tori on a grid of (Toda energy, u). It tabulates $h_k$, Ω and their derivatives with splines.
- `scripts/islands_compare.py` and `islands_phase.py` draw the pendulum islands over HH's section.

### 5.2 Figures

![Resonances (pendulum)](../figures/03_first_order_toda/resonances_kOmega__pendulum.png)

![Resonances (zeros)](../figures/03_first_order_toda/resonances_kOmega__zeros.png)

**`figures/03_first_order_toda/resonances_kOmega__{pendulum,zeros}.png`: where the resonances are, and how strong.**
- $K\cdot\bar\Omega$ across the family for each low-order $K$, together with $|h_K|$.
- Each zero crossing marks a resonant torus.

![Islands](../figures/03_first_order_toda/islands_compare.png)

**`figures/03_first_order_toda/islands_compare.png`: triple-orbit island, theory over HH.** The predicted island boundary (its maximum width) drawn on HH's section.

![Islands with phase](../figures/03_first_order_toda/islands_phase.png)

**`figures/03_first_order_toda/islands_phase.png`: the same, including the resonance phase.** Using the phase of $h_{03}$ puts the islands at the right angle on the section, not just at the right width.

![Phase 3 summary](../figures/03_first_order_toda/phase3_summary.png)

**`figures/03_first_order_toda/phase3_summary.png`: the summary of Phase 3.**
- **Left: triple-island width.**
  - Right to 3–8% up to E ≈ 0.125.
  - Fails at 0.145, where HH's stable triple orbit has already gone unstable.
- **Right: rotation number about the loop orbit.**
  - The $h_0$ frequency shift is essential; bare Toda is off by 2–3×.
  - Even with the shift, the error reaches 25% at E = 0.125.
  - This was the first sign that first order would not be enough.

---

## 6. Head to head: Toda vs the oscillator

*The main question. Detail: [sections/head_to_head.md](sections/head_to_head.md).*

### 6.1 The rival: the Birkhoff–Gustavson normal form

The standard theory treats HH as $H_2+H_3$ (oscillator + cubic).
- Lie transforms remove all non-resonant terms, degree by degree, up to degree N.
- What remains, $K_N$, is integrable.
- Its second integral, mapped back to the original coordinates, is Gustavson's integral $G_N$.
- The series is asymptotic: raising N helps up to an optimum order, and that optimum falls as E rises.

`todahh/gustavson.py` builds it for N = 4–10.

**What is a fair comparison?** Toda already contains all of HH's cubic structure. So first order in Δ, which is O(r⁴), is formally comparable to Gustavson at N ≈ 4–6. Three tests were run.

### 6.2 Test 1: approximate integrals

**The score.**
- For each candidate integral, take its wobble along one regular HH orbit.
- Divide by its spread between different tori.
- The score is the median over all regular orbits. Lower is better.

**Two fixes were needed to make this fair.**
- Toda's actions were first interpolated from a table, which biased Toda by about 2%. They are now computed exactly, on about 2,100 section points per energy.
- Normalising by the full range of values rewarded badly conserved integrals, whose noise widens the range. The range of per-orbit means is used instead.

![Integral conservation](../figures/04_toda_vs_oscillator/compare_integrals_fraction.png)

**`figures/04_toda_vs_oscillator/compare_integrals_fraction.png`: which approximate integral is best conserved?** Score against E for:
- each oscillator order N;
- plain Toda's $J_1'$;
- the structural member's $J_1'$ (added later, §11).

![Integral maps (E0.083)](../figures/04_toda_vs_oscillator/compare_integrals_maps__E0.083.png)

![Integral maps (E0.105)](../figures/04_toda_vs_oscillator/compare_integrals_maps__E0.105.png)

![Integral maps (E0.125)](../figures/04_toda_vs_oscillator/compare_integrals_maps__E0.125.png)

![Integral maps (E0.145)](../figures/04_toda_vs_oscillator/compare_integrals_maps__E0.145.png)

![Integral maps (E0.163)](../figures/04_toda_vs_oscillator/compare_integrals_maps__E0.163.png)

**`figures/04_toda_vs_oscillator/compare_integrals_maps__{E0.083,E0.105,E0.125,E0.145,E0.163}.png`: where each integral works.**
- Per-orbit conservation, mapped over the section.
- Toda's zeroth-order action $J_1$ is the best-conserved quantity inside the triple-orbit island.

![Integral level curves](../figures/04_toda_vs_oscillator/compare_integrals_sections.png)

**`figures/04_toda_vs_oscillator/compare_integrals_sections.png`: level curves over HH's section.** Gustavson's $G_8$ and Toda's $J_1'$ drawn over the true section points. A good integral's level curves follow the orbits.

### 6.3 Test 2: stability of periodic orbits

![Stability](../figures/04_toda_vs_oscillator/stability_compare.png)

**`figures/04_toda_vs_oscillator/stability_compare.png`: stability, every theory against HH.**
- Panels: triple-orbit residues, X-point position, island width and periods.
- Sources: each oscillator order, Toda's pendulum, and HH itself.
- Toda's first order underestimates the triple residues by 47–77% (E = 1/12 to 0.125).

### 6.4 Test 3: loop chains

Toda predicts a 1/5 island chain around the loop orbit. HH has this chain. The oscillator normal form cannot have one at all: once truncated it is integrable, and it has no resonance between the loop and triple islands.

![Loop chains](../figures/04_toda_vs_oscillator/loop_chains.png)

**`figures/04_toda_vs_oscillator/loop_chains.png`: rotation number about the loop orbit.** Measured in HH along the line $p_y=0$. The island chains show up as plateaus.

> **Corrected later.**
> - This figure's chain width was measured along $p_y=0$. That line passes through the chain's X-points, where the islands have zero width.
> - It underestimates HH's 1/5 chain by about 6×.
> - The corrected measurement is in §10.3.

### 6.5 Verdict of the head-to-head

- **Toda wins on the triple-orbit island.**
  - Location exact, width to 3–8%.
  - Its action is the best-conserved quantity inside the island.
  - First-order Toda beats the oscillator theory at N ≤ 6.
- **Toda loses to N = 8–10** on the global integral (2–4× worse), on residues and on frequencies.
- **The reason.**
  - Δ changes Toda's slow frequency by order 100%.
  - The first-order twist correction is about 45%.
  - So first order has not converged.

---

## 7. Where HH's chaos comes from

*Detail: [sections/toda_to_hh.md](sections/toda_to_hh.md), [sections/harmonics.md](sections/harmonics.md), [sections/twist.md](sections/twist.md).*

**Why this detour.** The second half of the question was whether starting from Toda helps *explain* HH's chaos. So the next step was to move continuously from Toda to HH and watch the chaos appear. `todahh/family.py` builds the interpolating potentials.

### 7.1 Path 1: mixing and Taylor truncation

- **Mixing,** $\Phi_T+\lambda\Delta$: chaos appears at λ·E ≈ 0.05–0.07 and grows smoothly with λ.
- **Truncating Toda's Taylor series at order N** (N = 3 is HH):
  - N = 4 shows no chaos up to E = 1;
  - N = 5, 6 and 8 become chaotic at progressively higher E.

  The polar expansion of §1.1 explains why:
  - N = 4 is central at both small and large r;
  - odd N are unbounded;
  - even N ≥ 6 end in an anisotropic $\cos6\theta$ term.
- **Fractional order.** Adding 10%, 20% or 40% of Toda's quartic term to HH cuts its chaos at E = 0.125 from 57% to 16%, 1% and 0 respectively.

![Toda to HH maps (mixing)](../figures/05_origin_of_chaos/toda_to_hh_maps__mixing.png)

![Toda to HH maps (truncation)](../figures/05_origin_of_chaos/toda_to_hh_maps__truncation.png)

**`figures/05_origin_of_chaos/toda_to_hh_maps__{mixing,truncation}.png`: chaos maps along the two paths.** The mixing path and the truncation path, shown as rows of section maps.

![Toda to HH scaling (mixing)](../figures/05_origin_of_chaos/toda_to_hh_scaling__mixing.png)

![Toda to HH scaling (truncation)](../figures/05_origin_of_chaos/toda_to_hh_scaling__truncation.png)

**`figures/05_origin_of_chaos/toda_to_hh_scaling__{mixing,truncation}.png`: how the chaos scales along the paths.** Chaotic fraction, Lyapunov exponent and stickiness against λ and E.

![Truncation order (distance)](../figures/05_origin_of_chaos/toda_to_hh_order__distance.png)

![Truncation order (fractional)](../figures/05_origin_of_chaos/toda_to_hh_order__fractional.png)

![Truncation order (vs_energy)](../figures/05_origin_of_chaos/toda_to_hh_order__vs_energy.png)

**`figures/05_origin_of_chaos/toda_to_hh_order__{distance,fractional,vs_energy}.png`: is the distance from Toda what matters?**
- No. Potentials equally far from Toda can be fully regular or strongly chaotic.
- That pointed to the angular split as the sharper test.

### 7.2 Path 2: the angular channels of Δ

Δ was split exactly into three parts:
- its central part $D_0$;
- its $\sin3\theta$ part $D_3$;
- its higher harmonics $D_{6+}$.

Each part was switched on in Toda, or off in HH (`scripts/harmonic_channels.py`). Results:
- **The central part decides.** Toda's central confinement combined with HH's anisotropy shows no chaos up to E = 0.15.
- Weakening Toda's confinement creates chaos (14–32%) before the potential becomes unbound.
- The anisotropic parts alone, added to Toda, create no chaos.
- The 6-fold and higher harmonics are secondary. Removing them takes HH from 57% to 40% chaotic at E = 0.125.

![Harmonic channels](../figures/05_origin_of_chaos/harmonic_channels.png)

**`figures/05_origin_of_chaos/harmonic_channels.png`: which angular part of Δ makes HH chaotic?** Chaotic fraction against E, with each channel switched on (in Toda) or off (in HH).

![Harmonic channel maps (hh_minus)](../figures/05_origin_of_chaos/harmonic_channels_maps__hh_minus.png)

![Harmonic channel maps (toda_plus)](../figures/05_origin_of_chaos/harmonic_channels_maps__toda_plus.png)

**`figures/05_origin_of_chaos/harmonic_channels_maps__{hh_minus,toda_plus}.png`: the channel potentials' chaos maps.** Same colour scale as the HH chaos maps.

### 7.3 Why the central part matters: the twist test

**The first reading, and why it was wrong.** My first reading was that Toda's stiff central part adds twist, and twist detunes resonances. This was tested on 96 (potential, energy) pairs, and it is wrong in direction.

**The quantity that matters is $\rho_\text{loop}$,** the rotation number at the loop orbit.
- The tori run from ρ = 0 (the resonant torus) to $\rho_\text{loop}$, so $\rho_\text{loop}$ is the span of rotation numbers available on the energy surface.
- A resonance at $\rho=1/q$ can only exist if $1/q$ lies inside that span.
- Fourier strengths fall steeply with $q$.
- So a narrow span admits only weak, high-order resonances, while a wide span admits strong low-order ones.

**Results.**
- **A sharp threshold.**
  - No potential with $\rho_\text{loop}<0.19$ has a chaotic fraction above 10⁻³.
  - Every potential with $\rho_\text{loop}>0.27$ has more than 9%.
  - In between, around 1/5 and 1/4, the strength of the anisotropy decides.
- **Toda's span is narrow; HH's is wide.**
  - Toda: 0.083–0.132.
  - HH: 0.198 at E = 1/12 and 0.325 at E = 0.125.

**The mechanism.** Take a potential $\tfrac12r^2+c_3r^3\sin3\theta+c_4r^4$. Two terms drive the precession, with opposite signs:
- the cubic term, at second order, proportional to $c_3^2E$;
- the quartic term, at first order, proportional to $-c_4E$.

Toda has $c_4/c_3^2=(1/2)/(1/3)^2=4.5$, so its quartic term cancels most of the cubic precession. HH has $c_4=0$, so nothing cancels it.

![Twist test](../figures/05_origin_of_chaos/twist_test.png)

**`figures/05_origin_of_chaos/twist_test.png`: what decides the chaos.**
- Each point is one potential at one energy (colour = E).
- **Left:** chaotic fraction against $\rho_\text{loop}$, with 1/5, 1/4 and 1/3 marked. The threshold is sharp.
- **Right:** chaotic fraction against the anisotropy size ε. There is no threshold: Toda itself has ε = 0.40–0.67 and no chaos.

### 7.4 Can Toda be bent to carry HH's frequencies?

**Not as a potential.**
- Every rescaled Toda $\Phi_T(a\mathbf x)/a^2$ has the same $c_4/c_3^2=4.5$.
- Matching HH's span would need $a^2\approx4$–11.
- That would come with an anisotropy 2–3.4× HH's.

**In action space, yes.** Any function of Toda's actions alone is integrable. So the natural "Toda with HH's frequencies" is

$$H_\text{ref}(J)=H_T+h_0+\bar H_2,\qquad \bar H_2=-\tfrac12\sum_{k\ne0}k\cdot\partial_J\!\left(\frac{|h_k|^2}{k\cdot\Omega}\right),$$

the first- and second-order averages of Δ (`scripts/second_order.py`).

![Second-order average (loop)](../figures/05_origin_of_chaos/second_order__loop.png)

![Second-order average (triple)](../figures/05_origin_of_chaos/second_order__triple.png)

**`figures/05_origin_of_chaos/second_order__{loop,triple}.png`: the second-order average.**
- It halves every frequency error: loop rotation number, rotation profile, chain location.
- It does not fix the triple-orbit residues.
- Lesson: frequencies were not the real problem. Resonance *strengths* were.

---

## 8. A better integrable starting point

*Detail: [sections/better_reference.md](sections/better_reference.md).*

**The question you asked:** is there an integrable system that matches HH's structure better than a Taylor-matched Toda?

### 8.1 Which integrable systems exist

**In the plane.**
- Integrable Hamiltonians of the form $\tfrac12p^2+\Phi$ are rare: separable potentials, a few polynomial classes, and the exponential (Toda-type) classes.
- With HH's 3-fold symmetry, only two remain: central potentials, and the A₂ Toda family $\kappa\Phi_T(a\mathbf x)$.

**From a higher dimension.**
- Folding an integrable higher-dimensional Toda lattice onto a symmetric plane gives the other rank-2 affine Toda systems: C₂⁽¹⁾, D₃⁽²⁾, A₄⁽²⁾, G₂⁽¹⁾ and D₄⁽³⁾.
- `scripts/affine_toda_fit.py` builds each from its affine Cartan matrix. It fits each to HH with free scale, strength, rotation, translation and constant.
- **Result:** all of them miss HH by 13–18% of E; A₂ Toda misses by 2–6%.
- **The reason is structural.** Their two linear frequencies are in ratio 1.41–1.93. HH's 1:1 resonance needs an isotropic quadratic term, which only the A₂ lattice has.

### 8.2 Choosing the member: the exact rescaling

So the base is the two-parameter family $\kappa\Phi_T(a\mathbf x)$. The rescaling

$$x=X/a,\qquad p=\sqrt\kappa\,P,\qquad \tau=a\sqrt\kappa\,t$$

turns HH into Toda + Δ″ in Toda's own variables:

$$\Delta''(X)=\frac{\Phi_{HH}(X/a)}{\kappa}-\Phi_T(X),\qquad\text{at energy } E/\kappa .$$

Two consequences:
- All the Toda machinery is reused unchanged.
- Residues and rotation numbers do not change under the rescaling, so the predictions compare directly with HH.

Four ways of choosing the reference were compared:

| Criterion | Member at E = 1/12 | What it optimises |
|---|---|---|
| Taylor (plain Toda) | a = 1, κ = 1 | HH = Toda + O(r⁴) |
| **Structural** | **a = 1.15, κ = 0.60** | rms of HH − member over the energy-allowed region, with uniform weight. Uniform weight over the allowed region is exactly how the microcanonical ensemble weights positions. The mismatch is 3.6–3.8× smaller than plain Toda's. |
| Torus deformation | a = 1.11, κ = 0.68 | rms of J′ − J (the non-resonant part of Δ″) |
| Fitted H₀(J) | not a potential | $H_T+h_0+\bar H_2+c(J)$, with $c$ fitted to HH's measured frequencies on 190–270 tori per energy |

**Code.**
- `scripts/toda_family_fit.py` refits the structural member at each energy.
- `scripts/structural_toda.py` runs the whole first-order theory about it.

### 8.3 Results

Error against HH at E = 1/12 / 0.105 / 0.125 (`results/reference_comparison.txt`). The chain width is at E = 0.105 / 0.125.

| Reference | loop ρ | stable triple R | unstable triple R | triple period | 1/5 chain width |
|---|---|---|---|---|---|
| oscillator N = 10 | −0.8 / −2.3 / −5.7% | −3 / −9 / −16% | +2 / +3 / +3% | −0.0 / −0.3 / −0.9% | cannot exist |
| Toda, 1st order | −13 / −18 / −25% | −61 / −71 / −77% | −47 / −55 / −61% | −4 / −7 / −11% | −97 / −91% |
| Toda + 2nd-order average | −5 / −9 / −14% | −57 / −67 / −74% | −41 / −48 / −53% | −2 / −5 / −8% | — |
| Toda with HH's frequencies | fitted | −58 / −67 / −73% | −43 / −49 / −52% | −2 / −3 / −7% | −19 / −62% |
| **structural, 1st order** | **−2.3 / −3.6 / −5.9%** | −25 / −34 / −42% | +6 / +14 / +28% | −2 / −4 / −7% | −77 / −55% |
| deformation-optimal | −4 / −8 / −14% | −35 / −51 / −62% | −9 / −19 / −29% | −3 / −5 / −8% | −87 / −78% |
| **structural, 2nd order + full resonance** (§10) | −1.3 / −2.2 / −4.1% | −7 / −15 / −22% | +0.4 / +1.7 / +7.8% | −0.7 / −1.7 / −3.6% | −36 / +15% |

What the table shows:
- **Fitting the potential where the orbits go beats matching the Taylor series.** The structural member cuts plain Toda's errors 3–6×.
- **Frequencies alone are not the issue.**
  - Giving Toda HH's exact frequencies barely helps.
  - The gain comes from a smaller perturbation, which gives the right resonance strengths.
- **Torus deformation is the wrong target.** Minimising it gives a member closer to plain Toda, and that member predicts worse.

![Reference comparison](../figures/06_structural_member/reference_comparison.png)

**`figures/06_structural_member/reference_comparison.png`: which integrable starting point predicts HH best?**
- Black is HH; each coloured curve is one perturbation theory.
- **Panels:**
  - loop rotation number;
  - stable and unstable triple residues;
  - triple-orbit period;
  - 1/5 chain width (log scale).
- **What it shows:**
  - The dark green curve (structural member, 2nd order) tracks HH most closely on the chain width and the unstable residue.
  - The oscillator at N = 8–10 (blue) still leads on the stable residue and the period at high E.

---

## 9. Predicting where HH becomes chaotic

### 9.1 Chirikov overlap (`scripts/chirikov_overlap.py`)

Each first-order resonance is treated as a pendulum:
- the triple island (0,3), at ρ = 0;
- the loop chains $(1,k_2)$, at $\rho=1/(1-k_2)$.

Each zone's half-width in rotation-number units is

$$w=2\sqrt{2G|h_K|}\,\left|\frac{d\rho}{d(K\cdot\bar\Omega)}\right|,$$

and two neighbours overlap with $s=(w_1+w_2)/\Delta\rho$.

Two versions are reported:
- **$s_\text{max}$**: the largest $s$ over all neighbouring pairs;
- **$s_\text{main}$**: the triple island and the 1/5 chain only.

| Prediction | E where s = 2/3 | E where s = 1 |
|---|---|---|
| **structural member, all resonances** | **0.099** | **0.110** |
| structural member, triple + 1/5 | 0.111 | 0.135 |
| plain Toda, all resonances | 0.135 | > 0.145 |
| plain Toda, triple + 1/5 | never | never |
| oscillator normal form | never | never |

**Reading the table.** HH is measured 10% chaotic at E = 0.100 and 30% at E = 0.113.
- The structural member predicts the onset where it happens.
- Plain Toda predicts it too late.
- The truncated oscillator theory has no competing resonances, so it cannot predict the onset at all.

![Chirikov overlap](../figures/06_structural_member/chirikov_overlap.png)

**`figures/06_structural_member/chirikov_overlap.png`: predicted overlap against energy.** The first version, on the coarse energy grid.

### 9.2 Dense energy grid and the effective threshold (`scripts/chirikov_dense.py`)

The structural member was refitted, and its tori rebuilt, at 14 energies.

**Effective threshold:** the predicted $s$ at the energy where HH is actually 10%, 30% or 50% chaotic.

| Prediction | at 10% chaos | at 30% | at 50% |
|---|---|---|---|
| structural, $s_\text{max}$ | 0.84 | 1.04 | 1.20 |
| structural, triple + 1/5, first order | 0.54 | 0.69 | 0.81 |
| **structural, triple + 1/5, second order** (§10) | **0.59** | **0.78** | **0.94** |
| plain Toda, $s_\text{max}$ | 0.28 | 0.41 | 0.46 |

**What this means.**
- The structural member's thresholds fall in Chirikov's standard range of 2/3 to 1. Its resonance widths are therefore the right size.
- Plain Toda would need a threshold of 0.3–0.45. That is another way of saying its widths are 2–3× too small.

![Chirikov dense](../figures/06_structural_member/chirikov_dense.png)

**`figures/06_structural_member/chirikov_dense.png`: overlap and HH's chaos.**
- **(a)** Predicted overlap against E. HH's measured chaotic fraction is shaded grey (right axis).
  - The jump in $s_\text{max}$ at E = 0.145 is a thin new chain (1/11) entering next to the triple island.
- **(b)** HH's chaotic fraction against the predicted $s$. The grey band is Chirikov's 2/3–1 range.
  - The green curves rise through the band.
  - The red curves rise far to its left.

### 9.3 How much survives: the loop-island area (`scripts/chaotic_fraction.py`)

The next question: does the theory predict not just *when* chaos starts but *how much* of phase space it takes?

**Converting rotation numbers to area.**
- On the section, a Toda torus around the loop orbit encloses area $2\pi(J_1-J_2)$.
- The whole section has area $2\pi J_1(u=0)$.
- So the tori beyond u cover the fraction
  $$f(u)=1-\frac{2(J_1-J_2)}{J_1(0)}.$$

**Why the simplest model fails.** A one-dimensional "chaotic band between resonance zones" model does not work. The triple resonance is so wide (40–60% of the rotation-number range) that the thin 1/8 and 1/11 chains sit inside it.

**What the overlap model can predict is where tori survive.** Resonance zones attached to the triple island through overlap form a cluster. The prediction is the area beyond that cluster's outer edge, which is where the loop islands live.

![Chaotic fraction](../figures/06_structural_member/chaotic_fraction.png)

**`figures/06_structural_member/chaotic_fraction.png`: surviving loop islands.**
- Black: HH's measured loop-island area, both senses of rotation.
- Green: the structural member, with first-order widths.
- Red: plain Toda.
- The structural member gets the level at onset and the downward trend.
- Plain Toda predicts almost no erosion.
- HH erodes faster than this first-order prediction.

**With second-order 1/5 widths (§10)** the 1/5 chain joins the cluster from E ≈ 0.13:

| E | 0.115 | 0.125 | 0.135 | 0.145 |
|---|---|---|---|---|
| predicted, 2nd-order chains | 0.45 | 0.40 | 0.21 | 0.21 |
| HH measured | 0.55 | 0.32 | 0.27 | 0.18 |

The remaining mismatch comes from the cluster model treating each chain as all-or-nothing. A chain is either in the cluster or not, so the prediction jumps where HH erodes gradually.

---

## 10. Second-order theory about the structural member

### 10.1 The second-order resonant correction

The Lie transform that removes the non-resonant terms also feeds the resonant harmonic at second order:

$$C_K=\tfrac12\sum_{k+k'=K}\Big[(k\cdot\partial_JW_{k'})\,h_k-(k'\cdot\partial_Jh_k)\,W_{k'}\Big],\qquad W_k=\frac{h_k}{k\cdot\Omega}.$$

- The sum runs over pairs of non-resonant harmonics that add up to $K$.
- The angle origin lies on the Lagrangian surface $x=0,\ p_y=0$. The $J$-derivatives of the complex $h_k$ are therefore canonical, and the phases are meaningful.
- **Code:** `scripts/second_order_resonant.py`, then vectorised over the whole torus grid in `scripts/second_order_full.py`.

**Results.**
- **Plain Toda.**
  - $h_{03}$ is anomalously small at first order.
  - The correction is large and in phase: $|h+C|/|h|$ = 1.22 rising to 1.69 from E = 0.03 to 0.125.
  - This matches an independent estimate from HH's measured island: 1.21× and 1.75×.
- **Structural member.** The correction is only +4–9%: its first order already captures the triple resonance's strength.

### 10.2 The stable/unstable asymmetry: the full one-resonance Hamiltonian

**The problem.**
- HH's stable triple orbit has a larger residue than its unstable partner: $R_s/|R_u|$ = 1.30–1.52.
- Any pendulum model gives ≈ 1.
- A (0,6) harmonic could split them, but second order generates far too little of it.

**The fix.** Keep the dependence on the actions that the pendulum freezes:

$$H(J,\psi)=\bar H(J)+2|h_{(0,3)}(J)|\cos\psi .$$

**Why this splits the two orbits.**
- By the mirror symmetry u → −u, both fixed points (cos ψ = −1 and +1) lie exactly at u = 0.
- Each is fixed by the energy condition alone.
- The ±2|h| term therefore places the two orbits at *different Toda energies*. Each gets its own fast frequency, period and curvature, and that is the asymmetry.
- **Code:** `scripts/asymmetric_resonance.py`.

**Results.** Error in the stable / unstable residue:

| E | structural, 2nd order | oscillator N = 8 | oscillator N = 10 |
|---|---|---|---|
| 0.03 | **−0.5 / −0.3%** | +3.8 / +3.7% | +4.5 / +4.4% |
| 1/12 | −7.4 / **+0.4%** | −7.6 / −1.5% | **−3.1** / +2.0% |
| 0.105 | −14.9 / **+1.7%** | −14.7 / −2.2% | **−8.5** / +2.6% |
| 0.125 | −22.5 / +7.8% | −22.5 / −2.8% | **−15.5 / +2.7%** |

**What this shows.**
- At second order the structural member ties oscillator N = 8 on the triple orbits.
- It beats N = 10 at low E, and on the unstable residue up to E = 0.105.
- It is essentially exact on the unstable residue through the onset of chaos: −0.1302 vs −0.1302 at E = 1/12.
- N = 10 keeps the lead on the stable residue and period at E ≥ 1/12.

### 10.3 The 1/5 chain, re-measured

**Why the measurement was revisited.**
- Second order makes the 1/5 chain about 2.7× wider than first order. The reason is that $|h_{(1,-4)}|$ is itself tiny, the same mechanism as $h_{03}$ in plain Toda.
- That disagreed with the old HH measurement, so the measurement was checked.

**What was wrong with the old measurement.** It took the jump in ρ along $p_y=0$. That line crosses the chain's X-points, where the islands have zero width.

**The new measurement (`scripts/chain_width_hh.py`).**
1. Launch orbits along 36 rays from the loop centre.
2. Inside an island, ρ = 1/5 exactly, so each island shows up as a plateau along a ray.
3. The widest plateau, on the ray through the island centre, times the slope dρ/dr of the surrounding tori, gives the width in rotation-number units. This is defined exactly as in the theory.

| E | 0.100 | 0.105 | 0.110 | 0.115 | 0.120 | 0.125 |
|---|---|---|---|---|---|---|
| HH width through island centres (×10⁻²) | 2.2 | 3.7 | 4.9 | 5.5 | 5.8 | 5.8 |
| **structural 2nd order / HH** | **0.72** | **0.64** | **0.67** | **0.77** | **0.92** | **1.15** |
| structural 1st order / HH | 0.25 | 0.23 | 0.25 | 0.29 | 0.35 | 0.45 |

**Reading.**
- Second order matches HH to 10–35%.
- First order is 2–4× too narrow; plain Toda is about 40× too narrow.
- The earlier claim that first order matched "to 20–30%" was two errors cancelling, and it has been retracted everywhere.
- One small caveat: if none of the 36 rays (10° apart) passes exactly through an island centre, HH's width is slightly underestimated.

### 10.4 The 1/4 and 1/3 chains: ruled out

**The hypothesis.** HH's faster loop-island erosion might come from 1/4 and 1/3 chains missing from the list of zones.

**Why they are weak.**
- The selection rule forbids (1,−3), (1,−2) and (2,−4).
- So these chains can only come from the third harmonics: (3,−9) for 1/4 and (3,−6) for 1/3.

**The test.** `scripts/chains_second_order.py` computes them at second order. Their half-widths are ≤ 1.4×10⁻⁴, about 400× narrower than the 1/5 chain. They are negligible.

![Second order full](../figures/06_structural_member/second_order_full.png)

**`figures/06_structural_member/second_order_full.png`: second-order theory about the structural member.**
- **(a) Triple-orbit residues.**
  - Black: HH. Light green: first order. Dark green: second order with the action-dependent correction $C(J)$.
  - The unstable branch (dashed) matches almost exactly.
- **(b) 1/5 chain width.** HH, measured through the island centres (black), lies on the second-order curve, well above first order.
- **(c) HH's chaotic fraction against $s_\text{main}$.** Second order sits more centrally in the Chirikov band (grey).

---

## 11. Robustness checks

### 11.1 Integral conservation

The structural member's improved action $J_1'$ was computed on exact tori at about 2,100 section nodes per energy (about 2.5 h on 14 processes). It was scored exactly like the others. Median score, lower is better:

| E | 1/12 | 0.105 | 0.125 | 0.145 | 0.163 |
|---|---|---|---|---|---|
| oscillator N = 8 | 0.018 | 0.031 | 0.034 | **0.036** | **0.017** |
| oscillator N = 10 | **0.009** | 0.026 | 0.034 | 0.055 | 0.023 |
| plain Toda $J_1'$ | 0.057 | 0.069 | 0.067 | 0.064 | 0.18 |
| **structural $J_1'$** | 0.014 | **0.025** | **0.029** | 0.044 | 0.053 |

**Reading.**
- The structural member's integral is the best of all at E = 0.105–0.125, where the chaotic sea is growing.
- It is 2–4× better than plain Toda at every energy.
- Overall, first order about the structural member performs like oscillator orders 8–10.

**Why no second-order integral.** It would cost about 2.5 h more compute. It would only refine a ranking that the sensitivity check below shows is not robust anyway.

### 11.2 Sensitivity to the choice of member (`scripts/sensitivity_members.py`)

At E = 1/12, 0.105 and 0.125, $a$ and κ were each perturbed by ±5%, one at a time. Tori were rebuilt, and every first-order prediction recomputed.

| Quantity | a ± 5% | κ ± 5% |
|---|---|---|
| potential mismatch | × 2.0–2.2 | × 1.1–1.3 |
| loop rotation number | ± 5–7% | ± 2–3% |
| stable triple residue | ± 11–13% | ± 7–9% |
| unstable triple residue | ± 11–20% | ± 9–11% |
| 1/5 chain width | ± 15–30% | ± 10–17% |
| Chirikov $s_\text{max}$ | ± 7% | ± 4% |

**What is robust.**
- The improvement over plain Toda: plain Toda's errors are 3–6× this spread.
- The predicted chaos onset: s = 1 falls between E ≈ 0.105 and 0.115.

**What is not robust.** The fine ranking against oscillator orders 8–10.

**No nearby member is better on everything.**
- Smaller $a$ helps the stable residue but hurts the unstable one; larger $a$ does the reverse.
- The potential-fit member sits near the balance point, even though it was chosen without using any of HH's dynamics.

### 11.3 One integrable Hamiltonian, not a family (`scripts/single_hamiltonian.py`)

**The worry.** The member is fitted separately at each energy. Is the reference then really one integrable system, or a different system on each energy shell?

**The construction.** The fitted parameters $a(E)$, $\kappa(E)$ and $c(E)$ vary smoothly with E. Define $E(z)$ at each phase-space point $z$ implicitly by

$$\tfrac12p^2+\kappa(E)\,\Phi_T\big(a(E)\,x\big)+c(E)=E .$$

Write $\Psi(z,E)=\tfrac12p^2+\kappa(E)\Phi_T(a(E)x)+c(E)-E$, so that $E(z)$ is the solution of $\Psi=0$. Differentiating with respect to E gives

$$\partial_E\Psi=-P,\qquad P=1-c'-\kappa'\,\Phi_T(ax)-a'\kappa\,x\cdot\nabla\Phi_T(ax).$$

**The argument.** If $P>0$ everywhere, then:
1. $E(z)$ is single-valued and smooth.
2. Its level sets are the members' energy shells.
3. Each shell is foliated by that member's Lagrangian tori.
4. Functions that are constant on the leaves of a Lagrangian foliation Poisson-commute.

So $H_\text{ref}=E(z)$ is exactly integrable on all of phase space.

**The check.** P's minimum is 0.89 at E = 0.03, 0.76 at E = 0.125 and 0.45 at E = 0.163. The condition $P>0$ holds for 0.03 ≤ E ≤ 0.163.

**What changes.** $H_\text{ref}$'s flow is the member's flow slowed down by the factor $1/P$.
- **Identical:** the tori, and all frequency *ratios*. That covers rotation numbers, residues, resonance locations and overlaps.
- **Different:** first-order averages taken in $H_\text{ref}$'s own angles are reweighted by P. P varies over a shell by:
  - 3–7% at low E;
  - 11–17% around the chaos onset;
  - 27–41% at E ≥ 0.145.

---

## 12. The chaotic sea: stickiness and statistics

*Side study. Detail: [sections/stickiness.md](sections/stickiness.md).*

**Your hypothesis.**
- As E rises, resonances overlap more.
- The cantori around islands (partial barriers left behind by broken tori) should then leak more.
- So chaotic orbits should get stuck less.

**Method.**
- 16 long orbits per energy, each 10⁵ time units (about 15,000 section crossings each).
- Scripts: `scripts/make_data.py`, `stickiness.py`, `poisson_counts.py`, `sticky_attribution.py`, `orbit_gallery.py`.
- Times are measured in Lyapunov times, the natural clock of the chaotic sea. This removes the effect of the clock simply running faster at high E.

**Results.**
- **Trapping times have power-law tails at every energy.** That is the signature of islands surrounded by smaller islands, without end.
- **Section counts are Poisson in the bulk of the sea.** The dispersion index (variance / mean) is ≈ 1 there. It is above 1 at island edges, where stickiness correlates successive visits.
- **The stickiness rise at E = 0.163 comes from period-2 islands.** These islands are created when both loop orbits period-double. The rise does not come from the triple orbit, as first suspected.

![Stickiness (lyapunov)](../figures/08_stickiness/stickiness__lyapunov.png)

![Stickiness (trapping)](../figures/08_stickiness/stickiness__trapping.png)

**`figures/08_stickiness/stickiness__{lyapunov,trapping}.png`: stickiness against energy.** Trapping-time distributions (colour = E) and summary measures. Panel (d) is in Lyapunov-time units.

![Sticky zones](../figures/08_stickiness/sticky_zones.png)

**`figures/08_stickiness/sticky_zones.png`: where traps happen.** Section points of long trapping episodes, drawn over the island map.

![Sticky attribution](../figures/08_stickiness/sticky_attribution.png)

**`figures/08_stickiness/sticky_attribution.png`: which islands cause the E = 0.163 rise?** Traps attributed to island families. The period-2 islands dominate.

![Poisson summary](../figures/08_stickiness/poisson_summary.png)

**`figures/08_stickiness/poisson_summary.png`: are the sea's counts Poisson?** Dispersion index against thinning and energy.

![Poisson maps](../figures/08_stickiness/poisson_maps.png)

**`figures/08_stickiness/poisson_maps.png`: where they are not.** The local dispersion is high only along island edges.

![Orbit gallery 0.125 (chaotic)](../figures/08_stickiness/orbit_gallery_E0.125__chaotic.png)

![Orbit gallery 0.125 (regular)](../figures/08_stickiness/orbit_gallery_E0.125__regular.png)

**`figures/08_stickiness/orbit_gallery_E0.125__{chaotic,regular}.png`: orbits in real space at E = 0.125.** Regular, sticky and chaotic orbits side by side.

![Orbit gallery 0.155 (chaotic)](../figures/08_stickiness/orbit_gallery_E0.155__chaotic.png)

![Orbit gallery 0.155 (regular)](../figures/08_stickiness/orbit_gallery_E0.155__regular.png)

**`figures/08_stickiness/orbit_gallery_E0.155__{chaotic,regular}.png`: the same at E = 0.155.**

Interactive viewers:
- `explorer/index.html`: click on the section and see the orbit in real space.
- `explorer3d/index.html`: trapped and resonance-hopping orbits in 3D.

---

## 13. Corrections and dead ends

Each of these changed a stated result at some point. All are fixed in the docs and in PLAN.md.

| What was claimed | What is true | Where |
|---|---|---|
| "Toda's twist detunes resonances" | Wrong in direction: the frequency span, not the twist, decides | §7.3 |
| HH's 1/5 chain width (measured along $p_y=0$) | ~6× too small: the line crosses the X-points. First order's apparent 20–30% agreement was two errors cancelling | §10.3 |
| The 1/4 and 1/3 chains cause the extra loop-island erosion | They are ~400× too weak | §10.4 |
| "The stable/unstable asymmetry is beyond any pendulum model" | Captured by the full one-resonance Hamiltonian | §10.2 |
| The first integral comparison | Needed exact Toda tori at the section nodes and a fairer normalisation | §6.2 |
| Stickiness at E = 0.163 comes from the triple orbit | It comes from the period-2 islands | §12 |
| Affine Toda code | The null vector came from the wrong matrix, and two system names were swapped. Both were fixed before the results quoted | §8.1 |
| toda.pdf's frequency formula | It gives $2\pi/T_i$, not $\Omega_i$ | §4.2 |

**Dead ends.**
- **A one-dimensional "chaotic band" area model.** The triple zone swallows the thin chains (§9.3).
- **A "twist-corrected" Toda potential.** It is impossible within the Toda family (§7.4).
- **Toda with HH's exact frequencies.** It barely helps (§8.3).

---

## 14. What is new, and what is still open

### 14.1 Prior work that must be cited

- Contopoulos & Polymilis (1987).
- The 1990 Physica D paper listed in [sections/literature.md](sections/literature.md).
- Birol & Hacinliyan (1995).
- Kaasalainen & Binney (1994).

Get the full texts of the two Physica D papers before claiming novelty.

### 14.2 What appears new (medium confidence)

- The per-energy structurally fitted Toda member as the reference, and the proof that the fitted family is one integrable Hamiltonian.
- The threshold in rotation-number span ($\rho_\text{loop}\approx0.19$), and the $c_4/c_3^2$ cancellation that explains why Toda's quartic term suppresses chaos.
- The full one-resonance explanation of the triple orbits' stable/unstable asymmetry.
- A chaos-onset prediction that lands in Chirikov's standard range.

### 14.3 Limitations

- **"Chaotic" is a finite-time SALI classification** (t = 3000). Sticky orbits and thin chaotic layers are undercounted.
- **Second order breaks down at E ≈ 0.15.** The triple island's half-width becomes larger than the range of rotation numbers available.
- **The overlap cluster model is all-or-nothing.** The predicted island area jumps where HH erodes gradually.
- **Per-shell first-order averages differ from $H_\text{ref}$'s own** by P's variation, 10–17% around the onset (§11.3).
- **Untested modules.** `gustavson.py`, `grid.py` and `sea.py` have no unit tests. They are checked indirectly through their results.

### 14.4 Possible next steps (not started)

- **The second-order approximate integral** (about 2.5 h of compute). Only worth running if a definite ranking on that test is wanted.
- **Generality tests:** generalised HH potentials, and the FPU chain.
- **Stickiness:** linking the predicted resonance structure to it.
- **A write-up** for an advisor.

---

## 15. Symbols

| Symbol | Meaning |
|---|---|
| $\Phi_{HH},\ \Phi_T$ | Hénon–Heiles and Toda potentials |
| $\Delta=\Phi_{HH}-\Phi_T$ | the perturbation |
| $\Delta''$ | the perturbation about a rescaled Toda member, in Toda's variables |
| $E$ | energy; HH orbits escape above 1/6 |
| $I$ | Hénon's second integral of Toda |
| $u=I/I_\text{max}$ | position across Toda's torus family at fixed E: ±1 the loop orbits, 0 the resonant torus |
| $J=(J_1,J_2)$, θ, Ω | Toda actions, angles and frequencies in the (fast, slow) basis |
| $h_k(J)$ | Fourier coefficient of Δ on a Toda torus; $h_0$ is the torus average |
| $\bar\Omega=\Omega+\partial h_0/\partial J$ | first-order frequencies |
| $K$ | resonance vector: (0,3) the triple orbits, (1,−4) the 1/5 loop chain |
| $G$ | twist, $K\cdot\partial\bar\Omega/\partial J\cdot K$ |
| $C_K$ | second-order correction to the resonant harmonic $h_K$ |
| $J_1'$ | first-order improved fast action (an approximate integral) |
| $G_N$ | Gustavson's integral at order N |
| $a,\ \kappa,\ c$ | scale, strength and offset of the Toda member $\kappa\Phi_T(a\mathbf x)+c$ |
| $R=(2-\mathrm{Tr}\,M)/4$ | Greene's residue |
| ρ, $\rho_\text{loop}$ | rotation number; its value at the loop orbit (the span of the torus family) |
| $s$, $s_\text{max}$, $s_\text{main}$ | Chirikov overlap: general; over all pairs; triple + 1/5 only |
| $w$ | resonance half-width in rotation-number units |
| $P$ | slow-down factor relating the fitted family to the single Hamiltonian $H_\text{ref}$ |
| SALI, χ | chaos indicator; finite-time Lyapunov exponent |

---

## 16. Code map and reproducing

**Running things.**
- **Interpreter.** Use `.venv/Scripts/python`. The system Python's newer SciPy breaks `resonances.py`.
- **Tests.** `.venv/Scripts/python -m pytest tests` runs 25 tests in about 3 minutes.
- **Caches and redrawing.** Expensive results are cached in `results/`. Most scripts redraw their figure from the cache with `--plot`; the full table of flags is in [GUIDE.md §5](GUIDE.md).

**The library, `todahh/`.**

| File | What it does |
|---|---|
| `potentials.py` | $\Phi_{HH}$, $\Phi_T$, forces, Δ, Hénon's integral $I$ |
| `fastint.py` | vectorised Yoshida-4 integrator, tangent vectors, SALI, Lyapunov exponent, section crossings |
| `grid.py` | chaos maps of the section (cached) |
| `periodic.py` | periodic orbits, monodromy, residues, continuation in energy |
| `freq.py` | NAFF frequency analysis |
| `toda_torus.py` | period-lattice tori: actions, frequencies, angle grid, $h_k$ |
| `gustavson.py` | Birkhoff–Gustavson normal form, orders 4–10 |
| `family.py`, `harmonics.py` | interpolating potentials; exact angular split of Δ |
| `plotstyle.py` | shared colour scales and figure conventions |

**The scripts, `scripts/`, grouped by section.**

| Section | Scripts |
|---|---|
| §3 Measuring HH | `phase1_demo.py`, `periodic_families.py`, `sos_compare.py` |
| §5 First-order Toda | `toda_actions.py`, `resonances.py`, `islands_compare.py`, `islands_phase.py`, `phase3_summary.py` |
| §6 Head-to-head | `compare_integrals.py`, `toda_section_nodes.py`, `stability_compare.py`, `loop_chains.py` |
| §7 Origin of the chaos | `toda_to_hh.py`, `truncation_onset.py`, `harmonic_channels.py`, `twist_test.py`, `second_order.py` |
| §8 Better reference | `toda_family_fit.py`, `structural_toda.py`, `affine_toda_fit.py`, `deformation_fit.py`, `fitted_reference.py`, `reference_comparison.py` |
| §9 Chaos onset | `chirikov_overlap.py`, `chirikov_dense.py`, `chaotic_fraction.py` |
| §10 Second order | `second_order_resonant.py`, `asymmetric_resonance.py`, `second_order_full.py`, `chain_width_hh.py`, `chains_second_order.py` |
| §11 Robustness | `sensitivity_members.py`, `single_hamiltonian.py` |
| §12 Chaotic sea | `make_data.py`, `stickiness.py`, `poisson_counts.py`, `sticky_attribution.py`, `orbit_gallery.py` |
