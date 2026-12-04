# Looking for a better integrable starting point than Toda

> **Figures (updated 2026-12-04).** The figures were moved into `figures/<folder>/`, relabelled, and some were split into several files (`<name>__<part>.png`). The current panel-by-panel reading guide is [docs/figures/06_structural_member.md](../figures/06_structural_member.md) and [docs/figures/07_resonant_reference_and_layer.md](../figures/07_resonant_reference_and_layer.md). Where this document refers to panel letters of a figure that has since been split, the figure guide is authoritative.

Scripts (all in `scripts/`):
- `toda_family_fit.py`: structural fit of the Toda family to HH.
- `structural_toda.py`: perturbation theory about any Toda member.
- `fitted_reference.py`: frequency-fitted H₀.
- `deformation_fit.py`: the torus-deformation-optimal member.
- `affine_toda_fit.py`: the other integrable Toda-type systems.
- `reference_comparison.py`: all methods head to head.
- `chirikov_overlap.py`: predicted onset of chaos.
- `second_order_resonant.py`: second-order resonant correction.

Figures: `figures/06_structural_member/reference_comparison.png`, `figures/06_structural_member/chirikov_overlap.png`.

## 1. Question

Is there an integrable starting point for HH perturbation theory that does better than both Toda (expanded so that HH = Toda + O(r⁴)) and the harmonic oscillator (Birkhoff–Gustavson)?

## 2. Which integrable systems are available

- **Natural Hamiltonians ½p² + Φ are very restricted.** The known integrable potentials fall into separable classes, polynomial classes (Hietarinta) and exponential (Toda-type) classes (Bogoyavlensky). Among these, the only ones with HH's 3-fold symmetry are central potentials and the A₂ Toda lattice with its rescalings κΦ_T(a·x).
- **Higher-dimensional systems** (option B). Folding an integrable N-particle Toda lattice onto a symmetric plane gives the other rank-2 affine Toda systems: C₂⁽¹⁾, D₃⁽²⁾, A₄⁽²⁾, G₂⁽¹⁾ and D₄⁽³⁾.
  - `affine_toda_fit.py` builds each from its affine Cartan matrix, checking the root lengths and the null vector Σnᵢαᵢ = 0.
  - It fits each to HH over the allowed region with free scale, strength, rotation, translation and constant.
  - All of them miss HH by 13–18% of E at every energy, against 2–6% for A₂ Toda.
  - The reason is structural: their two linear frequencies are in ratio 1.41–1.93. HH's 1:1 resonance requires an isotropic quadratic term, which only the 3-fold-symmetric A₂ lattice has.
- **The usable family** is therefore Toda with two free parameters, (a, κ). The choice is which member to use, and that is where the criterion matters.

## 3. Choosing the member: three criteria

All three reuse the Toda machinery through an exact rescaling. With $x=X/a$, $p=\sqrt\kappa P$ and $\tau=a\sqrt\kappa\,t$, HH becomes Toda + Δ″ in Toda's own variables, with Δ″(X) = Φ_HH(X/a)/κ − Φ_T(X), at energy E/κ. Residues and rotation numbers are unchanged by the rescaling.

| Criterion | Member at E = 1/12 | What it optimises |
|---|---|---|
| Taylor (plain Toda) | a = κ = 1 | HH = Toda + O(r⁴) |
| **Structural (potential fit)** | a = 1.15, κ = 0.60 | rms of HH − member over the allowed region (uniform weight = microcanonical measure), 3.6–3.8× smaller than plain Toda |
| Torus deformation (option C) | a = 1.11, κ = 0.68 | rms of J′ − J relative to J₁ (non-resonant part of Δ″) |

A fourth, non-potential reference ("Toda with HH's frequencies") was also tested. It is an integrable H(J) = H_T + h₀ + H̄₂ + c(J), with c fitted to HH's measured frequencies on 190–270 regular tori per energy.

## 4. Results (`results/reference_comparison.txt`)

Error against HH at E = 1/12 / 0.105 / 0.125:

| | loop ρ | stable triple R | unstable triple R | triple period | 1/5 chain width |
|---|---|---|---|---|---|
| oscillator N = 10 | −0.8 / −2.3 / −5.7% | −3 / −9 / −16% | +2 / +3 / +3% | −0.0 / −0.3 / −0.9% | none (cannot exist) |
| Toda 1st order | −13 / −18 / −25% | −61 / −71 / −77% | −47 / −55 / −61% | −4 / −7 / −11% | −97 / −91% |
| Toda + 2nd-order average | −5 / −9 / −14% | −57 / −67 / −74% | −41 / −48 / −53% | −2 / −5 / −8% | — |
| Toda with HH's frequencies | fitted | −58 / −67 / −73% | −43 / −49 / −52% | −2 / −3 / −7% | −19 / −62% |
| **structural member, 1st order** | **−2.3 / −3.6 / −5.9%** | −25 / −34 / −42% | +6 / +14 / +28% | −2 / −4 / −7% | −77 / −55% |
| deformation-optimal member | −4 / −8 / −14% | −35 / −51 / −62% | −9 / −19 / −29% | −3 / −5 / −8% | −87 / −78% |

What the table shows:
- **Matching the potential where the orbits go beats matching the Taylor series.** The structural member cuts plain Toda's errors 3–6×. (Chain widths: first order is 2–4× too narrow; second order gets them to 15–35%, §6.2.) At first order its loop rotation number equals the order-10 oscillator theory's at E ≥ 0.105, and beats it at 0.145 (−13% vs −16%).
- **Frequencies alone are not the issue.** Giving Toda HH's exact frequencies barely helps. The gain comes from the smaller perturbation, which gives the right resonance strengths.
- **Torus deformation is the wrong target.** Minimising it (option C) gives a member closer to a = 1 that predicts worse than the structural one.

## 5. Predicting where chaos appears (`chirikov_overlap.py`)

Each first-order resonance (the triple island (0,3) at ρ = 0, and the loop chains (1, k₂) at ρ = 1/(1 − k₂)) is a pendulum. Its half-width in rotation-number units is $w=2\sqrt{2G|h_K|}\,|d\rho/d(K\cdot\bar\Omega)|$. The Chirikov parameter of neighbours is s = (w₁ + w₂)/Δρ.

| Prediction | s = 2/3 at E | s = 1 at E |
|---|---|---|
| structural member, all resonances | 0.099 | 0.110 |
| structural member, (0,3) and 1/5 only | 0.111 | 0.135 |
| Toda, all resonances | 0.135 | > 0.145 |
| Toda, (0,3) and 1/5 only | never | never |
| oscillator normal form | never (no competing resonances) | never |

HH's measured chaotic fraction reaches 10% at E = 0.100, 30% at 0.113 and 50% at 0.122.
- The structural member predicts the onset of large-scale chaos where it happens.
- Plain Toda predicts it too late.
- The truncated oscillator normal form cannot predict it at all.

This answers the project's original question for the structural reference: it explains where HH's chaos comes from (the triple-orbit island reaching the loop chains).

Caveat: with all resonances, the largest s at E ≥ 0.105 comes from the triple island reaching very thin high-order chains (1/8, 1/11). That is why the two-resonance version is also reported; it gives the same ordering, shifted to higher E.

### 5.1 Dense energy grid and the effective threshold (`chirikov_dense.py`, `figures/06_structural_member/chirikov_dense.png`)

The structural member was refitted and its tori built at 14 energies, E = 1/12, 0.09, 0.095, …, 0.15 (60 new rows of tori; `results/chirikov_dense.txt`).
- **The two measures behave differently with energy.**
  - s_main (triple island + 1/5 chain) rises smoothly: 0.39 → 1.27.
  - s_max rises from 0 (E = 1/12) to 0.77 at 0.095, then smoothly to 1.56 at 0.14. It jumps at E = 0.145, where a new thin chain (1,−10) at ρ = 1/11 enters next to the triple island.
- **Effective threshold.** This is the predicted s at the energy where HH is actually 10 / 30 / 50% chaotic:

| | 10% | 30% | 50% |
|---|---|---|---|
| structural, s_max | 0.84 | 1.04 | 1.20 |
| structural, triple + 1/5 only | 0.54 | 0.69 | 0.81 |
| plain Toda, s_max | 0.28 | 0.41 | 0.46 |
| plain Toda, triple + 1/5 only | 0.35 | 0.41 | 0.46 |

- **Reading.**
  - With the structural member, widespread chaos sets in at s ≈ 0.7–1. That is the standard Chirikov range: 1 for the bare criterion, ≈ 2/3 empirically, because of thin chains and separatrix layers neglected in the pair overlap. So the resonance widths it predicts are the right size.
  - Plain Toda would need a threshold of ≈ 0.3–0.45, which says its widths are about 2–3× too small. That is consistent with its −61 to −77% residue errors.
- **Caveats.**
  - The jump at E = 0.145 shows that s_max depends on which thin chains exist.
  - HH's chaotic fraction is a finite-time (t = 3000) SALI measure interpolated from 15 energies.

### 5.2 How much survives: loop-island area (`chaotic_fraction.py`, `figures/06_structural_member/chaotic_fraction.png`)

**Converting rotation numbers to area.** On the section, the curve of a Toda torus u around the loop orbit encloses area 2π(J₁ − J₂). The whole section is 2πJ₁(u = 0) (checked to 0.1%). So tori with |u′| < u cover the fraction f(u) = 1 − 2(J₁ − J₂)(u)/J₁(0).

**Why the simplest model fails.** A 1D "chaotic band between resonance zones" fails here. The triple-orbit resonance is so wide (half-width 40–60% of the rotation-number range) that the 1/8 and 1/11 chains lie inside it.

**What the overlap model can predict:** where tori survive. That is the area beyond the outer edge of the resonance cluster attached to the triple island, where the loop islands live.

| E | HH loop islands (measured, both senses) | structural member | plain Toda |
|---|---|---|---|
| 0.115 | 0.55 | 0.49 | — |
| 0.125 | 0.32 | 0.46 | 0.63 |
| 0.135 | 0.27 | 0.42 | — |
| 0.145 | 0.18 | 0.32 | 0.55–0.61 |

(At E = 0.105 the sea is too thin to separate HH's islands, so the classification is unreliable.)

**Reading.**
- The structural member gets the magnitude at onset and the downward trend; plain Toda predicts almost no erosion.
- HH's loop islands erode faster than predicted, by 0.13–0.15 too much area at E ≥ 0.125.
- *Tested and ruled out:* HH's 1/4 and 1/3 loop chains. Even at second order their half-widths are ≤ 1.4×10⁻⁴ (`chains_second_order.py`). What does help is the second-order 1/5 width, which links the 1/5 chain into the cluster from E ≈ 0.13. The predicted loop area is then 0.45 / 0.40 / 0.21 / 0.21 at E = 0.115 / 0.125 / 0.135 / 0.145 (HH 0.55 / 0.32 / 0.27 / 0.18). The remaining mismatch comes from the all-or-nothing cluster model. The original hypothesis, kept for the record: The 3-fold selection rule allows harmonics only with k₂ − 2k₁ ≡ 0 (mod 3). Because the rule is linear it holds at every order, so these chains can only come from the weak third harmonics: (3,−9) for 1/4 and (3,−6) for 1/3, since (1,−3), (1,−2) and (2,−4) are forbidden. They are not in the first-order zone list.

## 6. Second order, resonant (`second_order_resonant.py`)

The Lie transform that removes the non-resonant terms also feeds the resonant harmonic at second order:
$$C_K=\tfrac12\sum_{k+k'=K}\big[(k\cdot\partial_JW_{k'})h_k-(k'\cdot\partial_Jh_k)W_{k'}\big],\qquad W_k=h_k/(k\cdot\Omega),$$
with $k,k'$ non-resonant ($k_1\ne0$). The angle origin lies on the Lagrangian surface $x=0,\,p_y=0$, so the J-derivatives of the complex $h_k$ are canonical.

**Plain Toda.** $h_{(0,3)}$ is anomalously small at first order: 4.7×10⁻⁶ at E = 0.03, while Δ itself is ~10⁻³. The second-order term is large and in phase: $|h+C|/|h|$ = 1.22, 1.34, 1.52, 1.61, 1.69 for E = 0.03 … 0.125.
- These agree with an independent diagnostic. HH's measured residue and island width give, through the pendulum relations ν·δp = 4|h| and ν/δp = G/2, the resonance strength HH effectively has: 1.21× and 1.75× Toda's at E = 0.03 and 1/12.
- With the correction, Toda's stable-triple residue at E = 1/12 rises from 0.068 to 0.107 (HH 0.170).

**Structural member.** The correction is only +4–9%: its first order already captures the resonance strength. At second order the triple residues at E = 1/12 are R_s = 0.140 and R_u = −0.150 (HH: 0.170, −0.130; oscillator N = 10: 0.164, −0.133).

**The remaining failure is the asymmetry between the stable and unstable triple orbits.**
- HH has R_s/|R_u| = 1.30 (1/12), 1.43 (0.105), 1.52 (0.125).
- Any pendulum about a single resonant torus gives ≈ 0.9–1. The structural member already gets their *average* right (0.145 vs 0.150 at E = 1/12).
- A (0,6) harmonic could split them, but second order generates only |h₀₆|/|h₀₃| ≈ 0.1–1%, against the ≈ 4.5% needed, and the two-harmonic pendulum still gives a ratio of 0.93.
- The split must come from terms a pendulum lacks: the fast frequency and the twist varying with the resonant angle (mixed $p\cos\varphi$ terms of the full normal form). The order-10 oscillator normal form contains these, which is why it still wins on the triple orbits' stability and period.

### 6.1 The asymmetry, resolved: the full one-resonance Hamiltonian (`asymmetric_resonance.py`)

**HH's data.** The asymmetry grows with E. The stable triple orbit both librates faster and has a longer period than the unstable one: ν_s/ν_u = 1.04, 1.17, 1.28, 1.48 and T_s/T_u = 1.003, 1.028, 1.053, 1.093 at E = 0.03, 1/12, 0.105, 0.125.

**Why the pendulum misses it.** The pendulum freezes the resonance strength and the frequencies at the resonant torus. The full one-resonance Hamiltonian keeps their action dependence:
$$H(J,\psi)=\bar H(J)+2|h_{(0,3)}(J)|\cos\psi,\qquad \bar H=H_T+h_0\,(+\bar H_2).$$
θ₁ is cyclic, so each fixed point cos ψ = c = ∓1 is a periodic orbit of HH.
- **Location.** By the mirror symmetry u → −u, which maps (J₁, J₂) → (J₁, J₁ − J₂), both fixed points lie exactly on u = 0. Each is fixed by the energy condition H = E alone. The two orbits therefore sit at *different Toda energies*: the 2|h|c term shifts them in opposite directions.
- **Fast frequency and period.** Each gets its own Ω₁ = ∂H/∂J₁, which includes 2c ∂|h|/∂J₁. Hence the periods differ.
- **Libration.** ν² = H_pp·H_ψψ, with p = J₂/3 and H_pp = 9 ∂²H/∂J₂², including the curvature of |h|.

**Results.** Error against HH (stable R / unstable R / stable period / unstable period):

| E | structural member, 2nd order + full resonance | oscillator N = 8 | oscillator N = 10 |
|---|---|---|---|
| 0.03 | **−0.5 / −0.3%** / −0.03 / −0.01% | +3.8 / +3.7% / 0.00 / 0.00% | +4.5 / +4.4% / 0.00 / 0.00% |
| 0.05 | −1.7 / −0.3% / −0.13 / −0.03% | −2.8 / −1.6% / −0.02 / +0.01% | −1.1 / −0.1% / −0.00 / −0.00% |
| 1/12 | −7.4 / **+0.4%** / −0.7 / −0.02% | −7.6 / −1.5% / −0.17 / +0.04% | **−3.1** / +2.0% / **−0.05** / −0.01% |
| 0.105 | −14.9 / **+1.7%** / −1.7 / +0.03% | −14.7 / −2.2% / −0.57 / +0.10% | **−8.5** / +2.6% / **−0.25** / −0.05% |
| 0.125 | −22.5 / +7.8% / −3.6 / +0.18% | −22.5 / −2.8% / −1.63 / +0.18% | **−15.5 / +2.7% / −0.92** / −0.14% |

- **The split is captured.** At first order the structural member's R_s/|R_u| goes from 0.92 (pendulum) to 1.19, and to 1.20 at second order; HH has 1.30 at E = 1/12.
- **Against the oscillator theory.** The structural member at second order now **ties the order-8 oscillator theory** on the triple orbits. It **beats order 10 at E ≤ 0.05 and on the unstable residue up to E = 0.105**. Order 10 keeps the lead on the stable residue and stable period at E ≥ 1/12.
- **Loop rotation number.** At second order the structural member's loop rotation number has errors −1.3 / −2.2 / −4.1 / −11.4% at E = 1/12 / 0.105 / 0.125 / 0.145. Order 10 has −0.8 / −2.3 / −5.7 / −15.6%, so the structural member is better from E = 0.105 up.
- **Caveat.** The second-order resonance correction is applied as a constant factor |h + C|/|h| from u = 0. Its own action dependence is not computed.

### 6.2 Complete second order (`second_order_full.py`, `figures/06_structural_member/second_order_full.png`)

The second-order resonant correction is now computed on the whole torus grid as a function of the actions, C₍₀,₃₎(J), and used in the full one-resonance model. The same machinery gives the 1/5 chain at second order: location from second-order frequencies, second-order twist, amplitude |h₍₁,₋₄₎ + C₍₁,₋₄₎|. Run over 13 energies, 1/12 … 0.145; at 0.15 the second-order energy surface leaves the band of tori built. The vectorised C₍₀,₃₎ reproduces the earlier single-point value exactly.

- **Triple orbits.**
  - The unstable residue is essentially exact through the onset of chaos: −0.1302 vs −0.1302 at E = 1/12, +0.8% at 0.10, +1.7% at 0.11, +6.9% at 0.125.
  - The stable residue is −7% at 1/12, −12% at 0.10 and −22% at 0.125, much as with the constant-factor version.
  - The periods are within 0.5% (stable) and 0.4% (unstable) up to E = 0.105.
- **1/5 chain.**
  - The second-order amplitude correction is large, about 2.7× the first-order width, because |h₍₁,₋₄₎| is itself tiny: the same mechanism as for h₍₀,₃₎ in plain Toda.
  - **Measured properly, HH agrees with second order** (`chain_width_hh.py`). The old HH measure (the ρ jump on the line p_y = 0) crosses the chain's X points, where the islands have zero width, and underestimates it ~6×. The new measure launches orbits on 36 rays from the loop centre; orbits inside an island have ρ = 1/5 exactly, so each island shows as a plateau. The widest plateau (the ray through the island centre) times the slope dρ/dr of the surrounding tori gives the width in rotation-number units, defined like the theory's. HH: 2.2, 3.7, 4.9, 5.5, 5.8, 5.8 ×10⁻² at E = 0.100, 0.105, 0.110, 0.115, 0.120, 0.125.
  - **Second order / HH = 0.72, 0.64, 0.67, 0.77, 0.92, 1.15.** First order / HH = 0.25, 0.23, 0.25, 0.29, 0.35, 0.45; its earlier apparent agreement with the X-point measure was a coincidence of two errors. Plain Toda is ~40× too narrow at E = 0.105.
  - HH's width is a slight underestimate if the best of the 36 rays misses the island centre (36 rays, 10° apart).
- **Overlap.** The second-order overlap s_main gives effective thresholds 0.59 / 0.78 / 0.94 at 10 / 30 / 50% chaos (first order: 0.54 / 0.69 / 0.81). Both sit in the Chirikov range 2/3–1, the second order slightly more centrally.

## 7. Integral conservation

The structural member's first-order action J₁′ was computed on exact tori at ~2,100 section nodes per energy (`toda_section_nodes.py --struct`, ~2.5 h on 14 processes). It is scored in `compare_integrals.py` exactly like the others: spread along a regular HH orbit ÷ spread between tori, median over regular orbits (lower is better); see `figures/04_toda_vs_oscillator/compare_integrals_fraction.png`.

| E | 1/12 | 0.105 | 0.125 | 0.145 | 0.163 |
|---|---|---|---|---|---|
| oscillator N = 8 | 0.018 | 0.031 | 0.034 | **0.036** | **0.017** |
| oscillator N = 10 | **0.009** | 0.026 | 0.034 | 0.055 | 0.023 |
| Toda, 1st order J₁′ | 0.057 | 0.069 | 0.067 | 0.064 | 0.18 |
| **structural member, 1st order J₁′** | 0.014 | **0.025** | **0.029** | 0.044 | 0.053 |
| fraction of regular orbits with spread < 0.03: structural / N = 10 | 1.00 / 1.00 | **0.82** / 0.66 | **0.53** / 0.33 | 0.21 / 0.17 | 0.14 / 0.96 |

- **Against plain Toda:** the structural member's integral is 2–4× better conserved, and that ratio holds at every energy.
- **Against the oscillator theory:** it is the best-conserved integral of all at E = 0.105 and 0.125, where the sea is growing. It is second to N = 10 at E = 1/12, and behind N = 8 at 0.145–0.163, where only 5–20% of the section is regular.
- **Overall:** first order about the structural member performs like the oscillator normal form at order 8–10.

## 7.1 Sensitivity to the choice of member (`sensitivity_members.py`)

At E = 1/12, 0.105 and 0.125, a and κ were perturbed by ±5% one at a time. The constant offset was refitted each time, new tori were built (72 rows), and every first-order prediction was recomputed (`results/sensitivity_members.txt`).

| | a ± 5% | κ ± 5% |
|---|---|---|
| potential mismatch | × 2.0–2.2 | × 1.1–1.3 |
| loop rotation number | ± 5–7% | ± 2–3% |
| stable triple residue | ± 11–13% | ± 7–9% |
| unstable triple residue | ± 11–20% | ± 9–11% |
| stable triple period | ± 1–2% | ± 0.5% |
| 1/5 chain width | ± 15–30% | ± 10–17% |
| Chirikov s_max | ± 7% | ± 4% |

What the scan shows:
- **Robust.**
  - The improvement over plain Toda: plain Toda is a = 1 vs 1.15 at E = 1/12, and its errors are 3–6× the spread above.
  - The predicted onset of chaos: s = 1 between E ≈ 0.105 and 0.115.
  - HH lies inside the ±5% spread for the loop rotation number, the unstable residue and the chain width.
- **Not robust.** The fine ranking against oscillator orders 8–10: ±5% in a moves the stable residue by about as much as the gap between them.
- **No nearby member is uniformly better.** Smaller a improves the stable residue but worsens the unstable residue and loop rotation; larger a does the opposite. The potential-fit member, whose criterion uses only HH's potential and not its dynamics, sits near the balance point.

## 7.2 One integrable Hamiltonian, not a family (`single_hamiltonian.py`)

The member (a, κ, c) is fitted per energy, but the fitted values vary smoothly. Cubic fits in E reproduce them to < 0.01.

**The construction.** Define E(z) implicitly by p²/2 + κ(E)Φ_T(a(E)x) + c(E) = E. Differentiating gives
$$\partial_E\Psi=-P,\qquad P(x)=1-c'-\kappa'\Phi_T(ax)-a'\kappa\,(ax)\cdot\nabla\Phi_T(ax)/a .$$
If P > 0 on every shell, then:
- E(z) is single-valued and smooth;
- its level sets are the members' energy shells, each foliated by that member's Lagrangian tori;
- functions constant on the leaves of a Lagrangian foliation Poisson-commute.

So **H_ref(z) = E(z) is an exactly integrable Hamiltonian on all of phase space**, with the member's Hénon integral as second integral.

**The check.** P is positive everywhere for 0.03 ≤ E ≤ 0.163: its minimum is 0.89 at E = 0.03, 0.76 at 0.125 and 0.45 at 0.163. The caveat "a family of integrable systems, one per shell" is therefore resolved.

**What changes.** ∇E = ∇H_m/P, so H_ref's flow is the member's flow slowed by 1/P(x).
- *Identical:* the tori, their actions, and all frequency ratios. That covers rotation numbers, residues, resonance locations and the overlap tests.
- *Different:* first-order averages in H_ref's own angles are weighted by P on each torus. P varies over a shell by 3–7% (E ≤ 0.09), 11–17% (0.105–0.125) and 27–41% (0.145–0.163).
- The per-shell numbers in this document are therefore one of two consistent first-order theories of the same splitting, differing at about that level. Recomputing the h_k with P-weighted angles has not been done.

## 8. Conclusions

**Verdict (2026-12-04, k₁ ≤ 7 numbers).** Is there an integrable starting point that beats *both* plain Toda and
the harmonic oscillator (Birkhoff–Gustavson normal form, order N = 10)? **Not uniformly. The structural member
κΦ_T(a x) comes closest.**

| Error vs HH at E = 1/12 / 0.105 / 0.125 | Structural member (2nd order) | Oscillator N = 10 | Plain Toda (1st order) | Winner |
|---|---|---|---|---|
| Loop-orbit rotation number | −0.3 / −0.9 / −2.5% | −0.8 / −2.3 / −5.7% | −13 / −18 / −25% | member |
| Integral conservation (median spread; §7) | 0.014 / 0.025 / 0.029 | 0.009 / 0.026 / 0.034 | 0.057 / 0.069 / 0.067 | member at 0.105–0.125, N = 10 at 1/12 |
| Unstable triple residue | −0.4 / +1.1 / +4.4% | +2 / +3 / +3% | −47 / −55 / −61% | member below 0.125 |
| Stable triple residue | −8 / −15 / −23% | −3 / −9 / −16% | −61 / −71 / −77% | **N = 10** |
| Stable triple period | −0.35 / −1.0 / −2.5% | −0.0 / −0.3 / −0.9% | −4 / −7 / −11% | **N = 10** |
| Island chains (1/5 width), chaos onset, chaotic-layer edge | predicted (1/5 width 0.68–1.19 × HH's over E = 0.100–0.125; onset E ≈ 0.10–0.11; layer edges in README §3) | cannot exist: the normal form is integrable with no island chains | chains 2–4× too narrow; onset far too late | member |

- **Plain Toda.** Both the member and the oscillator beat it everywhere.
- **Oscillator N = 10.** It keeps a real lead on the stable triple orbit, its residue and its period. The
  stable-triple error is beyond second order (method_checks.md §6). Only the calibrated resonant reference H_ref
  fixes it, and that uses HH's own triple orbits as input.
- **Structural member.** Everything about frequencies, conservation and chaos is better with it, and that includes
  the resonant reference H_ref built on it. Chaos is what the oscillator theory cannot describe at all.

The points below are the original conclusions (k₁ ≤ 3 era). §9 has the k₁ ≤ 7 update they are superseded by.

1. **Within integrable potentials, A₂ Toda is the only viable base.** Every other Toda-type system obtainable from higher dimensions has the wrong linear frequency ratio.
2. **How the member is chosen matters more than anything else tried.** Fitting the potential over the region the orbits occupy, rather than matching Taylor coefficients, gives a reference whose first-order theory:
   - beats plain Toda 3–6× on every measure;
   - matches the order-10 oscillator theory on frequencies and on integral conservation, and is the best integral of all at E = 0.105–0.125;
   - is the only one that predicts the loop chains (widths to 15–35% at second order; 2–4× too narrow at first order) and the energy at which HH becomes chaotic.
3. **At second order, with the full one-resonance Hamiltonian, the structural member ties the order-8 oscillator theory on the main island's stability.** The stable/unstable asymmetry, beyond any pendulum, comes from the action dependence of |h₍₀,₃₎|. The order-10 oscillator theory keeps a lead only on the stable triple orbit's residue and period at E ≥ 1/12.
4. **Caveats.**
   - The per-energy family is a single integrable Hamiltonian (§7.2), but the per-shell first-order averages differ from its own by the 10–17% variation of P around the chaos onset.
   - Loop-island erosion: the overlap cluster is all-or-nothing, so the prediction jumps where HH erodes gradually. With second-order chains it brackets HH from E ≈ 0.13. The third-harmonic chains 1/4, 1/3 are negligible (§5.2, `chains_second_order.py`).
   - Fine rankings against the oscillator theory are within the ±5% member sensitivity (§7.1).

## 9. Update (2026-12-04): fast harmonics k₁ ≤ 7, and repaired tori

**Why.** The numbers above were computed with harmonics k₁ ≤ 3. Δ″ is quartic and higher, so |h_k₁| peaks at
k₁ = 4 and only falls off past k₁ ≈ 6. The methodology audit ([method_checks.md](method_checks.md) §6) tested the
theory as an expansion in ε, with H_ε = member + εΔ″:
- with k₁ ≤ 3, the loop-side second-order average leaves an ε² error;
- with k₁ ≤ 7 that error falls ∝ ε³.

So the second-order results here were redone with k₁ ≤ 7:
- `scripts/rows_k7.py` adds the k₁ ≤ 7 harmonics to the *same* stored tori;
- every script in this document now takes `--k7`, which writes `results/*_k7.txt` and `figures/*_k7.png`.

The k₁ ≤ 3 outputs are kept under their original names.

**Corrupt tori.** The audit's mirror scan also found tori whose lattice basis had jumped during continuation, at
u = −0.97 … −0.68:
- `dense_rows.pkl` at E = 0.13, 0.135, 0.15;
- `sensitivity_rows.pkl` at 0.125;
- `structural_rows_deformation_fit.pkl` at 1/12.

They were repaired from the exact mirror symmetry (`fix_mirror_rows.py`). The first-order results (§§4–5, 7.1)
change by ≤1e-4 relative: those nodes barely enter them.

**What changes.**
- First-order results are unchanged: chaos onset (§5, §5.1), loop-island area (§5.2), and every first-order
  column. First order uses only h₀ and single low harmonics.
- Second-order results, structural member:

| Quantity | E | k₁ ≤ 3 | k₁ ≤ 7 | HH |
|---|---|---|---|---|
| Loop ρ, 2nd order (error) | 1/12 / 0.105 / 0.125 / 0.145 | −1.3 / −2.2 / −4.1 / −11.4% | **−0.3 / −0.9 / −2.5 / −9.8%** | |
| Stable triple R_s, 2nd (`second_order_full`) | 1/12 / 0.105 / 0.125 | −7.0 / −14.2 / −21.5% | −8.0 / −15.1 / −23.0% | 0.169 / 0.402 / 0.772 |
| Unstable triple R_u, 2nd | 1/12 / 0.105 / 0.125 | +0.1 / +1.2 / +6.9% | −0.4 / +1.1 / +4.4% | |
| Stable triple period, 2nd | 1/12 / 0.105 / 0.125 | −0.48 / −1.22 / −2.75% | −0.35 / −1.02 / −2.49% | |
| 1/5 chain width, 2nd / HH | 0.100 … 0.125 | 0.72 / 0.64 / 0.67 / 0.77 / 0.92 / 1.15 | 0.78 / 0.68 / 0.70 / 0.81 / 0.96 / 1.19 | |
| C₍₀,₃₎ / h₍₀,₃₎ (`second_order_resonant`) | 1/12 / 0.105 / 0.125 | 8.3 / 8.7 / 7.8% | 6.3 / 6.4 / 5.5% | |
| s_main, 2nd (triple + 1/5 overlap) | 0.105 / 0.125 / 0.145 | 0.663 / 0.998 / 1.416 | 0.664 / 0.993 / 1.427 | |

**Reading.**
- **Loop frequencies.** The second-order loop rotation number improves at every energy (errors 2–4× smaller below
  E = 0.125), as the ε test predicts.
- **Triple orbits.** The stable residue gets about 1 point worse, while the unstable residue and the period get
  slightly better. The stable-triple error was already known to be beyond second order (see the calibrated
  H_ref, README §2 step 10), and the k₁ ≤ 3 value was partly a cancellation.
- **Chain width.** The 1/5 width rises ~5%: closer to HH below 0.12, further above.
- **Chaos onset.** The second-order overlap barely moves, so the onset energies stand.
- **Plain-Toda comparator.** Its second-order triple orbits at E = 0.145 (`asymmetric_resonance_k7.txt`) are
  no longer computable. With the larger k₁ ≤ 7 H₂, the stable fixed point needs E_T just above the top of that
  row grid. All other plain-Toda entries are computed.
