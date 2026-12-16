# Hénon–Heiles as a perturbed Toda lattice: progress report

16 December 2026

## Summary

The aim is to treat the Hénon–Heiles (HH) potential as a perturbation of the integrable Toda potential, predict its island chains, and test Chirikov's overlap criterion against HH itself.

1. **Toda's angle–action coordinates are in hand and tested.** A class supplies (x, p) ↔ (θ, J), H(J) and Ω(J). The coordinates are canonical to 1e-6 and cover all of Toda's tori.
2. **First-order theory about Toda finds the right resonances, but misplaces most of them.** It gets the width of the main (triple-orbit) island to 3–8% up to E = 0.125. Its frequencies are up to 25% wrong there, so the thinner chains land in the wrong place.
3. **Torus mapping cures this.** At E = 0.105 the mapped tori run through the island centres of the 1/5 and 1/8 chains. They give the resonance amplitudes h_K to 0.3% and the island widths to 0.3%. Classical perturbation theory, even carried out about a better integrable Hamiltonian, is wrong by 6–24% in h_K.
4. **Chirikov's criterion.** The overlap parameter of the two chains reaches s = 2/3 at E ≈ 0.119. HH loses its last torus between them at 0.1175 < E < 0.120. The bare criterion s = 1 would give E ≈ 0.129, which is too high.

**Main limitation.** 2/3 is the customary empirical threshold, not something derived here. Replacing it by a prediction needs the chains lying between 1/5 and 1/8, which have not been mapped yet.

**Contents**

1. [The problem and conventions](#1-the-problem-and-conventions)
2. [Angle–action coordinates for Toda](#2-angleaction-coordinates-for-toda)
3. [Finding the resonances](#3-finding-the-resonances)
4. [Resonant perturbation theory](#4-resonant-perturbation-theory)
5. [Choosing a better integrable starting point](#5-choosing-a-better-integrable-starting-point)
6. [Torus mapping](#6-torus-mapping)
7. [Chirikov's criterion](#7-chirikovs-criterion)
8. [Where HH's chaos comes from, and how chaotic orbits behave](#8-where-hhs-chaos-comes-from-and-how-chaotic-orbits-behave)
9. [Errors found and corrected](#9-errors-found-and-corrected)
10. [Limitations, next steps and questions](#10-limitations-next-steps-and-questions)
11. [Code, tests and how to reproduce](#11-code-tests-and-how-to-reproduce)

Proofs are in [DERIVATIONS.md](DERIVATIONS.md), cited below as D§1, D§2, and so on.

---

## 1. The problem and conventions

$$\Phi_{HH}=\tfrac12(x^2+y^2)+x^2y-\tfrac13y^3,\qquad
\Phi_T=\tfrac1{24}\left[e^{2y+2\sqrt3x}+e^{2y-2\sqrt3x}+e^{-4y}\right]-\tfrac18 .$$

Toda's Taylor series agrees with HH through cubic order. The first difference is −r⁴/2, which is purely central. HH escapes at E = 1/6, while Toda is bound at every energy.

![HH and Toda equipotentials](figures/01_potentials.png)

**Figure 1. Why Toda is a natural starting point.** Equipotentials of HH (black) and Toda (red) in the (x, y) plane. They coincide near the origin and separate towards HH's escape triangle.

![Sections of Toda and HH](figures/02_sections_toda_vs_hh.png)

**Figure 2. What has to be explained.** Surfaces of section x = 0, p_x > 0, with axes y and p_y, for numerically integrated orbits. Left: Toda. Right: HH at the same energy. Toda has only smooth curves. HH has islands and a chaotic sea that grows with energy.

| Term | Meaning |
|---|---|
| **Units** | Dimensionless HH units: both potentials have unit frequency at the origin. Section areas are in the same units and equal 2π × an action |
| **Loop orbit** | The closed orbit that circulates round the origin, at the centre of the large right-hand oval in Figure 2 |
| **Triple-orbit island** | The island pair near y = 0, p_y ≈ ±0.25 in Figure 2 |
| **ρ** | Rotation number: turns about the loop orbit per section crossing |
| **1/q chain** | A chain of q islands at ρ = 1/q |
| **u = I/I_max** | Position across Toda's tori at fixed energy. u = ±1 are the two senses of the loop orbit; u = 0 is the torus with Ω₂ = 0 |
| **E, E_T** | Energy in HH, and energy of a Toda torus |

---

## 2. Angle–action coordinates for Toda

### 2.1 Construction

The note `toda.pdf` proposes stepping round each torus for the actions, fitting J(H_T, I) with a spline, and integrating dw/dθ = [w, J]. I used the same two integrals, H_T and Hénon's I, in a way that needs no choice of cut and no spline.

- **Period lattice.** The flows of H_T and I commute. The pairs (t, s) for which the combined flow returns to its starting point form a lattice, and two basis vectors (T_k, S_k) define the two cycles.
- **Actions** are ∮p·dq/2π along those cycles.
- **Frequencies** follow from ∂J_k/∂E = T_k/2π and ∂J_k/∂I = S_k/2π, which are exact (D§1).
- **Angles** are the flow (T_k X_H + S_k X_I)/2π from an origin on each torus.

Two points needed care:

- **The origin of the angles.** An arbitrary origin on each torus gives angles that advance uniformly but are *not* canonical. The origins are placed on {x = 0, p_y = 0}, which is Lagrangian, and this makes [θ₁, θ₂] = 0 (D§3).
- **The sign change across u = 0.** Ω₂ changes sign there. The two halves are related by J(−u) = (J₁, J₁ − J₂) and θ → (θ₁ + θ₂ + π, −θ₂) (D§4). The section x = 0, p_x > 0 is crossed at frequency Ω₁ + Ω₂ for u > 0 but at Ω₁ for u < 0, so the formula for ρ differs between the halves.

![Toda's actions and frequencies](figures/03_toda_actions_frequencies.png)

**Figure 3. The structure of Toda's tori.** Horizontal axis of (a)–(c): u. Colour: Toda energy. (a) Both actions are smooth from one loop orbit to the other, so there is one family and no separatrix. (b) Fast frequency. (c) The rotation number vanishes at u = 0, where every orbit is closed. (d) Where the tori were launched on the section.

### 2.2 The checks asked for in the note

| Check | Result |
|---|---|
| Actions by stepping round the torus | 114 closed cuts (dx = 0, dy = 0, fixed R, fixed φ) all equal integer combinations of the two actions, to 4e-12 (Figure 4) |
| Frequencies against an orbit's spectrum | The 10 strongest lines are integer combinations of Ω₁ and Ω₂, to 2e-8 (Figure 5) |
| Angles along an orbit are straight lines of slope Ω₂/Ω₁ | Deviation 2e-9 rad over t ≈ 115; slopes right to 2e-10 (Figure 6) |

Two remarks on the note itself:

- **Cuts.** Where they wrap round the torus, the dx = 0 and dy = 0 cuts often give the same action, as the note expected, and polar cuts give two independent ones. But 55 of the 114 cuts close without going round the torus and give zero, and some cuts stall near a critical level. Stepping therefore needs care over which cycle has been traced.
- **Frequencies.** The formula Ω_i = 2δE/(J_{i+} − J_{i−}) at fixed I does not give the frequencies, because changing E at fixed I changes both actions (D§2). At E = 1/12 it gives (1.04, 2.54), and the true values are (1.008, 0.088). The full 2×2 Jacobian must be inverted.

![Actions by stepping](figures/04_check_actions_stepping.png)

**Figure 4. Are the actions right?** Left: the cuts in the (x, y) plane on one torus. Right: the difference between the stepped integral and the lattice action, relative to J₁ (log scale), against I.

![Spectrum check](figures/05_check_frequencies.png)

**Figure 5. Are the frequencies right?** Left: spectrum of x + ip_x along a Toda orbit; red lines mark the strongest components, labelled (k₁, k₂). Right: each line's distance from k·Ω (log scale).

![Angle check](figures/06_check_angles.png)

**Figure 6. Do the angles advance uniformly?** Left: angles recovered from phase-space points alone (dots) against θ = Ωt (lines). Middle: the same against time. Right: the deviation in radians (log scale).

### 2.3 Further checks

These test what the note's checks cannot: that the coordinates are canonical, and that the perturbation is expanded correctly.

| Property | Independent test | Result |
|---|---|---|
| [θ_i, J_j] = δ_ij, [θ₁, θ₂] = [J₁, J₂] = 0 | Finite differences through freshly built tori, 20 points, both signs of u and of p_x | 1e-6 |
| Round trip (θ, J) → (x, p) → (θ, J) | Direct | 1e-8 |
| Ω = ∂H/∂J | Differences of H(J) | 1e-7 |
| Mirror relation between u and −u | Tori built independently on each side | 4e-10 |
| Fourier coefficients h_k of Δ, with phases | Time averages of Δe^{−ik·Ωt} along orbits | 2e-7 |
| I_max = (1 + 8E)^{3/2} − 1 | Closed form against numerical maximum | 1e-15 |
| J, Ω, h₀ and H₂ on sample tori | A collaborator's independent code, using different cycles | all 9 printed digits (Ω); 4e-6 (h₀); 1e-5 (H₂) |

**Conclusion.** These are the correct angle–action coordinates of Toda, over its whole family of tori.

### 2.4 The toy-potential class

[`todahh/toda_aa.py`](../todahh/toda_aa.py) packages this as a toy potential:

```python
from todahh.toda_aa import TodaAA
aa = TodaAA()                  # plain Toda; TodaAA(a, kappa) gives kappa * Phi_T(a x)
E, Om = aa.H(J), aa.Omega(J)   # Hamiltonian and frequencies as functions of the actions
z = aa.xp(theta, J)            # (theta, J) -> (x, y, p_x, p_y)
theta, J = aa.aa(z)            # (x, y, p_x, p_y) -> (theta, J)
dz = aa.dxp_dJ(theta, J)       # d(x, p)/dJ at fixed theta, needed for torus mapping
```

Output of [`code/worked_example.py`](code/worked_example.py), part 2:

```
H(J) = 0.0831620921;  energy of the image point - H(J) = -2.5e-14
round trip: |d theta| = 2.2e-16, |dJ| = 2.3e-14
Omega = [1.03250992 0.04462224];  dH/dJ (differences) = [1.03250992 0.04462223]
```

(The round trip here starts from the true angles, so it is more favourable than the 1e-8 in the table.)

---

## 3. Finding the resonances

### 3.1 Which resonances can act

A rotation by 120° shifts both Toda angles by 2π/3 (D§5, checked numerically). So h_k vanishes unless **k₁ + k₂ is a multiple of 3**. This has two consequences:

- **The torus with Ω₂ = 0** feels only K = (0, 3) and its multiples. HH must break it into three stable and three unstable orbits, and these are the triple orbits of HH.
- **About the loop orbit** the strong chains are those with q = 2, 5, 8, 11, …. HH's prominent chains are indeed 1/5 and 1/8.

### 3.2 Where they lie

To first order an HH orbit moves in H̄ = H_T(J) + h₀(J), with frequencies Ω̄ = Ω + ∂h₀/∂J. A resonance is a zero of K·Ω̄ at which h_K is not zero.

![Zeros of k·Ω](figures/07_resonances.png)

**Figure 7. The plot of k·Ω against I requested in the note.** One panel per HH energy; horizontal axis u = I/I_max. Solid: with the first-order shift. Dashed: bare Toda. Coloured lines: k = (1, k₂), by the colour bar. Markers: zeros where h_K is appreciable. The 1/5 resonance (red triangles) exists only because of the shift.

### 3.3 Are they in the right place?

**The triple-orbit island is.** Symmetry fixes it at u = 0, and the phase of h_K puts its stable point on HH's stable triple orbit: Re h_K/|h_K| = −0.9996 to −0.9998 there, where −1 is exact.

**The chains about the loop orbit are not, at first order.** The perturbation is too large for first-order frequencies:

| E | ρ of loop orbit: HH | Toda | Toda, first order |
|---|---|---|---|
| 0.030 | 0.069 | 0.036 | 0.067 (−4%) |
| 0.083 | 0.198 | 0.085 | 0.172 (−13%) |
| 0.105 | 0.258 | 0.101 | 0.211 (−18%) |
| 0.125 | 0.325 | 0.115 | 0.244 (−25%) |

**The mapped tori of §6 are.** At E = 0.105, HH's own tori place the chains as follows. Nothing from HH's orbits enters the mapped values.

| Chain | Enclosed area: HH | Mapped resonant torus |
|---|---|---|
| 1/5 | 0.0672 ± 0.0001 | 0.0674 |
| 1/8 | 0.1673 ± 0.0001 | 0.1675 |

---

## 4. Resonant perturbation theory

### 4.1 The pendulum, tested on the main island

Near a resonance only the terms ±K are kept, giving H = ½Gp² + 2|h_K| cos ψ with G = K·(∂Ω̄/∂J)·K and half-width 2√(2|h_K|/G) (D§7).

![Triple-island pendulum](figures/08_triple_island_pendulum.png)

**Figure 8. Does the pendulum predict the size of the triple-orbit island?** Horizontal axis: p_y along the line y = 0 of the section. Vertical axis: pendulum energy in units of 2|h_K|, so the island is where the curve lies below 1 (red). Blue band: HH's island, measured from the stable and unstable manifolds of its X point.

| E | 0.03 | 0.05 | 0.083 | 0.105 | 0.125 | 0.145 |
|---|---|---|---|---|---|---|
| HH width | 0.081 | 0.109 | 0.152 | 0.173 | 0.160 | 0.102 |
| Pendulum | 0.079 | 0.102 | 0.142 | 0.159 | 0.173 | 0.193 |

Agreement is 3–8% up to E = 0.125. The phase of h_K matters: assuming that the line cuts the island at its widest point overestimates the width by about 18%. At E = 0.145 the comparison fails, because HH's stable triple orbit became unstable at E ≈ 0.135.

![First-order summary](figures/09_first_order_summary.png)

**Figure 9. What first-order theory about Toda does and does not get right, against HH energy.** (a) Island width. (b) Rotation number of the loop orbit. (c) Position y of the X point. Black: HH. Colours: theory.

**Why widths are better than frequencies.** A width goes as √(h/G) and a libration frequency as √(hG). At first order both h and G are too small, so the errors partly cancel in the width. The stable triple orbit's residue, which depends on the frequency, is 61–77% too small. A good island width is therefore not evidence that the theory has converged.

### 4.2 Is it a correct expansion?

Agreement at one energy can be accidental. The decisive test is how the error scales when the perturbation is weakened. For H_ε = H_integrable + εΔ, the error must fall as ε² at first order and ε³ at second order. Here H_integrable is the fitted Toda potential of §5.

![Epsilon test](figures/10_epsilon_test.png)

**Figure 10. Are the first- and second-order terms correct?** Horizontal axis: ε (log), where 1 is HH at E = 0.105. Vertical axis: median error in rotation number against integrated orbits (log). Grey guides: slopes 2 and 3. Left: tori about the loop orbit. Right: inside the triple-orbit island.

- **First order** falls as ε², as it should.
- **Second order** falls as ε³ on the loop side, but only with harmonics up to k₁ = 7 (green). With k₁ ≤ 3 (red) the slope stays at 2. This test exposed a real truncation error: the largest harmonics of Δ are near k₁ = 4. All second-order results were then recomputed.
- **Inside the island** second order also beats ε², but three values of ε do not pin down the exponent.

### 4.3 An integrable Hamiltonian that contains the island

Toda's tori have no separatrix, so no expansion in them can describe the neighbourhood of the main island. Keeping the resonant term gives

$$H_{\rm ref}=\bar H(J)+2A(J)\cos3\theta_2 ,$$

with H̄ and A to second order. It does not depend on θ₁, so it is exactly integrable, and it has HH's triple-orbit separatrix built in.

![Resonant reference](figures/11_resonant_reference.png)

**Figure 11. How close is H_ref to HH?** Rotation number against enclosed section area, which is a comparison free of coordinates. Grey: HH orbits. Green: H_ref. Orange: the same without the resonant term. Top: about the loop orbit. Bottom: inside the triple-orbit island. Horizontal runs of grey points are orbits trapped in island chains.

| Rms error in ρ | E = 1/12 | 0.105 | 0.125 |
|---|---|---|---|
| About the loop orbit | 0.0003 | 0.0007 | 0.013 |
| Inside the triple island | 0.0035 | 0.011 | 0.037 |

**Conclusion.** Resonant perturbation theory is being applied correctly: it has the right order in ε and the right phase. But it has not converged at the energies of interest, especially inside the main island. That is why torus mapping is needed.

---

## 5. Choosing a better integrable starting point

Rescaling Toda to κΦ_T(a**x**) keeps it integrable (D§11). I fitted (a, κ) at each energy to HH's potential over the accessible region, with no information from orbits. At E = 0.105 this gives a = 1.207, κ = 0.497, and reduces the rms potential difference by a factor 3.5.

![Comparison of starting points](figures/12_reference_comparison.png)

**Figure 12. Which integrable starting point predicts HH best?** Each panel shows one property of HH's periodic orbits against energy; the last shows the width of the 1/5 chain (log scale). Black: HH. Blue: Birkhoff–Gustavson normal forms about the harmonic oscillator. Red: plain Toda. Green: fitted Toda, first order (light) and second order (dark).

| Error against HH at E = 1/12 / 0.105 / 0.125 | Fitted Toda, 2nd order | Oscillator, order 10 | Plain Toda, 1st order |
|---|---|---|---|
| Loop rotation number | −0.3 / −0.9 / −2.5% | −0.8 / −2.3 / −5.7% | −13 / −18 / −25% |
| Unstable triple residue | −0.4 / +1.1 / +4.4% | +2 / +3 / +3% | −47 / −55 / −61% |
| Stable triple residue | −8 / −15 / −23% | −3 / −9 / −16% | −61 / −71 / −77% |
| 1/5 chain | Predicted: 0.68–1.19 of HH's width for E = 0.100–0.125 | Cannot exist in the normal form | Far too thin |

**Fitted Toda is better than plain Toda throughout, but not uniformly better than the oscillator.** The order-10 normal form still wins on the stable triple orbit. Being integrable, though, the normal form has no chains about the loop orbit, so it cannot address resonance overlap.

The fitted Toda potential is the toy used below.

---

## 6. Torus mapping

### 6.1 Method

Classical perturbation theory evaluates h_K on a *Toda* torus. The torus that matters is the one through the centres of HH's islands. I followed the three steps suggested: map tori through the centres of two neighbouring chains, find h_K on each, then find the island sizes.

1. **Generating function.** S(θ_T, J′) = θ_T·J′ + Σ(s_n sin n·θ_T + c_n cos n·θ_T). The image is a torus with actions J′ whatever the coefficients (D§9). They are fitted so that H_HH is constant on it.
2. **The chain's own K is left out of the sum.** The torus then runs through the chain instead of trying to resolve it.
3. **The resonant torus** satisfies H′(J′) = E and K·Ω′ = 0, from 15 tori fitted round each chain.
4. **New angles** θ′ = ∂S/∂J′ are used for the Fourier analysis.

```python
# The fit, condensed from scripts/torus_mapping.py (fit_torus). N: Fourier vectors n, without multiples of K.
def actions(p):                             # J_T(theta_T) = J' + dS/dtheta_T on the 64 x 64 angle grid
    s, c = p[1:M+1], p[M+1:]
    J1 = Jp[0] + np.tensordot(N[:, 0]*s, C, 1) - np.tensordot(N[:, 0]*c, Sn, 1)
    J2 = Jp[1] + np.tensordot(N[:, 1]*s, C, 1) - np.tensordot(N[:, 1]*c, Sn, 1)
    return J1, J2

def residual(p):                            # p[0] = H', the energy of the fitted torus
    Z, *_ = toy(*actions(p))                # toy map (theta_T, J_T) -> (x, p)
    return (H_t(Z) - p[0]).ravel()          # zero everywhere if the image were an exact HH torus

least_squares(residual, first_order_guess, jac=jac, method="lm")
```

**Point transformation.** A canonical radial stretch applied to the toy first (D§10) reaches the same residual with 100–132 Fourier terms instead of 230, and changes h_K by under 0.1%. It is used for E ≥ 0.115.

### 6.2 Do the tori run through the islands?

![Mapped tori and periodic orbits](figures/13_mapped_tori_vs_periodic_orbits.png)

**Figure 13. Does each mapped torus pass through its island centres?** Section (y, p_y) at E = 0.105. Filled circles: HH's stable periodic orbits (island centres). Crosses: its unstable ones (X points). Blue dotted: unmapped toy torus. Orange dashed: first-order map. Green: fitted map.

| E = 0.105 | 1/5 | 1/8 |
|---|---|---|
| Rms(H − ⟨H⟩)/E: unmapped | 1.8e-2 | 2.3e-2 |
| — first-order map | 1.5e-3 | 3.3e-3 |
| — fitted map | 5.8e-5 | 4.6e-5 |
| Distance of island centres from the torus, as a fraction of the island half-width | 8% | 5% |

**The fit has reached its floor.** The harmonic left in H on each torus is the chain's own K, which cannot be removed. Its rms is √2|h_K|, or 5.5e-5 of E for 1/5, against a residual of 5.8e-5.

**The remaining 8% offset is expected.** |h_K| varies across the chain, which pushes the centres and X points to opposite sides of the resonant torus. The predicted separation in area is 0.0027 and the measured one is 0.0028. For 1/8 the two are 0.0019 and 0.0015.

![Mapped tori on HH's section](figures/14_mapped_tori_on_section.png)

**Figure 14. The mapped tori on HH's own section**, at an energy where tori separate the chains (left) and one where none is left (right). Grey: HH orbits. Blue and red: mapped 1/5 and 1/8 tori. The kink in the red curve near y = −0.1 at E = 0.120 is discussed in §10.

### 6.3 Is h_K right?

HH gives its own value. The stable and unstable orbits of a chain differ in action by ΔS = 4|h_K|T_q (D§7, test A), and both orbits can be integrated directly.

![Resonance amplitudes](figures/15_resonance_amplitude.png)

**Figure 15. Resonance amplitude by each method, divided by HH's own value**, at E = 0.105. Blue: perturbation theory about the fitted Toda. Orange: about H_ref. Grey and green: the mapped torus, in the old and the new angles.

- **Torus mapping:** 1.002 (1/5) and 1.001 (1/8).
- **Classical perturbation theory** is badly wrong about Toda's tori, especially for 1/8, and 6–24% wrong about H_ref. So the suspicion that classical theory would be insufficient was right.
- **The new angles are essential.** In the toy's angles the same tori give 0.94 and 0.78.

### 6.4 Are the islands the right size?

With ω the frequency of section crossings, the full width in section area is W = 8√(π|h_K|/(ω|dρ/dA|)) (D§8).

![Twist and width](figures/16_twist_and_width.png)

**Figure 16. Twist and island width at E = 0.105.** Rotation number against enclosed area (HH units). Dark points: HH's tori. Light points: orbits trapped in chains. Green line: ρ(A) from the mapped tori. Green band: predicted full width; its height has no meaning.

| E = 0.105, HH units | 1/5: mapped | 1/5: HH | 1/8: mapped | 1/8: HH |
|---|---|---|---|---|
| Twist dρ/dA | −0.789 | −0.785 | −0.752 | −0.758 |
| Full width W | 0.0332 | 0.0332 | 0.0297 | 0.0298 |
| Gap in HH's unlocked tori, (2/π)W | 0.0212 | 0.0220 | 0.0189 | 0.0170 |

HH's "full width" comes from its action difference and its own twist through the same pendulum formula, so that row tests h_K and the twist but not the pendulum. The gap in the last row is measured directly from orbits. It agrees to 4% and 11%.

### 6.5 An independent test of the pendulum

The same h_K and twist also predict the *stability* of HH's periodic orbits: Tr M = 2cos(νT_q) at the island centre and 2cosh(νT_q) at the X point (D§7, test B). The mapping makes no use of these traces.

![Pendulum against HH orbits](figures/17_pendulum_vs_hh_orbits.png)

**Figure 17. Does one pendulum explain both the action difference and the stability of HH's orbits?** Horizontal axis: HH energy. (a) h_K from the mapped tori divided by HH's value. (b) νT_q in radians. Lines: the pendulum. Circles: HH's stable orbit. Crosses: its unstable orbit. For an exact pendulum all three would coincide.

| E | 0.105 | 0.110 | 0.115 | 0.120 | 0.125 |
|---|---|---|---|---|---|
| 1/5: h_K / HH | 1.003 | 1.003 | 1.003 | 1.004 | 1.004 |
| 1/8: h_K / HH | 1.001 | 1.000 | 0.989 | 0.982 | 0.996 |
| 1/5: νT_q / mean of HH's two orbits | 1.004 | 1.004 | 1.005 | 1.006 | 1.014 |
| 1/8: νT_q / mean of HH's two orbits | 1.001 | 0.999 | 0.987 | 0.957 | — |

- **1/5** is described well at every energy.
- **1/8** is described well up to E = 0.110. By 0.120 HH's two orbits differ by 24% in νT_q, so a simple pendulum is then only a rough description of that chain.
- **At E = 0.125** the centre of the 1/8 islands is itself unstable (trace −3.12).

---

## 7. Chirikov's criterion

For the two chains, s = ½(W₁ + W₂)/|A₁ − A₂|.

HH's own breakup was measured without any theory. At each energy 400 orbits were launched, and I counted those that are regular, not trapped in a chain, and have 1/8 < ρ < 1/5. These are the tori separating the two chains.

![Chirikov's criterion](figures/18_chirikov.png)

**Figure 18. The test.** Horizontal axis: HH energy. (a) Enclosed area of each resonant torus (line) and the predicted island width (band); the bands touch when s = 1. (b) s. (c) Number of separating tori found in HH. Grey strip: where HH loses the last one.

| E | 0.105 | 0.110 | 0.115 | 0.1175 | 0.120 | 0.125 |
|---|---|---|---|---|---|---|
| W, 1/5 chain | 0.033 | 0.046 | 0.060 | | 0.076 | 0.092 |
| W, 1/8 chain | 0.030 | 0.038 | 0.048 | | 0.058 | 0.071 |
| **s** | **0.31** | **0.42** | **0.55** | | **0.69** | **0.86** |
| Separating tori in HH | 59 | 52 | 29 | 14 | 0 | 0 |

- **s = 2/3** is reached at E = 0.119 (interpolated), inside the bracket 0.1175–0.120 where HH's last separating torus disappears.
- **s = 1** would be reached at E ≈ 0.129 (extrapolated), about 0.01 too high.

**How much weight this carries.** The widths are now reliable, so the comparison tests the criterion and not the perturbation theory. That the bare criterion s = 1 is too generous is expected, since it ignores the thinner chains in between and the chaotic layers round the separatrices. The value 2/3 is the usual empirical allowance for them. I did not adjust it, but I have not derived it either.

The chains in between are not negligible. Perturbation theory about H_ref gives the 2/13 chain, which lies between the two, a width of 0.005 at E = 0.105 (HH's value is also 0.005) and 0.029 at E = 0.125.

---

## 8. Where HH's chaos comes from, and how chaotic orbits behave

**Which part of Δ matters.** Toda can be turned into HH one angular component at a time.

![Source of chaos](figures/19_source_of_chaos.png)

**Figure 19. Which component of Δ makes HH chaotic?** Vertical axis: fraction of the section that is chaotic. Horizontal axis: strength λ of one component. Top: added to Toda. Bottom: scaled down in HH. Columns: the central part, the sin 3θ part, and higher harmonics.

Replacing a quarter of HH's *central* part by Toda's removes all detectable chaos, even at E = 0.15, where HH is 82% chaotic. The anisotropic parts alone create none in Toda.

**Why.** The cubic term makes orbits precess, and Toda's r⁴/2 nearly cancels that precession. HH lacks the r⁴ term, so its rotation numbers spread up to 1/5 and beyond, where strong resonances are available.

![Span of rotation numbers](figures/20_rotation_number_span.png)

**Figure 20. What decides how chaotic a potential is?** Each point is one potential at one energy (colour). Vertical axis: chaotic fraction (log; the grey band means none found). (a) Against the rotation number of the loop orbit, which is the span of ρ available. (b) Against the size of the anisotropy.

Of 96 cases, none with a loop rotation number below 0.19 has a chaotic fraction above 1%, and every one above 0.27 has more than 9%.

**Stickiness.** Chaotic orbits are trapped near islands for times with a power-law tail, with exponent 1.1–1.6 for E = 0.115–0.163. I had expected trapping to fall steadily as the chaotic sea grows. It does not: the fraction of time spent in long traps varies between 5 and 13% with no clear trend.

![Stickiness](figures/21_stickiness.png)

**Figure 21. Does trapping weaken as energy rises?** (a) Fraction of trapping episodes longer than τ (HH time units, log–log). (b) Two measures of stickiness, and the size of the chaotic sea, against energy.

---

## 9. Errors found and corrected

| Error | How it was found | Effect |
|---|---|---|
| Frequencies from the fixed-I ratio | Compared with an orbit's spectrum | Would have made every resonance wrong; never used in results |
| Harmonics with k₁ > 3 left out of second order | ε test (§4.2) | Loop-side errors 2–5 times too large; everything recomputed |
| The basis of cycles jumped on some stored tori at u < 0, for 5 energies | Mirror relation of §2.1 | Results at E = 0.125 were wrong; tori repaired and rerun, and all files now pass to 2e-10 |
| Island widths of HH first read from the gap between tori | Factor 2/π (D§7), confirmed by action differences | Theory had looked 1.5 times too wide, but was right |
| Comparison of chain positions used a theory value as if it were HH's | Re-measured for this report (§3.3) | Agreement is better than first stated |

---

## 10. Limitations, next steps and questions

**Limitations**

1. **Two chains and an empirical threshold** (§7).
2. **Extrapolation at the higher energies.** The toy tori are tabulated on a grid of actions. For the 1/8 chain 5%, 7% and 14% of the points on the resonant torus lie outside it at E = 0.115, 0.120 and 0.125. The kink in Figure 14 and the 1–2% errors in h_K appear at the same energies. I estimate the effect on the crossing energy of s = 2/3 at under 0.001, but the grids should be widened to confirm it.
3. **The pendulum is only approximate for 1/8** above E = 0.115 (§6.5).
4. **HH's breakup is a finite experiment:** 400 orbits per energy, followed to t = 3000. A very thin surviving layer of tori would be missed.
5. **The triple-orbit island has not been mapped.** Toda's tori do not have its topology, so it needs a toy that contains it, such as H_ref.

**Next steps**

1. Widen the toy grids and repeat E = 0.115–0.125.
2. Map the chains between 1/5 and 1/8 (2/13, 1/6, 1/7, 2/11), to see whether the overlap of *neighbouring* chains reaches s = 1 at the observed breakup. That would remove the empirical 2/3.
3. Use H_ref as the toy for the triple-orbit island.

**Questions**

1. Is the overlap of successive neighbouring chains the right way to remove the empirical 2/3, or would you use a different criterion, such as Greene's residue for the last torus?
2. For the triple-orbit island, is H_ref a sensible toy, or is there a better way to map tori inside a large resonance?
3. The fitted Toda potential changes with energy. Is that acceptable for the toy, or would you want one Hamiltonian for all energies?

---

## 11. Code, tests and how to reproduce

The code was written with an AI assistant (Claude) under my direction. For that reason each step is checked against something computed independently, and not only for internal consistency.

| File | Purpose |
|---|---|
| [`todahh/toda_torus.py`](../todahh/toda_torus.py) | Toda tori from the period lattice |
| [`todahh/toda_aa.py`](../todahh/toda_aa.py) | The toy-potential class (§2.4) |
| [`scripts/resonances.py`](../scripts/resonances.py), [`islands_phase.py`](../scripts/islands_phase.py) | First-order resonances and the triple-island pendulum (§3, §4.1) |
| [`scripts/method_checks.py`](../scripts/method_checks.py) | Canonical brackets, Fourier coefficients, section frequencies, ε test |
| [`scripts/resonant_reference.py`](../scripts/resonant_reference.py) | H_ref (§4.3) |
| [`scripts/torus_mapping.py`](../scripts/torus_mapping.py) | Torus mapping at E = 0.105, steps 1–3 (§6) |
| [`scripts/torus_mapping_scan.py`](../scripts/torus_mapping_scan.py) | The same at each energy, and HH's breakup (§7) |
| [`scripts/point_transform.py`](../scripts/point_transform.py) | The point transformation |
| [`scripts/pendulum_stability_check.py`](../scripts/pendulum_stability_check.py), [`hh_chain_continuation.py`](../scripts/hh_chain_continuation.py), [`hh_chain_location.py`](../scripts/hh_chain_location.py) | Measurements on HH itself |

```
.venv/Scripts/python -m pytest tests                    # 37 tests, all pass (about 4 min)
.venv/Scripts/python r_updates/code/worked_example.py   # short checks quoted here and in DERIVATIONS.md
.venv/Scripts/python scripts/torus_mapping.py           # step 1; then "step2" and "step3"
.venv/Scripts/python scripts/torus_mapping_scan.py --plot
```

The tests cover the potentials and forces, conservation of both integrals, [H_T, I] = 0, closure of the period lattice, the frequency and angle checks of §2.2, the maps of the toy class on both halves of the torus family, and its canonical brackets.

The pendulum numbers at E = 0.105 can be reproduced by hand. Output of `worked_example.py`, part 4:

```
1/5: G = 85.10, full width W = 0.0332, nu T_q = 1.0298, predicted traces +1.030 (stable) +3.158 (unstable)
1/8: G = 199.96, full width W = 0.0297, nu T_q = 2.2427, predicted traces -1.245 (stable) +9.525 (unstable)
s = (0.0332 + 0.0297)/2 / (0.1675 - 0.0674) = 0.314
```

HH's measured traces are +1.002 and +3.093 for 1/5, and −1.328 and +9.025 for 1/8.

**References.** Binney & Tremaine, *Galactic Dynamics*; McGill & Binney (1990) and Kaasalainen & Binney (1994) on torus mapping and point transformations; Hénon (1974) for Toda's second integral; Gustavson (1966) for the normal form; Chirikov (1979) and Lichtenberg & Lieberman, *Regular and Chaotic Dynamics*, for the overlap criterion.
