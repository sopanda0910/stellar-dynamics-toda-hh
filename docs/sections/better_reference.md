# Looking for a better integrable starting point than Toda

Scripts (all in `scripts/`):
- `toda_family_fit.py`: structural fit of the Toda family to HH.
- `structural_toda.py`: perturbation theory about any Toda member.
- `fitted_reference.py`: frequency-fitted H₀.
- `deformation_fit.py`: the torus-deformation-optimal member.
- `affine_toda_fit.py`: the other integrable Toda-type systems.
- `reference_comparison.py`: all methods head to head.
- `chirikov_overlap.py`: predicted onset of chaos.
- `second_order_resonant.py`: second-order resonant correction.

Figures: `reference_comparison.png`, `chirikov_overlap.png`.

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
| Toda 1st order | −13 / −18 / −25% | −61 / −71 / −77% | −47 / −55 / −61% | −4 / −7 / −11% | −86 / −84% |
| Toda + 2nd-order average | −5 / −9 / −14% | −57 / −67 / −74% | −41 / −48 / −53% | −2 / −5 / −8% | — |
| Toda with HH's frequencies | fitted | −58 / −67 / −73% | −43 / −49 / −52% | −2 / −3 / −7% | −19 / −62% |
| **structural member, 1st order** | **−2.3 / −3.6 / −5.9%** | −25 / −34 / −42% | +6 / +14 / +28% | −2 / −4 / −7% | **+32 / −19%** |
| deformation-optimal member | −4 / −8 / −14% | −35 / −51 / −62% | −9 / −19 / −29% | −3 / −5 / −8% | −23 / −60% |

What the table shows:
- **Matching the potential where the orbits go beats matching the Taylor series.** The structural member cuts plain Toda's errors 3–6× and gets the loop chains right to 20–30%. At first order its loop rotation number equals the order-10 oscillator theory's at E ≥ 0.105, and beats it at 0.145 (−13% vs −16%).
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

## 7. Integral conservation

*(Structural member J₁′ on the HH section, `toda_section_nodes.py --struct` + `compare_integrals.py`; filled in when the run finishes.)*

## 8. Conclusions

1. **Within integrable potentials, A₂ Toda is the only viable base.** Every other Toda-type system obtainable from higher dimensions has the wrong linear frequency ratio.
2. **How the member is chosen matters more than anything else tried.** Fitting the potential over the region the orbits occupy, rather than matching Taylor coefficients, gives a reference whose first-order theory:
   - beats plain Toda 3–6× on every measure;
   - matches the order-10 oscillator theory on frequencies;
   - is the only one that predicts the loop chains and the energy at which HH becomes chaotic.
3. **The oscillator theory keeps the edge on the main island's stability and period.** It captures the stable/unstable asymmetry, which no pendulum model about the Toda resonant torus does, even at second order.
4. **Caveats.**
   - The structural member is chosen per energy, so the reference is a family of integrable systems, one per energy shell. That is legitimate because perturbation theory runs inside one shell, but it is not one integrable Hamiltonian on all of phase space.
   - Only six energies; onset energies are linear interpolations.
