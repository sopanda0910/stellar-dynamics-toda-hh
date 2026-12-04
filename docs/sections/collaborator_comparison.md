# Comparison with the FrontierFellowship_Projects Toda–HH notebooks (2026-12-04)

**Source.** The collaborator's repository, https://github.com/o-ti/FrontierFellowship_Projects, is cloned
read-only into `external/FrontierFellowship_Projects/` (gitignored).
- `Toda_HH/`: 11 notebooks.
- `Documents/toda_hh_maths.pdf`: the maths notes, dated 2 Dec 2026.
- `Visualisations/`: SOS and orbit galleries.

Their code was read, not run.

## 1. What they do

**Goal.** The same as ours: Hénon–Heiles as H_T + Δ, with Δ = Φ_HH − Φ_T (plain Toda), Toda tori built
numerically, then canonical perturbation theory compared with integrated HH orbits.

**Notebooks, in order** (git history is one commit; the order is inferred from content):

| # | Notebook | Content |
|---|---|---|
| 1 | TodaHH | Prototype. Fixed-y cut, J(E, I) spline, Ω from the full Jacobian. Shows the note's fixed-I ratio formula is wrong, as we found. |
| 2 | TodaHH_V2 | DOP853 action cycles, resonances, pendulums, HH SOS at E = 0.125 and 0.14 |
| 3 | TodaHH_V2_revised | Audited rewrite of 2, with convergence and domain checks |
| 4 | TodaHH_minimal | Condensed version of 3 |
| 5 | TodaHH_H_of_J | Bicubic-spline H_T(J); frequencies from its gradient; Toda and HH SOS at 7 energies |
| 6 | TodaHH_torus_comparison | First-order HH tori drawn as section curves |
| 7 | TodaHH_expanded_sections | Harmonic multiples, negative-y launches, time reversal. Documented in `toda_hh_maths.pdf`. |
| 8 | TodaHH_exact_Delta | Closed-form Δ (₁F₁ series). Same results as 7. |
| 9 | TodaHH_minimal_diagnostics | Positive polar actions, angle origin on x = p_y = 0, Yoshida-6 integrator cross-check |
| 10 | TodaHH_second_order(1) | 9 + second order. **Their latest state.** |
| 11 | TodaHH_first_order_torus | A teaching re-derivation of 10 |

**Methods.**
- **Actions.** Polar cycles: J_R along the ray φ = ±π/2, J_φ around a circle, traced with a cut-preserving
  combination of the H and I flows.
  - Only loop tori are covered: I_c = 8(2E)^{3/2} < |I| < I_max = (1+8E)^{3/2} − 1.
  - I_max is analytic, from the Lax-matrix discriminant.
- **Frequencies.** Ω from inverting ∂J/∂(E, I). They do not use the note's 2δE/(J₊ − J₋).
- **Angles.** Combined flows from an origin. From notebook 9 on, the origin is on x = p_y = 0, i.e. Lagrangian,
  as ours.
- **h_k.** FFT on a 32² or 64² angle grid. A coefficient counts as resolved only if it is stable between N and N/2.
- **Perturbation theory.**
  - First order: H̄ = H_T + h₀, with pendulums for resonances.
  - Second order: H₂ over the 50 largest harmonic pairs.
  - **They also build the perturbed torus in phase space** (W = W₀ + W_J g₁ + ½W_JJ g₁g₁ + …). They check it with
    the invariance-equation residual and with the distance to HH section curves.
- **Numerics.** DOP853 with rtol 1e-10 to 2e-12, cross-checked against a 6th-order symplectic integrator.

**Their results.**
- Torus-shape error vs HH falls with energy as expected: rms d/a = 1.2e-4 at E = 0.001, 5e-3 at 0.05, 2.7e-2 at
  0.1, 5.9e-2 at 0.125.
- The invariance residual scales as ε² at first order and ε³ at second order.
- At E = 0.125, first order captures 75% / 86% of the HH frequency shift.
- A first-order (5,9) resonance chain is predicted at E = 0.125.

## 2. Same physics, different basis: our codes agree

**Basis map.** On the loop side (our u > 0), their frequencies are Ω_R = 2Ω₁ + Ω₂ and Ω_φ = Ω₁ + Ω₂. The actions
transform dually: J_R = J₁ − J₂ and J_φ = 2J₂ − J₁. Consequences:
- Their resonance (5,9) is our loop-side 1/5 chain, K = (1, −4).
- Their (7,12) is 2/7, and (4,7) at harmonic 3 is 1/4.
- Their selection rule k_φ ≡ 0 (mod 3) is our k₁ + k₂ ≡ 0 (mod 3). We found that rule independently.

**Numerical cross-check.** Our code (`todahh/toda_torus.py`, `scripts/second_order.py`) against their printed
values:

| Quantity | Theirs | Ours | Agreement |
|---|---|---|---|
| Ω_R, Ω_φ at E = 0.1, I = 0.95 | 2.12872631, 1.09910482 | 2.12872631, 1.09910482 | all 9 printed digits |
| J_R, J_φ (same torus) | 0.016391132, 0.062975167 | 0.016391132, 0.062975 | all printed digits |
| h₀ at E_T = 0.133658, I = 1.671794 | −7.754929e-3 | −7.754899e-3 | 4e-6 relative |
| H₂ (same torus, all non-resonant terms) | −9.0327e-4 | −9.03280e-4 | 1e-5 relative |

Two independent implementations, with different cycles, integrators and basis, agree on the tori, the
frequencies, h₀ and the second-order average. That validates both.

## 3. Where the approaches differ

1. **Coverage.** Their polar-cycle chart covers only loop tori. In our variable that is |u| ≳ 0.5 (0.55 at
   E = 0.125). They call |I| = I_c "a singular boundary", but it is only where their cycles fail; our period
   lattice shows one smooth torus family across it. As a result their method cannot reach the u = 0 resonant torus,
   so it cannot see **the triple-orbit island**: HH's dominant resonance, and the one that bounds the chaotic layer.
2. **Their first-order (5,9) prediction is misplaced.** At E = 0.125 HH's frequency ratio Ω_R/Ω_φ on their launch
   line never exceeds 1.758 (their V2, cell 30), so the 9/5 = 1.8 resonance cannot sit where they place it. This is
   our finding that first-order Toda frequencies are not converged: Δ shifts the slow frequency by about 100%.
   - Plain-Toda first order gets ρ 0.097 → 0.206 against HH's 0.280.
   - Our fixes are the structural member and second order (`better_reference.md`).
3. **Chain widths.** Their widths use the first-order |h_(5,9)| = 2e-7. The chain amplitudes that matter come from
   perturbation theory about the resonant reference H_ref, and they match HH's measured barriers (README §2,
   steps 8–9).
4. **Their 1.4035 end of the ratio range** coincides with the edge of their FFT search band (1.4 |Ω_φ|) and is
   probably an artefact.
5. **"No roots found" in notebooks 9–10** comes from their search range |K_i| ≤ 5, which excludes (5,9) and (7,12).
6. **Harmonic truncation.** They keep the 50 largest pairs with |k| < 16, which includes the fast harmonics we
   found necessary (k₁ ≤ 7). Their ε³ scaling at second order is consistent with that.

## 4. What we can use from them (ranked)

1. **Torus shape as an independent test.**
   - Their perturbed-torus embedding (W_J g₁ + ½W_JJ g₁g₁) and its diagnostics test perturbation theory through
     the shape of the torus, not only its frequencies. These are the invariance residual and the section-curve
     distance to HH.
   - Our checks are all frequency- and area-based (ρ vs enclosed area, ε-scaling).
   - Adding a torus-shape test about H_ref is the most valuable addition.
2. **Analytic checks of our endpoints.** The closed-form loop orbit and I_max(E) = (1+8E)^{3/2} − 1 give exact
   values at u = ±1, where our grid currently stops at 0.97.
3. **Diagnostics worth adopting:**
   - classifying Fourier modes as resolved, by comparing N and N/2;
   - a second, higher-order symplectic integrator as a cross-check;
   - time reversal for the left-hand branches.
4. **Figures.** Their SOS and orbit galleries (Toda vs HH in matching rows over 7 energies,
   `Visualisations/Graphs/`) are good teaching figures. Something similar would suit `figures/01_hh_phase_space`.

## 5. What they can use from us

- **The period-lattice construction** (`todahh/toda_torus.py`). It covers the whole torus family, including
  u = 0 and the triple island.
- **A better starting point than first-order plain Toda:** the structural member, and second order with k₁ ≤ 7.
- **Second-order resonant amplitudes** (C_K) and the resonant reference H_ref for chain widths. Also the
  barrier-vs-gap factor 2/π when comparing widths with HH.
- **The section's cycle-class switch at u = 0**, which matters for any rotation-number formula
  (`method_checks.md` §4).
- **The mirror-symmetry integrity scan** (`fix_mirror_rows.py --scan`). It caught corrupt tori in four of our
  grids.

## 6. Follow-ups done (2026-12-04)

All four items of §4 are done:
1. **Torus-shape test** (`scripts/torus_shape.py`; figures `09_method_checks/method_checks__torus_shape*.png`).
   - Loop side: H_ref tori mapped back with the first-order generator match numerical tori with shape error ∝ ε²,
     3.4% on HH itself.
   - Island: shapes need the second-order generator. The absolute error is ∝ ε², large against the √ε-wide
     island.
   - Their second-order embedding (W_J g₂ + ½W_JJ g₁g₁) is the piece we would need. That is the most concrete
     thing to take from their code next.
2. **Exact endpoint checks** (`scripts/collab_checks.py endpoints`).
   - Their I_max(E) = (1 + 8E)^{3/2} − 1 matches our numerics to 1e-15.
   - Their closed-form loop orbit matches our loop centres to 1e-9.
   - Our tori extrapolated to u → 1 reproduce the loop orbit's frequency to 5e-6 and its monodromy rotation
     number to 4e-5.
3. **Diagnostics** (`collab_checks.py fftres integrator`).
   - Our 64² Fourier coefficients equal 128² to 2e-13, with no unresolved modes.
   - DOP853 agrees with an independent Yoshida-6 integrator to 3e-10 in section points.
4. **Section gallery** (`scripts/sos_gallery.py`; `01_hh_phase_space/sos_gallery__{low,high}.png`). Toda and
   HH side by side at seven energies.
