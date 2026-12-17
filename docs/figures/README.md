# Figures: overview

Every figure of the project, by folder, in the order of the reasoning (README §2). Each folder's guide
(`<folder>.md` here) explains every figure: the redraw command, what is computed, how to read it panel by panel,
the key numbers and the caveats. Conventions for making new figures: [STYLE.md](STYLE.md).

This overview is written for a reader who knows Binney & Tremaine, *Galactic Dynamics*: surfaces of section,
action–angle variables and tori, resonances, resonant trapping and the pendulum, and KAM and resonance overlap.
All of this is in its Chapter 3, *The orbits of stars*.

## What kind of result is on a figure

The project compares one numerically solved system, Hénon–Heiles, with a ladder of approximations built from an
integrable one, Toda:

| Rung | What it is | Where |
|---|---|---|
| **HH, numerical** | Orbits of Φ_HH integrated numerically. Gives SALI chaos maps, periodic orbits with residues, section curves, and rotation numbers. This is the truth everything is tested against. | all folders |
| **Toda tori, exact** | Tori of the integrable Toda Hamiltonian, computed numerically to machine precision: actions J, frequencies Ω, angles θ, Fourier coefficients h_k of Δ = Φ_HH − Φ_T. | 02 |
| **0th order** | Toda's own frequencies, with Δ ignored. | 03, 04, 05 |
| **1st-order PT** | Averaged Hamiltonian H̄ = H_T + h₀(J), plus a pendulum for each resonance K·Ω̄ = 0 (the triple-orbit island K = (0,3); the loop chains). | 03, 04, 06 |
| **2nd-order PT** | Adds the second-order average H₂ and the resonant amplitude correction C_K. | 05, 06, 09 |
| **Oscillator normal form** | Birkhoff–Gustavson perturbation theory about the harmonic oscillator, order N = 4–10: the standard approach, used as the competitor. | 04, 06 |
| **Structural member** | Same ladder, but about the Toda member κΦ_T(a x) fitted to HH at each energy instead of plain Toda. | 06, 07 |
| **Resonant reference H_ref** | H̄(J) + 2A(J) cos 3θ₂: an exactly integrable Hamiltonian that already contains the triple-orbit island and its separatrix. | 07 |
| **PT about H_ref** | The remainder H − H_ref treated as a perturbation of H_ref's own tori. It gives the p/q island chains and, through their overlap (Chirikov 2/3 rule), the edge of the chaotic layer. | 07 |
| **Calibrated H_ref** | H_ref with 3 parameters per energy fitted to HH's stable and unstable triple orbits. Agreement at those three numbers is input, not prediction. | 07 |

## Energies and units

- **E** is always the HH energy (HH escapes at E = 1/6).
- **Toda tori** are labelled by their own energy E_T. To first order an HH orbit of energy E lies on the torus with
  H̄ = E_T + h₀ = E.
- **Structural member.** Its theory runs in member units: E″ = E/κ, coordinates X = a x, momenta P = p/√κ. Figures
  show section areas in HH units (member area × √κ/a). Rotation numbers and residues need no conversion.
- **Section.** Always x = 0, p_x > 0, plotted in (y, p_y). An invariant curve encloses an area equal to 2π × the
  action of its cycle. That is why "rotation number vs enclosed area" is used to compare tori without reference to
  coordinates.

## Folders


### [01_hh_phase_space](01_hh_phase_space.md): HH phase space

- [`chaos_maps_hh.png`](../../figures/01_hh_phase_space/chaos_maps_hh.png)
- [`note_potential_contours.png`](../../figures/01_hh_phase_space/note_potential_contours.png)
- [`periodic_families_hh.png`](../../figures/01_hh_phase_space/periodic_families_hh.png)
- [`periodic_orbits_hh.png`](../../figures/01_hh_phase_space/periodic_orbits_hh.png)
- [`chain_orbits__loop.png`](../../figures/01_hh_phase_space/chain_orbits__loop.png)
- [`chain_orbits__more.png`](../../figures/01_hh_phase_space/chain_orbits__more.png)
- [`regular_fraction_hh.png`](../../figures/01_hh_phase_space/regular_fraction_hh.png)
- [`sos_compare.png`](../../figures/01_hh_phase_space/sos_compare.png)
- [`sos_gallery__high.png`](../../figures/01_hh_phase_space/sos_gallery__high.png)
- [`sos_gallery__low.png`](../../figures/01_hh_phase_space/sos_gallery__low.png)

### [02_toda_tori](02_toda_tori.md): Toda's exact tori

- [`note_actions_stepping.png`](../../figures/02_toda_tori/note_actions_stepping.png)
- [`note_check1_spectrum.png`](../../figures/02_toda_tori/note_check1_spectrum.png)
- [`note_check2_angles.png`](../../figures/02_toda_tori/note_check2_angles.png)
- [`toda_actions.png`](../../figures/02_toda_tori/toda_actions.png)

### [03_first_order_toda](03_first_order_toda.md): First-order perturbation theory about Toda

- [`islands_compare.png`](../../figures/03_first_order_toda/islands_compare.png)
- [`islands_phase.png`](../../figures/03_first_order_toda/islands_phase.png)
- [`phase3_summary.png`](../../figures/03_first_order_toda/phase3_summary.png)
- [`resonances_kOmega__pendulum.png`](../../figures/03_first_order_toda/resonances_kOmega__pendulum.png)
- [`resonances_kOmega__zeros.png`](../../figures/03_first_order_toda/resonances_kOmega__zeros.png)

### [04_toda_vs_oscillator](04_toda_vs_oscillator.md): Toda-based theory vs the oscillator normal form

- [`compare_integrals_fraction.png`](../../figures/04_toda_vs_oscillator/compare_integrals_fraction.png)
- [`compare_integrals_maps__E0.083.png`](../../figures/04_toda_vs_oscillator/compare_integrals_maps__E0.083.png)
- [`compare_integrals_maps__E0.105.png`](../../figures/04_toda_vs_oscillator/compare_integrals_maps__E0.105.png)
- [`compare_integrals_maps__E0.125.png`](../../figures/04_toda_vs_oscillator/compare_integrals_maps__E0.125.png)
- [`compare_integrals_maps__E0.145.png`](../../figures/04_toda_vs_oscillator/compare_integrals_maps__E0.145.png)
- [`compare_integrals_maps__E0.163.png`](../../figures/04_toda_vs_oscillator/compare_integrals_maps__E0.163.png)
- [`compare_integrals_sections.png`](../../figures/04_toda_vs_oscillator/compare_integrals_sections.png)
- [`loop_chains.png`](../../figures/04_toda_vs_oscillator/loop_chains.png)
- [`stability_compare.png`](../../figures/04_toda_vs_oscillator/stability_compare.png)

### [05_origin_of_chaos](05_origin_of_chaos.md): Where HH's chaos comes from

- [`harmonic_channels.png`](../../figures/05_origin_of_chaos/harmonic_channels.png)
- [`harmonic_channels_maps__hh_minus.png`](../../figures/05_origin_of_chaos/harmonic_channels_maps__hh_minus.png)
- [`harmonic_channels_maps__toda_plus.png`](../../figures/05_origin_of_chaos/harmonic_channels_maps__toda_plus.png)
- [`quartic_comparison.png`](../../figures/05_origin_of_chaos/quartic_comparison.png)
- [`second_order__loop.png`](../../figures/05_origin_of_chaos/second_order__loop.png)
- [`second_order__triple.png`](../../figures/05_origin_of_chaos/second_order__triple.png)
- [`toda_to_hh_maps__mixing.png`](../../figures/05_origin_of_chaos/toda_to_hh_maps__mixing.png)
- [`toda_to_hh_maps__truncation.png`](../../figures/05_origin_of_chaos/toda_to_hh_maps__truncation.png)
- [`toda_to_hh_order__distance.png`](../../figures/05_origin_of_chaos/toda_to_hh_order__distance.png)
- [`toda_to_hh_order__fractional.png`](../../figures/05_origin_of_chaos/toda_to_hh_order__fractional.png)
- [`toda_to_hh_order__vs_energy.png`](../../figures/05_origin_of_chaos/toda_to_hh_order__vs_energy.png)
- [`toda_to_hh_scaling__mixing.png`](../../figures/05_origin_of_chaos/toda_to_hh_scaling__mixing.png)
- [`toda_to_hh_scaling__truncation.png`](../../figures/05_origin_of_chaos/toda_to_hh_scaling__truncation.png)
- [`twist_test.png`](../../figures/05_origin_of_chaos/twist_test.png)

### [06_structural_member](06_structural_member.md): The structural Toda member as reference

- [`chaotic_fraction.png`](../../figures/06_structural_member/chaotic_fraction.png)
- [`chirikov_dense.png`](../../figures/06_structural_member/chirikov_dense.png)
- [`chirikov_overlap.png`](../../figures/06_structural_member/chirikov_overlap.png)
- [`reference_comparison.png`](../../figures/06_structural_member/reference_comparison.png)
- [`second_order_full.png`](../../figures/06_structural_member/second_order_full.png)

### [07_resonant_reference_and_layer](07_resonant_reference_and_layer.md): The resonant reference H_ref and the chaotic layer

- [`chaotic_layer__island.png`](../../figures/07_resonant_reference_and_layer/chaotic_layer__island.png)
- [`chaotic_layer__loop.png`](../../figures/07_resonant_reference_and_layer/chaotic_layer__loop.png)
- [`resonant_reference.png`](../../figures/07_resonant_reference_and_layer/resonant_reference.png)
- [`separatrix_three_ways.png`](../../figures/07_resonant_reference_and_layer/separatrix_three_ways.png)
- [`second_order_layer__island.png`](../../figures/07_resonant_reference_and_layer/second_order_layer__island.png)
- [`second_order_layer__loop.png`](../../figures/07_resonant_reference_and_layer/second_order_layer__loop.png)
- [`second_order_layer_cal__island.png`](../../figures/07_resonant_reference_and_layer/second_order_layer_cal__island.png)
- [`second_order_layer_cal__loop.png`](../../figures/07_resonant_reference_and_layer/second_order_layer_cal__loop.png)
- [`resonance_staircase.png`](../../figures/07_resonant_reference_and_layer/resonance_staircase.png)
- [`overlap_chaos_map__E0.105.png`](../../figures/07_resonant_reference_and_layer/overlap_chaos_map__E0.105.png)
- [`overlap_chaos_map__E0.125.png`](../../figures/07_resonant_reference_and_layer/overlap_chaos_map__E0.125.png)

### [08_stickiness](08_stickiness.md): Stickiness and statistics of the chaotic sea

- [`orbit_gallery_E0.125__chaotic.png`](../../figures/08_stickiness/orbit_gallery_E0.125__chaotic.png)
- [`orbit_gallery_E0.125__regular.png`](../../figures/08_stickiness/orbit_gallery_E0.125__regular.png)
- [`orbit_gallery_E0.155__chaotic.png`](../../figures/08_stickiness/orbit_gallery_E0.155__chaotic.png)
- [`orbit_gallery_E0.155__regular.png`](../../figures/08_stickiness/orbit_gallery_E0.155__regular.png)
- [`poisson_maps.png`](../../figures/08_stickiness/poisson_maps.png)
- [`poisson_summary.png`](../../figures/08_stickiness/poisson_summary.png)
- [`stickiness__lyapunov.png`](../../figures/08_stickiness/stickiness__lyapunov.png)
- [`stickiness__trapping.png`](../../figures/08_stickiness/stickiness__trapping.png)
- [`sticky_attribution.png`](../../figures/08_stickiness/sticky_attribution.png)
- [`sticky_zones.png`](../../figures/08_stickiness/sticky_zones.png)

### [09_method_checks](09_method_checks.md): Methodology checks

- [`method_checks__crossing.png`](../../figures/09_method_checks/method_checks__crossing.png)
- [`method_checks__eps_scaling.png`](../../figures/09_method_checks/method_checks__eps_scaling.png)
- [`method_checks__torus_shape.png`](../../figures/09_method_checks/method_checks__torus_shape.png)
- [`method_checks__torus_shape_scaling.png`](../../figures/09_method_checks/method_checks__torus_shape_scaling.png)

### [10_torus_mapping](10_torus_mapping.md): Torus mapping for the Chirikov test

- [`torus_mapping__step1.png`](../../figures/10_torus_mapping/torus_mapping__step1.png)
- [`torus_mapping__step2.png`](../../figures/10_torus_mapping/torus_mapping__step2.png)
- [`torus_mapping__step3.png`](../../figures/10_torus_mapping/torus_mapping__step3.png)
- [`torus_mapping__scan.png`](../../figures/10_torus_mapping/torus_mapping__scan.png)
- [`torus_mapping__hh_checks.png`](../../figures/10_torus_mapping/torus_mapping__hh_checks.png)
- [`torus_mapping__sos.png`](../../figures/10_torus_mapping/torus_mapping__sos.png)
- [`torus_mapping__widths.png`](../../figures/10_torus_mapping/torus_mapping__widths.png)
- [`torus_mapping__toys.png`](../../figures/10_torus_mapping/torus_mapping__toys.png)
- [`torus_mapping__overlap_vs_chaos.png`](../../figures/10_torus_mapping/torus_mapping__overlap_vs_chaos.png)
- [`torus_mapping__chaotic_orbit.png`](../../figures/10_torus_mapping/torus_mapping__chaotic_orbit.png)
- [`torus_mapping__breakup_sections.png`](../../figures/10_torus_mapping/torus_mapping__breakup_sections.png)
- [`torus_mapping__breakup_rho.png`](../../figures/10_torus_mapping/torus_mapping__breakup_rho.png)
- [`torus_mapping__overlap_theory_vs_hh.png`](../../figures/10_torus_mapping/torus_mapping__overlap_theory_vs_hh.png)
- [`torus_mapping__overlap_bounce.png`](../../figures/10_torus_mapping/torus_mapping__overlap_bounce.png)

### [11_resonance_overlap](11_resonance_overlap.md): How resonance overlap makes HH chaotic

The step-by-step explainer is [../resonance_overlap/README.md](../resonance_overlap/README.md); it uses these and figures from 01, 07 and 10.

- [`overlap_story__one_resonance.png`](../../figures/11_resonance_overlap/overlap_story__one_resonance.png)
- [`overlap_story__s_along_chains.png`](../../figures/11_resonance_overlap/overlap_story__s_along_chains.png)

### archive_k1le3

Superseded versions of the `--k7` figures made with Fourier harmonics k₁ ≤ 3 only. They are kept so the effect of the truncation can be seen ([../sections/method_checks.md](../sections/method_checks.md) §6, [../sections/better_reference.md](../sections/better_reference.md) §9). Do not use them for results.
