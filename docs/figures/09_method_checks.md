# 09 — Method checks

These figures summarise the methodology audit ([sections/method_checks.md](../sections/method_checks.md)). They
show the two checks that are easiest to see as a picture. The other checks are listed below.

Redraw both from the saved results (seconds): `.venv/Scripts/python scripts/method_checks.py plot`

---

## `method_checks__eps_scaling.png`: is the perturbation theory a correct expansion?

**What is computed.**
- **The family of Hamiltonians.** H_ε = (member) + εΔ″, at fixed member energy E″ = E/κ with HH energy
  E = 0.105. ε = 1 is exactly Hénon–Heiles, written in member units. ε < 1 scales the non-integrable part down.
- **Numerical side.** For each ε, about 300 orbits of H_ε are integrated (Yoshida-4, t = 3000). The regular ones
  give a rotation number ρ (about the loop orbit, or about the stable triple orbit) and the section area they
  enclose (section x = 0, p_x > 0).
- **Perturbation-theory side.** The resonant reference H_ref is built for the same ε with two orders:
  - **1st order:** H̄ = H_T + εh₀ and resonance amplitude A = ε|h₍₀,₃₎|.
  - **2nd order:** H̄ = H_T + εh₀ + ε²H₂ and A = |εh₍₀,₃₎ + ε²C₍₀,₃₎|.
- **The comparison.** H_ref's ρ is read off at each numerical torus's area. The plotted error is the median
  |ρ_predicted − ρ_numerical| over tori with 10–80% of the separatrix area.

**How to read it.**
- **Panels.** Left: the loop side, i.e. tori around the loop orbit, outside the triple-orbit separatrix. Right:
  tori inside the triple-orbit island.
- **Reference lines.** The grey lines have slopes ε² and ε³. A correct n-th-order theory leaves an error that
  falls like ε^{n+1}.
- **Markers.** Blue: first order. Red: second order using Fourier harmonics with fast index k₁ ≤ 3 only. Green:
  second order with k₁ ≤ 7.

**What it shows.**
- **First order** falls as ε² on both sides, so it is correct.
- **Loop side, second order with k₁ ≤ 3,** still falls only as ε², so an ε² term is missing. With k₁ ≤ 7 it falls
  as ε³, reaching 3e-6 at ε = 1/8. The missing term was the large fast harmonics, k₁ = 4–7, in the second-order
  average H₂.
- **Consequence.** Every second-order result in the project uses k₁ ≤ 7 (the `--k7` runs). At ε = 1, real HH,
  the loop-side error is 4× smaller than with k₁ ≤ 3.
- **Island side.** Second order beats first order by a factor that shrinks ∝ ε, so no ε² term is missing there.
  At ε = 1 the remaining island error (1e-2) is higher order. The calibrated H_ref
  (`07_resonant_reference_and_layer`) absorbs it.

**Caveats.**
- Each point is a median over 20–70 tori.
- At ε = 1/8 the island has too few tori in the 10–80% window, so it is not plotted.
- The k₁ ≤ 3 island curve falling slightly faster than the k₁ ≤ 7 one is a partial cancellation of errors, not a
  better theory. See method_checks.md §6.

---

## `method_checks__crossing.png`: which frequency does the surface of section count?

**What is computed.**
- **Exact frequencies.** The lines are the frequencies Ω₁ (fast) and Ω₁ + Ω₂ of the Toda tori stored for the
  E = 0.105 grid, one row at Toda energy E_T = 0.202 in member units. They are computed exactly from each torus's
  period lattice.
- **Numerical rates.** The black points are the measured rate at which numerically integrated Toda orbits on
  those tori cross the section x = 0 with p_x > 0, over t = 3000.

**How to read it.**
- **Horizontal axis.** u = I/I_max runs across the Toda torus family at fixed energy:
  - u = ±1 are the two loop orbits (counter-rotating);
  - u = 0 is the resonant torus, the one that breaks into HH's triple-orbit island.
- **Points against lines.** Each point lies on the frequency combination that the section actually counts.

**What it shows.**
- **The switch.** On u > 0 the section is crossed at Ω₁ + Ω₂. On u < 0 it is crossed at Ω₁.
- **Why.** This must happen. The mirror symmetry u → −u maps Ω to (Ω₁ + Ω₂, −Ω₂), so no single combination k·Ω can
  be the crossing rate on both sides. The switch is at the resonant torus, which contains an orbit lying in the
  section plane (along the y axis).
- **Consequence for the rotation-number formulas.** In the angle variables of the stored basis:
  - about the loop orbit (u > 0): ρ = Ω₂/(Ω₁ + Ω₂);
  - inside the island, which straddles u = 0 where the two counts agree: ρ = ν/Ω₁′.

  The reference H_ref uses exactly these. On u < 0 the tori cut this section in arcs, not closed curves about the
  other loop orbit, which is why that side is never used with these formulas.

**Caveat.** The measured rates carry ~1e-4 error from the finite integration time. The deviations visible from
the lines are of that size.

---

## Checks without a figure (see [sections/method_checks.md](../sections/method_checks.md))

- **Actions vs frequencies across the stored torus grids:** consistent to 1e-5.
- **Mirror symmetry** on every stored torus: to 2e-10. It also found and repaired corrupt nodes in four files.
- **Canonicity:** the Poisson brackets of the computed (θ, J) are canonical to 1e-6, on both sides of u = 0 and
  both halves of each torus.
- **Fourier coefficients h_k** match windowed time averages along orbits to 2e-7, phases included.
