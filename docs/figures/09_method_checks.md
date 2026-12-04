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

---

## `method_checks__torus_shape.png`, `method_checks__torus_shape_scaling.png`: are the predicted tori the right *shape*?

**Made by.** `.venv/Scripts/python scripts/torus_shape.py` (~10 min, 14 processes; `--plot` redraws). Results are in
`results/torus_shape.txt`. The calibrated island case is `--cal`, giving `results/torus_shape_cal.txt`. The idea
comes from the collaborator's perturbed-torus diagnostics
([collaborator_comparison.md](../sections/collaborator_comparison.md)).

**Why.** Every other test compares rotation numbers with enclosed areas, i.e. frequencies. This one compares the
section curve of a predicted torus point by point with the section curve of a numerically integrated orbit.

**What is computed.** Three predictions of the same section curve (x = 0, p_x > 0), at HH energy E = 0.105:
- **0th order (blue, dotted).** The exact member (Toda) torus through a point of the numerical orbit, with its
  actions held constant. Loop side only: inside the island the member torus through a point is a loop torus, not
  comparable.
- **H_ref torus (orange, dashed).** The torus of the resonant reference H_ref = H̄(J) + 2A(J) cos 3θ₂, with
  second-order H̄ and A and k₁ ≤ 7, drawn as if its normal-form variables (J′, θ′) were the member's.
- **H_ref + 1st-order generator (green, solid).** The same torus mapped back to the member's variables with the
  first-order Lie generator: J = J′ − ∂w/∂θ, where ∂w/∂θ = Σ k h_k e^{ik·θ}/(k·Ω) over the non-resonant k.
  - Each point needs the member torus at its (θ₂, J₂), rebuilt in the stored basis.
  - The shift in J is applied by linearising z(J, θ) over neighbouring tori.

**The numerical side.** An orbit of H_ε = member + εΔ″ (ε = 1 is HH) is launched on each predicted curve. The
first launch point whose orbit goes all the way round the curve is used; chain-locked orbits are rejected.

**The error.** The rms distance of the predicted points from the numerical curve, divided by the rms radius of
the predicted curve.

**How to read it.** The first figure shows the three panels at ε = 1:
- the loop side at 35% and at 70% of the separatrix area;
- inside the triple-orbit island at 50%.

Grey dots are the HH orbit. The second figure shows the error against ε on log axes, with ε and ε² reference lines.

**What it shows.**

| Torus | ε | 0th order | H_ref torus | H_ref + generator |
|---|---|---|---|---|
| loop, 35% | 1 / 0.5 / 0.25 | 12.9 / 3.7 / 1.6% | 6.0 / 2.9 / 1.4% | 3.4 / 0.40 / 0.095% |
| loop, 70% | 1 / 0.5 / 0.25 | 5.4 / 2.9 / 1.9% | 16 / 2.0 / 0.96% | 3.4 / 0.27 / 0.059% |
| island, 50% | 1 / 0.5 / 0.25 | — | 5.2 / 1.9 / 0.96% | 5.3 / 2.8 / 1.1% |

- **Loop side.** The H_ref torus alone is off at O(ε), as a normal-form torus must be. Mapped back with the
  generator, the error falls as ε² (×4.2 and ×4.6 per halving). That is the scaling first-order theory requires,
  so the generator, its sign and the angle conventions are all right. On HH itself (ε = 1) the predicted loop tori
  match the true ones to 3.4% in shape.
- **Island.** The generator does not help.
  - **What H_ref gets right.** The predicted curve encloses exactly H_ref's own action: 0.0550 vs 2πJ_lib = 0.0553,
    member units.
  - **What is missing.** The HH orbit through the same point encloses 11% more at ε = 1 (5% at 0.5, 2% at 0.25).
    The absolute area mismatch falls as ε² (×3.5, ×3.3 per halving), so it is the second-order part of the
    torus-to-coordinates map.
  - **Why it matters only here.** That ε² error is small next to the O(1) loop tori, but not next to an island
    only √ε wide.
  - **The fix.** Island shapes need the second-order generator, which is exactly the collaborator's second-order
    embedding W_J g₂ + ½W_JJ g₁g₁.
  - **Calibration cannot help.** The calibrated H_ref gives the same 5.4% (`--cal`), because it changes H_ref's
    energy function, not the map back to coordinates.

**Caveats.**
- Each value is one torus and one numerical orbit.
- The 70% loop torus at ε = 1 lies near the 1/8 chain, which is why the uncorrected error jumps to 16% there.
- The linearisation of z(J, θ) is itself accurate only to O(δJ²), the same order as the first-order shape error.
