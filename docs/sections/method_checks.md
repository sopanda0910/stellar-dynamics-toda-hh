# Methodology audit: tori, action–angle variables, Fourier coefficients and perturbation theory

Script: `scripts/method_checks.py <part>` (parts `grid`, `canon`, `cross`, `fourier`, `eps`; `eps --k7` uses the
k₁ ≤ 7 harmonics). Outputs: `results/method_checks_<part>.txt`. The measured H_ε tori are cached in
`results/method_checks_eps_meas.pkl`.

Every number the perturbation theory produces rests on a chain of steps:
1. building Toda (member) tori;
2. the action–angle variables on them;
3. the Fourier coefficients h_k of Δ″ in those angles;
4. the first- and second-order averages and the resonant reference H_ref built from them;
5. reading H_ref's rotation numbers and section areas.

Each check below tests one step against something computed independently: a different method, a different
quantity, or the orbits themselves. None of them reuses the step it checks.

Conventions are those of the rest of the project. Section x = 0, p_x > 0. Member coordinates are X = a x,
P = p/√κ, energy E″ = E/κ. u = I/I_max runs across the torus family, +1 being the cw loop orbit that the H_ref
loop side is built on. Angles are measured from the point z₀ of each torus on the line x = 0, p_y = 0.

---

## 1. Analytic review (code read against the derivations)

**Rescaling to the structural member** (`structural_toda.py`).
- With x = X/a, p = √κ P and τ = a√κ t, HH becomes exactly P²/2 + Φ_T(X) + Δ″(X), where
  Δ″ = Φ_HH(X/a)/κ − Φ_T(X).
- dx∧dp = (√κ/a) dX∧dP, so HH section areas are member areas × √κ/a. This is the factor `sc` used everywhere.
- Rotation numbers are invariant under the rescaling, and H_HH = κ H″.

**Angles are canonical because their origin lies on a Lagrangian surface.**
- Each torus's angle origin z₀ is on {x = 0, p_y = 0, p_x > 0}. The symplectic form dx∧dp_x + dy∧dp_y vanishes
  on that surface, so it is Lagrangian.
- Angles measured from a Lagrangian section are canonical, θ = ∂S/∂J. The base-point term −p·∂q₀/∂J is a closed
  1-form, hence a gradient.
- This matters because the phases of h_k vary with J. The second-order resonant term C_K and the h₍₀,₃₎ phase are
  only meaningful in canonical angles. It is confirmed numerically in §3.

**Second-order average** (`second_order.py`). The Lie generator w = Σ h_k e^{ik·θ}/(i k·Ω) gives
- H₂ = ½⟨{h̃, w}⟩ = −½ Σ_{k≠0} k·∂_J(|h_k|²/(k·Ω)).
- The code computes −div_J Q with Q_j = Σ over the half-plane of k_j|h_k|²/(k·Ω). The terms k and −k are
  equal, so the half-plane sum absorbs the ½. This is correct.
- Zeroth-order (Toda) frequencies in the divisor are correct at this order.

**Second-order resonant coefficient** (`second_order_full.py`, `C_field`). The K-harmonic at second order is
½{h_NR, w} + {h_R, w} (R = resonant set, including k = 0). Written out,
C_K = ½ Σ_{k+k′=K} [(k·∂_J W_{k′}) h_k − (k′·∂_J h_k) W_{k′}], with W = h/(k·Ω).
- The code sums only non-resonant k and k′ with weight ½.
- The {h_R, w} cross terms need k ∈ R and k′ = K − k non-resonant. For K = (0,3), every (0, k₂) is resonant at
  u = 0. For K = (1,−4), K − k is a multiple of K for every k ∈ R. So these terms vanish in both cases, and
  the code is complete for both resonances it is used on.

**Resonant reference H_ref = H̄(J) + 2A(J) cos 3θ₂** (`resonant_reference.py`).
- **Island action.** cos 3θ₂ = c(J₂) bounds one island in θ₂ over a width 2(π − arccos c)/3. So
  J_lib = (2/3π)∫₀^{u_m}(π − arccos c) dJ₂, using J₂′(−u) = J₂′(u) from the mirror symmetry. Correct.
- **Circulating action.** H increases with J₂ on u > 0. The fraction of θ₂ below the level curve at height J₂
  is 1 − arccos(c)/π. Correct.
- **Frequencies.** ν = 1/(∂J/∂E) and Ω₁′ = −(∂J/∂J₁)/(∂J/∂E). Correct.
- **Section rotation numbers.**
  - Island: ρ = ν/Ω₁′.
  - Loop side: ρ = ν/(Ω₁′ + ν).
  - Both need the section crossing frequency to be Ω₁ + Ω₂ on u > 0, and the island's crossing frequency to
    be Ω₁′. Tested in §4.
- **Dropped first-order resonant harmonics.** h₍₀,₆₎ and h₍₀,₉₎ are also exactly resonant at u = 0 and are
  dropped. On the grid, |h₍₀,₆₎/h₍₀,₃₎| = 3e-4 (E = 1/12), 7e-4 (0.105) and 1.4e-3 (0.125). Negligible.
- **Real amplitude.** h₍₀,₃₎ is real and positive on every node: |Im h₍₀,₃₎|/|h₍₀,₃₎| ≤ 1.5e-9. Reality
  h₋ₖ = h̄ₖ holds to 1e-18. So dropping the phase of the resonant term is exact.

**Grid nodes.** `row()` can nudge u by ±2–5e-3 when a lattice search fails, which would put a torus off its
spline node. No stored node is nudged: max |u − U| = 0 at all three layer energies.

---

## 2. Stored grids (`grid`)

Checks on `structural_rows.pkl` and `structural_rows_k7.pkl` at E = 1/12, 0.105 and 0.125 (interior nodes):

| E | ∂J/∂(E,I)·B − 1, max (median) | Asymmetry of ∂Ω̄/∂J (2nd order), max | Mirror u → −u, relative error |
|---|---|---|---|
| 1/12 | 7.5e-7 (2.8e-8) | 1.9e-5 | ≤ 3e-11 |
| 0.105 | 3.0e-6 (5.4e-8) | 5.1e-5 | ≤ 3e-11 |
| 0.125 | 1.0e-5 (9.3e-8) | 1.3e-4 | ≤ 4e-10 |

- **∂J/∂(E,I)·B = 1.** The left factor is spline derivatives of the stored actions across tori. B = [Ω; Ω^I] is
  the stored frequencies, from each torus's own period lattice. Their product is the identity. So actions and
  frequencies are mutually consistent, and the basis is continued without jumps.
- **Hessian symmetry.** The second-order frequency Hessian ∂Ω̄/∂J is symmetric to 1e-4 or better. A Hessian is
  symmetric only if the frequencies are the gradient of a single function, so this is a built-in check.
- **Mirror relation.** At 0.125 it includes the 21 nodes repaired from it. Every node computed independently on
  the other side still satisfies it to 4e-10.

## 3. Canonicity of (θ, J) (`canon`)

Test points:
- E_T = 0.1;
- u = +0.6, +0.2, −0.3, −0.7;
- five angle pairs each, on both halves of the torus (p_x > 0 and p_x < 0).

At each point, (θ(z), J(z)) is computed for z ± h e_j (h = 1e-5) with no reference to the base torus's angle
grid. The method is a fresh torus through each displaced point, its own p_y = 0 origin, the basis matched to
the base torus, and Newton for the angles.

The Poisson-bracket matrix D S Dᵀ equals the canonical one at all 20 points:
- {θᵢ, Jⱼ} = δᵢⱼ to 1e-6;
- {θ₁, θ₂} ≤ 2e-7;
- {J₁, J₂} ≤ 2e-11.

So the construction of actions, angles, origin and basis is canonical on both sides of the resonant torus and on
both halves of each torus. There is no sign flip anywhere.

## 4. Which frequency the section counts (`cross`)

The test orbits start exactly on stored nodes: E = 0.105, middle E_T row, nodes nearest u = ±0.8, ±0.4, ±0.1.

| u | Crossing frequency (orbit) | Matches | Rotation about cw loop centre (orbit) | Ω₂/(Ω₁+Ω₂) |
|---|---|---|---|---|
| +0.82 | 1.188984 | Ω₁+Ω₂ = 1.188956 | 0.113862 | 0.113862 |
| +0.39 | 1.161353 | Ω₁+Ω₂ = 1.161394 | 0.056197 | 0.056197 |
| +0.10 | 1.139101 | Ω₁+Ω₂ = 1.138969 | 0.014177 | 0.014179 |
| −0.10 | 1.139422 | Ω₁ = 1.138969 | — | — |
| −0.39 | 1.161189 | Ω₁ = 1.161394 | — | — |
| −0.82 | 1.189103 | Ω₁ = 1.188956 | — | — |

**The section's cycle class changes at u = 0.**
- On u > 0 the section x = 0, p_x > 0 is crossed at Ω₁ + Ω₂. On u < 0 it is crossed at Ω₁.
- It has to be so. The mirror map gives Ω(−u) = (Ω₁ + Ω₂, −Ω₂)(u), so no fixed k·Ω can be the crossing
  frequency on both sides.
- The I = 0 torus contains the line orbit along the y axis, which lies inside the section plane. That is where
  the crossing count changes.

**Consequences for H_ref.**
- The loop formula ρ = ν/(Ω₁′ + ν) is right on u > 0, where all circulating H_ref tori used here lie.
- The island formula ρ = ν/Ω₁′ is right too. The island straddles u = 0, where the two counts agree (Ω₂ = 0),
  and θ₂ has zero mean on a librating torus.
- On u < 0 the tori cut the p_x > 0 section in C-shaped arcs, not closed curves about the ccw loop centre. There
  is no rotation number about that centre on this section, so the u < 0 side must not be used with the u > 0
  formulas, and H_ref never does.

(A first run used orbits started at u = 0.8 and compared them with the node at 0.8245. That produced spurious
0.1–3% mismatches, which disappear when the orbit starts on the node.)

## 5. Fourier coefficients (`fourier`)

Independent estimate: h_k = ⟨Δ″(x(t)) e^{−ik·Ωt}⟩ along an orbit started at the torus origin, with
θ(t) = Ω t, a sin² window and T = 4000. It is compared with the stored 64×64 angle-grid FFT (`h7`) at
u = ±0.485 (E = 0.105).

- Ten harmonics were tested: k = (0,0), (0,3), (1,−4), (1,−1), (2,−1), (3,0), (4,−2), (4,2), (5,−10), (7,1).
- All agree to |Δh|/max|h| ≤ 2e-7, phases included, on both sides of u = 0.
- Symmetry-forbidden harmonics, such as (2,−1), (4,−2) and (7,1), come out at ~1e-10 from the orbit and ~1e-16
  from the grid.

This also verifies the angle origin and the sign of the basis independently of §3. A wrong origin or an
orientation flip would rotate the phases.

## 6. Perturbation theory as an expansion in ε (`eps`)

**Construction.**
- H_ε = member + εΔ″, at the fixed member energy E″ = 0.105/κ. ε = 1 is HH.
- For each ε, about 300 orbits are integrated, started on rays from the numerically continued loop and
  stable-triple centres of H_ε. The regular ones give the section rotation number and enclosed area.
- The resonant H_ref is built for the same ε with:
  - **first order:** H̄ = H_T + εh₀ and A = ε|h₍₀,₃₎|;
  - **second order:** H̄ = H_T + εh₀ + ε²H₂ and A = |εh₍₀,₃₎ + ε²C₍₀,₃₎|.
- The error is the median of (predicted − measured) ρ over tori with 10–80% of the separatrix area.

**What to expect.** A correct n-th-order theory leaves an error ∝ ε^{n+1}. This is the sharpest test available:
it does not depend on how good the member is, only on whether the terms are derived and coded correctly.

Results with the k₁ ≤ 3 harmonics (`structural_rows.pkl`, as `resonant_reference.py` uses):

| ε | Loop, 1st order | Loop, 2nd order | Island, 1st order | Island, 2nd order |
|---|---|---|---|---|
| 1 | −4.2e-3 | −2.6e-3 | −2.0e-2 | −9.6e-3 |
| 1/2 | −1.2e-3 | −6.2e-4 | −4.4e-3 | −8.7e-4 |
| 1/4 | −2.8e-4 | −1.3e-4 | −1.3e-3 | −1.0e-4 |
| 1/8 | −1.1e-4 | −4.6e-5 | (too few tori) | (too few tori) |

- **First order falls ∝ ε² on both sides.** First order is correct.
- **Island side, second order: correct.** The error falls faster than ε² (×11, then ×8 per halving). So H₂ and
  C₍₀,₃₎ supply the complete ε² island term.
- **Loop side, second order: an ε² term is missing.** The error still falls only ∝ ε², at ~0.4–0.6 of the
  first-order error.
- **Suspected cause: k₁ truncation.** The k₁ ≤ 3 grid omits the fast harmonics k₁ = 4–7, which are the largest
  (|h_k₁| peaks at k₁ = 4). Their |h_k|²/(k·Ω) terms belong in H₂.
With the k₁ ≤ 7 harmonics (`structural_rows_k7.pkl`, `method_checks.py eps --k7`,
`results/method_checks_eps_k7.txt`); first order is unchanged:

| ε | Loop, 1st order | Loop, 2nd order (k₁ ≤ 7) | Island, 1st order | Island, 2nd order (k₁ ≤ 7) |
|---|---|---|---|---|
| 1 | −4.2e-3 | −4.4e-4 (median abs 6.2e-4) | −2.0e-2 | −1.1e-2 |
| 1/2 | −1.2e-3 | −7.4e-5 (7.9e-5) | −4.4e-3 | −1.4e-3 |
| 1/4 | −2.8e-4 | −7.6e-6 (8.5e-6) | −1.3e-3 | −3.0e-4 |
| 1/8 | −1.1e-4 | +2.8e-7 (2.7e-6) | — | — |

- **Loop side: fixed.** The second-order error now falls ×7.8, then ×9.2 per halving of ε, i.e. ∝ ε³. At ε = 1/8
  it reaches the measurement floor. So the missing ε² term was the fast harmonics k₁ = 4–7 in H₂, and the
  second-order average is correct once they are included. Even at ε = 1 (HH itself) the loop-side error drops 4×,
  from 2.6e-3 to 6.2e-4.
- **Consequence.** Every result built on the k₁ ≤ 3 grid carries this ε² loop-side error. That covers
  `resonant_reference.py` before `--k7` was added, and the dense-energy scripts of `better_reference.md`.
  The layer pipeline (`chaotic_layer`, `second_order_layer`, `calibrated_reference`) already used `--k7`. All of
  them were rerun with `--k7` on 2026-12-04, from k₁ ≤ 7 harmonics of the same tori (`rows_k7.py`).
  - **H_ref vs HH:** loop-side ρ rms 0.0016 / 0.0028 → 0.0003 / 0.0007 at E = 1/12 / 0.105.
  - **Structural member:** second-order loop ρ error −1.3 / −2.2 / −4.1% → −0.3 / −0.9 / −2.5%.
  - The full table is in [better_reference.md](better_reference.md) §9.
- **Island side.** With k₁ ≤ 7 the second-order error falls ×7.7, then ×4.7. With k₁ ≤ 3 it was ×11, then ×8.7.
  Either way it falls clearly faster than first order: second order over first order goes 0.53 → 0.32 → 0.24,
  shrinking ∝ ε. So no ε² term is missing on the island side. With three usable ε values, and ~20–30 island tori
  each, the exact power is not pinned down. At ε = 1 the remaining island error (1.1e-2) is the higher-order
  residual that `calibrated_reference.py` absorbs.
- **Caveat.** The k₁ ≤ 3 island numbers falling *faster* than the k₁ ≤ 7 ones is not evidence that k₁ ≤ 3 is
  better. Both are beyond second order. The k₁ ≤ 3 H₂ is wrong at ε² on the loop side, and the island interior
  shares the same H₂.

## 6.1 Grid integrity scan (`fix_mirror_rows.py --scan`)

The mirror relation (§2) was applied to every stored torus file. It found the lattice-basis jump that had
corrupted E = 0.125 (u = −0.97 … −0.68, J₁ jumping to −1 … −8) in three more files:
- `dense_rows.pkl` at E = 0.13 / 0.135 / 0.15 (53 nodes);
- `sensitivity_rows.pkl` at 0.125 (70 nodes);
- `structural_rows_deformation_fit.pkl` at 1/12 (8 nodes).

How the repair was done and checked:
- The u ≥ 0 sides were checked smooth first: max relative second difference of J ≤ 7e-4, the same as the clean
  files.
- The bad nodes were then replaced by the mirror of their +u partner. Every file now passes to ≤2e-10.
- Rebuilding a repaired torus from its stored frequencies (`rows_k7.py`) reproduces the stored J to 1e-12 and h
  to 1e-12, an independent check of the repair.
- Effect on the k₁ ≤ 3 first-order results: ≤1e-4 relative (sensitivity study), and 0.6–1% on two second-order
  triple entries at 1/12 (deformation fit).

## 6.2 Torus shapes (`scripts/torus_shape.py`)

This test compares the section curve of a predicted torus with that of a numerically integrated orbit, for
H_ε = member + εΔ″ (full description in `docs/figures/09_method_checks.md`).

**Loop side: correct.**
- The H_ref torus mapped back with the first-order Lie generator (J = J′ − ∂w/∂θ) matches in shape with an error
  ∝ ε²: 0.40% → 0.095% and 0.27% → 0.059% from ε = 0.5 to 0.25.
- Without the generator the error is ∝ ε.
- On HH (ε = 1) the shape error is 3.4%.

**Island: needs second order.**
- H_ref's island tori are right in action, but the HH torus through the same point is larger by an absolute area
  ∝ ε².
- That is the second-order part of the coordinate map. It is negligible against the O(1) loop tori but not against
  an island √ε wide.
- Island shapes therefore need the second-order generator. Calibration cannot help: it changes H_ref, not the map.

## 6.3 Exact endpoints, Fourier resolution, integrator (`scripts/collab_checks.py`)

- **Endpoints.**
  - I_max(E) = (1 + 8E)^{3/2} − 1, the collaborator's Lax-matrix bound, equals our numerical maximum to ≤9e-16.
  - The loop orbit's closed form, S̃(q) = 3√(1+8E), gives the loop centres to 1e-9 and is conserved along the
    integrated orbit to 2e-12.
  - Our tori extrapolated from u = 0.97 to 1 reproduce the loop orbit: J₁ − J₂ → 0 to 5e-5, Ω₁ + Ω₂ → 2π/T_loop
    to 5e-6, and ρ → its monodromy rotation number to 4e-5.
- **Fourier resolution.** The stored 64² coefficients equal 128² to 2e-13 relative, at u = ±0.49, 0.05 and 0.92.
  No mode up to |k₂| = 30 is unresolved.
- **Integrator.** DOP853 against an independent 6th-order symplectic integrator on a regular HH orbit: section
  points agree to 3e-10 and the rotation number to 4e-12.

## 7. Summary

| Step | Status |
|---|---|
| Rescaling to the member, area factor √κ/a | correct (analytic) |
| Torus actions, frequencies, basis continuation | consistent to 1e-5 or better at every node (§2) |
| Angle variables | canonical to 1e-7 on both sides of u = 0 and both halves of the torus (§3) |
| Angle origin and orientation (the "sign around the torus") | consistent: mirror relation to 1e-10 (§2), Fourier phases match orbits to 2e-7 (§5) |
| Section rotation-number formulas | right for u > 0 and the island; the section's cycle class changes at u = 0 (§4) |
| h_k | match orbit time averages to 2e-7 (§5) |
| Torus shapes (loop side) | match numerical tori with error ∝ ε² after the first-order generator; 3.4% on HH (§6.2) |
| Torus shapes (island) | need the second-order generator (absolute error ∝ ε², large against the √ε-wide island) (§6.2) |
| Exact endpoints, FFT resolution, integrator | I_max to 1e-15, loop orbit to 1e-9; 64² FFT converged to 2e-13; DOP853 = Yoshida-6 to 3e-10 (§6.3) |
| Stored torus grids | four files had basis-jump nodes at u < 0; repaired, all pass the mirror check to 2e-10 (§6.1) |
| First-order theory | error ∝ ε² (§6) |
| Second-order resonant (island) | error falls faster than ε² (§6) |
| Second-order average (loop side) | correct (error ∝ ε³) **only with the k₁ ≤ 7 harmonics**; with k₁ ≤ 3 an ε² term is missing (§6). Use `--k7` everywhere. |
