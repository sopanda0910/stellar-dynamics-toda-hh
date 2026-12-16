# Testing Chirikov's criterion with mapped tori: plan (2026-12-08)

**Purpose.** This document responds to the request to work in three steps:
1. tori through the centres of two neighbouring island chains;
2. the h_k for each chain;
3. island sizes from the dominant h_k, then the Chirikov overlap test.

It does three things:
- §1 states the toy-potential class that now exists;
- §2 says exactly how the existing code puts Toda tori into HH phase space, and where that falls short;
- §3 proposes the torus-mapping programme, with a numerical check before each step.

---

## 1. The toy potential: `todahh/toda_aa.py`, class `TodaAA`

This is everything required of a toy potential, for Toda (`TodaAA()`) or for the rescaled member κΦ_T(a x)
(`TodaAA(a, kappa)`):

| Method | Returns |
|---|---|
| `H(J)`, `Omega(J)`, `dOmega_dJ(J)` | Hamiltonian, frequencies and their Hessian as functions of the actions |
| `xp(theta, J)` | phase-space point(s) (x, y, p_x, p_y) at angles θ on torus J |
| `aa(z)` | (θ, J) of a phase-space point |
| `dxp_dJ(theta, J)` | ∂(x, p)/∂J at fixed θ (needed for torus mapping) |
| `EI_of_J(J)` | the torus's energy and Hénon integral |

**How it works.** It uses the period lattice of the commuting flows of H and Hénon's I (no fitting, no splines).
The angle origin is on x = 0, p_y = 0, p_x > 0, which is a Lagrangian surface. One continuous basis covers the
whole torus family u = I/I_max ∈ (−1, 1), using the exact mirror symmetry for u < 0.

**Tests** (`tests/test_toda_aa.py`, all pass):
- H(J) and Ω(J) reproduce independently built stored tori to 1e-11 and 1e-9, on both sides of u = 0.
- (θ, J) → (x, p) → (θ, J) closes to 1e-8, and energy is conserved on the image to 1e-11.
- Ω = ∂H/∂J to 1e-7.
- The map is canonical (Poisson brackets) to 1e-5 on both sides.
- The θ origin lies where stated, and the member scaling holds.

## 2. How the existing code puts Toda tori into HH phase space

**Construction.** It does not map individual tori. Toda's (θ, J) are used as one global set of canonical
coordinates on the bound region of HH phase space, which Toda's tori fill at these energies. In them,
H_HH(θ, J) = H_T(J) + Δ(x(θ, J)), and everything after that is **classical canonical (Lie-series) perturbation
theory**:
- **First order:** H̄ = H_T + h₀(J).
- **Second order:** the average H₂ and the resonant amplitude C_K.
- **Resonances:** located where K·Ω̄ = 0. Each is modelled as a pendulum whose amplitude h_K is the Fourier
  coefficient of Δ on the **Toda torus** J = const at that location.
- **Resonant reference:** later, the integrable H_ref = H̄(J) + 2A(J) cos 3θ₂, which contains the triple island,
  and chains from first- and second-order perturbation theory about H_ref.

**Where this falls short.** The resonant HH torus, the one through the chain's island centres, is not a Toda
torus. It is the image J = J′ − ∂w/∂θ + O(ε²) of one. So h_K is evaluated on the wrong surface, displaced at
O(ε). The torus-shape test measures that displacement (`method_checks.md` §6.2):
- Taking an H_ref torus as a Toda torus puts its section curve 6–16% (rms, relative to the curve's size) away from
  the true HH curve at E = 0.105. The plain Toda torus through the same point is off by 5–13%.
- The first-order generator brings this to 3.4%.
- Inside the triple island even that is not enough: the remaining error is the second-order part of the map,
  large compared with an island only √ε wide.

So the concern is correct: classical perturbation theory is what is used, and its torus maps are adequate only
for the large loop tori.

**How this shows up in the results.**
- Chain widths about H_ref match HH's measured barriers to 3–6% for the strong loop-side chains (1/5, 1/8), but
  the island-side 1/6 chain is 36% too narrow (`chain_barrier.py`).
- The structural member's 1/5 width from second-order theory is 0.68–1.19 of HH's (E = 0.100–0.125).
- The stable triple orbit's residue stays 8–23% low at second order.

## 3. Proposed programme (torus mapping, non-perturbative)

**Method.** Torus mapping with a toy from `TodaAA`, in the spirit of McGill & Binney (1990) and Kaasalainen &
Binney (1994):
- **Generating function.** S(θ_T, J′) = θ_T·J′ + Σ_{n∈𝒩} S_n(J′) e^{in·θ_T} (complex, so no symmetry is assumed
  until it is checked).
- **Image torus.** It is the points TodaAA.xp(θ_T, J_T(θ_T)) with J_T = J′ + ∂S/∂θ_T.
- **Fit.** The S_n are fitted so that H_HH is constant on the image (Levenberg–Marquardt, with Jacobians from
  `dxp_dJ`).
- **New angles.** θ′ = θ_T + ∂S/∂J′, with ∂S_n/∂J′ from fits at neighbouring J′.

**Chains.** Two neighbouring strong chains on the loop side: **1/5, K = (1, −4)**, and **1/8, K = (1, −7)**. These
are the two that bound HH's regular region near the chaos onset.
- At E = 0.105 both are clean, and their HH barriers are measured: full width 0.033 and 0.030 in section area.
- Their overlap is what HH's layer edge is about at 0.105–0.125.

**Steps and checks.** Each step ends with a check whose numbers are shown before going on.

1. **Tori through the island centres.**
   - Fit image tori at target J′ along a line crossing each chain, with 𝒩 excluding the chain's resonant vector
     and its multiples, so the fitted torus threads the chain instead of resolving it.
   - Locate the resonant torus: K·Ω′(J′) = 0.
   - **Check:** the image torus must pass through the HH chain's stable q-periodic orbit points. These are computed
     independently with the Newton code of `chain_barrier.py`. Report the distance of those points from the image
     torus.
   - **Check:** the fit residual (rms of H_HH − H̄ on the image), and convergence with |𝒩|.
2. **h_K on those tori.**
   - Fourier-analyse H_HH on the image torus in the new angles θ′, giving h_K and its harmonics.
   - **Check:** the coefficients are stable under the grid doubling N → 2N and under the choice of 𝒩.
   - **Check:** comparison with the perturbative h_K of §2.
3. **Island sizes, then Chirikov.**
   - Pendulum H = H(J′) + 2|h_K| cos(K·θ′): the twist is G = K·∂Ω′/∂J′·K, from H(J′) on neighbouring fitted tori.
     The full width is 4√(|h_K|/|G|) in the resonant action; convert it to section area.
   - **Check:** compare with HH's measured widths, both the barrier (stable/unstable action difference) and the
     angle-averaged gap.
   - **Then Chirikov:** s = (sum of half-widths) / (separation of the two resonant tori). Scan E from 0.095 to
     0.13 and compare where s reaches 2/3 and 1 with where HH's last torus between 1/5 and 1/8 breaks. That
     breakup can be measured directly from orbits.

**Decisions to confirm before starting.**
- **Toy.** Plain Toda, or the structural member κΦ_T(a x)? Proposal: the member. Its tori are closer to HH's
  (smaller S_n). Plain Toda's frequencies are off by up to ~100% near the loop orbit, which makes the
  generating function large.
- **Chains and energy.** 1/5 and 1/8 at E = 0.105 first, then the scan.
- **Scope of step 1.** Loop-side chains only. The triple island would need the toy itself to contain the
  resonance, for example H_ref's tori as toy. That is a later extension.

---

## 4. Step 1 done (2026-12-08): tori through the island centres

**Configuration.**
- **Toy:** the member κΦ_T(a x), i.e. plain Toda in member units, via `TodaAA()`.
- **Target:** HH at E = 0.105, in the same units.
- **Chains:** loop-side 1/5 (K = (1, −4)) and 1/8 (K = (1, −7)).
- **Script:** `scripts/torus_mapping.py`. Results: `results/torus_mapping_step1.txt`. Figure:
  `figures/10_torus_mapping/torus_mapping__step1.png`.

**Implementation.**
- **Toy tori.** Exact `TodaAA` tori on a 17 × 14 grid in (J₁, √(J₁ − J₂)) per chain, each on a 64² angle grid.
  z(θ_T, J) between nodes comes from local cubic interpolation in J at fixed θ_T (error ≤ 2e-8).
- **Generating function.** s_n, c_n for 230 modes: n₁ ≤ 14, |n₂| ≤ 24, n₁ + n₂ ≡ 0 (mod 3), multiples of K
  omitted. Fitted by Levenberg–Marquardt with an analytic Jacobian. Fifteen tori around each chain give H′(J′);
  the resonant torus satisfies H′ = E and K·Ω′ = 0.
- **Mode set.** n₁ ≤ 6 was not enough: the leftover residual was dominated by (7..9, ·) harmonics. With n₁ ≤ 14
  the fit is converged: rms unchanged from |n₂| ≤ 24 to 30, and the resonant coefficient stable to 1%.

| | 1/5 chain | 1/8 chain |
|---|---|---|
| Resonant torus J′_res (member units) | (0.181078, 0.162737) | (0.185499, 0.139897) |
| Its enclosed section area (HH units) vs HH's own chain location (`scripts/hh_chain_location.py`) | 0.0674 vs 0.0672 ± 0.0001 | 0.1675 vs 0.1673 ± 0.0001 |
| rms(H − ⟨H⟩)/E on J′_res: unmapped / 1st-order map / fitted | 1.8e-2 / 1.5e-3 / **5.8e-5** | 2.3e-2 / 3.3e-3 / **4.6e-5** |
| Dominant harmonic left on the fitted torus | (1, −4) = K | (1, −7) = K |
| \|h_K\| from that residual | 8.2e-6 | 4.9e-6 |
| Mean distance of HH stable orbit from the image (unmapped / 1st / fitted) | 7.8e-3 / 5.1e-3 / **1.8e-3** | 9.4e-3 / 7.8e-3 / **7.5e-4** |
| Same for the HH unstable orbit | 1.1e-2 / 2.5e-3 / **1.9e-3** | 1.5e-2 / 4.3e-3 / **7.1e-4** |
| Fitted distance relative to the island half-width | ~8% | ~5% |

(Distances are in member units, for section curves of rms radius 0.20 and 0.30.)

**Reading.**
- **The fitted tori pass through the island centres and the X points of both chains.** They are 4–10× closer
  than the first-order (classical perturbation theory) map, and their residual is the resonant harmonic only.
- **The 1/5 offset is physical.** For 1/5 the offset is the same at all ten points. Refitting at shifted
  J₁ − J₂ shows the centres lie on a torus about 0.0014 (HH area) outside J′_res and the X points about 0.0015
  inside, with J′_res midway. That is the pendulum's split of elliptic and hyperbolic points when |h_K|
  depends on the action, and h₍₁,₋₄₎ grows fast near the loop orbit. Step 3 can predict it from ∂|h_K|/∂J′ and
  the twist, as a further check.

**Next: step 2,** h_K by Fourier analysis of H on these tori in the new angles θ′ = θ_T + ∂S/∂J′.
- The h_K above come from the toy angles θ_T. The two agree to the order of S_n.
- Checks: stability under N → 2N, and against the perturbative h_K (H_ref chains: 9.2e-6 for 1/5).

## 5. Step 2 done (2026-12-08): h_K on the mapped tori

**Method** (`python scripts/torus_mapping.py step2`; `results/torus_mapping_step2.txt`; figure
`figures/10_torus_mapping/torus_mapping__step2.png`).
- **New angles.** On the step-1 resonant torus J′_res, θ′ = θ_T + ∂S/∂J′. The ∂s_n/∂J′ and ∂c_n/∂J′ come from a
  quadratic fit of each map coefficient over the 15 neighbouring fitted tori (fit residual ≤ 1e-6).
- **Fourier integral.** The coefficients of H in θ′ are computed as integrals over θ′, done on the uniform θ_T grid
  with the Jacobian det(∂θ′/∂θ_T), which lies in 0.64–1.74. H − ⟨H⟩ is used in the integral: the mean
  integrates to zero exactly, but its grid sum aliases at high |k|.
- **Independent HH value.** HH's stable and unstable q-orbits of the chain differ in reduced action by
  ΔS = 4|h_K| T_q, the pendulum's energy barrier over one period. So |h_K| = ΔS/(4T_q), converted to member
  units (÷ κ), uses no theory of the tori at all.

| \|h_K\| (member units) | 1/5, K = (1, −4) | 1/8, K = (1, −7) |
|---|---|---|
| **HH's own barrier** | **8.694e-6** | **6.366e-6** |
| **Mapped torus, new angles θ′** | **8.714e-6 (1.0024)** | **6.374e-6 (1.0012)** |
| Mapped torus, toy angles θ_T | 8.206e-6 (0.944) | 4.940e-6 (0.776) |
| Perturbation theory about H_ref, 1st / 2nd order | 9.225e-6 / 7.509e-6 (1.061 / 0.864) | 5.731e-6 / 4.845e-6 (0.900 / 0.761) |
| Classical PT about the member's Toda tori, 1st / 2nd order | 1.15e-6 / 8.00e-6 (0.132 / 0.920) | 4.0e-9 / 6.8e-7 (0.0006 / 0.107) |

(Ratios to HH in brackets.)

**Checks.**
- **Grid resolution.** The 32² subgrid gives the same h_K to all printed digits.
- **Mode set.** With n₁ ≤ 10 instead of 14 the toy-angle value changes by 0.2–0.3%.
- **Single harmonic.** |h_2K| and |h_3K| are ≤ 0.7% of |h_K|, so a single-harmonic pendulum is adequate.
- **The resonant term dominates.** Every other coefficient of H in θ′ is ≤ 16% of h_K.

**Reading.**
- **The mapped tori give the resonance amplitude HH actually has, to 0.1–0.2%,** for both chains.
- **Every perturbative estimate is off:**
  - classical first order about the Toda tori by factors of 8 and 1600;
  - classical second order by 8% and 9×;
  - perturbation theory about the resonant reference H_ref, the project's best so far, by 6–24%.
- **The new angles are essential.** The same tori analysed in the toy angles are 6% and 22% low.
- **Caveat.** The HH value assumes a pendulum: ΔS = 4|h_K| T_q holds for H = H(J′) + 2|h_K| cos(K·θ′). The
  harmonic content measured here (one dominant harmonic) supports that.

**Next: step 3,** pendulum island widths from h_K and the twist G = K·∂Ω′/∂J′·K, from H′(J′) on the fitted tori.
They will be checked against HH's measured widths, and the predicted 1/5 split of centres and X points against
step 1. Then the Chirikov parameter for 1/5 and 1/8 as a function of E.

## 6. Step 3 done at E = 0.105 (2026-12-08): island widths and the Chirikov parameter

**Method** (`python scripts/torus_mapping.py step3`; `results/torus_mapping_step3.txt`; figure
`figures/10_torus_mapping/torus_mapping__step3.png`).
- **The twist.** H′(J′) is a quadratic fit through the 15 fitted tori around each chain. Its gradient gives the
  mapped frequencies Ω′, hence on the energy shell the rotation number ρ(A) = Ω′₂/(Ω′₁ + Ω′₂) about the loop
  orbit, and its slope dρ/dA.
- **The width.** The pendulum island's half-width in section area is ΔA = 4√(π|h_K|/(ω_τ |dρ/dA|)), with
  ω_τ = Ω′₁ + Ω′₂ the section-crossing frequency. This is the same pendulum relation as HH's barrier
  ΔS = 4|h_K| T_q. As a cross-check, the fixed-I pendulum with G = K·H″·K gives the same width to all printed
  digits.
- **The split.** The action dependence of |h_K| (fitted across the 15 tori) displaces the island centres and X
  points to opposite sides of J′_res, by ±2(d|h_K|/dp)/G along J′ = J′_res + Kp.

| HH units, E = 0.105 | 1/5 | 1/8 |
|---|---|---|
| Twist dρ/dA: mapped tori / HH's own tori either side | −0.789 / −0.785 | −0.752 / −0.758 |
| Island full width: mapped tori / HH barrier (stable/unstable orbit action difference) | **0.0332 / 0.0332** | **0.0297 / 0.0298** |
| Angle-averaged gap (2/π × width) vs HH's measured gap in unlocked tori | 0.0212 vs 0.0220 | 0.0189 vs 0.0170 (plateau 0.0235) |
| Centre–X-point split: predicted / measured on the energy shell (step-1 tori) | +0.0027 / +0.0028 | −0.0019 / −0.0015 |

(A positive split means the centres lie outside J′_res.)

**Reading.**
- **Twist and width.** The mapped tori give the twist to 0.5–0.8% and the island widths to 0.3% of HH's. The
  widths come from h_K (step 2) and the twist (this step), and both are independently right.
- **The split.** It is reproduced in sign for both chains, and in size to 4% (1/5) and 25% (1/8). For 1/8 it is
  a small second-order effect.
- **Chirikov.** s = (0.0166 + 0.0148)/0.1001 = **0.31** at E = 0.105. That is well below overlap, as HH shows:
  regular tori separate the two chains at this energy.

**Next (proposed): scan in energy.** Repeat steps 1–3 at E = 0.110, 0.115, 0.120 and 0.125, and find where
s(1/5, 1/8) reaches 2/3 and 1. Compare with the energy at which HH's last torus between the two chains breaks,
measured directly from orbits.
- **Cost:** about 30 min per energy (toy grids of 2 × 238 tori, 30 fits, steps 2–3), so about 2 h in all.
- **Expected difficulty:** as E rises the 1/5 chain moves toward the triple separatrix, and secondary chains
  between 1/5 and 1/8 (2/11, 1/6, 2/13, 1/7) grow. Two-resonance Chirikov is known to overestimate the energy of
  breakup when such chains are present, so those may have to be included.

## 7. Point transformation in front of the toy (2026-12-08)

**Why.** The toy is the Toda member. HH's tori are stretched radially relative to Toda's,
and the generating function S had to absorb that stretch with high harmonics (n₁ up to 14, 230 modes). A
canonical point transformation applied to the toy's phase space before S takes up the smooth part of that
distortion with four numbers. S then only has to fit what is left. This is the device of
Kaasalainen & Binney (1994): toy → point transformation → generating function.

**What it is** (`scripts/point_transform.py`). In polar coordinates (R, Φ) of the toy's configuration space:

    r = R (1 + α R² + β R⁴ + λ R sin 3Φ),     φ = Φ + γ R² cos 3Φ,     p = (∂q/∂Q)^(−T) P.

The momentum rule makes the map canonical for any (α, β, λ, γ). The sin 3Φ and cos 3Φ terms respect HH's
threefold symmetry. With all four set to zero it is the identity (checked to 2e-16).

**How it is fitted.** For each chain and energy, (α, β, λ, γ) and the S coefficients are fitted together on the
resonant torus J′_res, again minimising the spread of H_HH over the image torus. If |β| > 0.05, β is set to zero
and the fit repeated, because a large β trades off against the n₁ harmonics without improving the fit.

**Test at E = 0.105, 1/5 chain** (`results/point_transform_test.txt`). Residual rms(H − ⟨H⟩)/E:

| Modes (n₁ ≤) | Without point transformation | With point transformation |
|---|---|---|
| 38 (2) | 1.2e-02 | 1.3e-03 |
| 69 (4) | 6.6e-03 | 1.8e-04 |
| 100 (6) | 9.1e-04 | **5.8e-05** |
| 132 (8) | 3.0e-04 | 5.8e-05 |
| 230 (14) | **5.8e-05** | 5.8e-05 |

The floor, 5.5e-05, is the chain's own resonant term √2|h_K|/E, which the map must not remove. With the point
transformation the floor is reached at n₁ ≤ 6–8 (100–132 modes) instead of n₁ ≤ 14 (230). The fitted
transformation is almost purely a radial stretch: α ≈ 0.08–0.09, β ≈ 0.01–0.02, λ and γ below 0.005.

**Physical results unchanged** (`results/point_transform_check.txt`, n₁ ≤ 8 with the point transformation vs
n₁ ≤ 14 without):

| E = 0.105 | 1/5 with / without | 1/8 with / without |
|---|---|---|
| \|h_K\| / HH barrier | 1.0026 / 1.0024 | 1.0007 / 1.0012 |
| Island full width | 0.0334 / 0.0332 | 0.0296 / 0.0297 |

The energy scan at E ≥ 0.115 (§8) therefore uses the point transformation with n₁ ≤ 8.

**Relation to "adjusting the toy in angle–action space".** The point transformation changes the toy's
coordinates, not its actions, so the transformed toy is still exactly integrable with Toda's (θ_T, J_T). It is
a cheaper starting point for the map, not a new integrable Hamiltonian. The integrable Hamiltonian that matches
HH is H′(J′): HH's energy on the fitted tori, as a function of their actions. It is already the "Toda adjusted in
angle–action space" that matches HH's resonances, and it comes out of the fits directly.

## 8. Energy scan: Chirikov's criterion against HH's breakup (2026-12-08)

**What was run.** Steps 1–3 for the 1/5 and 1/8 chains at HH energies E = 0.105, 0.110, 0.115, 0.120 and 0.125
(`scripts/torus_mapping_scan.py`; summary in `results/torus_mapping_scan.txt`).
- E = 0.105 and 0.110 use the plain toy with n₁ ≤ 14.
- E ≥ 0.115 use the point transformation of §7 with n₁ ≤ 8.
- Each energy uses its own Toda member as toy (`rows_k7.member`).

**HH's breakup, measured directly** (`torus_mapping_scan.py --breakup`, `results/torus_mapping_breakup.txt`).
For each energy, 400 orbits were launched on the section from the loop orbit out to the boundary. The count is the
number that are regular, not chain-locked, and have 1/8 < ρ < 1/5, i.e. tori that separate the two chains:

| E | 0.105 | 0.1075 | 0.110 | 0.1125 | 0.115 | 0.1175 | 0.120 | 0.1225 | 0.125 |
|---|---|---|---|---|---|---|---|---|---|
| Separating tori found | 59 | 55 | 52 | 44 | 29 | 14 | 0 | 0 | 0 |

The last separating torus breaks between E = 0.1175 and 0.120: **E_break ≈ 0.119 ± 0.0015.**

**Results** (HH units for widths):

| E | 0.105 | 0.110 | 0.115 | 0.120 | 0.125 |
|---|---|---|---|---|---|
| 1/5: mapped \|h_K\| / HH barrier | 1.0025 | 1.0029 | 1.0033 | 1.0041 | 1.0042 |
| 1/8: mapped \|h_K\| / HH barrier | 1.0012 | 0.9998 | 0.9887* | 0.9824* | 0.9963* |
| 1/5 island full width W | 0.0333 | 0.0458 | 0.0600 | 0.0759 | 0.0924 |
| 1/8 island full width W | 0.0297 | 0.0381 | 0.0475 | 0.0584 | 0.0710 |
| Fit residual rms/E (worst chain) | 5.8e-5 | 1.0e-4 | 1.7e-4 | 2.6e-4 | 3.7e-4 |
| **Chirikov s(1/5, 1/8)** | 0.314 | 0.422 | 0.547 | **0.694** | 0.859 |

\* HH's 1/8 barrier at these energies comes from `scripts/hh_chain_continuation.py`; see "1/8 orbits" below.

**Reading.**
- **The amplitudes stay right.** The mapped tori give HH's resonant amplitude to within 0.4% for 1/5 and 1.8% for
  1/8 at every energy, up to and past the breakup. Since W ∝ √|h_K|, the widths are right to < 1%.
- **s = 2/3 is crossed at E ≈ 0.119** (linear interpolation between 0.115 and 0.120), which coincides with HH's
  E_break ≈ 0.119 ± 0.0015. **s = 1 is not reached until E ≈ 0.129** (extrapolated), well after the breakup.
- **This is the textbook behaviour.** The two-resonance criterion s = 1 overestimates the breakup energy, because the
  thinner chains between 1/5 and 1/8 (2/11, 1/6, 2/13, 1/7) and the chaotic layers round the separatrices also take
  up phase space. The empirical correction, s ≈ 2/3 (Chirikov 1979, Phys. Rep. 52, 263; Lichtenberg & Lieberman, *Regular and Chaotic Dynamics*), matches here.
  That agreement is consistent with the standard picture, but it is a calibrated threshold, not a first-principles
  prediction. The in-between chains could be added to make it one (not yet done).
- **What the perturbative approach would have given.** Classical or resonant perturbation theory about Toda
  misestimates h_K by 6–24% or worse (§5); widths scale as √h_K, so s would be off by 3–12% before any error in the
  twist. The torus mapping removes that uncertainty: the remaining question is only which s threshold applies.

**1/8 orbits above E = 0.110.** The scan seeds Newton from the extrema of the resonant term on the mapped torus,
and accepts an orbit as "stable" only if |trace| < 2. For 1/8 at E ≥ 0.115 this found only one of the pair, so the
scan could not compute HH's barrier there. `scripts/hh_chain_continuation.py` instead follows the known E = 0.105 pair
up in energy (steps of 0.000625, extrapolated seeds), and finds both orbits at every energy
(`results/hh_chain_continuation_1-8.txt`):

| E | 0.105 | 0.110 | 0.115 | 0.120 | 0.1225 | 0.125 |
|---|---|---|---|---|---|---|
| trace, stable (centre) orbit | −1.33 | −2.00 | −1.11 | +1.60 | +1.73 | **−3.12** |
| trace, unstable (X-point) orbit | +9.0 | +17.1 | +36.0 | +83.4 | +131 | +208 |

- The unstable orbit's trace grows quickly, so its Newton basin from a torus seed shrinks: that is why the scan
  missed it at 0.115 and 0.120.
- At E = 0.125 the island centre has itself gone inversion-unstable (period-doubled), so the |trace| < 2 test
  rejected it. That is a real feature of HH's dynamics above the breakup, not a numerical failure.
- **Correction (2026-12-16).** An earlier version said the 1/8 orbits have no point on p_y = 0. That is wrong for the
  stable orbit: it has two there, and a search along p_y = 0 finds it with the same traces at every energy. Only the
  unstable orbit has none, which is why that search could not supply the pair.
- **Independent check of the pendulum** (`scripts/pendulum_stability_check.py`). The same h_K and twist predict the
  orbits' traces, 2cos(νT_q) and 2cosh(νT_q), which the mapping never uses. νT_q agrees with the mean of HH's two values
  to 0.4–1.4% (1/5, all energies) and 0.1% (1/8, E ≤ 0.110), 1.3% (0.115), 4% (0.120).

**Caveats.**
- **Toy-grid extrapolation.** The counts in `torus_mapping_scan.txt` include points in the edge cells of the toy grid. Points
  truly outside it, out of 4096 on the resonant torus: 1/8: 0 / 1.6 / 4.9 / 7.4 / 13.7% at E = 0.105 / 0.110 / 0.115 /
  0.120 / 0.125, up to 0 / 0.3 / 1.9 / 2.6 / 3.5 cells beyond the edge; 1/5: 0% to 0.115, then 3.1 and 5.6%. The 1/8 errors
  of 1–2% at E ≥ 0.115 and a small kink in its section curve at E = 0.120 (y ≈ −0.1) coincide with this. Wider toy
  grids should be run before relying on E ≥ 0.115 at better than a few per cent.
- **Only two chains.** s is the two-resonance parameter; the threshold 2/3 is empirical.
- **Point transformation vs not.** The two methods agree at E = 0.105 (§7). Energies 0.105–0.110 and 0.115–0.125
  were not each run both ways.

**Figures.** `figures/10_torus_mapping/torus_mapping__{scan,hh_checks,sos}.png` (guide: `docs/figures/10_torus_mapping.md`).
