# Toda / Hénon–Heiles project plan

## Layout

```
Toda/
  toda.pdf            the note this project implements
  todahh/             shared code: potentials, Hénon integral, integrator, SoS
  tests/              pytest checks (forces, Delta = O(r^4), conservation of E and I)
  scripts/            one script per figure/experiment
  figures/            output
  FrontiersPython/    binneyox/FrontiersPython (reference; same x,y convention as todahh)
  Agama/              TW299/Agama fork (AGAMA + Binney's new torus generator, agamab)
  .venv/              Windows venv: numpy, scipy, matplotlib, pytest, ipykernel
```

**Full documentation: `docs/GUIDE.md`** (physics, every script, how to read every figure, results, caveats).

Run tests: `.venv/Scripts/python -m pytest tests` · SoS figure: `.venv/Scripts/python scripts/sos_compare.py 0.05 0.0833`

**Agama** cannot load on Windows here (Smart App Control blocks self-compiled DLLs), so
it is built in WSL: `wsl ~/toda-venv/bin/python` (source copy in `~/Agama-build`).
The fork needed missing `#include <cmath>` (headers in `src/`) and `<ctime>`
(`tests/example_stream.cpp`) to compile with GCC — MSVC tolerates their absence. These
patches are only in the WSL copy; the clone in `Agama/` is untouched. Exposed in Python:
`TorusGenerator.fitTorus/interpTorus`, `Torus.J/freqs/fromAngles/zSoS`, `ActionFinder`, `ActionMapper`.
Agama's tori are for *axisymmetric 3D* potentials, so it cannot construct Toda/HH tori
directly. Its role here is (a) reference implementation of the perturbation machinery we
need — `TorusGenerator::get_pH` / `eTorus` in `Agama/src/actions_newtorus.*` compute
exactly the `h_k(J)` of the note — and (b) the galactic application later.

## Conventions

- `Phi_HH = (x²+y²)/2 + x²y − y³/3`, `Phi_Toda = [e^{2y+2√3x}+e^{2y−2√3x}+e^{−4y}]/24 − 1/8`.
- Section: `x = 0, p_x > 0`, plotted in `(y, p_y)` (matches FrontiersPython).
- `Delta = Phi_HH − Phi_Toda`, leading term quartic (tested).
- Integrator: DOP853, rtol 1e-11. FrontiersPython's rtol=1e-5 is too loose for actions.

---

## Phase 1 — shared tooling (needed by every item below) — BUILT

| Tool | Module | Notes |
|------|--------|-------|
| Vectorised integrator + SALI/mLCE | `todahh/fastint.py` | Yoshida-4 symplectic, all orbits in lock-step; tangent map of the same scheme; Hermite-interpolated section crossings; escape guard. dt=0.02 → \|ΔE\| ≲ 1e-8. ~2.5k orbits × T=2000 in ~40 s. |
| Grid driver / chaos map | `todahh/grid.py` | `chaos_map(E, pot, n, t_end)` → log SALI, mLCE, chaotic mask, regular area fraction. Chaotic ⇔ SALI_min < 1e-8. |
| Periodic orbits | `todahh/periodic.py` | Newton on P^n with DOP853 (rtol 1e-12); monodromy M by central finite differences of P^n (h=1e-6), not variational equations; Greene residue → stable / unstable / parabolic (Toda resonant tori). `scan_periodic` seeds from a coarse grid. |
| Frequency analysis | `todahh/freq.py` | NAFF (Hann window, ~1e-8 accuracy on test signals); Laskar frequency-diffusion indicator. |

Findings so far:
- HH regular fraction (T=2000, 110² grid): E=1/12 → 0.995, 1/8 → 0.45, 0.154 → 0.15. **Not converged in T**
  at intermediate E (1/8: 0.69 at T=500 → 0.45 at T=2000) because of sticky orbits — use T ≥ 2000 and quote the T-dependence.
- HH period-1 orbits at E=1/12: 2 stable loops (R=0.338), 3 unstable (R=−0.130), stable triple (R=0.170; the
  member along the y-axis lies in the section plane and is not seen).
- Toda at E=1/12: a continuum of R≈0 fixed points with T=5.9497 — a resonant torus. In HH it breaks into the
  stable + unstable triples above (Poincaré–Birkhoff), the simplest instance of what Phase 3 must predict.
- Finite-time mLCE: regular orbits decay ∝ ln t / t, the HH chaotic sea at E=1/8 has λ ≈ 0.05–0.06.
- Regular fraction vs E (`figures/01_hh_phase_space/regular_fraction_hh.png`): T=3000 gives 0.99 (E=0.084), 0.90 (0.10), 0.45 (0.124),
  0.26 (0.14), 0.04 (0.165); T=500 is systematically higher — sticky orbits.
- Grid-seeded `scan_periodic` misses orbits at higher E; use `continue_family` from E=1/12 instead
  (`scripts/periodic_families.py`, `figures/01_hh_phase_space/periodic_families_hh.png`). Results: loop family stable until a
  period-doubling at E≈0.147 (R crosses 1); unstable triple hyperbolic throughout; stable triple loses stability
  ≈0.135, regains ≈0.153, lost again ≈0.162, period → ∞ as E → 1/6 (approaches the saddles); all R → 0, T → 2π as E → 0.
  ⚠ The last stable-triple point (E=0.1657, R=0.835, T jumps by 1.1) may be on another branch — unverified.
- **New Phase 3 test:** the pendulum predicts the libration frequency about each island centre, hence the residue
  R(E) of the stable orbit. Compare predicted vs measured R(E) curves — sharper than comparing island areas.

1. **Periodic-orbit finder.** Fixed points of the n-th return map on the section,
   by Newton iteration with the 2×2 monodromy matrix (integrate variational eqs).
   Output: position, period, stability (residue `R = (2 − Tr M)/4`, Greene).
2. **Chaos indicator.** Max Lyapunov exponent or (cheaper, sharper) SALI/GALI₂,
   plus frequency-map diffusion (Laskar): NAFF frequency in two time windows, `log|ΔΩ/Ω|`.
3. **Frequency analysis.** NAFF / windowed FFT of `x(t)`, `y(t)`; this is also check #1 in the note.
4. **Grid driver.** Launch a grid of `(y, p_y)` on the section at fixed E, classify every
   point → maps of chaos indicator over the section. All later area/fraction numbers come from this.

## Stickiness, item 4 (Poisson) and item 6 (real-space orbits) — first results

Data: `scripts/make_data.py E` → chaos map (120², T=3000) + 16 chaotic orbits × T=1e5 (~239k crossings)
at E = 0.105, 0.115, 0.125, 0.135, 0.145, 0.155, 0.163. Analyses: `scripts/stickiness.py`,
`scripts/poisson_counts.py`; shared geometry in `todahh/sea.py`.

**Stickiness** (`figures/08_stickiness/stickiness__{lyapunov,trapping}.png`, `figures/08_stickiness/sticky_zones.png`, `results/stickiness.txt`)
- Sticky episodes sit on island boundaries at every E (sticky_zones), as the cantorus picture predicts.
- Trapping-time survival has power-law tails P(τ>t) ~ t^-γ with γ ≈ 1.1–1.6 at all E ≥ 0.115 — no exponential cutoff
  appears: stickiness does not switch off while islands survive.
- Sea Lyapunov exponent grows ×4 (0.028 → 0.119). Raw chaos-detection times therefore overstate the decline of
  stickiness; in Lyapunov times, the fraction of chaotic ICs needing >40 λ⁻¹ to be detected falls 0.20 → 0.07
  (E 0.115 → 0.155), and the fraction of orbit time in long traps (τ>300) falls 0.13±0.02 → 0.05±0.02.
- **Both measures rise again at E=0.163** (0.11, 0.12±0.02). Candidate cause, not yet tested: the stability changes of
  the stable-triple period-1 family between E≈0.153 and 0.166 (`figures/01_hh_phase_space/periodic_families_hh.png`).
- E=0.105: the sea is a thin separatrix layer; the distance-based "core" fails there (no long excursions found).
  Needs a different trapping definition (e.g. windowed rotation number).
- Flight times between sticky episodes / island-switching statistics are too noisy (~100–200 episodes per E)
  to test "faster transitions between resonances" directly. Labelling episodes by resonance (Phase 2–3 actions,
  or windowed frequency ratios) is the way to do it properly.

**Poisson counts** (`figures/08_stickiness/poisson_summary.png`, `figures/08_stickiness/poisson_maps.png`, `results/poisson_summary.txt`)
- Interior cells of the sea: dispersion D falls from 1.7–4.3 (m=1, correlated successive crossings) to 1.0–1.15
  by m≈32–64 for E ≥ 0.115 → counts consistent with Poisson once thinned: the bulk sea is ergodic and well mixed.
  D(m=1) shrinks with E (4.3 → 1.7, E 0.115 → 0.155) = faster decorrelation; rises again at 0.163 (3.6).
- Local dispersion across the 16 orbits: ≈1.1–1.5 far from islands for E ≥ 0.125 (2.8 at E=0.115), 1.4–18 within 3 px of islands → the sea is
  non-Poisson exactly at island edges (sticky layers). Strongest at E=0.163 (D≈18) and 0.145.

**Real-space orbits** — interactive explorer (`explorer/index.html` + `maps.json`, built by
`scripts/export_explorer.py`; published as a private artifact) and static `figures/orbit_gallery_E*.png`.

## Phase 2 — Toda actions & angles (toda.pdf, page 1–2)

1. Actions from section curves: `J = (1/2π) ∮ p_y dy` = area of a Toda invariant curve / 2π.
   A second, independent cycle (polar cut, or the `y = const` cut) gives `J₂`.
   Cross-check against the stepping method in the note.
2. **Map the Toda orbit families first.** The Toda SoS has ≥2 families separated by
   separatrices (see `figures/01_hh_phase_space/sos_compare.png`). `J(H, I)` is smooth only within each;
   fit one spline per family.
3. Frequencies `Ω = ∂H/∂J` from the spline; verify against NAFF (note's check 1).
4. Angles: `θ = θ₀ + Ωt` along an orbit; plot θ₂ vs θ₁, slope Ω₂/Ω₁ (note's check 2).

### Phase 2 — status: done (`todahh/toda_torus.py`, `scripts/toda_actions.py`, `tests/test_phase2.py`)

**Method used (replaces steps 1–3 above).** H and I commute, so their flows φᴴ_t, φᴵ_s sweep out the torus.
The (t, s) with φᴴ_t φᴵ_s z₀ = z₀ form the *period lattice*; a basis vₖ = (Tₖ, Sₖ) gives, with no sections,
splines or numerical derivatives:
- Jₖ = (1/2π)[∫ 2K dt + ∫ p·∂I/∂p ds] along the cycle vₖ;
- ∂Jₖ/∂E = Tₖ/2π, ∂Jₖ/∂I = Sₖ/2π (exact), hence Ω = ∂H/∂J and Ωᴵ = ∂I/∂J from [Ω, Ωᴵ] = 2π V⁻¹;
- the note's angle ODE dw/dθₖ = [w, Jₖ] = (Tₖ Xᴴ + Sₖ Xᴵ)/2π, so the angle grid is a combined flow;
- h_k by FFT of Δ on that grid (`TodaTorus.fourier`; converged to 10 digits at 32×32).

Basis: canonical "fast/slow" (Ω_fast ≈ 1, Ω_slow = smallest), continued from torus to torus in I.
Lattice vectors are found from near-returns of each flow + Gauss–Newton; near the resonant torus all
near-returns are multiples of one periodic orbit, so the cell's rational points are tested for a finer lattice.

**Checks (all pass, `tests/test_phase2.py`).** ∂J/∂(E,I) vs finite differences of J between neighbouring tori:
agree to 7–9 digits. NAFF lines of x+ip_x = k·Ω to 1e-7–1e-10. Angles of points along an orbit (recovered
independently by Newton) are straight lines with slope Ω to 1e-10. h₀ = orbit time-average of Δ to 1e-7.
⚠ The note's formula Ωᵢ = 2δE/(Jᵢ₊ − Jᵢ₋) is **not** Ωᵢ: at fixed I both actions change. E.g. at E=1/12 it gives
(1.04, 2.54) where the true Ω = (1.008, 0.088); Ω must come from inverting the full Jacobian ∂(J)/∂(E,I).

**Findings** (`figures/02_toda_tori/toda_actions.png`, `results/toda_tori_E*.npz`, E = 0.05 … 0.163):
- Toda has **no separatrix** at these energies: all tori at given E are one family, I ∈ [−I_max, I_max], from the
  ccw loop orbit to the cw loop orbit (the section's closed ovals vs C-shaped arcs is only section geometry).
- J₁ ≈ E/ω (0.049 → 0.155) ≈ constant across the family; J₂ runs from 0 (one loop) to J₁ (the other),
  ≈ (J₁ + L)/2 with L an angular momentum (to leading order I ≈ −12 L).
- Ω_fast ≈ 1.00–1.02 at the u = +1 end, 1.06–1.17 at u = −1 (the continued basis; a basis effect). The section rotation number ρ = Ω_slow/ω_x is nearly linear in I, zero at I = 0 and only
  |ρ| ≤ 0.055 (E=0.05) … 0.13 (E=0.163) at the loop orbits → Toda's own resonances are 1/q with q ≳ 8.
- **I = 0 is a fully resonant torus** (Ω_slow = 0; every orbit periodic, the 3 line orbits included). On it only the
  harmonics h_(0,3m) of Δ are non-zero (3-fold symmetry; others vanish to 1e-15), h_(0,3) ≈ 7e-5 at E=1/12.
  So HH must break it into **3 stable + 3 unstable** orbits — the stable/unstable triple families of Phase 1.
  This is the first island Phase 3 should predict.
- The HH loop orbit's residue (R = 0.338 at E=1/12 ⇒ ρ ≈ 0.20) is far from Toda's ρ ≈ 0.08 there: Δ shifts the
  slow frequency by O(100%). Phase 3 must include the h₀(J) frequency shift, not only resonant terms.

## Phase 3 — perturbation theory for HH (toda.pdf, "after checks pass")

1. `h_k(J)` = FFT amplitude of `Delta(x(t), y(t))` along a Toda orbit at frequency `k·Ω`.
   Include `h_0(J)`: it is the same order as `h_k` and shifts frequencies, so resonances are
   where `k·(Ω + ∂h₀/∂J) = 0`.
2. For each small `k` (−1,1), (1,−2), (2,−3), (1,−3) …: find `(E, I)` of the resonance,
   build the pendulum `H = ½G J_s² + 2|h_K| cos θ_s`, predict island half-width `2√(2|h_K|/|G|)`
   **and its location** (the phase of `h_K` fixes where the stable/unstable orbits sit).
3. Compare against the HH section at the same E, and against the periodic orbits from Phase 1:
   the stable orbit should sit at the island centre, the unstable one at the X-point.
4. Energy scan: run the comparison for E = 0.02 … 0.16 and find where it breaks down.
   Benchmark against Gustavson's (1966) Birkhoff normal form for HH, i.e. perturbation theory
   about the harmonic oscillator instead of Toda — **does Toda do better, and by how much?**

### Phase 3 — status: toda.pdf steps done (`scripts/resonances.py`, `islands_compare.py`, `islands_phase.py`, `phase3_summary.py`)

**Method.** First-order averaged Hamiltonian H̄(J) = H_T(J) + h₀(J). An HH orbit of energy E sits near the
torus with H̄ = E (Toda energy E_T = E − h₀). Tori are built on an (E_T, u = I/I_max) grid around that
surface; splines give Ω, Ω̄ = Ω + ∂h₀/∂J and the Hessian ∂Ω̄/∂J (symmetric to 1e-5…1e-10: built-in check).
Resonances = zeros of K·Ω̄ (the note's k·Ω plot, `figures/03_first_order_toda/resonances_kOmega__{pendulum,zeros}.png`, dashed = bare Toda Ω).
Pendulum H = ½G p² + 2|h_K| cos(K·θ + arg h_K), G = K·(∂Ω̄/∂J)·K, half-width Δp = 2√(2|h_K|/|G|).

**Resonances found** (h_k vanish by symmetry unless allowed; the 3-fold symmetry leaves few):
- K = (0,3) at I = 0, every E: the triple-orbit island. |h_K| = 4.7e-6 (E=0.03) … 3.5e-4 (E=0.145), G ≈ 40 → 33.
- K = (1,−4) and its mirror (1,5) near the loop orbits for E ≥ 0.105, |h_K| = 7.5e-9 (E=0.105) … ~1e-6 (thin chains).
  This resonance exists **only because of the h₀ shift** — bare Toda k·Ω never reaches zero there.
- Secondary resonances inside islands (e.g. HH's 5-island chain at E=0.125) are not first-order
  resonances of Toda tori; they need the pendulum's own action-angle variables (second order).

**Comparison with the HH section** (`figures/03_first_order_toda/phase3_summary.png`, `results/islands_phase.txt`, `loop_rotation.txt`).
Measured island = separatrix of the HH unstable triple orbit (its unstable manifold, plus the stable one
by reversibility), crossing the line y = 0 through the island centre.

| E | HH island width | pendulum, max width | pendulum with phase | loop ρ: HH | Toda | Toda+h₀ |
|---|---|---|---|---|---|---|
| 0.03 | 0.081 | 0.097 | 0.079 (−3%) | 0.069 | 0.036 | 0.067 |
| 0.05 | 0.109 | 0.130 | 0.102 (−7%) | 0.116 | 0.056 | 0.108 |
| 0.083 | 0.152 | 0.178 | 0.142 (−7%) | 0.198 | 0.085 | 0.172 |
| 0.105 | 0.173 | 0.207 | 0.159 (−8%) | 0.258 | 0.101 | 0.211 |
| 0.125 | 0.160 | 0.235 | 0.173 (+8%) | 0.325 | 0.115 | 0.244 |
| 0.145 | 0.102 | 0.262 | 0.193 (fails) | 0.432 | 0.127 | 0.276 |

- The island **size** is predicted to 3–8% up to E = 0.125, and its **location** exactly: at the island centre
  Re h_K/|h_K| = −1.000 at every E, i.e. the theory puts the stable points on the three line orbits (HH's stable
  triple family) and the X points between them. The 'max width' column overestimates by a constant ~18%
  because the line y = 0 is not at fixed resonant angle — the phase must be used.
- It fails at E = 0.145: the stable triple orbit goes unstable at E ≈ 0.135 (Phase 1) and the island breaks up.
- The h₀ frequency shift is essential: bare Toda frequencies miss the loop rotation number by a factor 2–3;
  first order gets it to 4% (E=0.03) … 25% (E=0.125). The residual grows like a second-order error.
- X point (zeroth order, Toda's I = 0 point): 7% off at E = 0.03, 27% at E = 0.145.

Lattice robustness fixes made on the way (all in `toda_torus.py`, regression test added): Euclid-based lattice
from any set of exact periods; rational-point test that only accepts genuinely new vectors; cell-area check
against the neighbouring torus with a short-return window search as fallback.

## Main question — Toda vs oscillator perturbation theory (head to head)

Does treating HH as "Toda + Δ" describe HH better than standard perturbation theory about the harmonic
oscillator (Birkhoff–Gustavson normal form, order N = degree kept)? First order in Δ = O(r⁴) is formally
comparable to Gustavson N = 4–6.

**1. Approximate integrals** (`scripts/compare_integrals.py`; Toda actions from exact tori on a node grid
over each HH section, `scripts/toda_section_nodes.py` + `scripts/toda_first_order.py`; interpolation error
~1e-5 of the range). Score: spread of the integral along a regular HH orbit ÷ spread between tori (range of
per-orbit means). Normalising by the range of all values instead rewards badly conserved integrals.
First order: J₁′ = J₁ + Σ_{k≠0} k₁ h_k/(k·Ω) (the (0,3) resonance has k₁ = 0 and drops out).

| median spread (regular orbits) | E=1/12 | 0.105 | 0.125 | 0.145 | 0.163 |
|---|---|---|---|---|---|
| Gustavson N=4 | 0.20 | 0.22 | 0.22 | 0.23 | 0.14 |
| Gustavson N=6 | 0.042 | 0.060 | 0.070 | 0.083 | 0.056 |
| Gustavson N=8 | 0.018 | 0.031 | 0.034 | 0.036 | 0.017 |
| Gustavson N=10 | 0.009 | 0.026 | 0.034 | 0.055 | 0.023 |
| Toda J₁ (0th) | 0.35 | 0.26 | 0.19 | 0.12 | 0.40 |
| Toda J₁′ (1st) | 0.057 | 0.069 | 0.067 | 0.064 | 0.18 |
| Hénon's I (raw) | 0.044 | 0.056 | 0.052 | 0.046 | 0.046 |

- Toda first order ≈ Gustavson N=6, 2–4× worse than N=8–10. Beats N=4 by 3×.
- Inside the triple-orbit islands the zeroth-order J₁ is the best integral of all at E = 0.105–0.125 (spread ~1e-4;
  at E=1/12 Gustavson N=10 is better at the island centres, 1.4e-5 vs 7.5e-5) — it *is* the
  action of the (0,3)-resonant normal form; the oscillator theory has to build that resonance from scratch.
- Hénon's raw I (also a zeroth-order Toda integral) beats J₁: J₁ depends on the Toda energy E − Δ(z), which
  oscillates along HH orbits.
- J₁ varies little between tori (it is the fast action, ≈ E/Ω₁), so it is a weak discriminator of tori.

**2. Stability and islands** (`scripts/stability_compare.py`, `figures/04_toda_vs_oscillator/stability_compare.png`). Oscillator:
periodic orbits of the normal form K_N (seeded by mapping HH's orbits into normal-form coordinates with the
same Lie series) and their residues; island/X point from the level sets of G_N. Toda: first-order pendulum.

| | Gustavson N=8–10 | Toda 1st order |
|---|---|---|
| loop residue | tracks HH to E≈0.11, then low | low; ρ 25% off by 0.125 |
| stable-triple residue | tracks HH, slightly low; N=10 reaches R≈1 near 0.15 (HH: 0.135) | low: ρ ×1.2 at E=0.03, ×2 by 0.105 |
| unstable-triple residue | almost exact | |R| too small |
| X-point position | N=8 exact at E=1/12, 5% at 0.125 | 7–27% off (0th order) |
| triple-island width | N=10 within ~2% to 0.105; N=8 5% (E=0.03) … 27% (0.105) low | 3–8% to E=0.125 (±1 grid step ≈ few %) |
| period of stable triple | close | short by 0.4% (E=0.03), 4% (1/12), 7% (0.105), 11% (0.125), 17% (0.145) |
- N=4 has no triple-orbit structure (degenerate, R ≡ 0); N=6 turns the stable triple orbit into a saddle
  with two satellite islands (no central island in G₆). (The edge finder still returns small N=6 "widths" for
  E ≤ 0.095 — unclear what they are; not used.)
- Why Toda fails on stability: G = K·∂Ω̄/∂J·K is ~45% the h₀ correction (bare Toda twist 22 → 40 at E=0.03),
  so G is not converged at first order. Width ∝ √(|h|/G) happens to come out right; libration frequency
  ∝ √(G|h|) does not. A second-order Toda theory is the fair next step.
- Normal-form series is asymptotic: N=10 is worse than N=8 for the X point and stability above E≈0.12.

**3. Weak loop resonances** (`scripts/loop_chains.py`, `figures/04_toda_vs_oscillator/loop_chains.png`): (1,−4) ↔ ρ = 1/5 chain,
(1,−7) ↔ 1/8 at 0.145. HH has the 1/5 chain (seen as a jump of ρ: the line p_y = 0 passes through its X
points) at y ≈ 0.065 (E=0.105), −0.01 (0.125); Toda first order puts it at 0.23, 0.14 — misplaced because the
first-order loop rotation number is too low. Width in rotation-number units (jump of ρ across 1/5 in HH vs
pendulum width × dρ/dy): E=0.105 HH 6.5e-3 vs Toda 9.5e-4 (×7 too small); E=0.125 3.2e-2 vs 5.0e-3 (×6, but
the HH jump there borders the chaotic sea); at 0.145 the HH "chain" is inside the sea. Part of the deficit is
the misplacement: Toda evaluates |h_(1,−4)| on a torus nearer the loop, where it is smaller. HH also has 1/4 (thin) and 1/8 (wide at 0.105) chains.
At first order 1/4 is zero by symmetry ((1,−3) forbidden); 1/8 ((1,−7)) is allowed but negligible (|h| = 1.5e-9 at E=0.145,
~600× below (1,−4), and below the 1e-9 cut at lower E). The oscillator normal form (1:1 resonance only) predicts no chains at all.

**Verdict so far.** Toda wins where its own resonant structure is HH's: the triple-orbit island (location
exact, width 3–8%, J₁ conserved to 1e-4 inside) and against low-order (N ≤ 6) oscillator theory. Against
N = 8–10 oscillator theory it loses on integrals (2–4×), residues and frequencies, because first order is not
enough when Δ shifts the slow twist by ~100%.

## Loose ends closed

- **Truncation path, figure** (`figures/05_origin_of_chaos/toda_to_hh_scaling__{mixing,truncation}.png`): N ≥ 4 points are zero chaotic fraction (N=5:
  2–4 pixels of ~7500 at E ≥ 0.15) — now drawn and labelled.
- **Terms needed vs energy** (`scripts/truncation_onset.py`, `figures/05_origin_of_chaos/toda_to_hh_order__{distance,fractional,vs_energy}.png`): onset (chaotic
  fraction > 1e-3): N=3 E<1/12; N=4 none up to E=1 (1 pixel at 0.75; isotropic r⁴/2 dominates → near-central,
  near-integrable); N=5 ≈0.2; N=6 ≈0.3–0.45; N=8 between 0.3 and 0.6 (0.0073 at 0.6). Smooth path Φ_HH + (s−3)P₄: 10% of the quartic term cuts chaos at
  E=0.125 from 57% to 16%, 20% → 1%, 40% → 0 (at E=0.163: 95% → 61% → 18% → 0.4% → 0).
- **δ collapse**: chaotic fraction vs δ = max|Φ−Φ_Toda|/E collapses for the mixing and fractional-order paths
  (same shape as HH, different strength), *not* for truncations at high E (shape changes; escape channels only for
  N=5; the truncation points are also at much higher E, a confound): distance from Toda alone does not set the chaos.
  Explanation (polar expansion): Toda = r²/2 + (1/3)r³ sin3θ + r⁴/2 + (1/3)r⁵ sin3θ + (2/9 r⁶ − (1/45) r⁶ cos6θ) + …;
  δ lumps central content (adds twist, suppresses chaos) with anisotropic content (drives it).
- **Angular channels of Δ** (`todahh/harmonics.py`, `scripts/harmonic_channels.py`, `figures/harmonic_channels*.png`,
  `docs/sections/harmonics.md`). Exact split by Jacobi–Anger: Φ_T = (I₀(4r)−1)/8 + (I₃(4r)/4) sin3θ + Σ_{m≥2}…;
  Δ = D₀ (central, −r⁴/2−…) + D₃ (sin3θ, −r⁵/3…) + D₆₊ (cos6θ+, +r⁶/45…); Φ = Φ_T + λ₀D₀ + λ₃D₃ + λ₆D₆₊.
  Chaotic fraction (HH = 0.6% / 57% / 82% at E = 1/12 / 0.125 / 0.15):
  · HH with λ₀ ≤ 0.75 (≥25% of Toda's central part restored): **0 at all three E**. Toda's confinement + HH's
    anisotropy (0,1,1) shows no chaos up to E = 0.15.
  · Toda + λ₃D₃ or + λ₆D₆₊ alone: 0 at every λ, E. Toda + λ₀D₀: 14% (λ₀=0.75, E=1/12), 32% (0.5, 0.125), then unbound.
  · HH with Toda's sin3θ part partly restored: more chaos (0.6% → 8% → 30% → 58% for λ₃ = 1 → 0.25 at E=1/12), unbound
    above E ≈ 0.08–0.12.
  · Removing D₆₊ from HH: 57% → 40% (0.125), 82% → 69% (0.15): secondary.
  (First reading, "Toda's central part adds twist that detunes resonances", was tested and is WRONG in direction — next item.)
- **Twist test** (`scripts/twist_test.py`, `figures/05_origin_of_chaos/twist_test.png`, `docs/sections/twist.md`; 96 potential×E pairs).
  Span of section rotation numbers ρ_loop (loop-orbit residue) vs chaos: no chaos > 1e-3 anywhere with ρ_loop < 0.19,
  > 9% everywhere with ρ_loop > 0.27; in between anisotropy strength decides. Chaos-free potentials have the SMALL span
  (Toda 0.08–0.13; Toda central + HH anisotropy 0.05), HH the large one (0.198 at 1/12, 0.325 at 0.125). Toda's r⁴/2
  cancels most of the cubic-induced precession (c₄/c₃² = 4.5 in Toda, 0 in HH): narrow frequency range → only weak
  high-order resonances. HH + βr⁴/2: ρ_loop 0.325 → 0.069 for β 0 → 1 (E=0.125).
- **Twist-corrected integrable reference.** Potential level impossible within the Toda family: rescaled Toda
  Φ_T(ax)/a² keeps c₄/c₃² = 4.5; matching HH's ρ_loop needs a² ≈ 4 (E=1/12) … 11 (0.125), i.e. 2–3.4× HH's anisotropy
  (`results/toda_loop_highE.txt`). Action level: H_ref = H_T + h₀ + H̄₂, H̄₂ = −½Σ k·∂_J(|h_k|²/k·Ω) (second-order
  average; `scripts/second_order.py`). Loop ρ errors halved: −13% → −5% (1/12), −25% → −14% (0.125), −36% → −25% (0.145);
  1/5 chain predicted at y = 0.150 (was 0.228; HH 0.066) at E=0.105. Stable-triple libration NOT fixed: G changes
  3–7%, ρ 0.087 vs HH 0.135 (1/12). Ratio HH/prediction → 1 as E → 0 (error ∝ E): missing piece is the second-order
  RESONANT normal form (corrections to h_(0,3) from h_k h_k' with k+k' = (0,3)). Next step.

## Better integrable starting point (`docs/sections/better_reference.md`)

- **Integrable candidates.** Only the A₂ Toda family κΦ_T(a·x) has HH's 1:1 linear structure. The rank-2 affine Todas C₂⁽¹⁾,
  D₃⁽²⁾, A₄⁽²⁾, G₂⁽¹⁾, D₄⁽³⁾ (folding higher-dim lattices; `affine_toda_fit.py`) have frequency ratios 1.41–1.93 and
  best-fit mismatch 13–18% of E (A₂: 2–6%).
- **Structural member** (`toda_family_fit.py`, `structural_toda.py`): fit κΦ_T(a·x) to HH over the allowed region
  (a = 1.04 … 1.36, κ = 0.86 … 0.30 for E = 0.03 … 0.145; mismatch 3.6–3.8× below Toda). First-order errors at
  E = 1/12 / 0.105 / 0.125: loop ρ −2.3 / −3.6 / −5.9% (Toda −13/−18/−25%, oscillator N=10 −0.8/−2.3/−5.7%); stable triple R
  −25/−34/−42% (Toda −61/−71/−77%, N=10 −3/−9/−16%); unstable +6/+14/+28%; 1/5 chain width −77/−55% (Toda −97/−91%) vs the corrected HH width (see below).
- **Integral conservation** (structural J₁′ on exact tori, `toda_section_nodes.py --struct` + `compare_integrals.py`):
  median spread 0.014 / 0.025 / 0.029 / 0.044 / 0.053 at E = 1/12 / 0.105 / 0.125 / 0.145 / 0.163 (Toda J₁′ 0.057 / 0.069 /
  0.067 / 0.064 / 0.18; oscillator N=10 0.009 / 0.026 / 0.034 / 0.055 / 0.023; N=8 0.018 / 0.031 / 0.034 / 0.036 / 0.017):
  best of all at 0.105–0.125, comparable to N = 8–10 overall, 2–4× better than plain Toda.
- **Asymmetry resolved** (`asymmetric_resonance.py`): full one-resonance H = Hbar(J) + 2|h₀₃(J)| cos ψ (action dependence
  kept; both fixed points on u = 0 by mirror symmetry, at different Toda energies). Structural member, 2nd order: errors
  R_s / R_u / T_s / T_u = −7.4 / +0.4 / −0.7 / −0.02% (E=1/12), −14.9 / +1.7 / −1.7 / +0.03% (0.105), −22.5 / +7.8 / −3.6 /
  +0.18% (0.125). Ties oscillator N=8; beats N=10 at E ≤ 0.05 and on R_u to 0.105; N=10 keeps R_s and T_s at E ≥ 1/12.
  Loop ρ at 2nd order −1.3 / −2.2 / −4.1 / −11.4% (N=10: −0.8 / −2.3 / −5.7 / −15.6%).
- **Sensitivity** (`sensitivity_members.py`, ±5% in a or κ at E = 1/12, 0.105, 0.125): predictions move ±5–7% (loop ρ),
  ±11–13% (R_s), ±11–20% (R_u), ±15–30% (chain width); chaos onset stays at E ≈ 0.105–0.115. The win over plain Toda is robust;
  the fine ranking vs oscillator N = 8–10 is within the spread. No nearby member is uniformly better.
- **Dense chaos onset** (`chirikov_dense.py`, 14 energies 1/12 … 0.15): structural s_max = 1 at E = 0.110 (2/3 at 0.093);
  effective threshold (s where HH is 10 / 30 / 50% chaotic) = 0.84 / 1.04 / 1.20 (s_max), 0.54 / 0.69 / 0.81 (triple + 1/5):
  inside the standard Chirikov range 2/3–1. Plain Toda would need 0.28–0.46 (widths 2–3× too small).
- **Literature** (`docs/sections/literature.md`): HH-as-Toda-truncation known (Contopoulos & Polymilis 1987, 4th order
  near-integrable; 1990 Physica D HH→Toda interpolation; Birol & Hacinliyan 1995); perturbation about Toda known for FPU
  (Taylor-matched); fitted integrable references known in galactic dynamics (de Zeeuw & Lynden-Bell 1985; Kaasalainen & Binney
  1994). Apparently new: Toda-torus perturbation theory for HH vs Gustavson; per-energy fitted Toda member; Toda-based onset
  prediction; 2nd-order (0,3) amplitude; residue asymmetry. Get full texts of the 1987 and 1990 Physica D papers first.
- **Loop-island area** (`chaotic_fraction.py`): section area of tori = 2π(J₁ − J₂) (checked 0.1%). Area beyond the resonance
  cluster attached to the triple island: structural 0.49 / 0.46 / 0.42 / 0.32 vs HH loop islands 0.55 / 0.32 / 0.27 / 0.18
  (E = 0.115 … 0.145); Toda 0.63 / 0.55–0.61. Trend right, erosion underpredicted (missing 1/4, 1/3 chains; selection rule
  k₂ − 2k₁ ≡ 0 mod 3 holds at all orders). A 1D chaotic-band model fails: the triple resonance is too wide.
- **Complete 2nd order** (`second_order_full.py`): C₀₃(J) on the grid. Unstable triple R essentially exact to the onset
  (−0.1302 vs −0.1302 at 1/12, +1.7% at 0.11); stable −7 / −12 / −22% (1/12, 0.10, 0.125). 1/5 chain width ×2.7 at 2nd order
  2nd-order thresholds 0.59 / 0.78 / 0.94.
- **HH 1/5 chain width, corrected** (`chain_width_hh.py`, plateau at ρ = 1/5 on rays through the island centres × dρ/dr):
  2.2 / 3.7 / 4.9 / 5.5 / 5.8 / 5.8e-2 at E = 0.100 … 0.125. The old p_y = 0 (X-point) measure underestimated it ~6×.
  Structural 2nd order / HH = 0.72 / 0.64 / 0.67 / 0.77 / 0.92 / 1.15; 1st order 0.23–0.45; plain Toda ~1/40.
- **Third-harmonic chains** (`chains_second_order.py`): 1/4 = (3,−9), 1/3 = (3,−6) (lowest allowed harmonics) are negligible
  (half-width ≤ 1.4e-4 at E = 0.145 even at 2nd order). Second-order 1/5 width links the 1/5 chain into the overlap cluster
  from E ≈ 0.13: predicted loop-island area 0.45 / 0.40 / 0.21 / 0.21 vs HH 0.55 / 0.32 / 0.27 / 0.18 (E = 0.115 … 0.145).
- **Single Hamiltonian** (`single_hamiltonian.py`): with smooth a(E), κ(E), c(E), P = 1 − c' − κ'Φ_T − a'κ x·∇Φ_T > 0 on every
  shell (min 0.89 → 0.45 for E = 0.03 → 0.163) ⇒ H_ref(z) = E(z) is exactly integrable (Lagrangian foliation). Same tori,
  actions and frequency ratios; first-order averages reweighted by P (variation 3–7% / 11–17% / 27–41%).
- **Frequency-fitted H₀** (HH's measured frequencies, `fitted_reference.py`): barely helps (stable R −58% at 1/12).
- **Deformation-optimal member** (option C, `deformation_fit.py`): smaller J'−J but WORSE predictions than the
  structural member. The potential-fit criterion wins.
- **Chaos onset** (`chirikov_overlap.py`): structural member s = 2/3 at E = 0.099, s = 1 at 0.110 (all resonances);
  0.111 / 0.135 (triple + 1/5 only). HH: 10% / 30% / 50% chaotic at 0.100 / 0.113 / 0.122. Toda: s = 2/3 only at 0.135;
  oscillator: never.
- **Second-order resonant** (`second_order_resonant.py`): Toda |h₀₃| × 1.22 … 1.69 (E = 0.03 … 0.125), matching the
  ν·δp = 4|h| estimate from HH's island (1.21, 1.75). Structural member +4–9% only; at 2nd order R_s/R_u at 1/12 =
  0.140/−0.150 (HH 0.170/−0.130). HH's stable/unstable asymmetry (1.3–1.5) is beyond any pendulum model: second order gives
  |h₀₆|/|h₀₃| ≤ 1% (≈ 4.5% needed). The oscillator normal form keeps the edge on triple stability and period.
- **Stickiness rise at E=0.163** (`scripts/sticky_attribution.py`): not the stable triple orbit (its islands are
  gone by 0.145). Both loop orbits (the y>0 one and its time-reversed partner, the y<0 crescent) period-double at
  E≈0.147; their islands become period-2 pairs. Sticky time in loop islands 0.031 → 0.048, partner 0.016 → 0.055
  (E 0.155 → 0.163) while their area falls 0.128 → 0.040: sticky time per unit island area ×7. 16 orbits: ±0.02.
  (Classifier follows period-2 chains and uses time reversal; loop and partner areas agree at every E — a check.)

---

## Your list, mapped onto the phases

| # | Item | Plan | Depends on |
|---|------|------|-----------|
| 1 | **Finding closed orbits** | Phase 1.1. Then a bifurcation diagram: track each family vs E (period, residue). Poincaré–Birkhoff: each Toda resonant torus breaks into exactly one stable + one unstable HH periodic orbit (per chain) — count them and check. | 1.1 |
| 2 | **Empty regions of HH** (= holes in the chaotic sea) | The holes are regular islands a chaotic orbit never enters. (i) Run one long chaotic orbit on the section and bin its points; empty cells mark the holes. (ii) Classify a grid of launch points (grid driver) to get each hole's boundary and the regular-area fraction vs E — the classic Hénon–Heiles curve. (iii) Identify every hole with a periodic orbit at its centre (Phase 1.1) and a Toda resonance `k` (Phase 3), and compare its measured area with the pendulum-predicted island size. | 1.1, 1.2, 1.4, 3 |
| 3 | **Toda–HH perturbation** | Phases 2–3 (the PDF). | — |
| 4 | **Do filled regions follow a Poisson distribution?** (classical) | Take N section points from one long chaotic orbit and grid the chaotic region (holes from item 2 masked out). If the orbit fills it ergodically and uniformly in area (the invariant measure on the section is uniform in (y, p_y)), counts per cell are Poisson with mean N·A_cell/A_chaotic. Tests: variance/mean ratio (=1 for Poisson), χ² of the count histogram, and how both behave vs cell size and N. Caveats to control: successive crossings are correlated, so thin the orbit (keep every m-th point, choose m from the autocorrelation time) or the counts will look over-dispersed for the wrong reason; cells cut by an island edge need area weighting. Expected physics: over-dispersion near island boundaries from stickiness (cantori). Companion test: Poincaré recurrence-time distribution to a cell — exponential (Poisson process) if mixing, power-law tail if sticky. Run vs E: the departure from Poisson should shrink as the islands shrink near E = 1/6. | 1.2, 1.4, item 2 |
| 5 | **Toda truncated at n terms: how much resonance overlap?** | Truncate Toda's Taylor series at order n (n=3 is HH). `Delta_n = O(r^{n+1})`, so it can reuse Phase 3 with no new machinery: compute island widths and Chirikov overlap `s = (w₁+w₂)/separation` for neighbouring resonances, vs (n, E). Easy computational cross-check: chaotic-area fraction from the grid driver vs (n, E). Watch out: odd-n truncations are unbound (escape energy), even-n are bound. Prediction to test: chaos onset energy rises with n. | 3, 1.4 |
| 6 | **What chaotic / trapped orbits look like, low vs high E** | For orbits picked from the grid: (x, y) trajectories, time-averaged density images, and running NAFF frequencies vs time (trapped orbits librate about `k·Ω = 0`; chaotic ones wander and stick). Low E: thin islands, near-Toda orbits; near E = 1/6: mostly chaos, escape channels. | 1.2, 1.3, 1.4 |

## Further questions worth posing

1. **Is Toda the best integrable reference?** Compare residual `|h_k|` and island predictions for
   (a) Toda, (b) Gustavson normal form, (c) a numerically fitted integrable `H₀(J)`
   (Kaasalainen–Binney style torus fit to HH itself).
2. **Scaling laws.** `Delta ∝ r⁴ ∝ E²` predicts `|h_K| ∝ E²` and island width `∝ E · (…)`;
   check the measured widths fall on the predicted power law, and where they peel off.
3. **Second-order effects / island-chain secondary resonances**: when does the
   pendulum approximation (single K) fail, and does keeping the extra terms Kaasalainen (1994)
   advocated fix it?
4. **Chirikov overlap vs measured chaos onset**: the overlap criterion is known to overestimate
   the threshold (≈ 2/3 rule); measure the factor for HH with the Toda-based widths.
5. **Escape above E = 1/6**: Toda is bound at all E and HH is not — how do escape rates relate
   to which Toda tori sit near the HH saddles?
6. **Galactic tie-in**: the pendulum machinery here is what Binney, Wright & Vasiliev (2026) use
   in Agama's `eTorus` for bar resonances (with an `rTorus` class planned). The Toda/HH case is a
   clean 2D test bed where the exact answer is known — a good validation for that code.

## References

- Hénon & Heiles 1964; Ford, Stoddard & Turner 1973; Hénon 1974 (Toda integral); Flaschka 1974;
  Flaschka & McLaughlin 1976 (Toda action-angle variables); Gustavson 1966 (HH normal form).
- Chirikov 1979 (resonance overlap); Greene 1979 (residue criterion); Laskar 1990–93 (NAFF/frequency maps).
- McGill & Binney 1990; Kaasalainen & Binney 1994; Kaasalainen 1994 thesis; Binney 2016, 2018, 2020.
- Vasiliev 2019, MNRAS 482, 1525 (AGAMA). Binney, Wright & Vasiliev 2026, MNRAS 550 (new torus generator for agama).
- Benettin & Ponno 2013 and later (FPU as perturbed Toda — the closest analogue in the literature).

## Resonant integrable reference (`scripts/resonant_reference.py`, `figures/07_resonant_reference_and_layer/resonant_reference.png`)

> Numbers in this and the next sections (through "Calibrated H_ref") were obtained in this order and some were later superseded: the E = 0.125 grid repair (2026-12-03) and the k₁ ≤ 7 harmonics (2026-12-04). Current values: README §3, `results/*_k7*.txt`, and the k₁ ≤ 7 tables at the end of this file.

- **Why** (normal form, all 3-fold ½r² + c₃r³sin3θ + c₄r⁴ + c₅r⁵sin3θ + c₆r⁶cos6θ): K = τ + aτ² + bL² + … + γ(τ²−L²)^{3/2}cos6ψ,
  b = 21/4 c₃² − c₄/2, γ = 63/2 c₃⁴ − 13c₃²c₄ + 7/2 c₃c₅ + 5/2 c₆. HH b = 7/12, γ = 7/18; Toda b = 1/3, γ = 0 exactly
  (no island: I = 0 is a degenerate resonant torus). Any reference built on Toda's foliation, incl. F(H_T, I), has γ = 0;
  F(H, I) does not change first-order theory at all (F is constant on tori).
- **Reference:** H_ref = Hbar(J) + 2A(J)cos3θ₂ on structural-member tori, Hbar = H_m + h₀ + H̄₂, A = |h₀₃ + C₀₃|(J) (h₀₃ real > 0
  everywhere). θ₁ cyclic ⇒ exactly integrable, with the triple separatrix built in. Own action-angles by 1D quadrature
  along J₁ = const; frequencies from J(J₁, E).
- **Test:** rotation number vs enclosed section area (coordinate-free), H_ref vs ~1000 regular HH orbits per E.
  | E | loop ρ rms: H_ref / averaged | island ρ rms | island centre ρ H_ref / HH | largest regular area loop, island: HH vs H_ref |
  |---|---|---|---|---|
  | 1/12 | 0.0016 / 0.0035 | 0.0033 | 0.130 / 0.135 | 0.204 vs 0.200, 0.0428 vs 0.0434 |
  | 0.105 | 0.0028 / 0.0027 | 0.013 | 0.200 / 0.218 | 0.227 vs 0.245, 0.046 vs 0.065 |
  | 0.125 | 0.0031 / 0.0072 | 0.040 | 0.278 / 0.341 | 0.101 vs 0.254, 0.022 vs 0.058 |
  At 1/12 the separatrix position (both sides) is predicted to 1–2% and the whole island rotation profile to 0.003;
  the averaged theory has no separatrix (loop tori run on to area 0.26). From 0.105 HH's regular region ends inside
  H_ref's separatrix: that gap is the chaotic layer, the target of first order about H_ref. Island rotation inherits
  the known stable-triple error (−8%, −18%).

## Chaotic layer from first order about H_ref (`scripts/chaotic_layer.py`, `figures/07_resonant_reference_and_layer/chaotic_layer__{island,loop}.png`, `results/chaotic_layer.txt`)

- **Method:** H = H_ref + R exactly; R's θ₁-dependent part is Σ_{k₁≠0} h_k e^{ik·θ} (all h_k real, k₁ + k₂ ≡ 0 mod 3).
  Integrate H_ref's own orbit over one period on each of its tori (sampled log-densely towards the separatrix; energy
  conserved to 1e-10; frequencies agree with the dJ/dE ones to 1e-5). Fourier-project R onto H_ref's torus angles → V_{m,n}.
  Each resonance p/q of the section rotation number is a pendulum chain of half-width (in enclosed area)
  ΔA = 4√(π|V| / (ω_τ |dρ/dA|)), ω_τ = section-crossing frequency. Chains crowd at the separatrix (ρ → 0); the layer is
  where they overlap.
- **Selection rules come out right:** loop side only q ≡ 2 (mod 3) chains are first order in m = 1 (1/5, 1/8, 1/11, 1/14 —
  exactly HH's strong plateaus); inside the island odd-q chains are ~300× weaker than even-q (HH: strong 1/6, 1/8, weak 1/7).
- **Chain widths** (full width, predicted vs HH gap in unlocked tori): loop 1/8 0.0065 vs 0.0078 (1/12), 0.028 vs 0.024 (0.105);
  1/5 0.033 vs 0.024 (0.105); 1/11 0.004 vs 0.006–0.009 (1/12); island 1/6 0.0067 vs 0.0036 (0.105). Within a factor ~1.5–2;
  positions to ~1–2% in area on the loop side.
- **Layer edge** (last regular torus, enclosed area). Overlap tested with Chirikov's 2/3 rule on the primary (m = 1) chains;
  edge = inner separatrix of the innermost connected chain. (Plain overlap, all chains, underestimates the layer as usual.)
  | E, side | H_ref separatrix | plain overlap | 2/3 rule (bounding chain) | HH last unlocked torus |
  |---|---|---|---|---|
  | 1/12 loop | 0.2045 | 0.2037 | 0.2031 (1/32) | 0.2035 |
  | 1/12 island | 0.0442 | 0.0435 | 0.0420 (1/18) | 0.0428 |
  | 0.105 loop | 0.2453 | 0.2209 | 0.1988 (1/11) | 0.2013 |
  | 0.105 island | 0.0657 | 0.0548 | 0.0437 (1/8) | 0.0456 |
  | 0.125 loop | 0.2782 | 0.1920 | 0.0796 (1/5) | 0.1006 |
  | 0.125 island | — (H_ref tori leave the u ≤ 0.97 grid) | | | 0.0218 |
  At 0.105 the bounding chain is the one HH shows (its 1/11 and 1/8 islands survive just outside the last KAM torus).
  At 0.125 the layer swallows everything out to the 1/5 chain, as in HH, but the 1/5 width is overpredicted (≈ 0.096 vs
  HH inner edge implying ≈ 0.06), so the edge lands 0.02 too deep. Caveat: the edge recipe (2/3 rule on primaries,
  inner separatrix) was fixed after looking at the 0.105 comparison.
- **Fixes after the first write-up:** (i) the circulating-torus period event was absolute in θ₂ after the step-off, so the
  FFT window was slightly short; the leakage produced spurious selection-forbidden chains (|V| ~ 1e-8). Now relative; ν
  matches dJ/dE exactly. (ii) The k₁ + k₂ ≡ 0 (mod 3) rule applies to the loop side only (island tori have no such rule).
  Edges changed by ≤ 1e-4.

## Second order about H_ref (`scripts/second_order_layer.py`, `figures/07_resonant_reference_and_layer/second_order_layer__{island,loop}.png`, `results/second_order_layer.txt`)

- **Method:** one Lie step about H_ref. V2_K = (i/2) Σ_{k+k'=K} [V_k (k·∂_I w_{k'}) − w_{k'} (k'·∂_I V_k)], w_k = V_k/(i D_k),
  D_k = mΩ₁' + nν; action derivatives from four neighbouring H_ref orbits (∂_{I₁} = ∂_{J₁}|_E + Ω₁'∂_E, ∂_{I₂} = ν∂_E).
  Orbits start on the reversal-symmetric line so all V are real (|Im V|/|V| ≤ 7e-4); the action Hessian is symmetric to
  1e-4. Near-resonant intermediate terms (|D| < ν/2) are dropped; m = 0 at second order is already in H̄₂ + C₀₃.
- **HH chain widths re-measured.** The old matcher took the gap around all orbits locked at p/q, but chain orbits can sit at
  unrelated areas (their polygon area is not a torus area). The loop-side "1/7 gap 0.0053" was actually the 2/13 chain and
  "1/9" was the 1/8 chain. Now: gap where the unlocked ρ(A) crosses p/q [plateau gap when the plateau is at the crossing].
  **Result: in HH the loop-side 1/6, 1/7, 1/9, 1/10 chains are all ≤ 0.002 wide**, as first order predicted (M = 3 only).
  The supposed second-order target was a measurement artefact.
- **Primary (m = 1) chains shrink ~10% at second order**, toward HH:
  | chain | 1st | 2nd | HH |
  |---|---|---|---|
  | 0.105 loop 1/5 | 0.0324 | 0.0291 | 0.0220 [0.0243] |
  | 0.105 loop 1/8 | 0.0281 | 0.0256 | 0.0170 [0.0235] |
  | 1/12 loop 1/11 | 0.0041 | 0.0038 | 0.0040 [0.0090] |
  | 0.105 island 1/6 | 0.0065 | 0.0060 | 0.0030 [0.0036] |
  | 0.125 loop 1/5 | 0.0960 | 0.0854 | layer inner edge implies ≈ 0.06 |
  The 1/5 overprediction is only partly fixed (still ~25%).
- **Genuine second-order (M = 2) chains are reproduced:** 0.105 loop 2/13: 0.0007 → 0.0048 vs HH 0.0047 [0.0062];
  2/19: 0.0004 → 0.0048 vs 0.0047 [0.0047]; island 1/7: 0.0001 → 0.0012 vs 0.0013 [0.0037].
- **Edges (2/3 rule):** 1/12 loop 0.2031 (HH 0.2035), island 0.0435 (0.0428); 0.105 loop 0.1997 (0.2013), island 0.0440
  (0.0456); 0.125 loop 0.0849 (0.1006; first order 0.0795). All move toward HH or stay put.
- **Validity:** within ~0.01–0.02 of the separatrix the M = 2 amplitudes blow up (V2 ≫ V1, small ν makes w large); those
  chains are inside the predicted layer anyway and are flagged "series not valid". The plain-overlap edge, which uses all
  chains, is contaminated by them at 0.125; the 2/3 rule on primaries is not. 0.125 island remains uncomputable.
- **Non-pendulum width** (∫|ρ−ρ*|dA = 8π|V|/ω_τ on each side, V at A*): changes every chain by < 1%; ρ(A) is nearly
  linear across each chain. H_ref's dρ/dA at the 1/5 and 1/8 chains matches HH's to 1–2%. So the remaining 1/5, 1/8
  overprediction is in |V| itself (~1.5× too large), not in shear.

## Island-side period bug and the k₁ ≤ 3 truncation

- **Island period bug (fixed):** chaotic_layer's island orbits also used an absolute event (u = 0 upward) after the 1e-2
  step-off, so the FFT window was 0.01 short (island ν off by 2.4e-4 vs dJ/dE). The leakage gave odd-n island harmonics
  at ~1% of the even ones, i.e. spurious first-order odd-q island chains (1/7 width 0.0016). Exact result: odd n vanish
  (1e-13) on island tori — the half-period symmetry (u, θ₂) → (−u, 2π/3 − θ₂). Island 1/7 is purely M = 2 (second order
  gives 0.0012 vs HH 0.0013). Edges moved ≤ 1e-3. Island ν now equals dJ/dE.
- **k₁ truncation:** the member harmonics do not decay until k₁ ≈ 7 and peak at k₁ = 4 (HH − Toda is quartic and higher):
  E = 0.105, u = 0: max|h_{k₁}| = 3.4e-4, 6.6e-5, 1.7e-3, 2.8e-3, 5.3e-4, 5.8e-4, 1.1e-4 for k₁ = 1..7.
  `scripts/structural_rows_k7.py` recomputes the same tori with k₁ ≤ 7 (`results/structural_rows_k7.pkl`, key `h7`;
  `h` reproduced exactly). `--k7` on chaotic_layer.py / second_order_layer.py uses them everywhere (H̄₂, C₀₃, V, the
  second-order pairs (m, M−m), |m| ≤ 7); outputs `*_k7*`.
- **Effect on H_ref:** H̄₂ changes 3–4× (0.105: range over u 1.2e-4 → 2.3e-4); A changes ~2%. Chain positions move toward
  HH (loop 1/5 at 0.0634 → 0.0665, HH crossing 0.0676).
- **Effect on the chains:** the extra pairs barely change V2/V1 at the primaries (1/5 at 0.105: −0.19), so the k₁
  truncation is not what makes 1/5 too wide (0.0309 at 2nd order vs HH 0.022–0.024).
- **Edges, 2/3 rule, k₁ ≤ 7, 2nd order:** 1/12 loop 0.2040 (HH 0.2035), island 0.0425 (0.0428); 0.105 loop 0.2014
  (0.2013), island 0.0432 (0.0456); 0.125 loop 0.0873 (HH 0.1006; 1st order 0.0826), set by the inner half of the 1/5 chain (centre 0.131, full width 0.088), which still reaches 0.013 too far in. The HH gap 0.117 is one merged zone covering 1/5, 1/6, 1/7 and 2/13, so the width comparison only holds on the inner edge. 0.125 island: no valid result, since the H_ref tori leave the u grid before the separatrix and the M = 2 terms blow up (V2 up to 5.7e-2).
- **m = 0 remainder ruled out:** |h₀,₆| ≈ 1e-3 |h₀₃|, h₀,₉ smaller still.

## Island-centre libration (superseded by the barrier test below) (`scripts/island_libration.py`, `results/island_libration.txt`)

- HH area gaps near strong chains are robust upper bounds (unlocked tori sampled every ~0.001 in area around loop 1/5 at
  0.105: last inside 0.0566, first outside 0.0786; locked orbits' polygon areas are not torus areas).
- Independent of areas: find the chain's elliptic fixed point in HH (centroid iteration, residual < 1e-8) and measure the
  rotation per q crossings of nearby orbits, extrapolated to the centre. Pendulum: rot_q = q² ΔA |dρ/dA| / 2.
  | E = 0.105 chain | HH rot_q | 1st-order V | 2nd-order V | HH width ⇔ pendulum with HH rot_q | HH area gap |
  |---|---|---|---|---|---|
  | loop 1/5 | 0.166 | 0.168 | 0.152 | 0.034 | ≤ 0.022 |
  | loop 1/8 | 0.366 | 0.337 | 0.310 | 0.031 | 0.017–0.024 |
  | island 1/6 | 0.151 | 0.085 | 0.079 | 0.011 | 0.003 |
- Loop side: first-order |V| reproduces HH's libration (1–8%); second order moves it away. So the width overprediction is
  not an amplitude error. HH chains librate 1.5× (loop) to 3.5× (island) faster than a pendulum of their measured width.
  rot_q = ω_lib/ν is the adiabatic ratio (libration vs spacing to the neighbouring harmonics k = K ± (0,1)); at
  0.15–0.37 the isolated averaged pendulum is not a good model for these chains' widths.
- Island 1/6: libration 1.8× faster than predicted — |V| (or the island-side shear) is off there by ~3×; H_ref's island
  ρ(A) also sits ~0.01–0.02 below HH.
- ~~Open: a width model for chains with rot_q ~ 0.2–0.4 (e.g. include the near-resonant neighbours (M, N±1) in a
  single-resonance normal form with x-dependent divisors, or measure separatrix widths of the q-map directly);
  island-side amplitude~~ — resolved below.

## Chain barriers: the first-order widths are right; the "overprediction" was the area measure (`scripts/chain_barrier.py`)

- The stable and unstable q-orbits of a chain, at the same energy, differ in reduced action S = ∮p·dq by
  ΔS = q × (barrier of the per-crossing map Hamiltonian). This holds for any 1-dof chain shape. For a pendulum of
  half-width dA (HH section area) and shear ρ′: ΔS = q dA² ρ′/2, rot_q = q² dA ρ′/2. The script Newton-solves both
  orbits in HH (DOP853, rtol 1e-12; the hyperbolic orbit is seeded between torus neighbours and accepted only if its
  period is within 1% of the elliptic one) and converts ΔS to a full width 2√(2ΔS/(qρ′)).
  | E = 0.105 chain | HH width from barrier | predicted 1st → 2nd | HH area gap | 2/π × barrier width |
  |---|---|---|---|---|
  | loop 1/5 | 0.0332 | 0.0342 → 0.0309 | 0.022 | 0.021 |
  | loop 1/8 | 0.0298 | 0.0282 → 0.0259 | 0.017 | 0.019 |
  | loop 2/13 (M = 2) | 0.0050 | 0.0008 → 0.0049 | ≤ 0.0047 (sampling-limited) | 0.0032 |
  | island 1/6 | 0.0099 | 0.0063 → 0.0058 at A_ref | 0.0057 | 0.0063 |
- **The area gap is not the separatrix width.** The gap between the unlocked tori just inside and just outside a chain is
  the angle average of the separatrix excursion, x_max|cos(φ/2)| averaged over φ = (2/π) x_max. The chain formula
  4√(π|V|/(ω|ρ′|)) is the maximum width. With the 2/π factor, the strong loop chains agree: 1/5 0.0196 (2nd order) vs
  0.022 and 1/8 0.0165 vs 0.017. second_order_layer reports now print (2/π × width) next to the HH gap. The Chirikov
  overlap and 2/3-rule edges correctly use maximum widths, which is why the edges matched all along.
- The libration mismatch in the section above is the same effect: rot_q and ΔS together fit the HH chains as pendulums
  (shape ratio ≈ 1), so the pendulum model holds even at rot_q 0.37.
- Small chains (HH gaps ≲ 0.002) are limited by how densely the HH orbits were sampled. Use the barrier for those.
- hh_crossing_gap now drops orbits with |ρ − p/q| < 3e-4. These are barely-unlocked separatrix-layer orbits, not
  tori outside the chain. One such orbit (A 0.02816, ρ 0.166644) had made island 1/6 read 0.0030 instead of 0.0057.
- **Island side: the amplitude is fine, the position is wrong.** H_ref's island ρ(A) is low everywhere. At E = 0.105 it is
  0.015 low near the centre, 0.006–0.008 low mid-island and 0.03 low near the separatrix. At E = 1/12 it is
  0.002–0.005 low. The loop side is within 3e-4 (1e-3 at 0.105) everywhere. So H_ref puts island 1/6 at A 0.0223 while
  HH has it at ≈ 0.028. |V(1,−6)| grows ≈ A³ (7.3e-7 at 0.0245, 1.8e-6 at 0.0315), and at A = 0.028 it is ≈ 1.16e-6.
  That is 2.2× the value at A_ref, which accounts for nearly all of the 2.5× barrier ratio (the residual 1.14× is
  like loop 1/8's +11%).
- **Open (the remaining real error):** the island-side rotation curve of H_ref. ρ → 0.1985 at the island centre vs
  HH ≈ 0.21 at E = 0.105, so the island libration frequency at the centre is ~6% low. The centre frequency is
  √(H̄″·A)-like, so this points at the second-order corrections to the resonant part of H_ref (H̄₂ and the second-order
  cos 3θ₂ and new cos 6θ₂ terms, i.e. V2 for K = (0, 3), (0, 6) from pairs (m, −m)), which the chain calculation does
  not feed back into the reference. 0.125 island (grid past u = 0.97) waits on this.

## Island-side error of H_ref: what is and is not missing (diagnosis, 2026-11-29)

- H_ref is *already* second-order resonant: Hbar = H_m + h0 + H̄₂ and A = |h₀₃ + C₀₃| (resonant_reference.py). C_field
  at K = (0,0) reproduces Grid2's H̄₂ exactly (−2.3336e-4 at u = 0, E = 0.105), so the second-order code is consistent.
  No harmonic above 1e-7 is dropped as "resonant on the grid" (member Ω₂ stays within ±0.18).
- Island-centre ρ, HH (stable-triple residue) vs H_ref k₁ ≤ 7: 0.1351 vs 0.1281 (−5%), 0.2186 vs 0.1969 (−10%),
  0.3415 vs 0.2825 (−17%) at E = 1/12, 0.105, 0.125. k₁ ≤ 7 does not help (k₁ ≤ 3: −4%, −9%, −19%).
- Exact test with the triple orbits: in H_ref both sit at u = 0 with θ₂ fixed, S = 2πJ₁, elliptic at H̄ − 2A = E and
  hyperbolic at H̄ + 2A = E. HH families 2 (stable) and 1 (unstable triple), Newton-converged, S = ∮p·dq:
  | E | S_ell ref / HH | S_hyp ref / HH | barrier ΔS HH/ref |
  |---|---|---|---|
  | 1/12 | 0.54604 / 0.54623 | 0.54180 / 0.54183 | 1.037 |
  | 0.105 | 0.69788 / 0.69860 | 0.68836 / 0.68846 | 1.066 |
  | 0.125 | 0.84346 / 0.84557 | 0.82544 / 0.82565 | 1.106 |
  So A is 4–11% low, and H̄ at u = 0 is off by about half of H̄₂ (energy shift ≈ 6e-5 HH units at 0.105). The rest of
  the ν² deficit (≈ 6%, 13%, 23%) is the curvature G_eff = H̄″ − 2A″ at the centre.
- cos 6θ₂ (h₀₆ + C₀₆, absent from H_ref): B/A = −0.003, −0.006, −0.012. Right sign, but it raises ν² by only 4|B|/A =
  1–5%, and shifts S_ell, S_hyp together by ~1/13 of the observed mean shift. Not the main term.
- C₀₃/h₀₃ ≈ +6.5% at all three energies, and HH wants a further +4–11%: the missing piece is third order (and up),
  growing ≈ E^2.5. Options: third-order Lie transform about the resonant normal form (triples k+k′+k″ = K, double
  divisors), or calibrate H̄(u) and A(u) at u = 0 from the HH triple orbits (2 numbers per energy) and test whether the
  island ρ(A) and chain positions then follow.

## Calibrated H_ref: island side fixed from two HH periodic orbits (`scripts/calibrated_reference.py`)

- Corrections on the member grid, even in x = J2 − J1/2: Hbar → Hbar + a, A → (1 + α) A exp(−b x²). Fitted per energy to
  three HH numbers: S of the stable and unstable triple orbits and the stable triple's rotation number (residue).
  | E | a (member units) | α | b |
  |---|---|---|---|
  | 1/12 | −2.7e-5 | +0.037 | 166 |
  | 0.105 | −1.15e-4 | +0.064 | 138 |
  | 0.125 | −3.8e-4 | +0.101 | 123 |
  Smooth in E: α grows like the third-order estimate, and a ≈ ½ H̄₂ at 0.105.
- First try, Hbar + a + g x²/2 with A → (1 + α) A: it fits the same three numbers, but the curvature it adds is global,
  so loop-side ρ moves by +0.007..+0.02 (H_ref was right to ~5e-4 there). Rejected. The Gaussian on A keeps the added
  curvature at the resonance.
- Predictions (not fitted), island ρ(A) error, H_ref → calibrated:
  - E = 1/12: −0.0018..−0.0050 → −0.0001..−0.0004.
  - E = 0.105: −0.006..−0.017 → −0.0002..−0.0020.
  - Loop side: basically unchanged (≤ 9e-4 at 1/12; at 0.105 ≤ 1e-3 except −0.0035 at A = 0.176, near the separatrix).
  - E = 0.125: the centre is fixed (+0.002 vs −0.053), but the error grows to +0.010 by A = 0.019, and the island
    separatrix area jumps from 0.064 to 0.092. Check before trusting.
- Chains and edges on the calibrated reference: `second_order_layer.py --k7 --cal` (outputs *_k7_cal*).

## E = 0.125 member grid was corrupt (fixed 2026-12-03, `scripts/fix_mirror_rows.py`)

- 21 member tori at E = 0.125 (rows E_T = 0.29368, 0.29971, 0.30574; u = −0.97..−0.68) had jumped lattice basis during
  continuation: J1 ≈ −1 to −8 instead of +0.26. Present in both structural_rows.pkl and structural_rows_k7.pkl. Other
  energies are clean.
- Repaired from mirror symmetry: the torus at −u is the torus at +u with J′ = (J1, J1 − J2), Ω′ = (Ω1 + Ω2, −Ω2),
  OmegaI′ = (−OmegaI1 − OmegaI2, OmegaI2), I′ = −I, h′_{k1,k2} = (−1)^k1 h_{k1,k1−k2}. Checked on every u < 0 node at
  E = 1/12 and 0.105: reproduced to 1e-12 (J) and 1e-13 (h). Originals kept as *.pkl.bak.
- **Every E = 0.125 result before this date used the corrupt grid**: resonant_reference / chaotic_layer /
  second_order_layer at 0.125, the "non-monotone 0.125 island", "tori leave the grid", the island V2 blow-ups
  (V2 up to 5.7e-2) and the first 0.125 calibration (separatrix area 0.092). Those need re-running.
- Also fixed: the 2/3-rule cascade used each chain's dominant harmonic and kept only m = 1-dominated chains. On the
  calibrated reference the (2, N) second-order term overtakes m = 1 for 1/14..1/23 near the separatrix, so the
  cascade never started and the 0.105 loop edge came out at the separatrix (0.2446). chains2 now stores each chain's
  own primary (j = 1) harmonic width (mn_m1, dA1_m1, dA_m1), and the 2/3 rule uses those.
- Rerun on the repaired grid (second order, k₁ ≤ 7, 2/3-rule edge; the order-1 overlap now also uses each chain's
  primary-harmonic width):
  | E, side | uncalibrated | calibrated | HH |
  |---|---|---|---|
  | 1/12 loop | 0.2040 | 0.2020 | 0.2035 |
  | 1/12 island | 0.0425 | 0.0420 | 0.0428 |
  | 0.105 loop | 0.2014 | 0.1977 | 0.2013 |
  | 0.105 island | 0.0432 | 0.0440 | 0.0456 |
  | 0.125 loop | 0.0859 | 0.0954 | 0.1006 |
  | 0.125 island | 0.0514 | 0.0158 | 0.0218 |
  The repaired 0.125 island is real and large: H_ref separatrix area 0.0886 uncalibrated, 0.0924 calibrated, so the
  earlier 0.092 was not an artefact of the calibration. Calibration fixes the 0.125 island (edge set by the 1/4 chain,
  0.006 inside HH's) and improves the 0.125 loop. It costs about 0.002–0.004 on the 1/12 and 0.105 loop edges, where
  the uncalibrated H_ref was already within 0.0005. Same sign as the calibrated loop ρ shift near the separatrix
  (−0.0035 at 0.105): the Gaussian in A still reaches the loop-side separatrix region.
- resonant_reference and chaotic_layer (plain and --k7) re-run at all energies on the repaired grid (2026-12-03).
  Only E = 0.125 changed; 1/12 and 0.105 came out byte-identical. At 0.125:
  - the H_ref frequency self-check (orbit ν, Ω1′ vs dJ/dE) now agrees exactly. Before, it was off by up to 8% on the
    island, which was the corruption;
  - the island no longer "leaves the grid": separatrix area 0.0896 (k₁ ≤ 7: 0.0886), island tori 0.058 → 0.088
    in resonant_reference;
  - first order, the island edge is set by the 1/6 chain at 0.050–0.051 (HH 0.0218), the same as uncalibrated second
    order. Only the calibrated reference gets the 0.125 island right;
  - first-order loop 2/3 edge: 0.0784 (k₁ ≤ 7: 0.0813), HH 0.1006.
- Run these with `.venv/Scripts/python`. The system Python's SciPy returns shape (1,) from
  RectBivariateSpline.ev on scalars, and Grid._omegabar then fails.

## Methodology audit (2026-12-04, `scripts/method_checks.py`, full write-up `docs/sections/method_checks.md`)

Each step was checked against something computed independently.
- **Analytic review.**
  - Member rescaling and the area factor √κ/a: correct.
  - Angle origin on {x = 0, p_y = 0}: a Lagrangian surface, so the angles are canonical.
  - H₂ = −½Σk·∂(|h_k|²/k·Ω): correct; the half-plane sum absorbs the ½.
  - C_K: correct, and the dropped {h_R, w} cross terms vanish for both K = (0,3) and (1,−4).
  - H_ref island and circulating action integrals and frequencies: correct.
  - Dropped h₍₀,₆₎: 3e-4 to 1.4e-3 of h₍₀,₃₎. Im h₍₀,₃₎/|h₍₀,₃₎| ≤ 1.5e-9. No nudged u nodes.
- **grid.** ∂J/∂(E,I)·B = 1 to ≤1e-5 (median 1e-7). The 2nd-order Hessian is symmetric to ≤1.3e-4. The mirror
  relation holds to ≤4e-10 on every node at all three energies.
- **canon.** Poisson brackets of (θ, J) from fresh tori through displaced points are canonical to ≤1e-6, at
  u = ±, on both p_x signs. No sign flip.
- **cross.** The section x = 0, p_x > 0 is crossed at Ω₁ + Ω₂ on u > 0 and at Ω₁ on u < 0. The cycle class
  changes at the resonant torus, as the mirror map requires.
  - Rotation about the cw loop is Ω₂/(Ω₁+Ω₂) to 1e-6.
  - The u < 0 tori are C-arcs on this section. The H_ref formulas (loop on u > 0, island straddling u = 0) are
    right.
- **fourier.** The stored h_k match windowed orbit time averages to 2e-7, phases included, at u = ±0.485.
- **eps.** H_ε = member + εΔ″ at E = 0.105, ε = 1 … 1/8, rotation number vs area against H_ref at 1st and 2nd
  order:
  - 1st-order error ∝ ε²;
  - island 2nd-order error falls faster than ε², so C₍₀,₃₎ and H₂ are complete there;
  - **loop-side 2nd-order error is still ∝ ε² with k₁ ≤ 3 harmonics** (~half the 1st-order error): an ε² term
    is missing. Suspected the k₁ = 4–7 harmonics missing from H₂ (`resonant_reference.py` used structural_rows.pkl).
  - **Confirmed (`eps --k7`):** with k₁ ≤ 7 the loop 2nd-order error is 6.2e-4 / 7.9e-5 / 8.5e-6 / 2.7e-6
    (ε = 1 … 1/8), ∝ ε³. So the second-order average is correct, but only with the fast harmonics. HH itself
    (ε = 1): loop error 4× smaller than with k₁ ≤ 3.
  - Island 2nd order (k₁ ≤ 7): 1.1e-2 / 1.4e-3 / 3.0e-4; the ratio to first order shrinks ∝ ε, so there is no
    missing ε² term. The power is not pinned down with three ε values.
  - Action: `--k7` added to `resonant_reference.py` (outputs `*_k7*`, plus an rms summary
    `results/resonant_reference{,_k7}.txt`). The whole layer pipeline was rerun with `--k7`.
  - The dense-energy scripts of better_reference.md (chirikov_*, second_order_full, chains_second_order,
    chaotic_fraction, structural_toda) still use k₁ ≤ 3. k₁ ≤ 7 tori exist only at E = 1/12, 0.105 and 0.125.

### Basis-jump corruption was in more files (found 2026-12-04, `fix_mirror_rows.py --scan`)

- Scanning every `*rows*.pkl` with the mirror relation found the same u < 0 basis jump (J₁ → −1…−8 at
  u = −0.97…−0.68) in:
  - `dense_rows.pkl` at E = 0.13 / 0.135 / 0.15 (14 / 35 / 4 nodes). These rows feed chirikov_dense,
    second_order_full, chains_second_order and chaotic_fraction at those energies.
  - `sensitivity_rows.pkl`, all four E = 0.125 members (70 nodes).
  - `structural_rows_deformation_fit.pkl` at E = 1/12 (8 nodes).
- Clean: `structural_rows.pkl` (all six energies), `resonance_rows.pkl` (plain Toda), `structural_rows_k7.pkl`.
- **Repair.** Every file was repaired from the mirror. The u ≥ 0 sides were checked smooth first: max relative
  2nd difference of J ≤ 7e-4, the same as the clean files. Every file now passes the mirror check to ≤2e-10.
  Originals are kept as `*.pkl.bak`.
- **Independent check of the repair.** `rows_k7.py` rebuilds tori directly from the stored frequencies. On the
  repaired nodes it reproduces the stored J to 1e-12 and h to 9e-13.
- **Effect on the k₁ ≤ 3 reruns.**
  - `sensitivity_members.txt`: E = 0.125 rows change by ≤1e-4 relative.
  - `structural_toda_deformation_fit.txt`: E = 1/12, two columns change by 0.6% and 1%.
  - No conclusion changes. The corrupt nodes are at u ≤ −0.68, which these first-order quantities barely use.
  - The dense-energy results at 0.13–0.15 are being redone with k₁ ≤ 7 (below).

### Everything on k₁ ≤ 7 (2026-12-04)

- **One switch.** `--k7` is now handled centrally in `resonances.py`. It sets K1_MAX = 7, and `load_rows_file()`
  maps `structural_rows`, `dense_rows` and `resonance_rows` to their `*_k7.pkl` versions with h = h7. Outputs of the
  dense-energy scripts get the suffix `_k7`. The older per-script patch in chaotic_layer.py is now a no-op.
- **`scripts/rows_k7.py`** adds k₁ ≤ 7 harmonics to the stored tori without recomputing them. Each node is
  rebuilt from its stored frequencies, V = 2πB⁻¹, polished by Gauss–Newton, from the stored start point, so the
  basis and angle origin are exactly those of the stored rows. Checks:
  - J vs stored: ≤2e-10;
  - k₁ ≤ 3 h vs stored: ≤8e-10. This also checks the member (a, κ) used for Δ″;
  - vs the independently built `structural_rows_k7.pkl` at 1/12, 0.105 and 0.125: ≤4e-10.

  Outputs:
  - `structural_rows_k7.pkl` now has all six energies. The 3-energy original is `structural_rows_k7_3E.pkl.bak`.
  - `dense_rows_k7.pkl`: ten energies.
  - `resonance_rows_k7.pkl`: plain Toda, a = κ = 1.
- **Layer pipeline rerun with `--k7`.** chaotic_layer, calibrated_reference, and second_order_layer (with and
  without `--cal`). The results are identical to before; they already used k₁ ≤ 7.
- **`resonant_reference.py --k7`** (new; `results/resonant_reference{,_k7}.txt`). Error of ρ against regular HH
  tori, rms (median), over 10–80% of the separatrix area, chain-locked orbits excluded:

  | E | loop, k₁ ≤ 3 | loop, k₁ ≤ 7 | island, k₁ ≤ 3 | island, k₁ ≤ 7 |
  |---|---|---|---|---|
  | 1/12 | 0.0016 (−0.0016) | 0.0003 (−0.0003) | 0.0028 | 0.0035 |
  | 0.105 | 0.0028 (−0.0027) | 0.0007 (−0.0006) | 0.0103 | 0.0114 |
  | 0.125 | 0.0158 (−0.0052) | 0.0129 (−0.0001) | 0.0359 | 0.0373 |

  - **Loop side:** 4–5× better, with the bias gone. This is exactly what the ε-scaling test predicted.
  - **Island side:** ~10% worse. The island error is beyond second order (calibrated_reference absorbs it), so
    the k₁ ≤ 3 island numbers were partly a cancellation of errors.
- **Dense-energy scripts rerun with `--k7`.** These are chirikov_overlap, structural_toda, second_order_resonant,
  asymmetric_resonance, second_order_two_harmonic, chirikov_dense, second_order_full, chains_second_order and
  chaotic_fraction. Outputs are `*_k7.txt`; the k₁ ≤ 3 originals are kept. Full table in
  `docs/sections/better_reference.md` §9.
  - **First order** is unchanged: onset s values, chaotic_fraction, loop ρ at 1st order.
  - **Second-order loop ρ error vs HH:** −1.3/−2.2/−4.1/−11.4% → −0.3/−0.9/−2.5/−9.8% (1/12, 0.105, 0.125, 0.145).
  - **Stable triple R_s (2nd):** −7.0/−14.2/−21.5% → −8.0/−15.1/−23.0%, slightly worse (beyond-2nd-order error;
    k₁ ≤ 3 was partly cancelling).
  - **R_u (2nd):** +0.1/+1.2/+6.9% → −0.4/+1.1/+4.4%.
  - **1/5 width ratio:** 0.64–1.15 → 0.68–1.19.
  - **C₀₃/h₀₃:** 8% → 6%.
  - **s_main (2nd):** unchanged to 1%.
  - **Plain Toda 2nd order at 0.145** (asymmetric_resonance): with k₁ ≤ 7 the stable fixed point lies just
    beyond the E_T grid top (0.1639). Left as nan.

## Figures reorganised and reviewed (2026-12-04)

- **Layout.** `figures/<folder>/`, nine folders in the order of the reasoning plus `archive_k1le3/` for the
  superseded k₁ ≤ 3 versions of `--k7` figures. One table in `todahh/plotstyle.py` (`FOLDERS`, `figpath`) sets
  every figure's location. All scripts save through `ps.figpath`.
- **Guides.** Conventions are in `docs/figures/STYLE.md`. Each figure must say:
  - numerical vs which order of perturbation theory, resonant PT, H_ref, or calibrated H_ref;
  - HH energy E vs Toda energy E_T vs member units;
  - areas in HH units.

  Overview: `docs/figures/README.md`. One guide per folder: `docs/figures/<folder>.md`, with redraw command,
  what is computed, panel-by-panel reading, key numbers and caveats.
- **Review.** Every figure was reviewed and redrawn from cached data. No numbers changed; every rewritten results
  file was diffed.
  - Crowded figures were split into `<name>__<part>.png`: resonances_kOmega, compare_integrals_maps (per energy),
    toda_to_hh_maps/scaling/order, harmonic_channels_maps, second_order, stickiness, orbit_gallery, chaotic_layer,
    second_order_layer(_cal).
  - On-plot text boxes were moved into the guides.
- **Fixed along the way:**
  - `compare_integrals_maps` silently dropped the structural-member J₁′.
  - `reference_comparison` plotted the k₁ ≤ 3 second-order numbers; it now has `--k7`.
  - Second-order chains that reach the separatrix ("series not valid") are now drawn faded.
  - A chain-locked HH orbit at area 0.49 no longer stretches the resonant_reference axis.
  - The twist-corrected Toda H_T + h₀ + H₂ is renamed H_tw (twist.md, second_order.py), so "H_ref" means only
    the resonant reference.
  - Stale figure statements in phase1, toda_phase3, head_to_head and GUIDE were fixed. All 352 figure references
    in the docs point to existing files.
- **Still k₁ ≤ 3:**
  - `second_order.py`: plain-Toda twist reference, an earlier stage;
  - the plain-Toda "+ 2nd-order average" curve in `reference_comparison`;
  - folder 03, which is first order only.

  All are noted in their guides.

## Collaborator repo compared (2026-12-04, `docs/sections/collaborator_comparison.md`)

- `external/FrontierFellowship_Projects` (gitignored, read only): the same programme with plain Toda, polar
  action cycles (loop tori only, |u| ≳ 0.5), and first/second-order PT including perturbed-torus shapes.
- **Cross-check passes.** Ω at (E, I) = (0.1, 0.95) agrees to all 9 printed digits, and J likewise after the basis
  map J_R = J₁ − J₂, J_φ = 2J₂ − J₁. h₀ agrees to 4e-6 and H₂ to 1e-5 at E_T = 0.133658, I = 1.671794.
- **Their limits:** no access to u = 0 (the triple island); a misplaced first-order (5,9) = 1/5 chain at
  E = 0.125, since first-order plain-Toda frequencies are unconverged; first-order chain widths.
- **Worth adopting:** a torus-shape test of second-order PT (invariance residual, section-curve distance);
  analytic I_max(E) and loop-orbit checks of the u = ±1 ends; N vs N/2 classification of resolved modes.

## Collaborator follow-ups (2026-12-04)

- **Torus-shape test** (`torus_shape.py`). The H_ref section curve is compared with a numerical H_ε orbit
  launched on it (E = 0.105).
  - **Loop side.** The shape error with the first-order generator is ∝ ε² (0.40 → 0.095%, 0.27 → 0.059%); without
    the generator it is ∝ ε. HH (ε = 1): 3.4%.
  - **Island.** The generator does not help. The HH torus through the same point encloses 11% more area at ε = 1;
    the absolute mismatch is ∝ ε², so it is the 2nd-order part of the coordinate map, which matters against an
    island √ε wide. The calibrated H_ref gives the same result.
  - **Next step if island shapes matter:** a second-order generator (the collaborator's W_J g₂ + ½W_JJ g₁g₁).
  - **Bugs fixed on the way:** θ₂ was sampled over 2π/3 instead of 2π; chain-locked HH launches are now rejected.
- **Exact checks** (`collab_checks.py`).
  - I_max(E) matches the closed form to ≤9e-16; loop centres match the closed-form loop orbit to 1e-9.
  - Tori extrapolated to u = 1 match the loop orbit: Ω to 5e-6, ρ to 4e-5.
  - 64² FFT = 128² to 2e-13.
  - DOP853 = Yoshida-6 to 3e-10 (after fixing my own comparison: the t = 0 launch event offset the crossing lists
    by one).
- **Gallery** (`sos_gallery.py`): `figures/01_hh_phase_space/sos_gallery__{low,high}.png`.

## Toy-potential class and torus-mapping plan (2026-12-08)

- **New `todahh/toda_aa.py`, class `TodaAA`.** It provides the Toda (or member κΦ_T(a x)) toy potential's
  angle–action maps: xp(θ, J), aa(z), H(J), Ω(J), ∂Ω/∂J and ∂(x, p)/∂J.
  - It uses one continuous basis over u ∈ (−1, 1). u < 0 is reached through the exact mirror symmetry, and the
    π shift of the θ₁ origin there is verified.
  - `tests/test_toda_aa.py` (12 tests) shows it reproduces the stored tori on both sides of u = 0 and round-trips
    to 1e-8, with Ω = ∂H/∂J, a canonical map, and correct member scaling.
- **Plan** `docs/sections/torus_mapping_plan.md`: replace classical perturbation theory's Toda-torus h_K by h_K on
  mapped tori threading two neighbouring chains (loop 1/5 and 1/8), then the pendulum widths and Chirikov
  overlap vs E. A numerical check closes each step.
  - Awaiting a decision on the toy (member proposed) and the chains and energy before starting.
- **Step 1 done** (`scripts/torus_mapping.py`, plan §4).
  - Fitted torus maps (230 modes, n₁ ≤ 14; n₁ ≤ 6 was not converged) make H flat on the 1/5 and 1/8 resonant tori
    to 5.8e-5 and 4.6e-5 of E, against 1.5e-3 and 3.3e-3 at first order. The residual is the resonant harmonic K
    alone.
  - The image tori pass through HH's island centres and X points within ~5–8% of the island half-width, 4–10×
    closer than the first-order map.
  - The resonant tori are at section areas 0.0674 and 0.1675 vs HH's own 0.0672 and 0.1673 (± 0.0001,
    `hh_chain_location.py`; the 0.0665 / 0.1666 quoted earlier were H_ref's predictions, not HH measurements).
  - The 1/5 centre/X-point split around J′_res is physical (action-dependent |h_K|).
  - Waiting for the go-ahead on step 2.
- **Step 2 done** (`torus_mapping.py step2`, plan §5).
  - h_K of H in the new angles on the mapped resonant tori: 8.714e-6 (1/5) and 6.374e-6 (1/8), member units.
  - HH's own barrier, ΔS/(4T_q κ), gives 8.694e-6 and 6.366e-6: agreement to 0.24% and 0.12%.
  - The perturbative values are off: PT about H_ref by 6–24%; classical about Toda tori by 8% to 1600×. The toy
    angles instead of the new angles are 6% and 22% low.
  - Converged in grid and mode set; one dominant harmonic.
  - Waiting for the go-ahead on step 3.
- **Step 3 done at E = 0.105** (`torus_mapping.py step3`, plan §6).
  - Twist dρ/dA from the mapped tori matches HH's tori to 0.5–0.8%.
  - Island full widths 0.0332 and 0.0297 vs HH barrier widths 0.0332 and 0.0298.
  - Centre/X-point splits +0.0027 / −0.0019 predicted vs +0.0028 / −0.0015 measured.
  - Chirikov s(1/5, 1/8) = 0.31 (no overlap, as in HH).
  - Proposed next: an energy scan (~2 h) for the s = 2/3 and 1 crossings vs HH's breakup of the last separating
    torus.
- **Point transformation in front of the toy** (`scripts/point_transform.py`, plan §7).
  - r = R(1 + αR² + βR⁴ + λR sin3Φ), φ = Φ + γR² cos3Φ, momenta by the transpose-inverse Jacobian, so canonical.
  - Fitted jointly with S. It reaches the residual floor at n₁ ≤ 6–8 (100–132 modes) instead of n₁ ≤ 14 (230).
    The fitted transformation is a radial stretch, α ≈ 0.08–0.09.
  - At E = 0.105 the h_K ratios and widths are unchanged (1/5: 1.0026 vs 1.0024; 1/8: 1.0007 vs 1.0012).
- **Energy scan done** (`scripts/torus_mapping_scan.py`, plan §8, figure `10_torus_mapping/torus_mapping__scan.png`).
  - E = 0.105–0.125; point transformation + n₁ ≤ 8 at E ≥ 0.115.
  - Mapped h_K matches HH's barrier to ≤ 0.4% (1/5) and ≤ 1.8% (1/8) at every energy.
  - Chirikov s(1/5, 1/8) = 0.31, 0.42, 0.55, 0.69, 0.86. s = 2/3 at E ≈ 0.119; s = 1 at E ≈ 0.129 (extrapolated).
  - HH's last torus between the chains breaks at E ≈ 0.119 ± 0.0015 (`--breakup`, 400 launches per energy).
  - So the empirical 2/3 threshold matches; s = 1 overshoots, as expected with only two chains.
  - HH's 1/8 pair at E ≥ 0.115 needed energy continuation (`scripts/hh_chain_continuation.py`). The scan's
    torus-seeded search missed the high-trace unstable orbit, and at 0.125 the centre has period-doubled
    (trace −3.12).
  - Open: in-between chains (2/11, 1/6, 2/13, 1/7) for a threshold-free test; wider toy grid for 1/8 above 0.12.

## Update for Binney (2026-12-16, `r_updates/`)

- `r_updates/UPDATE.md` (report), `DERIVATIONS.md` (proofs), `code/worked_example.py`, `figures/` (copies).
- New checks made for it:
  - `pendulum_stability_check.py`: pendulum from mapped tori vs the traces of HH's 1/5 and 1/8 orbits.
  - `hh_chain_location.py`: HH's own chain areas.
  - `torus_mapping_sos.py`: mapped tori on HH's section.
  - A 120-degree rotation shifts both Toda angles by 2 pi/3, which proves the rule k1 + k2 = 0 (mod 3).
- Corrected: the 1/8 stable orbit does have points on p_y = 0; true toy-grid extrapolation counted (plan section 8).
- `torus_mapping*.py` and `point_transform.py` commented; steps 2-3 and the E = 0.105 scan reproduce the stored results.

## Toda toy against harmonic-oscillator toy, and new figures (2026-12-17)

- `toy_comparison.py`: the same torus mapping at E = 0.105 with the isotropic oscillator as toy.
  - 1/5: the fits never converge (1.8–3.6e-2 of E); the map needs J+ < 0. This persists with the point transformation and |n2| <= 40.
  - 1/8: the best fit is 1.8e-4 (floor 4.3e-5), giving h_K = 0.25 x HH and W = 0.0158 (HH 0.0298).
  - Toda: floor at about 230 vectors; h_K 1.003 / 1.001 x HH.
- New figures:
  - `chain_orbits__{loop,more}`: orbits of the 1/5, 1/8, 2/13 and 1/6 chains.
  - `separatrix_three_ways`: HH, Toda and H_ref at E = 0.105.
  - `torus_mapping__breakup_{sections,rho}`: the tori between the 1/5 and 1/8 chains vanish between 0.1175 and 0.120. HH's
    tori end at the (2/pi)W edges of the predicted islands.
  - `torus_mapping__widths`: island widths by method.
- Correction: the old ray-and-plateau HH width of the 1/5 chain (`chain_width_hh.py`, 0.037 in rho at 0.105) is about 1.4x the
  width from HH's action difference (0.026). The fitted Toda second-order width is then 0.96 x HH, not 0.68.
- Overlap and chaos (2026-12-17):
  - `overlap_vs_chaos.py`: the chaotic fraction between the 1/5 and 1/8 chains is 0 below s ~ 0.45, 0.35 at s = 0.62 and
    0.56–0.73 at s = 0.66–0.69.
  - `chaotic_orbit_overlap.py`: one orbit at E = 0.125 sticks near 1/5 (~800 time units), 1/8, 2/13 and 1/6, and spends ~47% of
    its time in the outer sea; divergence rate ~0.02. At 0.120 no orbit (12 tried) crossed between the chains within t = 40000.


## Resonance-overlap explainer (2026-12-17)

- `docs/resonance_overlap/README.md`: step-by-step argument that HH's chaos is where resonances overlap, with 12 figures
  copied into `docs/resonance_overlap/figures/` (`scripts/collect_overlap_story.py` refreshes them). The steps:
  1. a single resonance;
  2. s along the chain sequence;
  3. the staircase;
  4. pixel maps;
  5. the 1/5–1/8 breakup with E;
  6. an orbit bouncing between resonances.
- New figure folder `figures/11_resonance_overlap/` (`scripts/overlap_story.py`): `overlap_story__one_resonance` and
  `overlap_story__s_along_chains`.
- Key result: s between neighbouring primary chains rises without bound towards H_ref's separatrix. The 2/3-rule edge vs
  HH's last torus, in enclosed area:

  | E | loop side: rule / HH | island side: rule / HH |
  |---|---|---|
  | 0.0833 | 0.2040 / 0.2035 | 0.0425 / 0.0428 |
  | 0.105 | 0.2014 / 0.2013 | 0.0432 / 0.0456 |
  | 0.125 | 0.0859 / 0.1006 | 0.0514 / 0.0218 |

  The last entry misses because H_ref is uncalibrated.
- Pixel maps (`overlap_chaos_map.py`, with `extend_rows.py` for E_T above the grid): 94% (E = 0.105) and 79% (0.125) of HH's
  chaotic pixels lie in the predicted overlap zone.
- Animation: `docs/resonance_overlap/animation/` (`index.html`, `data.json` from `scripts/overlap_animation_data.py`), also a
  private claude.ai artifact "Resonance overlap orbits". It has 4 orbits at E = 0.105 (torus, trapped 1/5, 1/5 X-point layer,
  trapped 1/8) and 2 at 0.125 (1/5 X-point start that escapes, the bouncing orbit).
