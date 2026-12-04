# Figures 03 — first-order perturbation theory about Toda

These figures test the simplest Toda-based theory: HH = Toda + Δ, with Δ = Φ_HH − Φ_T treated to **first order**.
The averaged Hamiltonian is H̄ = H_T(J) + h₀(J). Each resonance K·Ω̄ = 0 is modelled as a pendulum.
Everything here uses **plain Toda** (a = κ = 1), so all quantities are already in HH units.

Physics and method: [docs/sections/toda_phase3.md](../sections/toda_phase3.md):
- §1.8: the averaged Hamiltonian;
- §1.9: the pendulum model and island width;
- §1.10: the loop rotation number;
- §1.11: how the HH island is measured.

Conventions used in every figure here:
- **Section.** x = 0, p_x > 0, plotted in (y, p_y).
- **E** is the HH energy. An HH orbit of energy E sits, to first order, on the Toda torus with H̄ = E_T + h₀ = E.
- **u = I/I_max** labels the Toda tori across one energy surface:
  - u = −1: counter-clockwise loop orbit;
  - u = 0: the resonant torus I = 0;
  - u = +1: clockwise loop orbit.
- **Resonance labels K = (k₁, k₂)** are in Toda's (fast, slow) angle basis:
  - (0,3) is the triple-orbit resonance on the torus I = 0;
  - (1, k₂) resonances are island chains about the loop orbit, with rotation number ρ = 1/(1 − k₂).

Redraw everything in this folder, in this order (seconds each; no recomputation):

```
.venv/Scripts/python scripts/resonances.py --plot
.venv/Scripts/python scripts/islands_compare.py --plot
.venv/Scripts/python scripts/islands_phase.py --plot
.venv/Scripts/python scripts/phase3_summary.py
```

---

## resonances_kOmega__zeros.png

**File / made by.**
- File: `figures/03_first_order_toda/resonances_kOmega__zeros.png`.
- Made by `scripts/resonances.py` (`plot`): `.venv/Scripts/python scripts/resonances.py --plot`.
- Without `--plot` it also rewrites `results/resonances_E*.npz` with the same numbers.
- It reads the cached tori `results/resonance_rows.pkl`; never pass `--recompute`, which rebuilds 1476 tori.
- It writes `resonances_kOmega__pendulum.png` at the same time.

**What is computed.**
- **Tori.** Exact Toda tori are built on a grid (E_T, u) and splined.
- **The curve.** For each HH energy E ∈ {0.03, 0.05, 1/12, 0.105, 0.125, 0.145}, the script follows the curve
  H̄ = E_T + h₀ = E across the torus family.
- **Along that curve** it evaluates k·Ω for several k, two ways:
  - **0th order (Toda):** the bare Toda frequencies Ω;
  - **1st-order PT:** Ω̄ = Ω + ∂h₀/∂J.
- A zero of k·Ω̄ is a candidate resonance. It is kept only if the Fourier amplitude |h_K| of Δ there exceeds 1e-9.
  The 3-fold symmetry makes most h_k vanish.

**How to read it.**
- **Panels (a)–(f).** One per HH energy.
  - x axis: u.
  - y axis: k·Ω. Where it is 0, the torus is resonant with K = k.
- **Line style.**
  - Solid: 1st-order PT (k·Ω̄).
  - Dashed: 0th order (k·Ω).
- **Line colour.** Black is k = (0,1), i.e. the slow frequency Ω̄₂ itself. The colour bar gives k for the
  (1, k₂) curves.
- **Markers** are resonances that survive the |h_K| > 1e-9 cut:
  - blue circle: (0,3);
  - small green square: (0,6), the second harmonic on the same torus;
  - red up-triangles: (1,−4) and its mirror (1,5) (the ρ = 1/5 loop chain);
  - orange down-triangles: (1,−7) and its mirror (1,8) (ρ = 1/8), at E = 0.145 only.
- Mirror pairs sit at ±u.

**What it shows.**
- **(0,3) dominates.** Every k₂·Ω̄₂ crosses zero at u = 0, so (0,3) sits on the resonant torus at every
  energy. It is the only resonance at E ≤ 0.05.
- **(1,−4) exists only at first order.** It appears from E = 0.105, at u = ±0.95 → ±0.74 by E = 0.145.
  - Compare solid and dashed: the h₀ shift steepens Ω̄₂ and pulls zeros inward.
  - The dashed (1,−4) curve never reaches zero.
- **The h₀ shift of Ω₂** (median along the surface) grows from 0.015 to 0.060 between E = 0.03 and 0.145.

**Caveats.**
- The zero search runs over k₁ ≤ 3 and |k₂| ≤ 30 only (plain `resonance_rows.pkl`, not the k₁ ≤ 7 rows). That is
  enough for the plotted k, which all have k₁ ≤ 1.
- The |h_K| > 1e-9 cut hides genuinely allowed but tiny harmonics. Example: (1,−7) at E = 0.105 and 0.125
  ([head_to_head.md](../sections/head_to_head.md) §4).
- Tori exist only for |u| ≤ 0.97. The loop orbits themselves are not on the grid.

---

## resonances_kOmega__pendulum.png

**File / made by.**
- File: `figures/03_first_order_toda/resonances_kOmega__pendulum.png`.
- Made by the same command as above.

**What is computed.**
- **The model.** First-order PT pendulum for each resonance in the previous figure:
  H = ½ G p² + 2|h_K| cos(K·θ + arg h_K).
- **Its ingredients**, each vs HH energy E, in HH units:
  - |h_K|, the Fourier amplitude of Δ on the resonant torus;
  - the twist G = K·(∂Ω̄/∂J)·K;
  - the island half-width Δp = 2√(2|h_K|/|G|) in the resonant action.

**How to read it.**
- **(a)** |h_K| (log scale).
- **(b)** G.
- **(c)** Δp (log scale).
- Markers and colours are the same as in `__zeros`. Mirror pairs have identical values, so they are shown once.

**What it shows.**

| HH energy E | (0,3): \|h_K\| | G | Δp |
|---|---|---|---|
| 0.03 | 4.7e-6 | 40.4 | 9.6e-4 |
| 0.145 | 3.5e-4 | 32.8 | 9.2e-3 |

- (0,3) dominates by 2–4 orders of magnitude at every E.
- (0,6) reshapes the same island and is not a separate island.
- The loop chain (1,−4) grows steeply: |h_K| goes from 7.5e-9 to 9.6e-7 between E = 0.105 and 0.145.
- (1,−7) at E = 0.145 has |h_K| = 1.5e-9.

Full table: [toda_phase3.md](../sections/toda_phase3.md) §2.3.

**Caveats.**
- About 45% of G comes from the h₀ correction (bare Toda gives 22, first order 40 at E = 0.03). So G is not
  converged at first order. Widths ∝ √(|h|/G) come out right; libration frequencies ∝ √(G|h|) do not
  (see `stability_compare.png` in folder 04).

---

## islands_compare.png

**File / made by.**
- File: `figures/03_first_order_toda/islands_compare.png`.
- Made by `scripts/islands_compare.py`: `.venv/Scripts/python scripts/islands_compare.py --plot`.
- It redraws from `results/islands_compare.txt` and `results/islands_compare_manifolds.npz`.
- Without `--plot` it re-integrates the manifolds (about 2 min).

**What is computed.**
- **HH (numerical).**
  - The unstable triple orbit (the X point) is found by Newton on the section map.
  - Its unstable manifold is traced from 600 seeds per branch.
  - The stable manifold is the mirror image p_y → −p_y (HH is reversible).
  - The island edges are the manifold crossings of the line y = 0 nearest the centre.
- **1st-order PT, maximum width.**
  - The (0,3) pendulum half-width Δp is converted to Hénon's integral by ΔI = |K·Ω^I| Δp.
  - The edges are the HH points on y = 0 at energy E where I = I_r ± ΔI.
  - This ignores the resonance phase, i.e. it assumes y = 0 cuts the island where it is widest.
- **0th order (Toda) X point.** The point of the resonant torus I = 0 on the line p_y = 0.

**How to read it.** One panel per HH energy, each a section in (y, p_y).
- Dark dots: the HH unstable manifold. Light blue: the stable manifold.
- Grey curve: edge of the energy surface.
- Blue filled circle: the HH X point. Red plus: its 0th-order Toda prediction.
- Green star: island centre, the stable triple orbit at p_y = √(2E)/2.
- Blue open circles: HH island edges on y = 0. Red crosses: 1st-order PT edges (maximum width).
- Panel titles give both widths.
- The width vs E summary is panel (a) of `phase3_summary.png`.

**What it shows.**
- **HH widths:** 0.081, 0.109, 0.152, 0.172, 0.160, 0.102 (E = 0.03 … 0.145).
- **Maximum-width prediction:** 0.097 … 0.262. That is a steady ~18% overestimate up to E = 0.105. After that,
  HH's island shrinks while the prediction keeps growing.
- **X point:** HH −0.041 … −0.217, Toda −0.038 … −0.159. The error grows from 7% to 27%.
- **Chaos:** from E = 0.105 the manifolds wind through a visible chaotic tangle.

**Caveats.**
- At E ≥ 0.125 the edges are the nearest crossings in a tangle, not a clean separatrix.
- Above E ≈ 0.135 the stable triple orbit is unstable, so the HH "island" at 0.145 is a remnant.
- The Toda X point is zeroth order, not a first-order prediction.
- Width is measured along one line (y = 0) only.

---

## islands_phase.png

**File / made by.**
- File: `figures/03_first_order_toda/islands_phase.png`.
- Made by `scripts/islands_phase.py`: `.venv/Scripts/python scripts/islands_phase.py --plot`.
- It redraws from the cached per-point tori `results/islands_phase_line.npz` and rewrites
  `results/islands_phase.txt` with identical numbers.
- Do not run it without `--plot` (or with `--serial`): that rebuilds 420 tori, about 25 min on one core.

**What is computed.**
- **The torus through each point.** For 70 HH points (x = 0, y = 0, p_y) at energy E, the Toda torus *through
  the point itself* is built. Its angles are zero there, so the resonant term of Δ at the point is 2 Re h_K.
- **The pendulum energy** (1st-order PT, including the resonance phase) is then
  H_pend = ½ G p² + 2 Re h_K, with p = (I − I_r)/|K·Ω^I|.
- **The island** is where H_pend < 2|h_K| (inside the separatrix).
- **HH island:** from `islands_compare`.

**How to read it.** One panel per HH energy.
- x axis: p_y along the line y = 0. y axis: H_pend / 2|h_K|.
- Black curve: the pendulum energy.
- Red dashed line at 1: the separatrix level. The red fill below it is the predicted island interior.
- Blue band: the HH island on y = 0.
- Orange crosses: edges of the maximum-width prediction (as in `islands_compare.png`).
- Green dotted line: the island centre p_c = √(2E)/2.
- The curve's minimum sits at p_c and is close to −1. That is the phase check: the stable point lies on the line
  orbit.

**What it shows.**
- **Width with the phase vs HH:**

  | HH energy E | 0.03 | 0.05 | 1/12 | 0.105 | 0.125 | 0.145 |
  |---|---|---|---|---|---|---|
  | 1st-order PT with phase | 0.079 | 0.102 | 0.142 | 0.159 | 0.173 | 0.193 |
  | HH | 0.081 | 0.109 | 0.152 | 0.173 | 0.160 | 0.102 |

  That is −3% to −8% up to E = 0.105 and +8% at 0.125. It fails at 0.145.
- **The phase.** Re h_K/|h_K| at the centre is −0.9996 to −0.9998 at every E. The phase of h_(0,3) puts the
  stable points exactly on the line orbits.
- Using the phase removes the ~18% bias of the maximum-width estimate.

**Caveats.**
- "With phase" edges are the first and last of 70 grid points inside. That is a ±1-step error (0.003–0.006 in
  p_y), the same size as the quoted 3–8% agreement.
- Each torus through a point has Toda energy H_T(z) ≠ E. This is consistent to first order, but it is an
  approximation.
- The jump of the black curve at the far right is where the line approaches the energy boundary.
- At E = 0.145 the HH island has broken up (stable triple orbit unstable above E ≈ 0.135). The pendulum cannot
  follow.

---

## phase3_summary.png

**File / made by.**
- File: `figures/03_first_order_toda/phase3_summary.png`.
- Made by `scripts/phase3_summary.py`: `.venv/Scripts/python scripts/phase3_summary.py`.
- Seconds. It also rewrites `results/loop_rotation.txt`.
- It reads `islands_phase.txt`, `islands_compare.txt`, `resonances_E*.npz` and `periodic_families_hh.txt`.

**What is computed.** Three first-order tests against HH, vs HH energy E:
- **(a) Width of the (0,3) triple-orbit island on y = 0.**
  - HH (numerical, separatrix).
  - 1st-order PT pendulum, maximum width.
  - 1st-order PT pendulum with the resonance phase.
- **(b) Rotation number ρ about the loop orbit.**
  - HH: from the loop orbit's Greene residue, R = sin²(πρ).
  - Toda: ρ = Ω₂/(Ω₁ + Ω₂), extrapolated to the loop orbit (u → 1) by a quadratic fit to u > 0.9. This uses bare
    Ω (0th order) or Ω̄ = Ω + ∂h₀/∂J (1st order).
- **(c) y of the X point on p_y = 0.**
  - HH unstable triple orbit (Newton).
  - 0th order: the point of the resonant torus I = 0.

**How to read it.**
- Black solid: HH (numerical). Dotted: 0th order. Dashed: 1st-order PT.
- The grey dotted vertical line in (a), at E ≈ 0.135, marks where HH's stable triple orbit turns unstable.

**What it shows.**
- **(a) Width.** With the phase, first order gets the width to 3–8% up to E = 0.125. Without the phase it
  overestimates by ~18%.
- **(b) Rotation number.**

  | HH energy E | HH | 0th order | 1st-order PT |
  |---|---|---|---|
  | 0.03 | 0.069 | 0.036 | 0.067 |
  | 0.125 | 0.325 | 0.115 | 0.244 |
  | 0.145 | 0.432 | 0.127 | 0.276 |

  - 0th order is off by a factor 2–3.
  - The h₀ shift captures most of the gap.
  - The remaining error (−4% at 0.03, −25% at 0.125) grows like a second-order term.
- **(c) X point.** The 0th-order X point drifts from 7% to 27% off.

**Caveats.**
- The X point is zeroth order only.
- The loop ρ for Toda is an extrapolation from |u| ≤ 0.97.
- Above E ≈ 0.135 the HH island width is not a clean island.
- The second-order and structural-member improvements are in folder 06
  ([better_reference.md](../sections/better_reference.md)).
