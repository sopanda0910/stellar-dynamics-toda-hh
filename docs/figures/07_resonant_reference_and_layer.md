# Figures 07 — The resonant reference H_ref and the chaotic layer

Folder: `figures/07_resonant_reference_and_layer/`. Physics and method: README §2 steps 7–11, PLAN.md sections
"Resonant integrable reference" to "Calibrated H_ref" and the E = 0.125 repair, and
[method_checks](../sections/method_checks.md) (§4 which frequency the section counts, §6 the ε test that made
k₁ ≤ 7 necessary). The structural member it is built on: [better_reference](../sections/better_reference.md).
Conventions: [STYLE.md](STYLE.md).

**H_ref.** Every reference built on Toda's foliation has no separatrix: the triple-orbit island is a resonance
*of* it. H_ref puts the island in:

  H_ref = H̄(J) + 2A(J) cos 3θ₂,  H̄ = H_member + h₀ + H₂,  A = |h₀₃ + C₀₃|(J),

in the structural member's action–angle variables. θ₁ is absent, so H_ref is exactly integrable; its tori are
librating inside the triple separatrix and circulating outside it (the loop side). Its own action–angle
variables come from 1-D quadrature at fixed J₁. In the legends it is "H_ref (resonant, 2nd order)".

**Perturbation theory about H_ref.** The rest of H (all harmonics with k₁ ≠ 0) is Fourier-projected onto
H_ref's tori. Each resonance p/q of the section rotation number is a chain of islands whose width follows from
a pendulum; near the separatrix ρ → 0 and the chains crowd and overlap. The **layer edge** (last regular torus)
is where they stop overlapping, counted inward from the separatrix: Chirikov's s = 1 on all chains, or the 2/3
rule on the primary (m = 1) chains, the edge being the inner separatrix of the innermost connected chain. This
is "1st order about H_ref" (`chaotic_layer.py`); one Lie step further gives the second-order chain amplitudes
V₁ + V₂ ("2nd order about H_ref", `second_order_layer.py`).

**Calibrated H_ref** (`calibrated_reference.py`, `--cal`). H̄ → H̄ + a and A → (1 + α) A e^{−b x²}, with the three
numbers (a, α, b) fitted per energy to three HH inputs: the actions of the stable and unstable triple orbits and
the stable triple's residue. Those three numbers are fitted, not predicted; everything else (the island's
rotation profile, the chains, the edges) is then a prediction.

**Units.** H_ref and the chains are computed in member units at E″ = E/κ; every area plotted is converted to
**HH units** (× √κ/a). Energies are **HH energies E** = 1/12, 0.105, 0.125. Rotation numbers are unit-free.

**HH (numerical).** At each energy 680–1230 regular HH orbits (`results/hh_rho_area_E*.npz`: 70 orbits on each
of 12 rays from the loop orbit and 12 from a stable triple orbit, integrated to t = 4000, regular ones kept;
1232 / 1102 / 678 at E = 1/12 / 0.105 / 0.125). For each, the enclosed area of its section curve (polygon area about the centre; = 2π × action) and
its rotation number ρ (Birkhoff average) about the loop orbit or about the stable triple orbit, whichever it
encircles. Orbits locked on a p/q chain show as horizontal plateaus at ρ = p/q.

All results use the member harmonics k₁ ≤ 7 (`--k7`); the k₁ ≤ 3 versions are in `figures/archive_k1le3/`. The
**surface of section is x = 0, p_x > 0**, plotted in (y, p_y). On the loop side ρ is about the loop orbit; inside
the island it is about the stable triple orbit at the island centre. Commands are run from the repository root
with the venv interpreter. **Do not** run the full (non-`--plot`) versions casually: they take tens of minutes
and their results are final.

| Figure | Question |
|---|---|
| `resonant_reference.png` | Does the integrable H_ref reproduce HH's tori, as ρ vs enclosed area, on both sides of the triple separatrix? |
| `chaotic_layer__loop.png` | Where does the chaotic layer begin on the loop side, from 1st order about H_ref? |
| `chaotic_layer__island.png` | Same, inside the triple-orbit island. |
| `second_order_layer__loop.png` | What does 2nd order about H_ref change in the chains and the layer edge, loop side? |
| `second_order_layer__island.png` | Same, inside the triple-orbit island. |
| `second_order_layer_cal__loop.png` | Same as `second_order_layer__loop`, about the calibrated H_ref. |
| `second_order_layer_cal__island.png` | Same, inside the island, calibrated H_ref. |

---

## resonant_reference.png

**File:** `figures/07_resonant_reference_and_layer/resonant_reference.png`.
**Made by:** `scripts/resonant_reference.py`: `.venv/Scripts/python scripts/resonant_reference.py --k7 --plot`
(seconds; also rewrites the rms summary `results/resonant_reference_k7.txt` from the saved npz). The full run
(without `--plot`) builds H_ref's tori and is slow.

**What is computed.** At HH energies E = 1/12, 0.105, 0.125:
- **H_ref (resonant, 2nd order):** ρ against enclosed section area along H_ref's own torus family, circulating
  (loop side: area 2π(J₁ − J_c), ρ = ν/(Ω₁′ + ν)) and librating (island: area 2πJ_l, ρ = ν/Ω₁′).
- **H̄ = member + h₀ + H₂ (2nd-order PT, no island):** the averaged Toda-foliation theory without the
  resonant term, on the loop side, for comparison.
- **HH (numerical):** the regular orbits described above, and the stable triple orbit's own ρ from its residue,
  ρ = arccos(1 − 2R)/2π, at area 0.

**How to read it.** Top row: loop side; bottom row: inside the triple-orbit island; columns: E. x-axis:
enclosed section area (HH units); y-axis: rotation number ρ about the loop orbit (top) or the stable triple
orbit (bottom). Grey dots: HH orbits. Dark green: H_ref. Orange dashed: H̄ without the island. Star: HH stable
triple orbit. Thin horizontal grey lines mark ρ = 1/q (loop side q = 5–8, island q = 3–7). The legend is in the
first panel of each row.

**What it shows** (`results/resonant_reference_k7.txt`; ρ error rms over 10–80% of the separatrix area,
chain-locked orbits excluded):
- **Loop side:** rms 0.0003 / 0.0007 / 0.0129 at E = 1/12 / 0.105 / 0.125 (median −0.0003 / −0.0006 / −0.0001).
  H_ref bends down to ρ → 0 at its separatrix where HH's last tori do; H̄ alone runs on linearly to a much
  larger area (no separatrix).
- **Island:** rms 0.0035 / 0.0114 / 0.0373, a systematic offset: H_ref's island ρ is low, by 5 / 10 / 17% at
  the centre (0.128 vs 0.135, 0.197 vs 0.219, 0.282 vs 0.341). This is the stable-triple residue error seen in
  folder 06, beyond second order.
- From E = 0.105 HH's regular tori stop well inside H_ref's separatrix: the gap is the chaotic layer, the
  subject of the following figures.

**Caveats.** H_ref's sampled family stops slightly short of its separatrix (largest loop area 0.201 / 0.242 /
0.276 here; the layer scripts resolve it to 0.205 / 0.247 / 0.280). HH orbits whose enclosed area exceeds 1.5× H_ref's
loop separatrix area are not drawn. The one such orbit (E = 0.125, area 0.49, ρ = 0.2) is locked on the 1/5
chain; its polygon area is not a torus area. With k₁ ≤ 7 the
island error is ~10% larger than with k₁ ≤ 3; the k₁ ≤ 3 value was partly a cancellation
([method_checks](../sections/method_checks.md) §6).

---

## chaotic_layer__loop.png and chaotic_layer__island.png

**Files:** `figures/07_resonant_reference_and_layer/chaotic_layer__loop.png`, `.../chaotic_layer__island.png`
(previously one six-panel `chaotic_layer.png`).
**Made by:** `scripts/chaotic_layer.py`: `.venv/Scripts/python scripts/chaotic_layer.py --plot --k7` (seconds;
from `results/chaotic_layer_k7_E*.pkl`, also rewrites `results/chaotic_layer_k7.txt`). The full run is tens of
minutes.

**What is computed.** **Chains about H_ref, 1st order**, at HH energies E = 1/12, 0.105, 0.125. On each H_ref
torus, H_ref's own orbit is integrated over one period (energy conserved to 1e-10) and the k₁ ≠ 0 remainder is
Fourier-projected onto its angles, giving V_{m,n}. Each p/q chain (p ≤ 3, q ≤ 80) is a pendulum of half-width
in enclosed area ΔA = 4√(π|V|/(ω_τ |dρ/dA|)), ω_τ the section-crossing frequency; the dominant harmonic of each
chain is used. Layer edges: Chirikov overlap of all chains (s = 1), and the 2/3 rule on the primary chains.
HH: the regular orbits; "HH last unlocked regular torus" is the end of the contiguous run of regular orbits not
locked on a p/q plateau.

**How to read it.** One figure per side; columns: E. x-axis: enclosed section area (HH units); y-axis: ρ about
the loop orbit (loop figure) or the stable triple orbit (island figure).
- Grey dots: HH regular orbits. Dark green line: H_ref's tori; dark green dashed vertical: H_ref's separatrix.
- Red horizontal bars: each first-order chain p/q, drawn at ρ = p/q across its full predicted width
  (centre ± ΔA). Chains narrower than 2e-4 are not drawn.
- Dark red band: predicted layer from plain overlap (s = 1), from its edge out to the separatrix. Pale band:
  the extra layer the 2/3 rule adds. Its inner end is the predicted last regular torus.
- Black dotted vertical: HH's last unlocked regular torus. The prediction is good when it falls at the inner
  end of the pale band.

**What it shows** (`results/chaotic_layer_k7.txt`; last regular torus, area in HH units, s = 1 / 2/3 rule vs HH):

| E, side | H_ref separatrix | s = 1 | 2/3 rule (bounding chain) | HH |
|---|---|---|---|---|
| 1/12 loop | 0.2054 | 0.2046 | 0.2040 (1/32) | 0.2035 |
| 1/12 island | 0.0437 | 0.0433 | 0.0425 (1/20) | 0.0428 |
| 0.105 loop | 0.2467 | 0.2225 | 0.2006 (1/11) | 0.2013 |
| 0.105 island | 0.0650 | 0.0541 | 0.0429 (1/8) | 0.0456 |
| 0.125 loop | 0.2798 | 0.1920 | 0.0813 (1/5) | 0.1006 |
| 0.125 island | 0.0886 | 0.0501 | 0.0501 (1/6) | 0.0218 |

- At 1/12 and 0.105 the 2/3-rule edge lands within 0.001–0.003 of HH on both sides. At 0.105 the bounding
  chains (loop 1/11, island 1/8) are the ones HH shows just outside its last torus.
- Selection rules come out as in HH: on the loop side only q ≡ 2 (mod 3) chains appear at first order (1/5,
  1/8, 1/11, …), exactly HH's strong plateaus.
- At 0.125 the loop layer swallows everything out to the 1/5 chain as in HH, but 0.02 too deep; the island edge
  is far off (0.050 vs 0.022) because H_ref's island rotation profile is wrong there (see
  `resonant_reference.png`). Only the calibrated reference fixes the 0.125 island.

**Caveats.** The edge recipe (2/3 rule on primary chains, inner separatrix of the bounding chain) was fixed after
looking at E = 0.105; it is predictive at 1/12 and 0.125. The plain-overlap layer is always too thin, as usual
for Chirikov's s = 1. Chain widths drawn are *maximum* widths; HH's area gap between unlocked tori around a chain
is the angle average, (2/π) × the maximum (README §2 step 9), so bars look wider than HH's plateau gaps.

---

## second_order_layer__loop.png and second_order_layer__island.png

**Files:** `figures/07_resonant_reference_and_layer/second_order_layer__loop.png`,
`.../second_order_layer__island.png` (previously one six-panel `second_order_layer.png`).
**Made by:** `scripts/second_order_layer.py`: `.venv/Scripts/python scripts/second_order_layer.py --plot --k7`
(seconds; from `results/second_order_layer_k7_E*.pkl`, also rewrites `results/second_order_layer_k7.txt`). The
full run is tens of minutes.

**What is computed.** **Chains about H_ref at 1st and 2nd order**, E = 1/12, 0.105, 0.125. One Lie step about
H_ref gives the second-order amplitude V₂ of each chain from pairs of first-order harmonics (action derivatives
from neighbouring H_ref orbits, all started on the reversal-symmetry line so the V are real); widths use
|V₁ + V₂|. The m = 0 second-order part is not added again: it is already H₂ + C₀₃ inside H_ref. Edge: 2/3 rule
on each chain's primary (m = 1) harmonic, at each order. The 1st-order widths here come from the same
symmetric-origin orbits and the primary harmonic, so they differ slightly from `chaotic_layer`'s.

**How to read it.** As the chaotic_layer figures, with both orders:
- Blue bars (drawn just above ρ = p/q): chain full width at 1st order; red bars (just below): at 2nd order.
- Blue / red dashed verticals: predicted last regular torus, 1st / 2nd order (2/3 rule).
- Dark green dash-dot vertical: H_ref separatrix. Black dotted: HH last unlocked regular torus.

**What it shows** (`results/second_order_layer_k7.txt`; 2/3-rule edge, 1st → 2nd order, vs HH):
1/12 loop 0.2040 → 0.2040 (HH 0.2035); 1/12 island 0.0425 → 0.0425 (0.0428); 0.105 loop 0.2006 → 0.2014
(0.2013); 0.105 island 0.0429 → 0.0432 (0.0456); 0.125 loop 0.0813 → 0.0859 (0.1006); 0.125 island 0.0501 →
0.0514 (0.0218).
- The primary chains shrink ~10% at second order, towards HH; the genuinely second-order chains (loop 2/13,
  2/19 and island 1/7 at 0.105) appear at their HH widths (PLAN.md "Second order about H_ref").
- Below 0.125 the uncalibrated reference is within 0.0005 on the loop side and 0.002 on the island side.
- At 0.125 the loop edge is set by the inner half of the 1/5 chain, still 0.015 too deep; the island stays off.

**Caveats.** Within ~0.01–0.02 of the separatrix the second-order amplitudes blow up (V₂ ≫ V₁, small ν): the
second-order chains that reach the separatrix (A + ΔA > A_sx, flagged "series not valid" in the text output) are
drawn faded, with their own legend entry. They lie inside the predicted layer and do not enter the 2/3-rule edge, which
uses primaries only. The 1/5 chain at 0.125 is still overpredicted.

---

## second_order_layer_cal__loop.png and second_order_layer_cal__island.png

**Files:** `figures/07_resonant_reference_and_layer/second_order_layer_cal__loop.png`,
`.../second_order_layer_cal__island.png` (previously one six-panel `second_order_layer_cal.png`).
**Made by:** `scripts/second_order_layer.py`:
`.venv/Scripts/python scripts/second_order_layer.py --plot --k7 --cal` (seconds; from
`results/second_order_layer_k7_cal_E*.pkl`, also rewrites `results/second_order_layer_k7_cal.txt`). The
calibration itself is `calibrated_reference.py --k7` (fitted parameters in PLAN.md "Calibrated H_ref").

**What is computed.** Exactly as `second_order_layer__*`, but about the **calibrated H_ref (3 HH inputs)**:
H̄ + a and (1 + α) A e^{−b x²}, with (a, α, b) fitted per energy to the stable and unstable triple orbits' actions
and the stable triple's residue (α = +0.037 / +0.064 / +0.101 at E = 1/12 / 0.105 / 0.125).

**How to read it.** Same layout and encoding as `second_order_layer__*`; the dark green line is now the
calibrated H_ref.

**What it shows** (`results/second_order_layer_k7_cal.txt`; 2/3-rule edge at 2nd order, calibrated vs
uncalibrated vs HH):

| E, side | H_ref | calibrated H_ref | HH |
|---|---|---|---|
| 1/12 loop | 0.2040 | 0.2020 | 0.2035 |
| 1/12 island | 0.0425 | 0.0420 | 0.0428 |
| 0.105 loop | 0.2014 | 0.1977 | 0.2013 |
| 0.105 island | 0.0432 | 0.0440 | 0.0456 |
| 0.125 loop | 0.0859 | 0.0954 | 0.1006 |
| 0.125 island | 0.0514 | 0.0158 | 0.0218 |

- **Island side:** the calibrated reference's ρ(A) now lies on the HH orbits across the whole island (errors
  ≤ 0.0004 at 1/12 and ≤ 0.002 at 0.105, from −0.005 / −0.017 uncalibrated). At 0.125 the island edge is set by
  the 1/4 chain at 0.0158, 0.006 inside HH's; uncalibrated it was 0.051.
- **Loop side:** 0.125 improves (0.0954 vs HH 0.1006); 1/12 and 0.105 lose 0.002–0.004, because the Gaussian in
  A still reaches the loop-side separatrix region.

**Caveats.** Three numbers per energy are fitted to HH (they fix the island centre's ρ and the two triple-orbit
actions), so agreement *at the island centre* is not a prediction; the rotation profile away from the centre,
the chains and the edges are. Same series-validity caveat near the separatrix as the uncalibrated figures (at
0.125 the red fans reach area 0.14 on the island side, past the separatrix at 0.092).

## separatrix_three_ways.png

**Made by:** `scripts/separatrix_three_ways.py` (a few minutes; curves cached in `results/separatrix_three_ways.pkl`).

**What is computed.** The edge of the triple-orbit island at HH energy E = 0.105, section x = 0, p_x > 0, HH units.
- **(a) HH (numerical):** the separatrix, i.e. the manifolds of the unstable triple orbit (`islands_compare.py`), with the
  stable triple orbits.
- **(b) Toda, fitted member (zeroth order):** its tori u = ±0.25, ±0.5, ±0.8 and u = 0, each at the Toda energy where the
  second-order averaged Hamiltonian equals E.
- **(c) H_ref, second order:** its separatrix and one torus on each side, drawn with Toda's (θ, J) as coordinates.
HH's separatrix is repeated faintly in (b) and (c).

**What it shows.** Toda has one family of tori and no island. H_ref's separatrix lies on HH's.

**Caveat.** H_ref's curves are drawn without the generator, as in `method_checks__torus_shape.png`.

## resonance_staircase.png

**Made by:** `scripts/resonance_staircase.py` (seconds; from `second_order_layer_k7_E*.pkl`, `hh_rho_area_E*.npz` and
`resonance_overlap_E*.pkl`).

**What is computed.** ρ against enclosed area at E = 0.0833, 0.105 and 0.125, loop side (left) and island side (right).
- **HH (numerical):** regular tori (grey), orbits locked in chains (orange), last regular torus (dotted).
- **Theory:** H_ref's ρ(A) (green). Every primary chain about H_ref (second order, k₁ ≤ 7) is a bar at ρ = p/q as wide as
  its islands: blue if isolated, red if it overlaps a neighbour (2/3 rule). Thin bars are p ≥ 2 chains, shown but not used in
  the rule. Boxes are the 1/5, 2/13 and 1/8 widths from torus mapping. Pink is the predicted chaotic layer.

**What it shows.** Where the bars are separated HH has tori between them; where they overlap HH has none. At E = 0.125
the overlap reaches the 1/5 chain on the loop side.

**Caveat.** At E = 0.125 the island side is predicted too chaotic (edge 0.051 vs HH 0.022): uncalibrated H_ref.

## overlap_chaos_map__E0.105.png, overlap_chaos_map__E0.125.png

**Made by:** `scripts/overlap_chaos_map.py` (about 80 s per energy with 8 workers, `NPROC` sets the number; below-normal
priority). It needs `results/structural_rows_k7_ext_E{E}.pkl` from `scripts/extend_rows.py` for pixels near y ≈ 0, whose
Toda energy is above the stored grid.

**What is computed.** A pixel-by-pixel test on the 120 × 120 HH SALI chaos map.
- Each pixel is mapped to the member's coordinates, then to its Toda torus (seeded from the grid frequencies) and angles.
- That gives its H_ref energy, and from it its side of the separatrix and its enclosed area.
- **Class:** predicted chaotic if the area is beyond the 2/3-rule layer edge; island band if inside an isolated chain;
  regular otherwise.
- Mirror symmetry p_y → −p_y halves the work.

**How to read it.**
- (a) Theory classes.
- (b) HH SALI (chaotic below 1e-8 at t = 3000), with the predicted-zone outline.
- (c), (d) Every chain as the band of area its islands take, with the edges.

**Key numbers.**

| E | pixels classed alike | HH-chaotic pixels inside the predicted zone | predicted-zone pixels HH finds chaotic |
|---|---|---|---|
| 0.105 | 91% | 94% | 66% |
| 0.125 | 77% | 79% | 80% |

**Caveat.** At 0.125 uncalibrated H_ref under-predicts the island-side regular core.
