# Figures 06 — The structural Toda member as the integrable reference

Folder: `figures/06_structural_member/`. Physics and method: [better_reference](../sections/better_reference.md)
(§3 the member, §4 the head-to-head, §5 Chirikov overlap, §5.1 dense grid, §5.2 loop-island area, §6–6.2 second
order, §9 the k₁ ≤ 7 update). The audit of every step is [method_checks](../sections/method_checks.md).
Conventions: [STYLE.md](STYLE.md).

**The structural member** is the rescaled Toda potential κΦ_T(a x), fitted to HH per energy over the region the
orbits occupy (a, κ in `results/toda_family_fit.txt`; the dense grid refits them at each energy, see
`results/chirikov_dense_k7.txt`). Under x = X/a, p = √κ P, HH at energy E is exactly *member + Δ″* at member
energy E″ = E/κ. All perturbation theory in this folder runs in member units; what is plotted is unit-free
(rotation numbers, residues, Chirikov parameters, area *fractions*) or converted back to HH (periods, energies).
Every energy on an axis is the **HH energy E**. "Plain Toda" means a = κ = 1.

Kinds of result in this folder (STYLE.md §1):
- **HH (numerical):** periodic orbits and their residues/periods (`results/periodic_families_hh.txt`), the loop
  orbit's rotation number, the 1/5 chain width measured on orbits (`results/chain_width_hh.txt`), the chaotic
  fraction of the section from SALI maps (`results/regular_fraction_hh.txt`; log₁₀ SALI < −8 at t = 3000), and
  the area of the loop islands.
- **1st-order PT:** averaged Hamiltonian H̄ = H_T + h₀ plus a pendulum per resonance, about plain Toda or the
  member.
- **2nd-order PT:** adds the second-order average H₂ and the resonant correction C_K (C₀₃ for the triple island,
  C₍₁,₋₄₎ for the 1/5 chain), and uses the full one-resonance Hamiltonian H̄(J) + 2|h₀₃ + C₀₃|(J) cos 3θ₂ for the
  triple orbits ([better_reference](../sections/better_reference.md) §6.1–6.2).
- **Oscillator normal form:** Birkhoff–Gustavson about the harmonic oscillator, order N = 8 and 10.

All second-order numbers use the member harmonics k₁ ≤ 7 (`--k7`); the k₁ ≤ 3 versions are kept in
`figures/archive_k1le3/` for comparison only. First-order results do not depend on the truncation.

The **surface of section is x = 0, p_x > 0**, plotted in (y, p_y). Rotation numbers ρ are per section crossing,
about the loop orbit unless stated. Commands are run from the repository root with the venv interpreter.

| Figure | Question |
|---|---|
| `reference_comparison.png` | Which integrable starting point predicts HH's periodic orbits, loop frequency and 1/5 chain best? |
| `chirikov_overlap.png` | Does the overlap of first-order resonances predict the energy where HH turns chaotic? |
| `chirikov_dense.png` | Same, on a dense energy grid: what overlap s corresponds to HH's actual chaos? |
| `chaotic_fraction.png` | How much of the section survives as loop islands, predicted vs HH? |
| `second_order_full.png` | What does second order add for the triple orbits, the 1/5 chain and the onset of chaos? |

---

## reference_comparison.png

**File:** `figures/06_structural_member/reference_comparison.png`.
**Made by:** `scripts/reference_comparison.py`:
`.venv/Scripts/python scripts/reference_comparison.py --k7` (seconds; reads only `results/*.txt`). With `--k7`
the structural-member columns come from `structural_toda_k7.txt`, `asymmetric_resonance_k7.txt` and
`second_order_full_k7.txt`; the table goes to `results/reference_comparison_k7.txt`. Without `--k7` it uses the
superseded k₁ ≤ 3 files.

**What is computed.** No new computation: it collects, at HH energies E = 0.03, 0.05, 1/12, 0.105, 0.125, 0.145,
the predictions of each integrable starting point and compares them with HH.
- **HH (numerical):** periodic-orbit families (stable and unstable triple orbits: residue, period), the loop
  orbit's rotation number (`loop_rotation.txt`), and the 1/5 chain width measured through the island centres
  (`chain_width_hh.py`, available at E = 0.100–0.125, interpolated to 0.105 and 0.125).
- **Oscillator normal form,** N = 8 and 10 (`stability_compare.txt`). It has only the 1:1 resonance, so no loop
  chains: it is left out of the chain panel.
- **Plain Toda, 1st-order PT** (Phase 3), and **plain Toda + 2nd-order average H₂** (`second_order.py`,
  `fitted_reference.py`). These plain-Toda results are k₁ ≤ 3; no k₁ ≤ 7 version exists for them.
- **Plain Toda tori with HH's measured frequencies** (fitted H₀, `fitted_reference.py`), first order. Its loop
  ρ equals HH's by construction and is not drawn.
- **Structural member, 1st-order PT,** and the **deformation-optimal member** (a member chosen to minimise torus
  deformation instead of fitting the potential; [better_reference](../sections/better_reference.md) §3).
- **Structural member, 2nd-order PT:** loop ρ from H̄ + H₂; triple orbits from the full one-resonance
  Hamiltonian with |h₀₃ + C₀₃| (`asymmetric_resonance.py`); 1/5 chain width from `second_order_full.py`.

**How to read it.** x-axis: HH energy E in every panel. Black = HH. Line style: dashed = 1st order, solid =
2nd order, dash-dot = oscillator normal form, dotted = fitted-frequency Toda. The shared legend is in the
empty sixth slot.
- **Top left:** rotation number ρ of the loop orbit (per section crossing).
- **Top middle:** Greene residue R = (2 − Tr M)/4 of the stable triple orbit (0 < R < 1 stable).
- **Top right:** residue of the unstable triple orbit (R < 0).
- **Bottom left:** period of the stable triple orbit in HH time units.
- **Bottom middle:** full width of the 1/5 loop chain in rotation number, log scale (E ≥ 0.105 only; HH only
  up to 0.125, where the chain still exists).

**What it shows** (errors vs HH at E = 1/12 / 0.105 / 0.125; full table in `results/reference_comparison_k7.txt`
and [better_reference](../sections/better_reference.md) §4, §6.1, §9):
- **Loop ρ:** structural member 1st order −2.3 / −3.6 / −5.9%, 2nd order −0.3 / −0.9 / −2.5%; oscillator N = 10
  −0.8 / −2.3 / −5.7%; plain Toda 1st order −13 / −18 / −25%.
- **Stable triple residue:** structural 2nd order −8 / −16 / −24% ties oscillator N = 8 (−8 / −15 / −23%);
  N = 10 is best (−3 / −9 / −16%). Plain Toda is −61 / −71 / −77%.
- **Unstable triple residue:** structural 2nd order −0.2 / +1.4 / +4.9%, as good as or better than N = 10
  (+2.0 / +2.6 / +2.7%).
- **1/5 chain:** plain Toda is ~40× too narrow at 0.105; structural 1st order is 4× too narrow; 2nd order is
  −32% at 0.105 and +19% at 0.125.
- Conclusion: fitting the member to the potential where the orbits go cuts plain Toda's errors 3–6×; with second
  order it competes with the order-8–10 oscillator normal form and is the only theory with loop chains.

**Caveats.**
- At E = 0.145 HH's stable triple orbit has R > 1 (it has gone unstable) and the 1/5 chain has dissolved in
  the chaotic sea.
- The plain-Toda second-order curve is k₁ ≤ 3 (no k₁ ≤ 7 version); with k₁ ≤ 7 the plain-Toda second-order
  triple orbits at 0.145 are not computable ([better_reference](../sections/better_reference.md) §9).
- The HH 1/5 width at 0.105 and 0.125 is interpolated from the 0.005-spaced measurement; it slightly
  underestimates if the best of the 36 rays misses the island centre.

---

## chirikov_overlap.png

**File:** `figures/06_structural_member/chirikov_overlap.png`.
**Made by:** `scripts/chirikov_overlap.py`: `.venv/Scripts/python scripts/chirikov_overlap.py --k7 --plot`
(seconds, from `results/chirikov_overlap_k7.txt`). Without `--plot` it re-analyses the stored tori (minutes).

**What is computed.** 1st-order PT about plain Toda and about the structural member, at the six HH energies
0.03 … 0.145. Every first-order resonance K·Ω̄ = 0 (the triple island K = (0,3) at ρ = 0 and the loop chains
(1, k₂) at ρ = 1/(1 − k₂)) is a pendulum of half-width w = 2√(2G|h_K|)·|dρ/d(K·Ω̄)| in rotation number. The
Chirikov parameter of two neighbours is s = (w₁ + w₂)/Δρ ([better_reference](../sections/better_reference.md) §5).
Compared with HH's chaotic fraction of the section (numerical, SALI at t = 3000).

**How to read it.** x-axis: HH energy E. Left axis: s. Right axis and grey fill: HH's chaotic fraction.
- **(a)** s_max: the largest s of any neighbouring pair of first-order resonances.
- **(b)** s_main: only the two main resonances, the triple-orbit island and the 1/5 chain.
- Horizontal lines: s = 1 (Chirikov's criterion) and s = 2/3 (the usual empirical threshold). Thin vertical
  lines in the colour of each theory: the energy where it crosses s = 2/3 (dotted) and s = 1 (solid).
- The oscillator normal form has no resonances besides the 1:1, so s = 0 at every energy.

**What it shows.** The structural member crosses s = 2/3 / 1 at E = 0.099 / 0.110 (s_max) and 0.111 / 0.135
(s_main). HH is 10 / 30 / 50% chaotic at E = 0.100 / 0.113 / 0.122. Plain Toda crosses 2/3 only at 0.135
(s_max) and never with s_main; the oscillator normal form never. Only the structural member predicts the onset
where it happens: HH's chaos comes from the triple-orbit island reaching the loop chains.

**Caveats.** Six energies only (see `chirikov_dense.png` for a dense grid). At E ≥ 0.105 s_max is set by thin
high-order chains (1/8, 1/11) next to the triple island, hence the jumps; s_main is smoother. First order only
(the k₁ truncation does not enter).

---

## chirikov_dense.png

**File:** `figures/06_structural_member/chirikov_dense.png`.
**Made by:** `scripts/chirikov_dense.py`: `.venv/Scripts/python scripts/chirikov_dense.py --k7 --plot`
(seconds, from `results/chirikov_dense_k7.txt` and `chirikov_overlap_k7.txt`). Without `--plot` it refits the
member and analyses the cached tori (`dense_rows_k7.pkl`).

**What is computed.** As `chirikov_overlap.png` (1st-order PT, s_max and s_main), for the structural member on
14 HH energies E = 1/12, 0.09, 0.095, …, 0.15, the member refitted at each. Plain Toda at its six energies.
Panel (b) pairs each predicted s with HH's chaotic fraction at the same E (interpolated from the SALI scan).

**How to read it.**
- **(a)** x: HH energy E; left axis: s. Green stars = structural member, red squares = plain Toda; dashed =
  s_max (all resonances), dotted = s_main (triple island + 1/5). Grey fill (right axis): HH chaotic fraction.
- **(b)** x: predicted s; y: HH chaotic fraction at that energy. The grey band is the standard Chirikov range
  2/3 ≤ s ≤ 1. A theory whose resonance widths are right should have HH's chaos rise inside the band.

**What it shows.** Effective threshold, i.e. predicted s where HH is 10 / 30 / 50% chaotic:
structural s_max 0.84 / 1.04 / 1.20, structural s_main 0.54 / 0.69 / 0.81 — both in or near the Chirikov range.
Plain Toda would need 0.28–0.46: its widths are 2–3× too small. s_main rises smoothly (0.39 → 1.27); s_max jumps
at E = 0.145, where the thin (1,−10) chain at ρ = 1/11 enters next to the triple island
([better_reference](../sections/better_reference.md) §5.1).

**Caveats.** s_max depends on which thin chains exist. HH's chaotic fraction is finite-time (t = 3000) and
interpolated from 15 energies.

---

## chaotic_fraction.png

**File:** `figures/06_structural_member/chaotic_fraction.png`.
**Made by:** `scripts/chaotic_fraction.py`: `.venv/Scripts/python scripts/chaotic_fraction.py --k7` (a few
minutes: re-analyses the cached tori and re-classifies the HH loop islands; writes
`results/chaotic_fraction_k7.txt`). Redraw only: add `--plot` (seconds).

**What is computed.** 1st-order PT, structural member (14 energies) and plain Toda (1/12, 0.105, 0.125, 0.145).
Starting from the triple-orbit island at ρ = 0, neighbouring first-order resonance zones are chained while
their overlap is s ≥ s_c (s_c = 1 or 2/3). Tori beyond the outer edge of that cluster survive as loop islands.
Their share of the section is 1 − f(u_edge), with f(u) = 1 − 2(J₁ − J₂)(u)/J₁(0) from the Toda actions (section
area 2π × action; [better_reference](../sections/better_reference.md) §5.2).
**HH (numerical):** the area of the two loop islands (both senses, with their period-2 pairs) classified from
orbits as in `sticky_attribution.py`, at E = 0.115–0.145.

**How to read it.** x: HH energy E. y: fraction of the whole section (x = 0, p_x > 0) inside loop islands.
Black = HH. Green stars = structural member, red squares = plain Toda; dashed s_c = 1, dotted s_c = 2/3 (the two
coincide where the dotted line is hidden).

**What it shows.** HH 0.55 / 0.32 / 0.27 / 0.18 at E = 0.115 / 0.125 / 0.135 / 0.145; structural member 0.49 /
0.46 / 0.42 / 0.32; plain Toda 0.63–0.61. The member gets the size at onset and the downward trend; plain Toda
predicts almost no erosion. HH erodes faster than predicted at E ≥ 0.125 (by 0.13–0.15 of the section). The dip
of the s_c = 2/3 curve at E = 0.095–0.105 is the 1/8 chain joining the cluster at the lower threshold.

**Caveats.** The cluster model is all-or-nothing: the prediction jumps where HH erodes gradually. At E = 0.105
and below HH's chaotic sea is too thin to separate the islands, so no HH point. Island interiors inside the
cluster are counted as lost. First order only; adding the second-order 1/5 width brings the prediction to
0.45 / 0.40 / 0.21 / 0.21 (not plotted; §5.2).

---

## second_order_full.png

**File:** `figures/06_structural_member/second_order_full.png`.
**Made by:** `scripts/second_order_full.py`: `.venv/Scripts/python scripts/second_order_full.py --k7 --plot`
(seconds, from `results/second_order_full_k7.txt`). Without `--plot` it recomputes C₀₃(J) and the 1/5 chain on
every energy's torus grid (minutes).

**What is computed.** Structural member at 1st and 2nd order, on the dense grid E = 1/12 … 0.15 (HH energies):
- triple orbits from the full one-resonance Hamiltonian H̄(J) + 2|h₀₃ (+ C₀₃)(J)| cos 3θ₂, with H̄ = member + h₀
  (+ H₂); C₀₃ is computed as a function of the actions on the whole grid;
- the 1/5 loop chain K = (1,−4): position from the 1st/2nd-order frequencies, twist from them, amplitude
  |h_K| or |h_K + C_K|;
- s_main = (w₀₃ + w₁₅)/0.2, the overlap of the triple island and the 1/5 chain, at each order.
HH (numerical): triple-orbit residues, the 1/5 chain width through the island centres, the SALI chaotic
fraction.

**How to read it.** Light green dashed = 1st-order PT, dark green solid = 2nd-order PT, black = HH.
- **(a)** x: HH energy E; y: Greene residue. Upper branch (R > 0): stable triple orbit; lower branch (R < 0):
  unstable triple orbit.
- **(b)** x: HH energy E; y: full width of the 1/5 chain in rotation number (log). HH from orbits launched on
  36 rays from the loop centre: plateau length on the ray through the island centre × dρ/dr.
- **(c)** x: predicted s_main; y: HH chaotic fraction at the same E. Grey band: Chirikov range 2/3–1.

**What it shows** (k₁ ≤ 7; [better_reference](../sections/better_reference.md) §6.2, §9).
- (a) Unstable residue essentially exact through the onset of chaos (−0.4 / +1.1 / +4.4% at E = 1/12 / 0.105 /
  0.125). The stable residue stays too low (−8 / −15 / −23%): this error is beyond second order (only the
  calibrated H_ref of folder 07 removes it).
- (b) The second-order amplitude raises the width ~3×: 2nd order / HH = 0.78, 0.68, 0.70, 0.81, 0.96, 1.19 at
  E = 0.100 … 0.125; 1st order / HH = 0.23–0.45.
- (c) Effective thresholds at 10 / 30 / 50% chaos: 0.54 / 0.69 / 0.81 (1st order), 0.59 / 0.78 / 0.94 (2nd).
  Both lie in the Chirikov range, the second order more centrally.

**Caveats.** At E ≥ 0.14 HH's stable triple orbit approaches and passes R = 1 (period doubling); the comparison
there is for orientation only. The HH 1/5 width exists only for E = 0.100–0.125. The 1/5 width here is in ρ
about the structural member's tori; the chains about H_ref in folder 07 are a different (resonant) reference
and give different first-order widths.
