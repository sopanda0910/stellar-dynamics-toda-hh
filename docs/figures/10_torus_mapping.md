# 10 — Torus mapping

Non-perturbative torus mapping with the Toda member as toy, for testing Chirikov's criterion
([sections/torus_mapping_plan.md](../sections/torus_mapping_plan.md)).

## `torus_mapping__step1.png`: does the image of the resonant torus pass through the island centres?

**Made by.** `.venv/Scripts/python scripts/torus_mapping.py` (~25 min with the toy grids cached; `--plot`
redraws).

**What is computed.** HH energy E = 0.105, section x = 0, p_x > 0, HH units on the axes. For the loop-side 1/5 and
1/8 chains, the resonant torus J′_res is the torus with K·Ω′ = 0. Three versions of it are drawn:
- **Toy torus (blue, dotted).** The member's (Toda) torus with actions J′_res, unmapped.
- **First-order map (orange, dashed).** J_T = J′ + ∂S/∂θ with S from classical first-order perturbation theory.
- **Fitted torus map (green, solid).** S fitted non-perturbatively, so that the HH Hamiltonian is as constant as
  possible on the image, with the chain's own harmonic K left out.

The markers are HH's own stable (●, island centres) and unstable (×, X points) periodic orbits of the chain, found
numerically by Newton iteration (`chain_barrier.py`).

**What it shows.**
- **The fitted image threads every island centre and X point of both chains,** within ~5–8% of the island
  half-width.
- **The unmapped toy torus misses them visibly,** and the first-order map is 4–10× further off than the fitted
  map.
- Numbers: [torus_mapping_plan.md §4](../sections/torus_mapping_plan.md).

**Caveat.** The 1/5 chain's centres lie slightly outside the curve and its X points slightly inside. That is the
pendulum's action-dependent amplitude, not a fitting error (§4 there).

## `torus_mapping__step2.png`: amplitude of the resonant term, theory vs HH

**Made by.** `.venv/Scripts/python scripts/torus_mapping.py step2` (~5 min; `step2 --plot` redraws).

**What is computed.** For the 1/5 and 1/8 chains at HH energy E = 0.105, each bar is the amplitude |h_K| of the
chain's resonant term, divided by the value implied by HH's own periodic orbits: the action difference of the
stable and unstable q-orbits, ΔS = 4|h_K| T_q.
- **Blue:** classical (Lie-series) perturbation theory about the member's Toda tori, first and second order.
- **Orange:** perturbation theory about the resonant reference H_ref, first and second order.
- **Grey:** the mapped resonant torus of step 1, Fourier-analysed in the toy angles.
- **Green:** the same torus in its own new angles θ′ = θ_T + ∂S/∂J′. This is the correct choice, because θ′ is
  canonically conjugate to J′.

**What it shows.**
- The mapped torus in the new angles reproduces HH's amplitude to 0.2% (1/5) and 0.1% (1/8).
- Every perturbative value is off: 6–24% about H_ref, and up to 1600× for classical first order about Toda.

**Caveat.** The HH reference value assumes the pendulum relation. The measured harmonic content (2K, 3K ≤ 0.7% of
K) supports it.

## `torus_mapping__step3.png`: twist and island width against HH tori

**Made by.** `.venv/Scripts/python scripts/torus_mapping.py step3` (`step3 --plot` redraws).

**What is computed.** HH energy E = 0.105, section x = 0, p_x > 0, areas in HH units.
- **Grey dots:** HH's numerically integrated orbits, plotted as rotation number about the loop orbit against
  enclosed area. Dark grey are regular tori; light grey are orbits locked in chains, i.e. near-rational ρ.
- **Green line:** ρ(A) of the mapped tori on the energy shell, from the frequencies Ω′ = ∂H′/∂J′ of the fitted
  maps. This is non-perturbative, with no HH input.
- **Green band:** the predicted island full width 8√(π|h_K|/(ω_τ |dρ/dA|)), centred on the resonant torus. Its
  height is only for visibility.

**What it shows.**
- The mapped ρ(A) lies on HH's tori on both sides of each chain: the twist is right to < 1%.
- The predicted width equals HH's barrier width to 0.3%, and spans HH's chain-locked orbits and the gap in its
  regular tori. The gap is the angle average, about 2/π of the full width.

**Caveat.** H′(J′) is a quadratic fit over ±0.0045 in J₁ − J₂, about the chain's own width, so ρ(A) is shown
only there.

## `torus_mapping__scan.png`: Chirikov's criterion from mapped tori, against HH's breakup

**Made by.** `scripts/torus_mapping_scan.py` (fits), `--breakup` (panel c); `--plot` redraws.

**What is computed.** HH energies E = 0.105-0.125, section x = 0, p_x > 0, areas in HH units.
- **(a)** Line: section area of the mapped resonant torus of each chain. Band: predicted island full width W.
- **(b)** s = (W1 + W2)/2 / separation, from panel (a). No HH orbit enters (a) or (b).
- **(c)** Regular, unlocked HH orbits with 1/8 < rho < 1/5, out of 400 launched (numerical).
- **Grey strip:** the bracket 0.1175-0.120 in which HH loses its last separating torus.

**What it shows.** s passes 2/3 at E = 0.119, inside the grey strip. s = 1 is not reached by 0.125.

**Caveat.** 2/3 is an empirical threshold for two resonances; the chains between 1/5 and 1/8 are not included.

## `torus_mapping__hh_checks.png`: the pendulum on the mapped tori against HH's periodic orbits

**Made by.** `scripts/torus_mapping_scan.py --plot`, from `hh_chain_continuation.py` and `pendulum_stability_check.py`.

- **(a)** |h_K| of the mapped torus divided by the value from HH's action difference, Delta S = 4|h_K| T_q.
- **(b)** nu T_q. Lines: pendulum. Circles: HH stable orbit, arccos(Tr/2). Crosses: HH unstable orbit, arccosh(Tr/2). For an
  exact pendulum all three coincide; the gap between circles and crosses measures how far HH is from one. The 1/8 circle is
  missing at E = 0.125 because that orbit has become unstable.

## `torus_mapping__sos.png`: the mapped tori on HH's surface of section

**Made by.** `scripts/torus_mapping_sos.py` (curves cached). Grey: numerical HH orbits. Blue, red: section curves of the mapped
1/5 and 1/8 resonant tori. At E = 0.105 tori separate the chains; at 0.120 chaotic orbits fill the gap. The small kink in the
red curve near y = -0.1 at E = 0.120 is where the map extrapolates beyond its toy grid.

## `torus_mapping__breakup_sections.png`, `torus_mapping__breakup_rho.png`: Chirikov's criterion in action

**Made by.** `scripts/chirikov_sequence.py` (orbits cached in `results/chirikov_sequence.pkl`; `--recompute`).

**What is computed.** HH (numerical) at E = 0.105, 0.110, 0.115, 0.1175, 0.120 and 0.125. 220 orbits per energy are launched
on p_y = 0 between the left edge of the section and the loop orbit, integrated to t = 3000. Each is classified as a surviving
torus round the loop orbit, locked in a chain (ρ within 2e-5 of p/q with q ≤ 60), or chaotic (SALI < 1e-6).

- **`__breakup_sections`:** the section at each energy. Tori are coloured by ρ, locked orbits orange, chaotic orbits black.
  The panel title counts the tori with 1/8 < ρ < 1/5.
- **`__breakup_rho`:** ρ against enclosed area for the surviving tori, with the 1/5 and 1/8 chains from torus mapping.
  - Light band: the maximum width W used in s.
  - Dark band: the angle-averaged width (2/π)W, the area the islands take from the tori.
  - The theory at 0.1175 is interpolated between the scan energies.

**What it shows.** The tori between the chains thin out and vanish between E = 0.1175 and 0.120. At every energy HH's tori end
at the edges of the dark bands.

**Caveat.** Finite sampling (220 orbits) and finite time; the counts differ from `torus_mapping_breakup.txt` (400 orbits).

## `torus_mapping__widths.png`: island widths by method

**Made by.** `scripts/width_comparison.py` (seconds; from stored results).

**What is computed.** HH energy E = 0.105, areas in HH units.
- **Top:** HH's tori near the 1/5 and 1/8 chains (numerical), with the gap each chain cuts.
- **Bottom:** the full island width W from each method, centred on HH's chain location so that only widths are compared.
- **Dashed lines:** HH's full width from its periodic orbits. **Dotted lines:** (2/π) of it, the expected gap in the tori.
- **Starred 1/8 values:** these come from |h_K| with HH's twist assumed.

**What it shows.** Perturbation theory about Toda's own tori makes both chains far too thin; about H_ref it is within 5–13%;
torus mapping matches HH.

## `torus_mapping__toys.png`: Toda toy against harmonic-oscillator toy

**Made by.** `scripts/toy_comparison.py` (about an hour; `--plot` redraws from `results/toy_comparison.pkl`).

**What is computed.** The resonant tori of the 1/5 and 1/8 chains at E = 0.105, mapped with the Toda toy and with the isotropic
oscillator, with and without the point transformation and with |n₂| ≤ 24 or 40. Everything else is identical. The vertical axis
is the rms of H − ⟨H⟩ over E; the dotted floor is the chain's own term √2|h_K|/E. Crosses mark fits that need J₊ < 0, i.e. tori
the oscillator does not have.

**What it shows.** Toda reaches the floor with about 230 vectors. The oscillator fails for 1/5, and for 1/8 stalls 4× above
the floor; its h_K is 0.25 of HH's (`results/toy_comparison.txt`).

**Caveat.** One oscillator only, started from S = θ·J′.

## `torus_mapping__overlap_vs_chaos.png`: chaos against the predicted overlap

**Made by.** `scripts/overlap_vs_chaos.py` (zone runs cached in `results/overlap_vs_chaos.pkl`; `--recompute`).

**What is computed.**
- **(a)** Separating tori (`torus_mapping_breakup.txt`) against s(1/5, 1/8) from torus mapping, interpolated in E.
- **(b)** Chaotic fraction (SALI < 1e-6 by t = 3000) of 120 orbits per energy, launched on p_y = 0 between the 1/8 chain's
  island centre and the 1/5 chain's X point (HH periodic orbits from `hh_chain_continuation_1-{5,8}.pkl`), at
  E = 0.105–0.125 in steps of 0.00125.
- **(c)** Chaotic fraction of the whole section (`regular_fraction_hh.txt`) against the first-order s_main and s_max of the
  fitted Toda (`chirikov_dense_k7.txt`).

**What it shows.** Between the chains, chaos switches on through s ≈ 0.5–0.65 and fills the zone above 2/3. Globally, the
chaotic fraction rises where s_main passes 2/3–1.

## `torus_mapping__chaotic_orbit.png`: one chaotic orbit visiting both chains

**Made by.** `scripts/chaotic_orbit_overlap.py` (a minute).

**What is computed.** HH (numerical) at E = 0.125. One orbit started at y = −0.0845, p_y = 0, between the chains, followed to
t = 40000. It was chosen from 24 launches at E = 0.120 and 0.125 as one that visits both chains.
- **Panels.** (a) Section coloured by running ρ (mean over 24 crossings). (b) Running ρ against time. (c) Time spent at
  each ρ. (d) Divergence from an orbit started 1e-9 away. (e), (f) The orbit in (x, y) near 1/5 and near 1/8, against the
  periodic orbit at each chain's island centres.
- **ρ ≈ 0** means the orbit is in the outer chaotic sea round the triple-orbit islands, not circling the loop orbit.

**What it shows.** The orbit sticks near the 1/5 chain, near the 1/8 chain and near the thin 2/13 and 1/6 chains between
them, and in between it escapes to the outer sea. It is chaotic: neighbouring orbits separate at about 0.02 per time unit.

**Caveat.** At E = 0.120 no launch crossed between the two chains' neighbourhoods within t = 40000.


## `torus_mapping__overlap_theory_vs_hh.png`: the predicted bands and overlap zone on HH's section

**Made by.** `scripts/resonance_overlap_figs.py` (torus mapping from `scripts/resonance_overlap_map.py`, results in
`results/resonance_overlap_E{E}.pkl`; curves cached in `results/resonance_overlap_curves.pkl`).

**What is computed.** At E = 0.105 and 0.125:
- **Left (theory):** the overlap zone from `overlap_chaos_map.py` (pink). On top, the bands of tori destroyed by the 1/5,
  2/13 and 1/8 chains: torus mapping, band edges drawn as fitted tori at ΔA = ±W/2.
- **Right (HH, numerical):** the SALI map, tori, locked orbits and the theory outlines.

**What it shows.** At 0.105 the three bands are separate and HH has tori between them. At 0.125 they overlap, and the
region they cover is chaotic.

| E | W(1/5) | W(2/13) | W(1/8) | s(1/5, 2/13) | s(2/13, 1/8) | s(1/5, 1/8) |
|---|---|---|---|---|---|---|
| 0.105 | 0.0333 | 0.0050 | 0.0296 | 0.31 | 0.45 | 0.32 |
| 0.125 | 0.0913 | 0.0265 | 0.0701 | 0.99 | 1.37 | 0.85 |

**Caveat.** Above s ≈ 1 the bands mark destroyed tori, not island shapes.

## `torus_mapping__overlap_bounce.png`: one chaotic orbit moving between resonances

**Made by.** `scripts/resonance_overlap_figs.py` (`plot_bounce`).

**What is computed.** One HH orbit at E = 0.125 (the orbit of `torus_mapping__chaotic_orbit.png`), to t = 40000.
- **Left:** its section points over the predicted bands, coloured by region.
- **Right:** running ρ (mean over 24 crossings) against time.

**What it shows.** The orbit sticks at ρ = 1/5, 2/13 and 1/8 in turn. Its time splits as follows:

| where | time fraction |
|---|---|
| near 1/5 | 0.04 |
| near 2/13 | 0.09 |
| near 1/8 | 0.08 |
| between the chains | 0.32 |
| outer sea | 0.47 |
