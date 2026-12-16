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
