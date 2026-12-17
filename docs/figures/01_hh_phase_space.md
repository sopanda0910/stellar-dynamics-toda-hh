# Figures 01 — Hénon–Heiles phase space (and how it compares with Toda)

Folder: `figures/01_hh_phase_space/`. Physics and method: [phase1](../sections/phase1.md) (Phase 1) and, for
Toda and Hénon's integral I, [toda_phase3](../sections/toda_phase3.md) §1. Conventions:
[STYLE.md](STYLE.md).

Everything in this folder except `note_potential_contours.png` and the Toda column of `sos_compare.png` is
**numerical HH**: orbits of H_HH = ½(p_x² + p_y²) + Φ_HH integrated numerically, with no perturbation theory.
**E is the HH energy**; escape is at E = 1/6. The **surface of section is always x = 0, p_x > 0**, plotted in
(y, p_y); p_x is fixed by the energy, p_x = √(2[E − Φ(0, y)] − p_y²).

All commands are run from the repository root with the venv interpreter.

| Figure | Question |
|---|---|
| `note_potential_contours.png` | How do the HH and Toda potentials differ? |
| `sos_compare.png` | How does the HH section differ from Toda's at the same energy? |
| `chaos_maps_hh.png` | Where on the HH section is the motion chaotic, at five energies? |
| `regular_fraction_hh.png` | How does the regular fraction fall with E, and how much does integration time matter? |
| `periodic_orbits_hh.png` | What do the HH period-1 orbits look like in (x, y)? |
| `chain_orbits__loop.png`, `chain_orbits__more.png` | What do the orbits of the 1/5, 1/8, 2/13 and 1/6 island chains look like? |
| `periodic_families_hh.png` | At what energies does each period-1 family change stability? |

---

## note_potential_contours.png

**File:** `figures/01_hh_phase_space/note_potential_contours.png`.
**Made by:** `scripts/toda_note_checks.py`, function `fig_contours`:
`.venv/Scripts/python scripts/toda_note_checks.py --only contours` (seconds).

**What is computed.** Contours of the two potentials; no orbits.
- Φ_HH = ½(x² + y²) + x²y − y³/3.
- Toda: Φ_T = (1/24)[e^{2y+2√3x} + e^{2y−2√3x} + e^{−4y}] − 1/8.
- The same eight levels for both: Φ = 1/96, 1/48, 1/24, 1/12, 1/8, 1/6, 0.25, 0.4.

**How to read it.**
- Axes: x, y in HH units, equal scale.
- Thin black: HH. Red: Toda.
- Thick black: the HH escape contour Φ_HH = 1/6. It is three straight lines, y = −1/2 and y = ±√3x + 1, that
  meet at the three saddle points (gold triangles) at (0, 1) and (±√3/2, −1/2).

**What it shows.**
- The two potentials agree through cubic order in r, so Δ = Φ_HH − Φ_T = O(r⁴). The innermost contours
  (1/96, 1/48) are indistinguishable.
- From Φ ≈ 1/24 outwards the Toda contours lie *inside* the HH ones: Toda is stiffer. Δ is negative and mostly
  central (−r⁴/2 + …); see [toda_phase3](../sections/toda_phase3.md) §1.1.
- Toda's contours stay closed at every level. HH's open beyond Φ = 1/6 (the outer black curves at 0.25 and
  0.4 run off to infinity between the saddles). Toda therefore has no escape energy.

**Caveats.** None; this is an exact plot of the two functions.

---

## sos_compare.png

**File:** `figures/01_hh_phase_space/sos_compare.png`.
**Made by:** `scripts/sos_compare.py`: `.venv/Scripts/python scripts/sos_compare.py` (redraws in seconds
from `results/sos_compare_{toda,hh}_E<E>.npz`; `--recompute` re-integrates, ~5 min).

**What is computed.**
- **Left column: Toda tori (exact, numerical).** Orbits of the integrable Toda Hamiltonian
  H_T = ½p² + Φ_T at Toda energy E_T.
- **Right column: HH (numerical orbits)** at HH energy E.
- The two columns of a row use the same numerical energy: E_T = E = 0.05 (top) and 1/12 (bottom). This is a
  side-by-side look, not a perturbation-theory statement. (In first-order theory an HH orbit of energy E lies
  near the Toda torus with H̄ = E_T + h₀ = E, which is a different E_T.)
- In each panel: 14 orbits launched on the line p_y = 0 of the section, at y evenly spaced across the allowed
  interval. DOP853 (rtol 1e-11) to t = 1500, about 240 section crossings each.

**How to read it.**
- Axes: y and p_y on the section x = 0, p_x > 0 (HH units). Grey curve: edge of the energetically allowed
  region, p_y² = 2[E − Φ(0, y)].
- Each colour is one orbit; ▲ marks its launch point on p_y = 0.
- Colour = Hénon's Toda integral I evaluated at the launch point. Blue I < 0, grey I ≈ 0, red I > 0. One
  colour bar per row, symmetric about 0 (the range of I grows with E).
  - In Toda, I is conserved and labels the torus. ±I_max are the two loop orbits (opposite senses of
    circulation); I = 0 is Toda's resonant torus.
  - In HH, I is not conserved. The colour only records which Toda torus the orbit started on.
- **Toda panels.** Every orbit stays on one smooth curve: integrability. The nested red ovals on the right
  surround the crossing of one loop orbit. The small blue oval on the left surrounds the crossing of the
  opposite-sense loop. The crescents between are the intermediate tori; the grey one is next to I = 0. All of
  these are one family of tori (no separatrix; see `02_toda_tori/toda_actions.png`). Ovals vs crescents is
  only how the tori cut the plane x = 0.
- **HH panels.** The same pattern, deformed: most tori survive (KAM).

**What it shows.**
- At E = 0.05 the HH and Toda sections are nearly the same picture, which motivates treating HH as Toda + Δ.
- At E = 1/12 the HH loop ovals are more compressed and the crescents are more bent.
- The new HH structure is near I = 0. The resonant Toda torus is broken into islands around the stable triple
  orbits at (y, p_y) = (0, ±0.20), bounded by a thin chaotic separatrix through the unstable triple orbits
  (Poincaré–Birkhoff; [phase1](../sections/phase1.md) §1.4). This structure lies between these launch points;
  it is seen properly in `chaos_maps_hh.png` (E = 1/12 panel). It is the "triple-orbit island" that the later
  perturbation theory has to predict.

**Caveats.**
- 14 orbits is a picture, not a census. Small islands between the launch points are missed.
- Rings that look dashed, in Toda as well as HH, are tori with near-rational rotation number that are not yet
  filled in by t = 1500. They are not by themselves island chains.
- Do not read colour differences between the Toda and HH panels as a physical result: in HH the colour is not
  conserved.

---

## chaos_maps_hh.png

**File:** `figures/01_hh_phase_space/chaos_maps_hh.png`.
**Made by:** `scripts/phase1_demo.py`: `.venv/Scripts/python scripts/phase1_demo.py maps` (redraws in
seconds from `results/chaos_maps_hh.npz` and `results/periodic_scan_hh.txt`; `--recompute` rebuilds them,
about 1 min per energy per 10⁴ orbits).

**What is computed.** HH (numerical orbits) only.
- At each of five HH energies E = 1/12, 1/10, 1/8, 0.14, 1/6.5 ≈ 0.1538, a 110 × 110 grid of launch points
  covers the allowed region of the section x = 0, p_x > 0. About 8,500–8,750 orbits per energy.
- Each orbit is integrated with the Yoshida-4 symplectic integrator to t = 2000 (about 320 orbital periods),
  together with two deviation vectors, giving the SALI.
- Markers: HH periodic orbits (numerical) of period 1 found by a seed scan (grid seeds + Newton,
  `scan_periodic`), with the Greene residue R = (2 − Tr M)/4 of the return map M.

**How to read it.**
- Panels 1–5: one per energy; axes y and p_y on the section, HH units. Each pixel is one orbit, coloured by
  log₁₀ of the minimum SALI reached (colour bar).
  - Pale: regular. SALI stays O(1); the orbit lies on a torus.
  - Black: chaotic, log₁₀ SALI < −8 by t = 2000 (the cyan tick on the colour bar).
  - White outside the coloured region: energetically forbidden.
- Panel titles give the regular area fraction (pixels above the threshold; each pixel is an equal area of
  the (y, p_y) plane).
- Sixth panel: legend.
  - ○ stable period-1 orbit, 0 < R < 1: an island centre.
  - × unstable period-1 orbit, R < 0 or R > 1: an X-point.

**What it shows.**

| HH energy E | regular area | period-1 orbits found by the scan |
|---|---|---|
| 1/12 = 0.0833 | 99.5% | 2 loop crossings (stable, R = 0.338); 3 unstable triple (R = −0.130); 2 stable triple (R = 0.169) |
| 1/10 | 91.4% | loop (stable, R = 0.478); 2 unstable triple (R = −0.239) |
| 1/8 | 44.8% | the anticlockwise loop only, crossing at y = −0.372 (stable, R = 0.726) |
| 0.14 | 29.0% | loop (stable, R = 0.895); 2 unstable triple (R = −0.745) |
| 1/6.5 ≈ 0.1538 | 15.3% | 1 unstable triple (R = −1.028) |

- E = 1/12: almost entirely regular. The triple-orbit island is visible: two stable triple centres at
  (0, ±0.204) and three X-points at (−0.120, 0) and (0.211, ±0.278), joined by a thin chaotic separatrix.
- E = 1/10: the separatrix through the triple X-points has become a visible chaotic band.
- E = 1/8: the chaotic sea fills about half the section. The loop island (right), the island around the
  opposite-sense loop (left crescent) and the triple islands remain, with a 5-island chain around the loop.
- E = 0.14 and 0.154: the sea dominates; only the loop island and a thin crescent survive.
- The median Lyapunov exponent in the chaotic sea rises from 0.017 (E = 1/12) to 0.05 (1/8) and 0.10 (0.154);
  see [phase1](../sections/phase1.md) §3.1.

**Caveats.**
- SALI classification is finite-time (t = 2000). Sticky chaotic orbits can look regular; see
  `regular_fraction_hh.png` and folder 08.
- The seed scan is incomplete at high E. It misses symmetric copies and whole families: at E = 1/8 the
  triples and the clockwise loop are not marked, and at E = 0.1538 the loop is not marked, although they exist
  (`periodic_families_hh.png` has the full families from continuation). Missing markers are not missing
  orbits.
- The regular-area numbers here (110², t = 2000) differ slightly from the curve in `regular_fraction_hh.png`
  (60², T = 3000).

---

## regular_fraction_hh.png

**File:** `figures/01_hh_phase_space/regular_fraction_hh.png`.
**Made by:** `scripts/phase1_demo.py`: `.venv/Scripts/python scripts/phase1_demo.py fraction` (redraws in
seconds from `results/regular_fraction_hh.txt` (T = 3000) and `results/regular_fraction_hh_T500.txt`
(T = 500); `--recompute` takes about 15 min).

**What is computed.** HH (numerical orbits). At 14 HH energies from 0.06 to 1/6 − 0.002, a 60 × 60 launch
grid on the section x = 0, p_x > 0, Yoshida-4 with SALI. An orbit is called chaotic if log₁₀ SALI < −8
before time T. The regular fraction is the fraction of the allowed section area classed regular. Two
integration times: T = 500 and T = 3000.

**How to read it.**
- x-axis: HH energy E. y-axis: regular fraction of the section area.
- Black filled circles, solid: T = 3000. Grey open squares, dashed: T = 500.
- Orange band: orbits that look regular at T = 500 but are flagged chaotic by T = 3000 (sticky chaotic
  orbits).
- Blue dashed verticals: the five energies of `chaos_maps_hh.png`. Black dotted vertical: escape energy 1/6.

**What it shows.**
- HH is fully regular below E ≈ 0.08: at T = 3000 chaos first appears between 0.076 and 0.084.
- The regular fraction (T = 3000) is 0.90 at E = 0.100, 0.45 at 0.124, 0.26 at 0.14 and 0.04 at 0.165.
- The T = 500 curve lies above it everywhere chaos exists. The gap is largest, about 0.24, at E ≈ 0.124: a
  quarter of the section is sticky there.

**Caveats.**
- Even T = 3000 is finite-time. The fraction keeps falling slowly with T; see `08_stickiness`.
- 60 × 60 grid: statistical uncertainty of order 1% of the allowed area.

---

## periodic_orbits_hh.png

**File:** `figures/01_hh_phase_space/periodic_orbits_hh.png`.
**Made by:** `scripts/phase1_demo.py`: `.venv/Scripts/python scripts/phase1_demo.py orbits` (seconds; uses
`results/periodic_scan_hh.txt` and `results/periodic_families_hh.txt`).

**What is computed.** HH periodic orbits (numerical). The period-1 orbits of the section map found by the
seed scan at HH energies E = 1/12 (left) and 1/8 (right). Each is integrated over one period and drawn in the
(x, y) plane. Each orbit is assigned to a family (loop, unstable triple, stable triple) by matching its period
to the continuation table behind `periodic_families_hh.png`.

**How to read it.**
- Axes: x, y in HH units, equal scale. Dark grey: zero-velocity curve Φ_HH(x, y) = E. Light grey: the escape
  contour Φ_HH = 1/6 (three lines through the saddles). Dotted vertical: the section plane x = 0.
- Blue: loop orbit. Two copies, clockwise and anticlockwise, which overlap in (x, y). They cross x = 0 with
  p_x > 0 at the top and the bottom respectively.
- Red: the unstable triple, three curved orbits related by the 120° symmetry.
- Green: the stable triple, three straight "line" orbits through the origin. The member along the y-axis
  lies inside the section plane x = 0, so the section search cannot find it; it is drawn from the symmetry.
- Markers on x = 0: where each orbit crosses the section (○ stable, × unstable).
- Legend: the period T and residue R of each family.

**What it shows.**
- At E = 1/12: loop T = 6.135, R = +0.338 (stable); unstable triple T = 6.716, R = −0.130; stable triple
  T = 6.902, R = +0.169.
- The two triples are what HH makes of Toda's resonant torus I = 0, on which every orbit is periodic. HH keeps
  only 3 + 3 of them (Poincaré–Birkhoff); see [phase1](../sections/phase1.md) §1.4.
- At E = 1/8 the seed scan finds only one crossing, of the anticlockwise loop (T = 6.076, R = +0.726).

**Caveats.** The right panel is incomplete. The triples and the clockwise-loop crossing still exist at
E = 1/8 (they are followed by continuation in `periodic_families_hh.png`); the coarse seed grid does not find
them.

---

## periodic_families_hh.png

**File:** `figures/01_hh_phase_space/periodic_families_hh.png`.
**Made by:** `scripts/periodic_families.py`: `.venv/Scripts/python scripts/periodic_families.py` (redraws
in seconds from `results/periodic_families_hh.txt`; `--compute` recomputes the table, 10–20 min).

**What is computed.** HH periodic orbits (numerical). One representative of each period-1 family found at
E = 1/12 is followed by natural-parameter continuation in HH energy E, down to 0.02 and up to 1/6 − 0.001
(steps of about 0.002). At each step: Newton refinement of the fixed point on the section x = 0, p_x > 0, the
period T, and the Greene residue R = (2 − Tr M)/4 of the 2 × 2 monodromy M of the section map.

**How to read it.**
- **Left panel:** R vs E.
  - Green band, 0 < R < 1: stable (elliptic), with a regular island around it.
  - R > 1: reflection-hyperbolic (R crossing 1 is a period-doubling).
  - R < 0: hyperbolic, an X-point.
- **Right panel:** the period T vs E. Dotted line: T = 2π, the small-oscillation limit.
- Colours, both panels: blue loop orbit; red dashed with × the unstable triple; green with squares the stable
  triple.
- Thin grey vertical: E = 1/12, where the families were seeded. Dotted vertical: escape, E = 1/6.

**What it shows.**
- As E → 0 all three families have R → 0 and T → 2π: the 1:1 isotropic oscillator limit, where every orbit is
  periodic.
- Loop orbit: stable up to E ≈ 0.149, where R crosses 1 (period-doubling). R = 0.338 at 1/12, 0.720 at 0.1245,
  1.22 at 0.1657. This is why the loop island breaks up between the E = 0.14 and 0.154 chaos maps.
- Unstable triple: hyperbolic (R < 0) throughout, from −0.130 at 1/12 to −1.32 at 0.1657.
- Stable triple: stable until E ≈ 0.135. Reflection-hyperbolic for 0.135 < E < 0.152 (max R ≈ 1.14 at
  0.145). Stable again until R crosses 0 at E ≈ 0.162. Its period grows rapidly, from 6.90 at 1/12 to 10.08 at
  0.1636, as the line orbit runs up towards the escape saddles.

**Caveats.**
- The last point of the stable-triple family (E = 0.1657: R = 0.835, T = 11.19) is suspect. T jumps by 1.1 in
  one step and R jumps from −0.156 back into the stable band. Continuation near a bifurcation and close to the
  saddle may have stepped onto another branch. Treat it as unverified
  ([phase1](../sections/phase1.md) §4, Caveats).
- Bifurcation energies are located only to the step size (about 0.002). Only period-1 orbits are followed:
  the orbits born at the bifurcations, and higher-period island chains, are not.

---

## `sos_gallery__low.png`, `sos_gallery__high.png`: Toda and HH sections over a range of energies

**Made by.** `.venv/Scripts/python scripts/sos_gallery.py` (~2 min). The layout follows the collaborator's
`sos_energies.png` ([collaborator_comparison.md](../sections/collaborator_comparison.md)).

**What is computed.**
- **Numerical orbits only.** Each row integrates both potentials at the same energy E (Yoshida-4, dt = 0.02,
  t = 1500): left Φ_T with H_Toda = E, right Φ_HH with H_HH = E.
  - `__low`: E = 0.01, 0.05, 1/12, 0.105.
  - `__high`: E = 0.125, 0.145, 0.163.
- **Launches.** About 30 orbits per panel, started on the line p_y = 0 of the section x = 0, p_x > 0 (y across the
  allowed interval) and on a vertical line through its middle.
- **No perturbation theory.** This is plain Toda at the same energy, not the fitted member.

**How to read it.**
- Each orbit has its own colour. The black curve is the boundary of the allowed region on the section.
- **Toda is integrable,** so every orbit draws a curve:
  - closed ovals around the clockwise loop orbit on the right (u > 0);
  - C-shaped arcs on the left (u < 0). These are tori that cut this section in arcs, not closed curves; see
    `09_method_checks/method_checks__crossing.png`.
- **In HH,** scattered dots are chaotic orbits.

**What it shows.**
- At E = 0.01 and 0.05 the two sections are almost identical: HH is Toda to cubic order.
- **The triple-orbit island.** Toda's resonant torus (u = 0) breaks into HH's three-island chain. Two islands are
  visible above and below the axis near y ≈ 0.
- **The chaotic sea grows** from a thin layer at 1/12 to most of the section at 0.145–0.163. Toda's section at
  the same energies stays fully regular.
- **The HH loop island** (right) shrinks and at 0.163 splits into the period-2 pair described in folder 08.

**Caveats.** t = 1500 is short. Sticky orbits can look regular, and thin chains are only partly filled.

## chain_orbits__loop.png, chain_orbits__more.png

**Made by:** `scripts/chain_orbits.py`: `.venv/Scripts/python scripts/chain_orbits.py` (about a minute; periodic orbits from
`results/chain_barrier.txt`).

**What is computed.** HH orbits (numerical) at HH energy E = 0.105, one row per island chain: 1/5 and 1/8 (`__loop`), 2/13 and
the 1/6 chain inside the triple-orbit island (`__more`).
- The chain's stable and unstable q-periodic orbits (Newton-converged).
- An orbit trapped in the chain, launched a quarter of the way from a stable point towards the nearest unstable one.

**How to read it.**
- **Left:** section x = 0, p_x > 0. Grey: HH orbits for context. Blue circles: the stable periodic orbit, i.e. the island
  centres. Red crosses: the unstable one, i.e. the X points. Green: crossings of the trapped orbit, which ring the q islands.
- **Middle:** the stable periodic orbit in the (x, y) plane over one period, coloured by time / period. Blue circles: its q
  upward crossings of x = 0 (the same points as on the left). Red dashed: the unstable periodic orbit. Black: zero-velocity
  curve.
- **Right:** the trapped orbit in (x, y): a thickened copy of the stable orbit.

**What it shows.** A 1/q chain about the loop orbit is a rosette that closes after q section crossings while turning once round
the loop orbit. The 1/6 chain lives inside the triple-orbit island, so its orbit is a narrow band along one symmetry axis.

**Caveat.** One energy only.
