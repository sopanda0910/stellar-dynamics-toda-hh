# Figures 04 — Toda perturbation theory vs the oscillator normal form

These figures put **first-order Toda perturbation theory** head to head with the standard theory for HH: the
**oscillator normal form** (Birkhoff–Gustavson perturbation theory about the 1:1 harmonic oscillator,
truncated at polynomial order N = 4, 6, 8, 10). There are three tests:
1. How well each theory's approximate second integral is conserved (`compare_integrals_*`).
2. Periodic orbits, their stability, and the triple-orbit island (`stability_compare`).
3. The weak island chains around the loop orbit (`loop_chains`).

Physics, method and full tables: [docs/sections/head_to_head.md](../sections/head_to_head.md):
- §1: the two theories;
- §2–4: the three tests;
- §5: the verdict.

The pendulum model of the Toda side is in [toda_phase3.md](../sections/toda_phase3.md) §1.9 and folder 03.

Conventions used in every figure here:
- **Section.** x = 0, p_x > 0, in (y, p_y).
- **E** is the HH energy.
- "Toda" means **plain Toda** (a = κ = 1), so all quantities are in HH units.
- The one exception is the green "structural member" curve in `compare_integrals_fraction.png`. It uses the
  per-energy fitted member κΦ_T(a x) ([better_reference.md](../sections/better_reference.md)).

Redraw everything in this folder (no recomputation):

```
.venv/Scripts/python scripts/compare_integrals.py --plot    # ~30 s: three figures, 7 files
.venv/Scripts/python scripts/stability_compare.py --plot    # seconds
.venv/Scripts/python scripts/loop_chains.py --plot          # seconds; rewrites results/loop_chains.txt identically
```

`stability_compare.py --plot` reads `islands_compare.txt`, `islands_phase.txt` and `loop_rotation.txt` from
folder 03's scripts.

---

## compare_integrals_fraction.png

**File / made by.**
- File: `figures/04_toda_vs_oscillator/compare_integrals_fraction.png`.
- Made by `scripts/compare_integrals.py` (`plot_fraction`): `.venv/Scripts/python scripts/compare_integrals.py --plot`.
- It reads `results/compare_integrals.txt`.
- Without `--plot` the script re-integrates the orbits (~6.5 min). It never rebuilds the Toda node tables
  (`toda_section_nodes.py`, ~54 min, cached).

**What is computed.**
- **Orbits.** Numerical HH orbits are launched on a 70×70 grid of the section and integrated for T = 600
  (Yoshida-4).
- **Scored integrals.** Each candidate second integral F is evaluated at every section crossing:
  - oscillator normal form G_N, N = 4, 6, 8, 10;
  - 0th order (plain Toda): the fast action J₁;
  - 1st-order PT (plain Toda): J₁′ = J₁ + Σ k₁h_k/(k·Ω);
  - 1st-order PT (structural member): J₁′ of the fitted member;
  - Hénon's Toda integral I: also zeroth order, shown for reference.
- **Spread** = std of F along one orbit ÷ spread of its orbit means between tori (0.5–99.5% range over regular
  orbits). So 0.01 means F wobbles along an orbit by 1% of its spread across the family of tori.
- Only orbits that are **regular** by SALI (log₁₀ SALI > −8 at t = 3000) are scored.

**How to read it.**
- **(a)** Median spread over regular orbits, log scale. Lower is better. Under each tick: the regular fraction of
  the section.
- **(b)–(d)** Fraction of regular orbits "captured", i.e. with spread below 0.03, 0.01, 0.003. Higher is better.
- **Lines:**
  - oscillator orders: blue dashed (darker = higher N);
  - 0th-order Toda J₁: light red;
  - 1st-order plain Toda J₁′: thick dark red;
  - structural member: thick green;
  - Hénon's I: grey dotted.

**What it shows.** Median spread:

| integral | E = 1/12 | 0.105 | 0.125 | 0.145 | 0.163 |
|---|---|---|---|---|---|
| oscillator N = 4 | 0.20 | 0.22 | 0.21 | 0.23 | 0.14 |
| oscillator N = 6 | 0.042 | 0.060 | 0.070 | 0.083 | 0.056 |
| oscillator N = 8 | 0.018 | 0.031 | 0.034 | 0.036 | 0.017 |
| oscillator N = 10 | 0.009 | 0.026 | 0.034 | 0.055 | 0.023 |
| 0th order J₁ | 0.35 | 0.26 | 0.19 | 0.12 | 0.40 |
| 1st-order PT J₁′ (plain Toda) | 0.057 | 0.069 | 0.067 | 0.064 | 0.18 |
| 1st-order PT J₁′ (structural member) | 0.014 | 0.025 | 0.029 | 0.044 | 0.053 |
| Hénon's I | 0.044 | 0.056 | 0.052 | 0.046 | 0.046 |

- **Plain first-order Toda ≈ oscillator N = 6.** It is 2–4× worse than N = 8–10 and 3× better than N = 4.
- **The structural member's first order** roughly ties N = 8. At E = 1/12 it captures 100% of regular orbits at
  0.03.
- **The oscillator series is asymptotic.** N = 10 beats N = 8 at E = 1/12 but not at E ≥ 0.125.

**Caveats.**
- Scores depend on T = 600 and the grid.
- Sticky orbits counted as regular by SALI inflate the spreads.
- At E = 0.163 only 5% of the section is regular, so the statistics are thin.
- The Toda J₁ and J₁′ are interpolated from ~2000 exact tori per energy. The interpolation error is negligible
  for the medians but grows near the energy boundary.

---

## compare_integrals_maps__E0.083.png, __E0.105, __E0.125, __E0.145, __E0.163

**File / made by.**
- Files: `figures/04_toda_vs_oscillator/compare_integrals_maps__E<E>.png`, one per HH energy.
- Made by `plot_maps`, with the same command as above.
- They read `results/compare_integrals_data.npz`.
- These replace the earlier single 5 × 7 panel `compare_integrals_maps.png`.

**What is computed.** The same per-orbit spread as in the fraction figure, shown pixel by pixel. Each pixel is
one numerical HH orbit, launched at that point of the section.

**How to read it.** Each file has eight panels.
- **Top row:** oscillator normal form, N = 4, 6, 8, 10.
- **Bottom row:** the Toda-based integrals:
  - 0th order J₁;
  - Hénon's I;
  - 1st-order PT J₁′ (plain Toda);
  - 1st-order PT J₁′ (structural member).
- **Colour:** log₁₀ spread. Yellow is conserved to ~1e-4; purple means F varies along the orbit as much as between
  tori.
- **Red contour:** the edge of HH's chaotic region (SALI). Inside it the colour means nothing.
- **White:** outside the energy surface.

**What it shows.**
- **Triple-orbit islands**, at (y, p_y) ≈ (0, ±0.2):
  - they are bright for every integral;
  - zeroth-order J₁ is the best conserved integral there at E = 0.105 and 0.125, with spreads ~1e-4;
  - the reason: J₁ *is* the action of the (0,3)-resonant Toda normal form.
- **Around the loop orbit** (the right-hand oval):
  - J₁ is purple, because it barely varies between those tori;
  - first-order J₁′ is much better, and the structural member better still.
- **The crescent at the left edge** (orbits near the other loop orbit): the oscillator orders do well there.

**Caveats.** As for the fraction figure. Colours inside the red contour (chaotic orbits) are not meaningful.

---

## compare_integrals_sections.png

**File / made by.**
- File: `figures/04_toda_vs_oscillator/compare_integrals_sections.png`.
- Made by `plot_sections`, with the same command as above. It rebuilds G₈ and the J₁′ interpolant.

**What is computed.**
- An integral's level curves on the section are the invariant curves its theory predicts.
- At E = 1/12 (top row) and E = 0.125 (bottom row), it draws 30 equally spaced level curves of:
  - the oscillator normal form G₈ (blue);
  - plain-Toda first-order J₁′ (red).
- Both are drawn over the numerical HH section (black points of every 37th launched orbit).

**How to read it.**
- Left: G₈ over HH. Middle: J₁′ over HH. Right: HH alone.
- Only the shapes matter. The level values carry no meaning, so there is no colour bar.

**What it shows.**
- **E = 1/12:** both theories reproduce the loop ovals and the triple islands.
- **E = 0.125:** J₁′ places the separatrix structure near the right-hand oval differently from HH. G₈ follows HH's
  curves more closely.

**Caveats.**
- The jagged red contours at the right edge come from interpolating J₁′ near the zero-velocity curve.
- An integrable theory cannot show the chaotic layer; its curves continue straight through it.

---

## stability_compare.png

**File / made by.**
- File: `figures/04_toda_vs_oscillator/stability_compare.png`.
- Made by `scripts/stability_compare.py`: `.venv/Scripts/python scripts/stability_compare.py --plot`.
- It reads `results/stability_compare.txt`, `results/stability_toda_pendulum.txt`,
  `results/periodic_families_hh.txt`, `islands_compare.txt`, `islands_phase.txt` and `loop_rotation.txt`.
- Without `--plot` it recomputes all N × E periodic orbits in a process pool.

**What is computed.**
- **HH periodic orbit (numerical).** Newton-continued loop, stable triple and unstable triple families, with Greene
  residues R = (2 − Tr M)/4. The island width comes from the separatrix (as in folder 03).
- **Oscillator normal form, order N.**
  - Periodic orbits of the integrable normal form K_N, found by Newton in normal-form coordinates. Residues are
    invariant under the change of coordinates, so they are compared directly with HH's.
  - The island edges and X point come from the level sets and saddle of G_N on the HH section.
- **1st-order PT (Toda).** The (0,3) pendulum: libration frequency ν = √(2G|h|).
  - Stable triple: R = sin²(πν/Ω̄₁).
  - Unstable triple: R = −sinh²(πν/Ω̄₁).
  - Period: 2π/Ω̄₁.
  - Loop orbit (panel a): R = sin²(πρ), with ρ from the first-order frequencies.
  - Island width: the pendulum with the resonance phase.
- **0th order (Toda), panel (e) only.** The X point is the point of the resonant torus I = 0 on p_y = 0.

**How to read it.**
- **Residues:**
  - (a) loop orbit;
  - (b) stable triple orbit (island centre);
  - (c) unstable triple orbit (X point), on a symlog axis that is linear for |R| < 0.01.
- **Grey bands:** the orbit is unstable there (R < 0 hyperbolic; R > 1 inverse hyperbolic, i.e. after a
  period-doubling).
- **Island geometry and period:**
  - (d) width Δp_y of the triple-orbit island on y = 0;
  - (e) y of the X point on p_y = 0;
  - (f) period of the stable triple orbit.
- **Line key:**
  - black: HH;
  - blue: oscillator orders (darker and longer dashes = higher N);
  - red triangles: 1st-order PT;
  - red dotted crosses: 0th-order Toda X point.

**What it shows.**

| quantity | oscillator N = 8–10 | Toda, 1st-order PT |
|---|---|---|
| loop residue | tracks HH to E ≈ 0.11, then low | low; ρ 25% off at E = 0.125 |
| stable-triple residue | tracks HH, slightly low | low: R = 0.17 vs HH 0.77 at E = 0.125 |
| unstable-triple residue | almost exact | \|R\| too small: −0.20 vs −0.51 at E = 0.125 |
| island width | N = 10 within 2% to E = 0.105 | −3 to −8% to E = 0.105, +8% at 0.125 |
| X point | N = 8: 0% at 1/12, −5% at 0.125 | 0th order: −7% to −27% |
| stable-triple period | close | 4% short at 1/12, 17% at 0.145 |

- **Toda gets the island width but not stability.** The width scales as √(|h|/G); the libration frequency
  scales as √(G|h|), so the error in the unconverged twist G compounds there
  ([head_to_head.md](../sections/head_to_head.md) §3).
- **N = 4** has no isolated triple orbits: R ≡ 0, shown as sporadic dotted points.
- **N = 6** turns the stable triple orbit into a saddle. Its island edges exist only for E ≤ 0.095, far below HH.
- **N = 10 is worse than N = 8** above E ≈ 0.12: the oscillator series is asymptotic.

**Caveats.**
- The pendulum residues use the linearised libration of a single resonance.
- The X point on the Toda side is zeroth order.
- The HH width at E = 0.145 is the remnant of an island that broke up at E ≈ 0.135, where HH's stable triple orbit
  period-doubles: R crosses 1 in (b).

---

## loop_chains.png

**File / made by.**
- File: `figures/04_toda_vs_oscillator/loop_chains.png`.
- Made by `scripts/loop_chains.py`: `.venv/Scripts/python scripts/loop_chains.py --plot`.
- It reads `results/loop_chains_E*.npz` and `resonances_E*.npz`, and rewrites `results/loop_chains.txt` with the
  same numbers.
- Without `--plot` it integrates 900 orbits × T = 15000 per energy.

**What is computed.**
- **HH (numerical).** Orbits are launched along the line p_y = 0, from just outside the X point to the loop orbit.
  For each, ρ = (mean angle turned about the loop fixed point per section crossing)/2π.
  - **Island chains** are plateaus where ρ is locked at 1/q (q = 3…8).
  - A line passing through a chain's X points shows a **jump** of ρ across 1/q instead.
- **Toda.** Each point of the line is mapped to its Toda torus, giving ρ = Ω₂/(Ω₁ + Ω₂) from:
  - bare Ω (0th order);
  - Ω̄ = Ω + ∂h₀/∂J (1st-order PT).
- **Toda chains.** A first-order resonance K = (1, k₂) is a chain at ρ = 1/(1 − k₂):
  - (1,−4) is ρ = 1/5;
  - (1,−7) is ρ = 1/8.
  - Each is drawn at its centre, with its pendulum width mapped to y.
- **The oscillator normal form** is integrable with only the 1:1 resonance kept. It predicts **no** chains here, so
  it has no curve.

**How to read it.** One panel per HH energy (0.105, 0.125, 0.145).
- x axis: y along p_y = 0. The X point is at the left, the loop orbit at the right.
- Black dots: HH ρ, one per orbit. The scatter at the left is chaotic orbits, where ρ is undefined.
- Blue dotted: 0th order. Red dashed: 1st-order PT.
- Grey bands, labelled 1/q at the top: HH chains the line passes through.
- Salmon bands with a red ▼: the first-order Toda chain (centre and pendulum width). The 1/8 band at 0.145 is too
  thin to see.
- Grey dotted horizontal lines: ρ = 1/q of each Toda resonance.
- Arrows: the HH ρ-jump across 1/5 (0.105, 0.125), or where HH crosses 1/8 at the edge of the chaotic sea (0.145).

**What it shows.**
- **Misplacement.** Toda puts the 1/5 chain much nearer the loop orbit than HH has it:

  | HH energy E | HH (y) | Toda (y) |
  |---|---|---|
  | 0.105 | 0.066 | 0.228 |
  | 0.125 | −0.011 | 0.141 |

  This is because its first-order loop ρ is too low: the red curve lies below the black.
- **Width.** Toda's ρ-gaps are 6–7× smaller than HH's jumps:

  | HH energy E | HH ρ-gap | Toda ρ-gap |
  |---|---|---|
  | 0.105 | 6.5e-3 | 9.5e-4 |
  | 0.125 | 3.2e-2 | 5.0e-3 |

- **Chains first order cannot produce:**
  - 1/4 and 1/6: their harmonics (1,−3), (1,−5) vanish by the 3-fold symmetry. Only k₂ ≡ 2 (mod 3) survives for
    k₁ = 1.
  - a wide 1/8 chain at 0.105 and 0.125: |h_(1,−7)| is below the 1e-9 cut there.
- **Neither theory does well here**, but Toda has the right mechanism and the oscillator form has none.

**Caveats.**
- The HH ρ-gap is meaningful only where the line crosses a chain cleanly through its X points. At E ≥ 0.125 the
  jumps border or sit inside the chaotic sea.
- At E = 0.105 the jump is measured through X points and understates HH's width about 6×. Through the island
  centres Toda is ~40× too narrow ([better_reference.md](../sections/better_reference.md) §6.2;
  [head_to_head.md](../sections/head_to_head.md) §4).
