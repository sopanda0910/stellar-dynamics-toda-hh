# Figures 05 — Where Hénon–Heiles' chaos comes from

Folder: `figures/05_origin_of_chaos/`. Physics and method: [toda_to_hh](../sections/toda_to_hh.md) (paths from
Toda to HH, Taylor truncation, the distance test), [harmonics](../sections/harmonics.md) (the angular split of
Δ), [twist](../sections/twist.md) (rotation-number span vs anisotropy; the second-order averaged Hamiltonian).
Conventions: [STYLE.md](STYLE.md).

**The question of this folder.** Toda and HH agree through cubic order, Δ = Φ_HH − Φ_Toda = O(r⁴). Which part of
Δ makes HH chaotic? The figures move continuously between the two potentials and measure the chaos of every
intermediate potential.

**The interpolating potentials** (all 3-fold symmetric; [toda_to_hh](../sections/toda_to_hh.md) §1):
- **Mixing path** Φ_λ = Φ_Toda + λΔ. The mixing strength λ runs from 0 (Toda) to 1 (HH); the *shape* of the
  departure from Toda stays that of HH's Δ, only its size changes.
- **Truncation path** Φ_N = Toda's exponentials expanded to Taylor order N in (x, y). N = ∞ is Toda, N = 3 is
  HH, N = 4 is HH + r⁴/2. Even N are bounded at every energy; odd N have escape saddles (HH at 1/6, N = 5 at
  0.359).
- **Fractional order** Φ_s = Φ_HH + (s − 3)·r⁴/2, s ∈ [3, 4]: HH plus a fraction of Toda's quartic term.
- **Angular channels** Φ_Toda + λ₀D₀ + λ₃D₃ + λ₆D₆₊, the exact split of Δ into its central part D₀ (−r⁴/2 − …),
  its sin 3θ part D₃ (−r⁵/3 sin 3θ − …) and its cos 6θ-and-higher part D₆₊ (+r⁶/45 cos 6θ + …)
  ([harmonics](../sections/harmonics.md) §2).

**Which energy.** In the path figures E is the energy of the potential being integrated (H = p²/2 + Φ = E); a
row or curve "at E" compares all members of a path at that same energy. It is the HH energy only for HH itself
(λ = 1, N = 3, s = 3). In `second_order__*` E is the HH energy.

**Kinds of result** (STYLE.md §1). Every figure except `second_order__*` is **numerical**: SALI chaos maps of
the section (Yoshida-4, 100 × 100 launch points over the allowed region, t = 3000, chaotic if log₁₀ SALI < −8),
or periodic orbits and their residues. The chaotic fraction is the chaotic share of the section's allowed area.
`second_order__*` compare HH (numerical) with **0th order (Toda)**, **1st-order PT** (Toda + h₀) and
**2nd-order PT** (Toda + h₀ + H₂) about plain Toda.

The **surface of section is x = 0, p_x > 0**, plotted in (y, p_y). Commands are run from the repository root.

| Figure | Question |
|---|---|
| `toda_to_hh_maps__mixing.png` | Where on the section does chaos appear as λ goes from Toda to HH? |
| `toda_to_hh_maps__truncation.png` | Is any Taylor truncation N ≥ 4 of Toda chaotic below HH's escape energy? |
| `toda_to_hh_scaling__mixing.png` | How do the chaotic fraction, Lyapunov exponent and stickiness grow with λ? |
| `toda_to_hh_scaling__truncation.png` | Chaotic fraction vs Taylor order N at four energies |
| `toda_to_hh_order__fractional.png` | How much of Toda's r⁴/2 must be added to HH to remove its chaos? |
| `toda_to_hh_order__vs_energy.png` | At what energy does each truncation N become chaotic? |
| `toda_to_hh_order__distance.png` | Is chaos set by the distance from Toda alone? |
| `quartic_comparison.png` | HH vs HH + r⁴/2, side by side |
| `harmonic_channels.png` | Which angular part of Δ makes HH chaotic? |
| `harmonic_channels_maps__toda_plus.png` | Section maps: Toda with one part of Δ switched on |
| `harmonic_channels_maps__hh_minus.png` | Section maps: HH with one part of Δ switched off |
| `twist_test.png` | Is chaos set by the span of rotation numbers or by the size of the anisotropy? |
| `second_order__loop.png` | Does second-order averaging about Toda fix the loop-orbit frequencies? |
| `second_order__triple.png` | Does it fix the libration frequency at the triple-orbit island centre? |

The earlier combined files `toda_to_hh_maps.png`, `toda_to_hh_scaling.png`, `toda_to_hh_order.png`,
`harmonic_channels_maps.png` and `second_order.png` were split into the parts above.

---

## toda_to_hh_maps__mixing.png

**File:** `figures/05_origin_of_chaos/toda_to_hh_maps__mixing.png`.
**Made by:** `scripts/toda_to_hh.py`: `.venv/Scripts/python scripts/toda_to_hh.py --plot-only` (~10 s; reads
`results/toda_to_hh.txt` and the cached maps `results/chaosmap_<pot>_E<E>_n100_T3000.npz`; never integrates).
The same command draws all four `toda_to_hh_maps__*` / `toda_to_hh_scaling__*` files.

**What is computed.** Numerical SALI chaos maps of Φ_λ = Φ_Toda + λΔ at four energies E = 1/12, 0.125, 0.150,
0.163 (all below HH's escape energy 1/6, so every Φ_λ is bound).

**How to read it.** Rows: energy. Columns: λ = 0 (Toda), 0.2, 0.4, 0.5, …, 0.9, 1 (HH). Each panel is the section
x = 0, p_x > 0 with y horizontal and p_y vertical; all panels in one row share axes. Colour is log₁₀ SALI
(colour bar): black/purple below −8 = chaotic, cream ≈ 0 = regular. The number in the corner is the chaotic
fraction ("<1%": non-zero but below 1%).

**What it shows.** Toda and every λ ≤ 0.3 are fully regular. Chaos first appears as thin black threads through
the X-points of the triple-orbit island chain (λ = 0.5 at E = 0.163, λ = 0.6 at E = 0.15) and thickens into a
connected sea that, at λ = 1, is HH's: 0.6%, 57%, 82%, 95% chaotic at the four energies. The first chaotic pixel
appears at λ = 0.85, 0.5, 0.35, 0.4 for E = 1/12, 0.125, 0.15, 0.163.

**Caveats.** The faint orange arcs in regular panels are slowly converging, near-resonant tori with SALI
10⁻³–10⁻² — five decades above the threshold, not chaos. One pixel is ≈ 1.3 × 10⁻⁴ of the section, so layers
thinner than a pixel can be missed and "first chaos" is an upper bound on the onset λ. Finite-time classification:
sticky chaotic orbits that have not left an island edge by t = 3000 count as regular.

## toda_to_hh_maps__truncation.png

**File:** `figures/05_origin_of_chaos/toda_to_hh_maps__truncation.png`. **Made by:** as above.

**What is computed.** Numerical SALI chaos maps of the truncated Toda potentials Φ_N at the same four energies.

**How to read it.** As the mixing figure, with columns N = ∞ (Toda), 10, 8, 7, 6, 5, 4 and N = 3 (HH; the same
map as λ = 1 of the mixing figure).

**What it shows.** Every truncation with N ≥ 4 is regular at all four energies. The only chaotic pixels are N = 5:
2 of ≈ 7500 at E = 0.15 and 4 at E = 0.163 (symmetric ±p_y pairs, a real thin layer). HH plus a single term, r⁴/2
(N = 4), has no chaotic pixel even at E = 0.163, where HH is 95% chaotic.

**Caveats.** As for the mixing maps. At these energies the truncations are only tested below 1/6; their own
onset energies are in `toda_to_hh_order__vs_energy.png`.

## toda_to_hh_scaling__mixing.png

**File:** `figures/05_origin_of_chaos/toda_to_hh_scaling__mixing.png`. **Made by:**
`.venv/Scripts/python scripts/toda_to_hh.py --plot-only`.

**What is computed.** From the mixing-path chaos maps (21 values of λ, step 0.05, four energies): the chaotic
fraction; χ, the median finite-time Lyapunov exponent of the chaotic launch points (maps with ≥ 5 chaotic
points); and a stickiness proxy, the fraction of chaotic launch points that needed more than 40 Lyapunov times
(40/χ) to reach SALI < 10⁻⁸. All numerical.

**How to read it.** Colour and marker = energy (legend in (a)).
- **(a)** chaotic fraction vs λ, linear axes.
- **(b)** the same data as log₁₀(fraction) vs 1/√λ, HH at the left edge, weaker perturbation to the right. For
  chaos confined to thin separatrix layers the near-integrable expectation is fraction ∝ exp(−c/√λ) (the
  resonance libration frequency scales as √λ; see [toda_to_hh](../sections/toda_to_hh.md) §1.5), i.e. a
  straight line here. Zeros are not shown.
- **(c)** χ vs λ: how strongly the sea mixes.
- **(d)** stickiness proxy vs λ. Hollow markers: fewer than 50 chaotic launch points, statistically noisy.

**What it shows.** (a) No chaos for λ ≤ 0.3; above onset a steep, sigmoidal rise (E = 0.163: 1% → 57% between
λ = 0.5 and 0.8), the resonance-overlap regime. λE at onset is roughly constant, 0.05–0.07. (b) The curves are
concave at large λ and roughly straight only in their tails (E = 0.163: slope −6 to −8 per unit 1/√λ over
λ = 0.65–0.4); compatible with the exponential law over 1.5–2 decades, too short to confirm it. (c) χ rises with
λ and E: ≈ 0.011–0.014 near onset, and 0.015, 0.050, 0.097, 0.119 at HH for E = 1/12 … 0.163. (d) 0–0.27 and
noisy; at E = 0.15 and 0.163 it peaks (~0.25) at λ ≈ 0.6–0.8, where the sea is still interleaved with many
islands.

**Caveats.** Fractions near 10⁻⁴–10⁻³ are 1–10 pixels and non-monotonic. χ is a finite-time median at t = 3000;
weakly chaotic orbits with χ ≲ 0.006 cannot reach the SALI threshold by t = 3000 at all. The proxy in (d) uses
one χ (the median) per map.

## toda_to_hh_scaling__truncation.png

**File:** `figures/05_origin_of_chaos/toda_to_hh_scaling__truncation.png`. **Made by:** as above.

**What is computed.** Chaotic fraction of the truncation-path maps (N = ∞, 10, 8, 7, 6, 5, 4, 3) at the four
energies. Numerical.

**How to read it.** x: Taylor order N, Toda at the left, HH (N = 3) at the right, matching the direction of the
mixing figure. y: chaotic fraction on a log axis; the grey band at the bottom means exactly 0. Colour = energy.

**What it shows.** All N ≥ 4 at exactly 0 except N = 5 at E = 0.15 and 0.163 (2–4 pixels, ≈ 3–5 × 10⁻⁴); the
jump to HH's 0.6–95% happens entirely between N = 4 and N = 3.

**Caveats.** The Lyapunov-exponent panel of the old combined figure was dropped: only N = 3 (HH) has a chaotic sea
at these energies, and its χ is the λ = 1 point of the mixing figure's panel (c).

## toda_to_hh_order__fractional.png

**File:** `figures/05_origin_of_chaos/toda_to_hh_order__fractional.png`.
**Made by:** `scripts/truncation_onset.py`: `.venv/Scripts/python scripts/truncation_onset.py --plot-only`
(seconds; reads `results/truncation_onset.txt`). The same command draws all three `toda_to_hh_order__*` files.

**What is computed.** Chaotic fraction of Φ_s = Φ_HH + (s − 3)·r⁴/2 for s = 3.0, 3.1, …, 4.0 at E = 0.125, 0.15,
0.163. Numerical (SALI maps).

**How to read it.** x: s; s = 3 is HH, s = 4 is the N = 4 truncation HH + r⁴/2. y: chaotic fraction. Colour =
energy.

**What it shows.** Adding 10% of r⁴/2 (s = 3.1) removes a third (E ≥ 0.15) to three quarters (E = 0.125) of the
chaos; 20% leaves 1–18%; s ≥ 3.4 has no chaotic pixel at any of the three energies. A small *central* addition
is enough. The reason (it cancels the precession HH's cubic anisotropy causes, shrinking the span of rotation
numbers) is tested in `twist_test.png`; see [twist](../sections/twist.md) §3.

**Caveats.** Only three energies and 0.1 steps in s; the threshold s is bracketed, not measured.

## toda_to_hh_order__vs_energy.png

**File:** `figures/05_origin_of_chaos/toda_to_hh_order__vs_energy.png`. **Made by:** as above.

**What is computed.** Chaotic fraction vs energy for truncation orders N = 3 (HH), 4, 5, 6, 8, up to E = 1.5,
where the bounded truncations are still bound. Numerical.

**How to read it.** x: energy of Φ_N (log axis). y: chaotic fraction. Colour = N (legend; "escapes" = odd N with
an escape saddle). Dotted vertical lines: escape energies of HH (1/6) and N = 5 (0.359).

**What it shows.** HH (N = 3) is chaotic from below E = 1/12. N = 4 stays regular up to E = 1 (one pixel at
E = 0.75). N = 5 turns chaotic between E = 0.163 and 0.2 (18% at 0.25, 73% at 0.35). The even orders N = 6, 8 turn
chaotic only at high energy (onset 0.3–0.45 and 0.3–0.6), where their anisotropic cos 6θ leading term dominates.
So "chaos onset rises with N" holds within each parity class, and N = 4 is the exception that sits above all.

**Caveats.** Coarse energy grids (4–7 energies per N); onsets are brackets. A few maps at high E were made with a
larger escape radius than the low-E ones (irrelevant below the escape energies).

## toda_to_hh_order__distance.png

**File:** `figures/05_origin_of_chaos/toda_to_hh_order__distance.png`. **Made by:** as above.

**What is computed.** For every (potential, energy) of the three paths: the chaotic fraction (numerical) against
δ = max |Φ − Φ_Toda| / E on the equipotential Φ = E, a single size measure of the departure from Toda.

**How to read it.** Log–log axes; the grey band at the bottom is exactly zero chaos (hollow symbols). Grey
circles: mixing path (E ≤ 0.163). Purple triangles: fractional order (E = 0.125–0.163). Squares, coloured by N
as in the energy figure: truncations at all their energies (black = HH). If chaos depended on δ alone, all points
would fall on one curve.

**What it shows.** The mixing and fractional-order points, whose departure from Toda has HH's shape, collapse
onto one curve: no chaos for δ ≲ 0.13–0.2, about 50% at δ ≈ 0.5, → 1 at δ ≈ 1.4. The truncations do not: N = 5,
6, 8 at high E are chaotic at much smaller δ (N = 8, E = 1: δ = 0.13, 36%), while N = 4 is regular up to
δ = 0.46. The *angular content* of the departure matters, not only its size — tested directly in
`harmonic_channels.png`.

**Caveats.** δ is a sup norm on the equipotential; other norms were not tried. The truncation points lie at
higher E than the mixing points, so part of the non-collapse could be an energy effect.

## quartic_comparison.png

**File:** `figures/05_origin_of_chaos/quartic_comparison.png`.
**Made by:** `scripts/quartic_comparison.py`: `.venv/Scripts/python scripts/quartic_comparison.py` (seconds;
uses the chaos maps cached by `truncation_onset.py` and `results/truncation_onset.txt`; integrates only if a
cache is missing).

**What is computed.** Numerical SALI chaos maps of HH and of HH + r⁴/2 (the N = 4 truncation) at E = 0.125, 0.15,
0.163, and the chaotic fraction of both vs energy.

**How to read it.** Left block: top row HH, bottom row HH + r⁴/2, one column per energy; axes of the section
x = 0, p_x > 0 (y, p_y), shared within a column; colour = log₁₀ SALI (black = chaotic). Panel titles give the
chaotic fraction. Right: chaotic fraction vs energy of the potential (log axis) for both; grey vertical lines mark
the three map energies, the dotted line HH's escape energy 1/6.

**What it shows.** One extra term removes the chaos: HH is 57%, 82%, 95% chaotic at the three energies, HH + r⁴/2
0%. HH + r⁴/2 stays at 0 up to E = 1 apart from a single pixel (1.3 × 10⁻⁴) at E = 0.75.

**Caveats.** As for all chaos maps: 100² grid, t = 3000. This figure duplicates data from
`toda_to_hh_maps__truncation.png` and `toda_to_hh_order__vs_energy.png`; it is the stand-alone version of the
argument.

## harmonic_channels.png

**File:** `figures/05_origin_of_chaos/harmonic_channels.png`.
**Made by:** `scripts/harmonic_channels.py`: `.venv/Scripts/python scripts/harmonic_channels.py --plot` (~10 s;
reads `results/harmonic_channels.txt` and the cached maps). Without `--plot` it recomputes all maps (~3 h). The
same command draws both `harmonic_channels_maps__*` files.

**What is computed.** Chaotic fraction (numerical SALI maps) of Φ_Toda + λ₀D₀ + λ₃D₃ + λ₆D₆₊ along six paths, at
E = 1/12, 0.125, 0.15. Potentials whose escape saddle lies below 1.02·E are not computed.

**How to read it.** Columns: the channel being varied — central part D₀, sin 3θ part D₃, cos 6θ-and-higher part
D₆₊ (definitions above and in [harmonics](../sections/harmonics.md) §2).
- **Top row, "switch on in Toda":** that channel at strength λ, the other two at 0. λ = 0 is Toda.
- **Bottom row, "switch off in HH":** that channel at strength λ, the other two at 1. λ = 1 is HH; λ = 0 means
  that part of HH is replaced by Toda's.
Colour/marker = energy (legend below). × below zero: the potential is unbound at that energy (staggered by
energy so they stay distinguishable).

**What it shows.**
- **The central channel controls the chaos.** Replacing a quarter of HH's central part by Toda's (λ₀ = 0.75,
  bottom left) removes all detectable chaos at every energy, including E = 0.15 where HH is 82% chaotic.
- **The anisotropic channels alone never create chaos in Toda** (top middle, top right: 0 everywhere).
- Weakening Toda's confinement while keeping Toda's strong anisotropy *does* make chaos (top left: 14% at E = 1/12,
  32% at 0.125) before the potential unbinds; giving HH back part of Toda's sin 3θ anisotropy raises its chaos
  (bottom middle, E = 1/12: 0.6% → 58%).
- **The 6-fold-and-higher harmonics are secondary:** removing them from HH lowers the chaos (57% → 40% at
  E = 0.125) but does not remove it.

**Caveats.** "No chaos" means none detected on a 100² grid by t = 3000. Only three energies and four λ values
per path; onsets are bracketed. The escape test searches only the symmetry axes. HH with its sin 3θ part reduced
is unbound at E ≥ 0.125, so that channel can be scanned only at E = 1/12.

## harmonic_channels_maps__toda_plus.png

**File:** `figures/05_origin_of_chaos/harmonic_channels_maps__toda_plus.png`. **Made by:**
`.venv/Scripts/python scripts/harmonic_channels.py --plot`.

**What is computed.** The SALI section maps behind the top row of `harmonic_channels.png`.

**How to read it.** Rows: E = 1/12, 0.125, 0.15. Columns: Toda; Toda + ½D₀ (Toda's anisotropy with weakened
confinement — the full D₀ swap is unbound at all three energies); Toda + D₃ (Toda with HH's 3-fold anisotropy
r³/3 sin 3θ); Toda + D₆₊ (Toda without its 6-fold-and-higher harmonics). Section x = 0, p_x > 0, y horizontal,
p_y vertical; colour = log₁₀ SALI; corner = chaotic fraction. An empty panel marks an unbound potential, with its
escape energy.

**What it shows.** Only weakening Toda's confinement creates chaos (32% at E = 0.125, in the same X-point
geometry as HH's sea). Changing Toda's angular content alone leaves every map regular.

**Caveats.** As for `harmonic_channels.png`.

## harmonic_channels_maps__hh_minus.png

**File:** `figures/05_origin_of_chaos/harmonic_channels_maps__hh_minus.png`. **Made by:** as above.

**What is computed.** The SALI section maps behind the bottom row of `harmonic_channels.png`.

**How to read it.** As above. Columns: HH − D₀ (Toda's central part with HH's anisotropy, the combination (0,1,1));
HH − D₆₊ (HH plus Toda's 6-fold-and-higher harmonics); HH.

**What it shows.** HH − D₀ has no chaotic pixel at any of the three energies (HH: 0.6%, 57%, 82%). HH − D₆₊ keeps
most of HH's sea (0.2%, 40%, 69%).

**Caveats.** As for `harmonic_channels.png`. HH − D₀ is not integrable; it has no *detectable* chaos.

## twist_test.png

**File:** `figures/05_origin_of_chaos/twist_test.png`.
**Made by:** `scripts/twist_test.py`: `.venv/Scripts/python scripts/twist_test.py --plot` (seconds; reads
`results/twist_test.txt`). Without `--plot` it recomputes the loop orbits and ε (~3 min, 14 processes; needs the
cached chaos maps).

**What is computed.** For 96 (potential, energy) pairs — HH + βr⁴/2 (β = 0 … 1), all angular-channel potentials,
and Toda, at E = 1/12, 0.125, 0.15, 0.163 — three numerical quantities:
- the chaotic fraction (SALI map);
- ρ_loop, the rotation number per section crossing about the loop orbit, from the loop orbit's Greene residue
  R = sin²(πρ). ρ_loop is the span [0, ρ_loop] of section rotation numbers across the 1:1 torus family. Loop
  orbits that have period-doubled (R > 1) are plotted at ρ = 1/2;
- the anisotropy ε = max |Φ − ⟨Φ⟩_θ| / E over the allowed region (size of the angle-dependent part).

**How to read it.** Each point is one potential at one energy; marker = family (legend), colour = energy (colour
bar). y: chaotic fraction, log axis; grey band = exactly 0. (a) against ρ_loop, with the 1/5, 1/4, 1/3
resonances marked. (b) against ε.

**What it shows.** (a) A threshold in ρ_loop: no potential with ρ_loop < 0.19 has a chaotic fraction above 10⁻³,
and every potential with ρ_loop > 0.27 has more than 9%; in between (around 1/5 and 1/4) the chaos ranges from 0
to 58%. HH has a large span (0.198 at E = 1/12, 0.325 at 0.125); Toda a small one (0.083–0.132). Adding r⁴/2 to HH
shrinks it steadily. (b) ε alone does not order the points: Toda has ε = 0.40–0.67 and no chaos. So chaos needs
low-order resonances inside the frequency span, plus enough anisotropy to make them wide. Toda's quartic term
cancels most of the precession its cubic anisotropy causes; HH lacks it ([twist](../sections/twist.md) §3).

**Caveats.** A correlation across many potentials, not a single-parameter experiment. Within the band 0.19–0.27
the chaos also depends on ε. Finite-time chaos maps as above.

## second_order__loop.png

**File:** `figures/05_origin_of_chaos/second_order__loop.png`.
**Made by:** `scripts/second_order.py`: `.venv/Scripts/python scripts/second_order.py` (~2 min; there is no
redraw-only mode — it rebuilds H₂ from `results/resonance_rows.pkl` and rewrites `results/second_order.txt` and
`results/second_order_triple.txt`). Draws both `second_order__*` files.

**What is computed.** The averaged Hamiltonian of **plain Toda** (not the structural member),
H̄(J) = H_T(J) + h₀(J) + H₂(J), where h₀ is the first-order average of Δ over the Toda torus and H₂ the
second-order average ([twist](../sections/twist.md) §4.2). H̄ depends on the actions only, so it is exactly
integrable. Its frequencies give the rotation number about the loop orbit, ρ = Ω₂/(Ω₁ + Ω₂), at
0th order (H_T), 1st order (+h₀) and 2nd order (+h₀ + H₂). Compared with HH (numerical): the loop orbit's residue
in (a), and rotation numbers measured on HH orbits launched along the line p_y = 0 in (b, c)
(`results/loop_chains_E*.npz`). Energies are HH energies.

**How to read it.** (a) ρ of the loop orbit vs HH energy E: black = HH, blue dotted = 0th order, red dashed = 1st
order, green solid = 2nd order. (b, c) Rotation-number profile across the loop side at E = 0.105 and 0.125: x is
the launch point's y on the line p_y = 0 of the section, from the X point of the triple-orbit chain (left) to the
loop orbit (right); y is the rotation number about the loop orbit. Black dots: HH orbits (the flat steps are
resonant island chains, the scatter at the left is the chaotic layer). Lines: the three orders.

**What it shows.** Second order halves the first-order error in the loop rotation number at every energy:
HH 0.198 / 0.258 / 0.325 at E = 1/12 / 0.105 / 0.125 against 0.172 / 0.211 / 0.244 (1st order) and
0.188 / 0.235 / 0.279 (2nd order); Toda alone gives 0.083 / 0.098 / 0.111. The profiles move toward HH's
everywhere, but a gap growing with E remains (−14% at E = 0.125, −25% at 0.145).

**Caveats.** This is plain Toda with harmonics k₁ ≤ 3, an earlier stage than the structural member of folder 06.
ρ_loop of the references is extrapolated from u ∈ [0.9, 0.97] to u = 1. The 2nd-order profile in (b, c) is placed
on the line through the 1st-order torus position at the same Toda u; the second-order shift of torus positions is
not included. Resonant terms are left out of H₂.

## second_order__triple.png

**File:** `figures/05_origin_of_chaos/second_order__triple.png`. **Made by:** as above.

**What is computed.** The libration rotation number at the centre of the triple-orbit island. Theory: the
pendulum model of the (0, 3) resonance on the resonant Toda torus (u = 0), ρ = √(2G |h₍₀,₃₎|) / Ω̄₁, with the
twist G = K·∂²H̄/∂J²·K from H̄ at 0th, 1st or 2nd order (the resonance amplitude h₍₀,₃₎ is first order in all
three). HH (numerical): ρ from the stable triple orbit's residue, ρ = arcsin(√R)/π.

**How to read it.** x: HH energy E. y: rotation number about the stable triple orbit. Black: HH. Coloured: the
pendulum with each order's twist (line styles as in `second_order__loop.png`).

**What it shows.** Second order barely helps: it changes G by only 3–7% (36.9 → 39.1 at E = 1/12), and the
predicted ρ stays far below HH's (0.087 vs 0.135 at E = 1/12, 0.149 vs 0.341 at 0.125). The missing piece is not
twist; it is the second-order correction to the resonance amplitude itself, treated later as C₍₀,₃₎
([better_reference](../sections/better_reference.md) §6). The HH point at E = 0.145 is plotted at ρ = 1/2: its
residue has reached R ≥ 1 there (the orbit is at or past its stability limit), so ρ is clipped.

**Caveats.** Plain Toda, k₁ ≤ 3. The ratio HH/prediction extrapolates to ≈ 1 as E → 0, so the first-order theory
is right in the limit.
