# Figures 08 — Stickiness, Poisson counts and real-space orbits in HH's chaotic sea

Folder: `figures/08_stickiness/`. Physics and method: [stickiness](../sections/stickiness.md) (§1 cantori and
stickiness, §2 the data, §3 trapping times, §4 attribution to islands, §5 Poisson counts, §6 real-space orbits,
§7 caveats). Conventions: [STYLE.md](STYLE.md).

**The question of this folder.** Above E ≈ 0.1 HH's section is a chaotic sea with regular islands in it. Does a
chaotic orbit wander through the sea freely, or does it get stuck near island edges (stickiness, through the
leaky barriers left by broken KAM tori — cantori)? Does stickiness fade as the sea grows with energy?

**Everything here is numerical Hénon–Heiles** (STYLE.md §1); no perturbation theory. E is the **HH energy**.
Data per energy E = 0.105, 0.115, …, 0.155, 0.163 (`scripts/make_data.py E`, ~13 min each, already run):
- a SALI chaos map of the section on a 120 × 120 grid to t = 3000 (Yoshida-4; chaotic if log₁₀ SALI < −8);
  its largest connected chaotic cluster is the **main sea**, everything else in the allowed region (regular
  islands and detached chaotic layers) counts as **islands**;
- 16 chaotic orbits launched deep in the sea, each integrated to t = 10⁵ (≈ 15,000 section crossings each),
  recording every crossing of the section (`results/longorbits_hh_E<E>.npz`).

**Definitions used throughout** ([stickiness](../sections/stickiness.md) §3.1):
- **Core** of the sea: the half of the sea's pixels farthest from any island.
- **Trap (excursion)**: a maximal run of consecutive section crossings outside the core. Its **trapping time τ**
  runs from the last core crossing before it to the first after it. A **long trap** has τ > 300 (≈ 50 orbital
  periods, 10–35 Lyapunov times).
- **Lyapunov time** 1/λ, with λ the median finite-time Lyapunov exponent of the sea's pixels in the chaos map.

The **surface of section is x = 0, p_x > 0**, plotted in (y, p_y). All redraws read saved data only. Commands are
run from the repository root.

| Figure | Question |
|---|---|
| `stickiness__trapping.png` | Are trapping times power-law distributed? Does stickiness fall as E grows? |
| `stickiness__lyapunov.png` | How fast is the sea's chaos, and how long do sticky launch points hide it? |
| `sticky_zones.png` | Where on the section do long traps happen? |
| `sticky_attribution.png` | Which islands cause the rise in stickiness at E = 0.163? |
| `poisson_summary.png` | Do a chaotic orbit's section crossings fill the sea like a Poisson process? |
| `poisson_maps.png` | Where in the sea is it not Poisson? |
| `orbit_gallery_E0.125__regular.png`, `orbit_gallery_E0.155__regular.png` | What do island (regular) orbits look like in real space? |
| `orbit_gallery_E0.125__chaotic.png`, `orbit_gallery_E0.155__chaotic.png` | What do sticky and fully chaotic orbits look like? |

The earlier combined files `stickiness.png`, `orbit_gallery_E0.125.png` and `orbit_gallery_E0.155.png` were split
into the parts above.

---

## stickiness__trapping.png

**File:** `figures/08_stickiness/stickiness__trapping.png`.
**Made by:** `scripts/stickiness.py`: `.venv/Scripts/python scripts/stickiness.py` (< 1 min; reads
`results/longorbits_hh_E*.npz` and the cached chaos maps; rewrites `results/stickiness.txt`). Draws both
`stickiness__*` files and `sticky_zones.png`.

**What is computed.** For each HH energy: the distribution of trapping times τ over all excursions of the 16 long
orbits; its tail exponent γ for τ > 300 (maximum-likelihood/Hill estimator, P(τ′ > τ) ∝ τ^−γ); the fraction of
total orbit time spent in long traps (error bar = standard error over the 16 orbits); and, from the chaos map,
the fraction of the sea's launch points that needed more than 40 Lyapunov times to reach SALI < 10⁻⁸.

**How to read it.**
- **(a)** x: trapping time τ (HH time units, log). y: fraction of excursions longer than τ (log). Colour =
  energy; γ in the legend. A straight line is a power law of slope −γ; the dashed line is a slope −1.5 guide; the
  dotted vertical line is τ = 300.
- **(b)** x: HH energy. Blue: time fraction in long traps; orange: slow-to-detect fraction (> 40 Lyapunov
  times); grey dashed: chaotic area fraction of the section, for scale. The hollow blue point at E = 0.105 is not
  meaningful (see caveats).

**What it shows.** Power-law tails at every E ≥ 0.115, γ = 1.1–1.6, straight out to τ ~ 10⁴, with no exponential
cut-off. While the sea grows from 17% to 95% of the section, both stickiness measures stay at 0.05–0.2: the
long-trap time fraction is 0.12–0.13 at E = 0.115–0.125, falls to 0.05 at 0.155 and rises again to 0.12 at
0.163; the slow-detect fraction falls 0.20 → 0.07 and rises to 0.11. Most excursions are short (median τ 14–17):
stickiness lives in the tail.

**Caveats.** 16 orbits: ±0.015–0.03 on each fraction, ±0.09–0.15 on γ; the 0.155 dip and 0.163 rise are ~2–3σ.
At E = 0.105 the sea is a thin layer and the core definition fails (no excursion longer than ~110), so its 0 is
not "no stickiness". Excursions cut by the start or end of a record are dropped, slightly under-sampling the far
tail. The core is a geometric proxy for "trapped".

## stickiness__lyapunov.png

**File:** `figures/08_stickiness/stickiness__lyapunov.png`. **Made by:** `.venv/Scripts/python scripts/stickiness.py`.

**What is computed.** From the 120 × 120 chaos map of each energy, main sea only: λ, the median finite-time
Lyapunov exponent at t = 3000; and for every sea launch point its chaos-detection time t_chaos (first time
SALI < 10⁻⁸), in units of the Lyapunov time, λ·t_chaos.

**How to read it.** (a) λ vs HH energy, each point labelled with the Lyapunov time 1/λ. (b) x: λ·t_chaos (log);
y: fraction of the sea's launch points not yet detected as chaotic (log); colour = energy; dotted line at 40
Lyapunov times, where the orange curve of `stickiness__trapping.png` (b) is read off.

**What it shows.** The clock speeds up ×4: λ = 0.028 → 0.119, 1/λ = 36 → 8 time units from E = 0.105 to 0.163. In
Lyapunov units most launch points are detected after 10–30 Lyapunov times at every E, but a tail of slow, sticky
launch points survives much longer; at 40 Lyapunov times it is fattest at E = 0.115 and thinnest at 0.155.

**Caveats.** λ is a finite-time median, used only as a clock. The curves end at the map's t = 3000, which is a
larger number of Lyapunov times at higher E. Sticky launch points misclassified as regular by t = 3000 are not
in the sea at all.

## sticky_zones.png

**File:** `figures/08_stickiness/sticky_zones.png`. **Made by:** `.venv/Scripts/python scripts/stickiness.py`.

**What is computed.** The section crossings made during long traps (τ > 300) of the 16 orbits, histogrammed on
80 × 80 bins of the section, with the island/sea/core geometry from the chaos map.

**How to read it.** One panel per HH energy, axes y and p_y of the section. Grey: islands. White: the main sea.
Blue contour: boundary of the core. Thin dark line: edge of the energy-allowed region. Colour (yellow → black,
log, one scale for all panels): crossings per bin made during long traps. Panel title: fraction of all orbit
time spent in long traps.

**What it shows.** At every E the long-trap crossings form bands hugging island boundaries — around the loop-orbit
islands, around the stable-triple islands while they exist (E ≤ 0.135), and around satellite chains. Long traps
do not happen in the open sea: the cantorus picture. At E = 0.163 the densest bands surround the period-2 island
pairs left by the period doubling of both loop orbits.

**Caveats.** "Islands" include detached chaotic layers and any sticky pixels the finite-time map called regular,
so islands look slightly larger than they are. E = 0.105: no long traps (core definition fails).

## sticky_attribution.png

**File:** `figures/08_stickiness/sticky_attribution.png`.
**Made by:** `scripts/sticky_attribution.py`: `.venv/Scripts/python scripts/sticky_attribution.py` (~30 s; reads
the long orbits, chaos maps and `results/periodic_families_hh.txt`; rewrites `results/sticky_attribution.txt`).

**What is computed.** Each long trap (τ > 300) is assigned to the island its crossings were most often nearest
to. Each island is classified by the HH periodic orbit it belongs to
([stickiness](../sections/stickiness.md) §4):
- **loop-orbit island**: contains the loop orbit's section point (y_loop, 0), y_loop > 0, or — after the loop
  orbit period-doubles (R = 1 at E ≈ 0.147) — the period-2 island pair around it, found by following the section
  map;
- **time-reversed loop island**: the island of the loop orbit circulating the other way, the thin crescent at
  y < 0 (or its period-2 pair), found exactly by time reversal;
- **stable-triple islands**: contain the stable triple orbit's section points (0, ±p_t);
- **other**: satellites and higher-period chains.

**How to read it.** Five section panels (E = 0.125 … 0.163): island pixels coloured by class (blue loop, cyan
time-reversed loop, red stable triple, green other), light grey = main sea, black dots = crossings during long
traps; magenta × = loop orbit's section point, magenta + = time-reversed loop orbit's point. Right: fraction of
total orbit time in long traps per class vs HH energy, and their sum (dashed; equals the blue curve of
`stickiness__trapping.png`).

**What it shows.** The stable-triple islands stop contributing by E = 0.145 (that orbit is unstable for
0.135 ≲ E ≲ 0.153, and its islands have area 0.004 at 0.155), so they are not the cause of the rise at 0.163. The
rise comes from the two loop orbits: their sticky time goes 0.047 → 0.103 between E = 0.155 and 0.163 while their
island area falls 0.128 → 0.040, i.e. sticky time per unit island area rises ×7. After period doubling each loop
island is a period-2 pair plus a ring around a small chaotic hole — much more boundary per area, and a new
hyperbolic orbit with fresh cantori. At E = 0.155 the hole around × is still below the map's resolution; at 0.163
it is visible.

**Caveats.** ±0.02 per point (16 orbits). The period-2 chain rule uses a centroid tolerance (0.06 in y); it is
checked by the equal areas of the loop and time-reversed islands (time reversal maps one onto the other).

## poisson_summary.png

**File:** `figures/08_stickiness/poisson_summary.png`.
**Made by:** `scripts/poisson_counts.py`: `.venv/Scripts/python scripts/poisson_counts.py` (< 1 min; reads the
long orbits and chaos maps; rewrites `results/poisson_summary.txt`). Draws both `poisson_*` files.

**What is computed.** The null hypothesis: the section map preserves area, so an ergodic, mixing orbit fills its
sea uniformly and the counts in equal-area cells are Poisson. Three tests ([stickiness](../sections/stickiness.md)
§5.1): (a) the global dispersion index D = χ²/dof (≈ variance/mean) of the pooled counts in 4 × 4-pixel cells lying
entirely inside the sea, keeping every m-th crossing of each orbit; (b) the count histogram at E = 0.125, m = 16;
(c) the local dispersion D_c = var/mean of the 16 orbits' separate counts in 6 × 6-pixel cells (every 4th
crossing), against the cell's distance to the nearest island.

**How to read it.**
- **(a)** x: thinning m (log). y: D (log). Black line: D = 1 (Poisson). Colour/marker = HH energy.
- **(b)** Grey histogram: crossings per interior cell (208 cells); red: Poisson pmf with the same mean (42.3).
- **(c)** x: distance from the cell to the nearest island, in units of y. y: median D_c in 2-pixel distance bins
  (log). Black line: Poisson.

**What it shows.** (a) Without thinning D = 1.6–4.3: successive crossings are correlated. D falls with m to
1.0–1.15 by m ≈ 32–64 for every E ≥ 0.115, so the bulk of the sea is uniformly filled. D(m = 1) falls with E
(4.3 → 1.7 from 0.115 to 0.155) and rises again at 0.163 (3.6), where stickiness rises. (b) Close to Poisson,
slightly wider (D = 1.33, ≈ 3σ above 1; 1.01 at m = 32). (c) D_c is largest within ~0.03 of islands (up to ~30 at
E = 0.163) and falls to ≈ 1.0–1.6 farther out: the non-Poisson part of the sea is the sticky layer at island
edges.

**Caveats.** E = 0.105 has only 17 interior cells (thin sea) and is not interpretable (labelled in the legend).
For a true Poisson sample D = 1 ± √(2/(N_c − 1)) = ±0.07–0.15. Any misclassified pixel inflates D. At m = 64
only ~10 counts per cell remain.

## poisson_maps.png

**File:** `figures/08_stickiness/poisson_maps.png`. **Made by:** `.venv/Scripts/python scripts/poisson_counts.py`.

**What is computed.** The local dispersion D_c = var_k(n_k)/mean_k(n_k) over the 16 independent orbits k of their
counts n_k in each 6 × 6-pixel cell (every 4th crossing kept). Poisson (independent, uniform filling) gives
D_c = 1; D_c > 1 means the orbits disagree more than chance — some get stuck in that cell, others rarely visit.

**How to read it.** One panel per HH energy, section axes (y, p_y). Cell colour: D_c on a diverging log scale
centred on 1 (pale yellow = Poisson, red = over-dispersed up to 30, blue = under-dispersed down to 0.3). Dark
grey: islands. Light grey: sea cells with too few counts (mean < 5 per orbit) for an estimate. White with black
outline: energetically forbidden. Title: median D_c of cells near islands (≤ 3 pixels) and far (> 6 pixels).

**What it shows.** Red bands line the island edges, strongest around the loop island at E = 0.145 and 0.163 and
along the crescent at 0.163 (median near/far: 3.7/1.4 at 0.145, 18.4/1.5 at 0.163). The open sea is pale yellow to
light orange (far medians 1.1–1.5 for E ≥ 0.125; 2.8 at 0.115, where even "far" cells are close to an island). At
E = 0.105 the thin sea is red almost everywhere: it is all edge.

**Caveats.** With 16 orbits the variance has 15 degrees of freedom: a perfectly Poisson cell scatters by ±37%
(roughly 0.5–1.6). Isolated blue or orange cells are noise; only coherent red bands mean something.

## orbit_gallery_E0.125__regular.png, orbit_gallery_E0.155__regular.png

**Files:** `figures/08_stickiness/orbit_gallery_E0.125__regular.png`, `…_E0.155__regular.png`.
**Made by:** `scripts/orbit_gallery.py`: `.venv/Scripts/python scripts/orbit_gallery.py` (seconds; draws from
the cached orbits `results/orbit_gallery_E<E>.npz`; `--recompute` re-integrates, ~1 min per energy). Draws all
four gallery files.

**What is computed.** Example HH orbits (numerical, DOP853, rtol 10⁻¹¹) launched from points chosen by
`scripts/export_explorer.py` (`explorer/maps.json`): the deepest pixel of each of the 3 largest islands
("island n centre", islands numbered by area, 1 = largest) and a "thick tube" point halfway between the centre
and the edge of island 1. The real-space trace runs to t = 600, the section crossings to t = 6000.

**How to read it.** One column per orbit. Top: the orbit in (x, y), inside the zero-velocity curve Φ_HH = E
(grey, the triangle it cannot leave). Bottom: its section crossings (green dots) over the chaos-map geometry
(darker grey islands, light grey sea), magenta + = launch point.

**What it shows.** At E = 0.125 islands 1 (the y < 0 crescent) and 2 (the y > 0 oval) both hold **loop orbits**,
rings around the centre circulating in opposite senses; their section curves are closed curves inside the
islands. Island 3 is a chain of small islands near the edge, a resonant orbit in a narrow band. The thick tube
fills a wider ring. At E = 0.155 the islands are smaller; the crescent's orbit is a three-lobed rosette, and
island 3's centre sits essentially on the **stable triple (straight-line) orbit**: a segment in real space and a
single repeated section point at the + (all its crossings coincide).

**Caveats.** The "centre" is the geometric centre of the island's pixels, not the periodic orbit, so most
centre orbits are thin tori around the periodic orbit.

## orbit_gallery_E0.125__chaotic.png, orbit_gallery_E0.155__chaotic.png

**Files:** `figures/08_stickiness/orbit_gallery_E0.125__chaotic.png`, `…_E0.155__chaotic.png`. **Made by:** as
above.

**What is computed.** Two **sticky chaotic** orbits, launched from the first crossing of the longest long trap
(τ > 300) found next to each of two different islands in the long-orbit data (the title gives that episode's
duration and island), and one **chaotic** orbit launched from the core pixel farthest from every island.

**How to read it.** As the regular gallery; orange = sticky chaotic, near-black = chaotic.

**What it shows.** The sticky orbits look like fuzzy loop orbits in real space; their section points crowd an
island edge (at E = 0.155 the second one hugs the crescent along its whole length). The chaotic orbit fills the
triangle and reaches into its corners, towards the escape saddles.

**Caveats.** The replay uses a different integrator (DOP853) from the long-orbit data (Yoshida-4), and chaos
amplifies the difference: it follows the stored episode only for some Lyapunov times. The orbit is still
chaotic and launched at an island edge, but need not stay stuck for the quoted duration — e.g. the first sticky
orbit at E = 0.155 ("~19893 time units at island 1") spreads over the whole sea within t = 6000.
