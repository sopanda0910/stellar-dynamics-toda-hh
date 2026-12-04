# Stickiness, Poisson counts and real-space orbits

> **Figures (updated 2026-12-04).** The figures were moved into `figures/<folder>/`, relabelled, and some were split into several files (`<name>__<part>.png`). The current panel-by-panel reading guide is [docs/figures/08_stickiness.md](../figures/08_stickiness.md). Where this document refers to panel letters of a figure that has since been split, the figure guide is authoritative.

This section covers the part of the project that studies the **chaotic sea** of Hénon–Heiles (HH) rather than its regular islands. It answers three questions from the plan (`PLAN.md`, "Your list", items 4 and 6, plus the user's stickiness hypothesis):

1. **Stickiness.** Do chaotic orbits get stuck near islands, for how long, and does this fall as the energy rises and the sea grows? (`scripts/stickiness.py`, follow-up `scripts/sticky_attribution.py`)
2. **Poisson counts.** Does one long chaotic orbit fill the sea uniformly and "randomly", so that the number of section points per cell is Poisson-distributed? Where does it fail? (`scripts/poisson_counts.py`)
3. **Real space.** What do trapped, sticky and chaotic orbits look like in the $(x,y)$ plane? (`scripts/orbit_gallery.py`, plus the interactive explorer built by `scripts/export_explorer.py`)

All three read the same data, produced once per energy by `scripts/make_data.py`. Shared geometry (islands, sea, distance to the nearest island) lives in `todahh/sea.py`.

| Script | Reads | Writes | Runtime (one core) |
|---|---|---|---|
| `make_data.py E` | — (computes) | `results/chaosmap_hh_E*_n120_T3000.npz`, `results/longorbits_hh_E*.npz` | ~5 min map + ~8 min orbits, per E |
| `stickiness.py` | the two files above | `results/stickiness.txt`, `figures/08_stickiness/stickiness__{lyapunov,trapping}.png`, `figures/08_stickiness/sticky_zones.png` | ~25 s |
| `poisson_counts.py` | same | `results/poisson_summary.txt`, `figures/08_stickiness/poisson_maps.png`, `figures/08_stickiness/poisson_summary.png` | ~35 s |
| `sticky_attribution.py` | same + `results/periodic_families_hh.txt` | `results/sticky_attribution.txt`, `figures/08_stickiness/sticky_attribution.png` | ~15 s |
| `orbit_gallery.py [E…]` | `explorer/maps.json`, chaos map, long-orbit file | `results/orbit_gallery_E*.npz` (cache), `figures/orbit_gallery_E*.png` | ~1 min per E first time, ~10 s from cache |
| `export_explorer.py` | chaos maps, long orbits | `explorer/maps.json` | ~1 min |

Energies: $E = 0.105, 0.115, 0.125, 0.135, 0.145, 0.155, 0.163$ (the escape energy is $1/6 \approx 0.1667$). Conventions as in `PLAN.md`: $\Phi_{HH} = \tfrac12(x^2+y^2) + x^2y - \tfrac13y^3$. The surface of section is $x=0$, $p_x>0$, plotted in $(y,p_y)$.

---

## 1. Physics background

### 1.1 The mixed phase space

At these energies the HH section is **mixed**. Regular islands (KAM tori around stable periodic orbits) sit inside one large chaotic component, the "sea". The main islands are:

- the two **loop-orbit islands** on $p_y = 0$. The large oval at $y>0$ and the thin crescent at $y<0$ are the two senses of circulation. The orbit-gallery panels "island 1/2 centre" at $E=0.125$ show both are loop (rosette) orbits.
- the pair of **stable-triple islands** at $y\approx0$, $p_y\approx\pm0.2$–$0.3$ (the orbit librating along a symmetry axis of the potential).
- chains of small **satellite islands** around these (higher-period resonances).

As $E$ rises the islands shrink and the sea grows. The chaotic area fraction goes from 0.17 at $E=0.105$ to 0.95 at $E=0.163$ (`results/stickiness.txt`, column `regular_frac`).

### 1.2 Stickiness and cantori

When an invariant torus at the edge of an island breaks, it leaves a **cantorus**: a Cantor set with gaps that orbits can leak through. Several layers of cantori around each island act as partial barriers. A chaotic orbit that enters the layer between cantori near the island edge can stay there for a long time before leaking out. While it is there it behaves almost like a regular orbit: its section points trace a thin band around the island, and its Lyapunov exponent drops. This is **stickiness**.

Islands carry islands around themselves, without end, and each level adds its own cantori. As a result the distribution of trapping times $\tau$ has a **power-law tail**, $P(\tau'>\tau)\sim\tau^{-\gamma}$ with $\gamma$ typically 1–2 in 2-dof systems, instead of the exponential tail of a uniformly hyperbolic ("fully mixing") system. Consequences:

- Time averages converge slowly. The variance of a count over time $T$ can grow faster than $T$, and if $\gamma\le2$ the variance of $\tau$ is infinite.
- Chaos indicators computed over a finite time (SALI, finite-time Lyapunov exponent) misclassify sticky chaotic orbits as regular. This is why `PLAN.md` found the regular fraction at $E=1/8$ falls from 0.67 ($T=500$) to 0.45 ($T=2000$).

**The user's hypothesis.** Raising $E$ makes resonances overlap more (Chirikov), so the cantori gaps should widen and the flux through them grow. Trapping times should then fall with $E$, although the power-law tail survives as long as islands exist.

### 1.3 Lyapunov time as the natural clock

The Lyapunov exponent $\lambda$ of the sea sets how fast nearby orbits separate, so $1/\lambda$ is the natural unit of time for "how long before an orbit forgets where it was". $\lambda$ grows about ×4 across our energy range (0.028 → 0.119). A trapping time measured in raw time units therefore mixes two effects: real changes in stickiness, and the clock simply running faster. Panel (d) of `figures/08_stickiness/stickiness__{lyapunov,trapping}.png` removes the second effect by measuring time in units of $1/\lambda$.

### 1.4 Why counts should be Poisson (the null hypothesis of item 4)

The Poincaré map $P:(y,p_y)\mapsto(y',p_y')$ is symplectic in 2D, so it **preserves area** in $(y,p_y)$. The section measure $dy\,dp_y$ is the measure the microcanonical ensemble induces on the section (flux through it), and it is invariant. If an orbit is **ergodic** on a chaotic component $A$, the long-time density of its section points is uniform on $A$. A cell of area $a$ then receives a fraction $a/|A|$ of the $N$ points.

If the orbit is also **mixing** fast enough that the visits to a small cell are effectively independent events, the count $n$ in the cell is binomial with tiny success probability, i.e. **Poisson** with mean $\mu = Na/|A|$. Then $\mathrm{var}(n) = \mu$, and the **dispersion index** $D = \mathrm{var}/\mathrm{mean}$ equals 1.

Two things break this, and the analysis has to separate them:

- **Correlated successive crossings (trivial).** Crossing $k+1$ lies close to the image of crossing $k$. Over a few crossings the orbit has not yet forgotten where it was, so points arrive in short correlated runs and $D>1$ even in a perfectly mixing sea. The fix is **thinning**: keep only every $m$-th crossing. Once $m$ exceeds the correlation time (a few Lyapunov times, measured in crossings), $D$ should drop to 1.
- **Stickiness (the physics).** A sticky orbit spends long, power-law-distributed episodes in the layers around islands. Counts in cells there depend on whether that particular orbit got trapped there or not. That variation does not average away with thinning, so $D$ stays $>1$ near island edges: **over-dispersion**.

### 1.5 What orbits look like in real space

- A **trapped (regular)** orbit lies on a torus. In $(x,y)$ it sweeps a smooth tube with sharp caustic edges. Loop orbits make a ring around the origin, the triple family a narrow band along a symmetry axis, and chain islands make rosettes. On the section it traces a closed curve, or one curve per island of a chain.
- A **chaotic** orbit fills the whole allowed triangle (the zero-velocity curve $\Phi_{HH}=E$) irregularly, and its section points scatter over the whole sea.
- A **sticky** orbit is chaotic but, during an episode, looks like a fuzzy version of the trapped tube it is stuck to.

---

## 2. The data: `scripts/make_data.py`

`python scripts/make_data.py E [M=16] [T_LONG=1e5]`

1. **Chaos map** `chaos_map_cached(E, "hh", n=120, t_end=3000)` (`todahh/grid.py`). It launches a uniform $120\times120$ grid of $(y,p_y)$ on the section, inside the energy-allowed region, with $p_x>0$ set by the energy (`start_on_x0`). Each point is integrated with the vectorised Yoshida-4 symplectic integrator (`todahh/fastint.py`, $dt=0.02$, two tangent vectors). The map stores per pixel: $\log_{10}$ of the minimum SALI, the finite-time largest Lyapunov exponent `mlce` at $t=3000$, `t_chaos` (first time SALI $<10^{-8}$, $\infty$ if never), and `chaotic` = (SALI$_{\min}<10^{-8}$). It is cached in `results/chaosmap_hh_E<E>_n120_T3000.npz` and reused automatically. All later scripts call the same function and get the cache.
2. **Main chaotic component.** `main_component` labels 8-connected chaotic pixels with `scipy.ndimage.label` and keeps the largest cluster: the sea. Detached chaotic layers (e.g. thin separatrix layers inside island chains) are excluded.
3. **Seeds.** `binary_erosion` keeps only "deep" sea pixels (all 8 neighbours in the sea), so no seed sits on a misclassified island edge. M = 16 of them are drawn at random with seed `int(E*1e6)`, so the draw is reproducible.
4. **Long orbits.** The 16 orbits run together with `fastint.run(..., T=1e5, dt=0.02, tangent=False, record_sos=True)`. Section crossings are found by Hermite interpolation. Each orbit makes ≈15,000 crossings, ~2.39×10⁵ in total per energy, about one every 6.7 time units (≈ one orbital period). Energy is conserved to $|\Delta E|\le 8\times10^{-9}$ (logs in `results/logs/make_data_*.log`).
5. Output `results/longorbits_hh_E<E>.npz`: arrays `i` (orbit index), `t`, `y`, `py` per crossing, sorted by orbit then time; `w0` (16 start vectors); `component` (the sea mask used); `T`, `E`, `max_dE`.

**Why these choices.** $T=3000$ for the map follows the convergence study in `PLAN.md`: $T\ge2000$, and stickiness makes the classification $T$-dependent. 16 independent orbits are needed for two reasons: they give an error bar (scatter between orbits), and the local Poisson test needs an ensemble. $10^5$ time units is roughly 4000–12000 Lyapunov times, long enough to sample trapping times up to $\sim10^4$.

### Shared geometry: `todahh/sea.py`

- `load(E)` returns `(orbits dict, chaos map)`.
- `SeaGeometry(cmap, comp)` takes the pixel grid with
  - `comp`: main sea; `obstacle = mask & ~comp`: "islands". This also includes detached chaotic layers and any sticky chaotic pixels the map misclassified as regular.
  - `islands`: 8-connected labels of the obstacle; `dist`: Euclidean distance **in pixels** from each pixel to the nearest obstacle pixel (`distance_transform_edt`); `near`: the label of that nearest island.
  - `pixel(y, py)` maps section points to pixel indices; `island_sizes()` and `island_centres()` give each island's deepest pixel (largest distance to the sea), used by the explorer presets.
- `block_counts(i, j, shape, b)` histograms points on $b\times b$-pixel blocks. `block_sum(grid, b)` sums a pixel grid on the same blocks, used to count how many sea pixels each cell contains.

---

## 3. Stickiness: `scripts/stickiness.py`

### 3.1 Method

**Core and traps.** For each energy:
- The **core** is the half of the sea farthest from any island: sea pixels with `dist` ≥ the median of `dist` over the sea (`CORE_Q = 0.5`). Defining it by a quantile makes it scale with the sea at every E. The core-boundary distance is 0.0085 (E = 0.105) to 0.108 (E = 0.163) in units of y (`core_dist` column).
- An **excursion** (trap) is a maximal run of consecutive crossings outside the core. Its **trapping time** τ runs from the last core crossing before the run to the first core crossing after it (`excursions()`). Runs cut off by the start or end of the record are dropped. Each excursion is labelled with the island its crossings were most often nearest to (`geo.near`).
- A **long trap** has τ > `TAU_LONG` = 300, about 50 orbital periods and 10–35 Lyapunov times depending on E.

**Measures** (one row per E in `results/stickiness.txt`):
- `sticky_time_frac`: total time in long traps ÷ total orbit time (16 × 10⁵). Its error bar `sticky_frac_sem` is the standard error of the 16 per-orbit fractions.
- `gamma`: tail exponent of $P(\tau'>\tau)\sim\tau^{-\gamma}$ for τ > 300, by the **Hill / maximum-likelihood** estimator $\hat\gamma = n/\sum\ln(\tau_i/300)$ (`tail_exponent`). It needs ≥ 15 tail events; `n_tail` = their number. Statistical error ≈ $\hat\gamma/\sqrt{n}$ ≈ 0.09–0.15.
- `median_flight`: median time between consecutive long traps of the same orbit. `island_switch_frac`: fraction of consecutive long traps that are at different islands. Both are noisy (see caveats).
- `lambda_sea`: median of the map's finite-time Lyapunov exponent over sea pixels. The median rather than the mean, because sticky pixels have depressed finite-time λ.
- `slow_detect_frac`: an independent stickiness measure taken from the chaos map alone. For every sea pixel (all of them chaotic by construction), $\lambda\,t_\text{chaos}$ is the detection time in Lyapunov times. The measure is the fraction needing more than `N_LYAP` = 40 Lyapunov times. A chaotic initial condition that takes many Lyapunov times to show its chaos must have spent that time stuck near an island.

### 3.2 Code

`analyse(E)` computes everything for one energy and returns a dict: the row above, τ list, geometry, core, the section points of long traps, and the sorted $\lambda t_\text{chaos}$. `plot_summary(res, R)` draws `figures/08_stickiness/stickiness__{lyapunov,trapping}.png` and `plot_zones(res)` draws `figures/08_stickiness/sticky_zones.png`. Neither does any computation. `excursions`, `TAU_LONG`, `CORE_Q` and `ENERGIES` are imported by `sticky_attribution.py` and `export_explorer.py`, so changing them changes those outputs too. Run: `python scripts/stickiness.py`.

### 3.3 Figure `figures/08_stickiness/stickiness__{lyapunov,trapping}.png`: how to read it

Suptitle question: *does stickiness fall as E increases and the chaotic sea grows?* Line colours encode energy, using the project-wide energy colour scale (`todahh/plotstyle.py`, colour bars beside (a) and (d)). The legends give the exact values.

- **(a) Trapping-time survival.** x: trapping time τ (log). y: $P(\tau'>\tau)$, the fraction of excursions longer than τ (log). A straight line on these axes is a power law. Its slope is $-\gamma$, and the fitted γ for τ > 300 (dotted vertical line) is in the legend. The dashed line is a $\tau^{-1.5}$ guide only. *Read:* every curve with E ≥ 0.115 is straight out to τ ~ 10⁴ with γ 1.1–1.6. There is no exponential cut-off at any energy. E = 0.105 drops vertically at τ ≈ 100: the sea there is a thin layer, the "core" is not a meaningful region, and no excursions longer than ~110 exist.
- **(b) Stickiness vs E.** Three fractions against E: blue, time in long traps (± scatter of the 16 orbits); orange, chaotic initial conditions needing > 40 Lyapunov times to be detected; grey dashed, the chaotic area fraction, for comparison. *Read:* the sea grows from 17% to 95% of the section while both stickiness measures stay at 0.05–0.2. They fall slowly from E ≈ 0.125 to 0.155, then rise again at 0.163 (annotated). The E = 0.105 blue point (0) is a failure of the core definition, not "no stickiness" (annotated).
- **(c) Lyapunov exponent of the sea** against E, each point labelled with the Lyapunov time 1/λ. λ grows 0.028 → 0.119, so 1/λ shrinks 36 → 8 time units.
- **(d) Chaos-detection survival in Lyapunov times.** x: $\lambda t_\text{chaos}$. y: fraction of sea initial conditions not yet flagged chaotic (SALI still > 10⁻⁸). The dotted line at 40 marks where the orange curve in (b) is read off. *Read:* the bulk is detected after 10–30 Lyapunov times at every E, but a tail of slow, sticky initial conditions survives much longer. The tail at 40 Lyapunov times is fattest at E = 0.115 and thinnest at 0.155. The curves end at the map's $t=3000$, which is a larger number of Lyapunov times at higher E.

### 3.4 Figure `figures/08_stickiness/sticky_zones.png`: how to read it

Question: *where do chaotic orbits stick?* One panel per energy, axes $y$ and $p_y$ on the section.
- Grey: islands (pixels not in the main sea). White: the sea. Blue contour: boundary of the core. Thin dark-grey line: edge of the energy-allowed region.
- Colour (yellow → black, log scale, colour bar in the last panel): number of section crossings made during long traps (τ > 300), per bin of an 80 × 80 histogram. All panels share one colour scale.
- Panel title: fraction of all orbit time spent in long traps.

*Read:* at every E the long-trap crossings form bands hugging island boundaries: around the loop islands, around the stable-triple islands while they exist (E ≤ 0.135), and around the satellite chains. This is the cantorus picture. Long traps do not happen in the open sea. At E = 0.163 the densest bands are around the period-2 island pairs left by the period doubling of both loop orbits (the ends of the y < 0 crescent and the ring around the y > 0 loop point).

### 3.5 Results (`results/stickiness.txt`)

| E | chaotic area | λ_sea | 1/λ | time in long traps | γ (n) | slow-detect (>40/λ) |
|---|---|---|---|---|---|---|
| 0.105 | 0.17 | 0.028 | 36 | — (core fails) | — | 0.19 |
| 0.115 | 0.33 | 0.039 | 26 | 0.119 ± 0.020 | 1.60 (214) | 0.20 |
| 0.125 | 0.56 | 0.049 | 20 | 0.133 ± 0.017 | 1.27 (224) | 0.19 |
| 0.135 | 0.65 | 0.068 | 15 | 0.099 ± 0.015 | 1.17 (154) | 0.12 |
| 0.145 | 0.80 | 0.085 | 12 | 0.105 ± 0.028 | 1.13 (106) | 0.11 |
| 0.155 | 0.86 | 0.106 | 9 | 0.050 ± 0.016 | 1.36 (82) | 0.07 |
| 0.163 | 0.95 | 0.119 | 8 | 0.116 ± 0.021 | 1.36 (166) | 0.11 |

Mean τ is 25–33 (18 at E = 0.105) and median τ 14–17 at every E: most excursions are short. Stickiness lives entirely in the tail.

**Conclusions.**
- Stickiness does **not** switch off while islands survive. Power-law tails with γ ≈ 1.1–1.6 are present at every E ≥ 0.115. With γ < 2 the variance of τ is formally infinite, so long-time averages converge slowly.
- In Lyapunov units the trend the user expected is there, but it is weak. The slow-detect fraction falls 0.20 → 0.07 and the long-trap time fraction falls 0.13 → 0.05 between E = 0.115/0.125 and 0.155. In raw time units the decline would look larger, because the clock (λ) speeds up ×4.
- Both measures rise again at E = 0.163. Section 4 looks into why.

---

## 4. Which islands cause it? `scripts/sticky_attribution.py`

**Question.** Why do the stickiness measures rise again at E = 0.163? The first hypothesis was that the stable-triple family's stability changes near E ≈ 0.153–0.166 (`figures/01_hh_phase_space/periodic_families_hh.png`) create new sticky islands around the triple orbit. The test below rejects it.

**Method.** The script uses the same core and long traps (τ > 300) as `stickiness.py`. Each long trap already carries the label of the island it was most often nearest to. `classify_islands` then assigns every island to the periodic orbit it belongs to. The orbit points come from `results/periodic_families_hh.txt`, interpolated to E.
- **loop**: the island containing the loop orbit's section point $(y_\text{loop}, 0)$, with $y_\text{loop} > 0$ (family 0).
  - Above E ≈ 0.147 the loop orbit has period-doubled: its residue crossed R = 1, so the orbit is reflection-hyperbolic and its section point lies in a small chaotic hole.
  - Its island is then replaced by a **pair of period-2 islands** on either side of it, which the section map swaps.
  - `chain_members` follows the section map from each island's centre for 4 crossings to find such chains. A chain whose centroid lies within 0.06 of $(y_\text{loop},0)$ is assigned to the loop. At E = 0.163 the pair is at y = 0.142 and 0.490 on $p_y = 0$; its centroid is 0.316, against $y_\text{loop} = 0.338$.
- **partner loop**: the islands of the **time-reversed** loop orbit, which circulates the other way.
  - The loop orbit crosses x = 0 with $p_x > 0$ at $y_\text{loop}$, and with $p_x < 0$ at some $y_2 < 0$. Its time reverse therefore crosses the section ($p_x>0$) at $(y_2, 0)$. This is the thin **crescent** island at y < 0.
  - The rule is exact. For each loop-class island, `reverse_image` takes its centre to the next $x=0$ crossing with $p_x<0$ and flips $p_y$. The island containing that image point is the partner.
  - This also catches the crescent's period-2 pair at E = 0.163, at $(-0.289, \pm 0.356)$. That pair is not centred on $(y_2, 0) = (-0.425, 0)$, because the crescent is curved.
- **stable triple**: the island(s) containing $(0, \pm p_t)$ (family 2).
- **other**: satellites and higher-period chains.

**Built-in check.** Time reversal maps the loop's islands onto the partner's islands one-to-one and preserves area. So the "loop" and "partner loop" island areas must be equal at every E, and they are: 0.158/0.162, 0.134/0.136, 0.091/0.090, 0.064/0.064, 0.020/0.020.

It reports, per class, the fraction of total orbit time in long traps and the fraction of section area covered. `analyse(E, fam)` computes, `plot(res, R)` draws. Run: `python scripts/sticky_attribution.py` (~30 s).

### Figure `figures/08_stickiness/sticky_attribution.png`: how to read it

- **Five section panels** (E = 0.125 … 0.163; axes y, $p_y$).
  - Island pixels are coloured by class: dark blue loop, light blue (cyan) partner loop / crescent, red stable triple, green other. Light grey is the main sea.
  - Black dots are section crossings made during long traps.
  - Magenta × marks the loop orbit's section point; magenta + marks the time-reversed loop's point $(y_2, 0)$.
- **The E ≥ 0.155 panels** are annotated: both loop orbits have period-doubled.
  - At 0.155 the hole around × is still below the 120² map resolution.
  - At 0.163 it is visible. The loop's island is a ring around a chaotic hole: the period-2 pair plus the ring around it. The crescent has shrunk to a thin arc, whose period-2 pair sits at its two ends.
- **Right panel**: fraction of total orbit time in long traps for each class against E, plus their sum (dashed black; this equals `sticky_time_frac` in `stickiness.txt`). Uncertainty per point ≈ ±0.02 (16 orbits).

### Results (`results/sticky_attribution.txt`)

| E | loop | partner loop (crescent) | stable triple | other | island area: loop / partner / triple / other |
|---|---|---|---|---|---|
| 0.125 | 0.031 | 0.045 | 0.043 | 0.015 | 0.158 / 0.162 / 0.062 / 0.058 |
| 0.135 | 0.020 | 0.018 | 0.033 | 0.028 | 0.134 / 0.136 / 0.049 / 0.036 |
| 0.145 | 0.054 | 0.036 | 0.000 | 0.015 | 0.091 / 0.090 / 0.000 / 0.021 |
| 0.155 | 0.031 | 0.016 | 0.000 | 0.003 | 0.064 / 0.064 / 0.004 / 0.011 |
| 0.163 | 0.048 | 0.055 | 0.000 | 0.013 | 0.020 / 0.020 / 0.000 / 0.009 |

**Reading.**
- **The triple orbit is ruled out.** The stable-triple islands stop contributing by E = 0.145. That orbit is unstable for 0.135 ≲ E ≲ 0.153, and its islands are tiny at 0.155 (area 0.004). So the rise at 0.163 is **not** caused by the triple orbit.
- **The rise comes from the two loop orbits.** Their islands' sticky time goes from 0.047 to 0.103 between E = 0.155 and 0.163, while their area falls from 0.128 to 0.040.
- **Sticky time per unit island area rises ×7** (0.37 → 2.6). After the period doubling, each loop island has become a period-2 pair plus a ring around a small chaotic hole. That has much more boundary per unit area, and the newly created hyperbolic orbit gives a fresh set of cantori close to the islands. Trapping in these near-separatrix layers is long.
- **Comparison with PLAN.md.** An earlier version of the classifier did not have the period-2 / time-reversal rules, so it put all of the E = 0.163 sticky time into "other". The numbers previously quoted in PLAN.md (crescent 0.055, loop 0.049 at 0.163) agree with this table.

---

## 5. Poisson counts: `scripts/poisson_counts.py`

### 5.1 Method

All three tests use the 16 long orbits and the pixel grid of the 120 × 120 chaos map.

1. **Global dispersion vs thinning** (`global_dispersion`). Keep every $m$-th crossing of each orbit ($m = 1, 2, 4, \dots, 64$) and pool the 16 orbits. Count points in 4 × 4-pixel cells (`B = 4`). Use only **interior cells**, whose 16 pixels all belong to the sea (`interior_cells`). Interior cells all have the same sea area, so under the null hypothesis they have the same expected count and no area weighting is needed. Then compute $D=\sum(n_c-\bar n)^2/[\bar n\,(N_c-1)] = \chi^2/\text{dof}$, the sample variance over the mean. For a true Poisson sample $D = 1 \pm \sqrt{2/(N_c-1)}$, which is ±0.07 (463 cells) to ±0.15 (86 cells). E = 0.105 has only 17 interior cells.
2. **Count histogram.** At E = 0.125 and m = 16, the histogram of interior-cell counts is compared with a Poisson pmf of the same mean.
3. **Local dispersion across orbits** (`local_dispersion`). Each of the 16 orbits, thinned by `M_LOCAL` = 4, is counted separately in 6 × 6-pixel cells (`B_LOCAL = 6`). For each cell, $D_c = \mathrm{var}_k(n_{ck})/\mathrm{mean}_k(n_{ck})$ over the 16 orbits, kept only where the mean exceeds 5. The 16 orbits are independent, so this needs no assumption about correlations along one orbit. It asks only whether the 16 orbits agree on how much time to spend in this cell, as well as independent Poisson samples would. It is a ratio, so cells partly covered by an island are valid too, and those are the interesting ones. Each cell also gets its mean distance to the nearest island, averaged over its sea pixels. "Near" means ≤ 3 pixels and "far" means > 6 pixels.

### 5.2 Code

`analyse(E)` → dict with `Ds` (D per m), the m = 16 counts, `Dc` map, and the distance profile (median $D_c$ in 2-pixel distance bins). `plot_maps(res)` draws `figures/08_stickiness/poisson_maps.png` and `plot_summary(res)` draws `figures/08_stickiness/poisson_summary.png`. Run: `python scripts/poisson_counts.py`.

### 5.3 Figure `figures/08_stickiness/poisson_summary.png`: how to read it

Suptitle question: *do section crossings fill the sea like a Poisson process (uniform and independent)?*
- **(a)** x: thinning m (log). y: global dispersion D (log). Black line: D = 1 (Poisson). Colour and marker per energy (colour bar at the right, legend). *Read:* at m = 1, D = 1.6–4.3. Successive crossings are correlated, as expected. D falls with m and reaches 1.0–1.15 by m ≈ 32–64 for every E ≥ 0.115. E = 0.105 (17 cells) behaves erratically and is not interpretable (annotated).
- **(b)** Histogram (grey) of the number n of crossings per interior cell at E = 0.125, m = 16 (208 cells), with the Poisson pmf of the same mean (42.3, red). *Read:* the shape and width are close to Poisson. D = 1.33 is about 3σ above 1, so a little residual correlation or non-uniformity remains at m = 16. D = 1.01 at m = 32.
- **(c)** x: distance from cell to nearest island (units of y; pixel distance × pixel width in y). y: median local dispersion $D_c$ (log). Black line: Poisson. *Read:* $D_c$ is largest within ~0.03 of islands, up to ~30 at E = 0.163, and falls to ≈ 1.0–1.6 farther out.

### 5.4 Figure `figures/08_stickiness/poisson_maps.png`: how to read it

Question: *where is the sea not Poisson?* One panel per E, axes y and $p_y$.
- Cell colour: $D_c$ on a diverging log scale centred on $D_c = 1$ (pale yellow = Poisson). Red is over-dispersed, up to 30. Blue is under-dispersed, down to 0.3. See the colour bar in the last panel.
- Dark grey: islands. Light grey: sea cells with too few counts for an estimate (mean < 5 per orbit). White with a black outline: energetically forbidden.
- Panel title: median $D_c$ near (≤ 3 px) and far (> 6 px) from islands.
- *Noise level:* with 16 orbits the variance estimate has 15 degrees of freedom, so even a perfectly Poisson cell scatters by about ±37% (roughly 0.5–1.6). Isolated blue or orange cells are noise. Coherent red bands are not.

*Read:* red bands line the island edges, most strongly around the loop island at E = 0.145 and 0.163 and the crescent at E = 0.163. The open sea far from islands is pale yellow to light orange. At E = 0.105 the thin sea is red almost everywhere: it is all "edge".

### 5.5 Results (`results/poisson_summary.txt`)

| E | D(m=1) | D(m=8) | D(m=32) | D(m=64) | $D_c$ near islands | $D_c$ far | interior cells |
|---|---|---|---|---|---|---|---|
| 0.105 | 9.2 | 4.5 | 0.99 | 0.55 | 8.5 | — | 17 |
| 0.115 | 4.26 | 1.33 | 1.19 | 1.15 | 4.7 | 2.8 | 86 |
| 0.125 | 3.17 | 1.47 | 1.01 | 0.89 | 3.0 | 1.45 | 208 |
| 0.135 | 1.83 | 1.20 | 1.05 | 0.97 | 1.38 | 1.15 | 258 |
| 0.145 | 1.96 | 1.11 | 1.03 | 1.03 | 3.7 | 1.41 | 376 |
| 0.155 | 1.65 | 1.24 | 1.10 | 1.09 | 1.84 | 1.12 | 419 |
| 0.163 | 3.56 | 1.30 | 1.11 | 1.08 | 18.4 | 1.46 | 463 |

**Conclusions.**
- Once thinned, the bulk of the sea is consistent with Poisson for E ≥ 0.115. The sea is ergodic and well mixed, and the invariant density on the section is uniform.
- D(m = 1) falls with E (4.3 → 1.7 from 0.115 to 0.155): successive crossings decorrelate faster as λ grows. It rises again at 0.163 (3.6), the same energy where stickiness rises.
- The non-Poisson part of the sea sits exactly at island edges: $D_c$ near islands is 1.4–18 against 1.1–1.5 far away (2.8 at E = 0.115, where even "far" cells are close to an island). This is the sticky layer seen independently in `figures/08_stickiness/sticky_zones.png`.

---

## 6. Real-space orbits: `scripts/orbit_gallery.py` and the explorer

### 6.1 Example orbits (`scripts/export_explorer.py` → `explorer/maps.json`)

For each energy the explorer exporter picks example launch points ("presets") from the chaos map and long orbits:
- **Trapped**: the deepest pixel (largest distance to the sea) of each of the 3 largest islands, plus a "thick tube" point halfway between the centre and the edge of the largest island. Islands are numbered by area, 1 = largest, after dropping specks < 4 pixels. The "centre" is a geometric centre, not the periodic orbit, so its orbit is usually a thin torus around the periodic orbit and not the periodic orbit itself. At E = 0.155, island 3's centre happens to be essentially on the stable triple orbit, so its section shows a single point.
- **Sticky**: the first crossing of the longest long trap found next to each of two different islands. The orbit is re-integrated from that point with a different integrator (DOP853), and chaos amplifies the difference. The replay therefore follows the stored episode only for some Lyapunov times. It is still a sticky orbit, but not necessarily stuck for the quoted duration.
- **Chaotic**: the core pixel farthest from every island.

`maps.json` also holds, per energy, the SALI map (8-bit), island labels and "near island" labels (base64), used by the explorer.

**Explorer** (`explorer/index.html`, a single self-contained page, published as a private artifact). Click a point on the section map, or a preset, and it integrates the HH orbit live in JavaScript with the same Yoshida-4 scheme and a tangent vector. It shows three linked views: the section, with the crossings accumulating over the SALI map; the $(x,y)$ trajectory; and a strip chart of the local (windowed) Lyapunov exponent. The strip chart shows sticky episodes directly: the local exponent drops toward 0 while the orbit is stuck. The explorer's numbers are for illustration and are not used in any result.

### 6.2 Gallery figure `figures/08_stickiness/orbit_gallery_E0.125__{chaotic,regular}.png`, `…_E0.155.png`: how to read it

`compute(m)` integrates each preset with DOP853 (rtol 10⁻¹¹): t ≤ 600 sampled densely for the trace, and t ≤ 6000 for section crossings. The result is cached in `results/orbit_gallery_E*.npz`. `plot(m)` draws from the cache. Run `python scripts/orbit_gallery.py [E …]`; add `--recompute` to re-integrate.

- **Columns** are the presets. The title gives the type and which island, e.g. "REGULAR (trapped) / island 1 centre" or "STICKY CHAOTIC / stuck ~27519 time units at island 1" (duration of the episode in the long-orbit data).
- **Top row**: the orbit in $(x,y)$ for t ≤ 600. The grey curve is the zero-velocity curve $\Phi_{HH}=E$ (the triangle the orbit cannot leave).
- **Bottom row**: section crossings for t ≤ 6000 over the chaos-map geometry (light grey sea, darker grey islands). The magenta + is the launch point.
- Colours: green = regular/trapped, orange = sticky chaotic, near-black = chaotic (legend at the bottom).

*Read at E = 0.125:* islands 1 (y < 0 crescent) and 2 (y > 0 oval) are both **loop orbits**: rings around the centre, of opposite sense. Island 3 is a chain island near the edge, giving a narrow resonant band. The thick tube fills a wider ring. The sticky orbits look like fuzzy loops, and their section points crowd the crescent edge or the loop-island edge. The chaotic orbit fills the triangle. *At E = 0.155* the islands are much smaller and the crescent has split into a pair (a resonant orbit with a three-lobed rosette). Island 3 is the stable triple (line) orbit itself: a straight segment in real space and a single section point. The chaotic orbit reaches into the triangle's corners, towards the saddles.

---

## 7. Caveats and limitations

- **Sixteen orbits.** Every fraction has a ±0.015–0.03 standard error from the 16-orbit scatter (`sticky_frac_sem`). Differences between neighbouring energies of ~0.02 are not significant. Tail exponents have ±0.09–0.15 statistical error. The E = 0.155 dip and E = 0.163 rise in sticky time are ~2–3σ effects.
- **Core definition.** "Outside the core" means "in the half of the sea closer to islands". This is a geometric proxy for "trapped", not a dynamical one. It fails at E = 0.105, where the whole sea is a thin layer (no excursions > 110). A windowed rotation number or local Lyapunov exponent would be a better trap detector there.
- **Censoring.** Excursions that run into the start or end of a record are dropped. Very long traps are more likely to be cut off, so the far tail (τ ≳ 10⁴) is slightly under-sampled and γ slightly biased high. With 10⁵ time units per orbit the effect is small but not zero.
- **Island map from finite T.** "Islands" are pixels the T = 3000 chaos map did not flag as chaotic, plus detached chaotic layers. Sticky chaotic pixels can be labelled as island, which makes islands look slightly larger and distances to them slightly smaller. The same map defines the sea for seeding, the core, interior cells and the island classes.
- **λ is a finite-time median** at t = 3000, not the asymptotic Lyapunov exponent. It is used only as a clock to rescale times.
- **Distances** are measured in pixels and converted with the pixel width in y. The pixel height in $p_y$ is similar but not identical, so "distance in units of y" is approximate.
- **Poisson tests.** Global D assumes equal expectation in all interior cells, so any non-uniformity, e.g. misclassified pixels, inflates it. Local $D_c$ with 16 samples is noisy (±37% per cell), and only coherent patterns mean anything. Thinning at m = 64 leaves ~10 counts per interior cell, so the m = 64 values have larger relative noise.
- **Flight times and island switching** (`median_flight`, `island_switch_frac`) come from only ~80–220 long traps per energy and jump around (900–6600). They are recorded but not interpreted. Testing "faster transitions between resonances" properly needs episodes labelled by resonance (Phase 2–3 actions or windowed frequency ratios).
- **Attribution classes.** The chain rule for the period-2 pair uses a centroid tolerance (0.06 in y) and a 4-crossing map from the deepest island pixel; it is checked by the equal loop/partner island areas but would need care at other energies (e.g. for period-4 islands after a second doubling).

---

## 8. Inconsistencies found while documenting (not fixed)

1. **Attribution at E = 0.163 (resolved).** The first version of `sticky_attribution.py` classed islands only by containment of the loop point, so after the loop orbit's period doubling all sticky time fell into "other" and the crescent was never separated. The classifier now follows period-2 chains and uses time reversal for the partner loop (section 4); its numbers agree with those previously quoted in `PLAN.md`.
2. *(merged into 1.)*
3. **Poisson far-from-island dispersion.** `PLAN.md` says "≈ 1.1–1.5 far from islands". That holds for E ≥ 0.125, but at E = 0.115 the "far" median is 2.78 (`poisson_summary.txt`).
4. **Old colour scale of `figures/08_stickiness/poisson_maps.png`.** The previous version plotted $\log_{10}D_c$ on `RdBu_r` from −0.5 to 1.5. The white centre of that scale was $D_c \approx 3.2$, not 1, although the colour-bar label said "0 = Poisson". The new figure centres the diverging scale on $D_c = 1$. The data are unchanged.
