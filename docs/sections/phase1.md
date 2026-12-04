# Phase 1 — surfaces of section, chaos maps and periodic orbits of Hénon–Heiles

> **Figures (updated 2026-12-04).** The figures were moved into `figures/<folder>/`, relabelled, and some were split into several files (`<name>__<part>.png`). The current panel-by-panel reading guide is [docs/figures/01_hh_phase_space.md](../figures/01_hh_phase_space.md). Where this document refers to panel letters of a figure that has since been split, the figure guide is authoritative.

Scripts covered here: `scripts/sos_compare.py`, `scripts/phase1_demo.py`, `scripts/periodic_families.py`.
Figures: `figures/01_hh_phase_space/sos_compare.png`, `figures/01_hh_phase_space/chaos_maps_hh.png`, `figures/01_hh_phase_space/regular_fraction_hh.png`,
`figures/01_hh_phase_space/periodic_orbits_hh.png`, `figures/01_hh_phase_space/periodic_families_hh.png`.
Library code used (documented in depth elsewhere): `todahh/potentials.py`, `orbits.py`, `fastint.py`,
`grid.py`, `periodic.py`, `plotstyle.py`.

## 0. Why this phase exists

The project treats the Hénon–Heiles (HH) potential as a perturbation of the integrable Toda potential:

$$\Phi_{HH} = \tfrac12(x^2+y^2) + x^2y - \tfrac13 y^3,\qquad
\Phi_T = \tfrac1{24}\left[e^{2y+2\sqrt3x}+e^{2y-2\sqrt3x}+e^{-4y}\right]-\tfrac18 ,$$

with $\Delta = \Phi_{HH}-\Phi_T = O(r^4)$ (Taylor-expanding $\Phi_T$ to third order gives $\Phi_{HH}$ exactly).
Toda has a second integral $I$ (Hénon 1974, cubic in the momenta), so every Toda orbit lies on a 2-torus.
HH has no second integral; perturbation theory (Phases 2–3) tries to predict *which* Toda tori survive in
HH, which break into island chains, and how big those islands are.

Before any theory can be tested we need the "ground truth" of HH itself:

1. **What the phase space looks like** — surfaces of section (`sos_compare.py`).
2. **Which orbits are chaotic**, over the whole section and as a function of energy, as numbers rather
   than by eye — chaos maps and the regular-area fraction (`phase1_demo.py`).
3. **The skeleton of the islands** — the periodic orbits at the island centres (stable) and at the
   X-points between islands (unstable), with their stability, tracked in energy
   (`phase1_demo.py`, `periodic_families.py`).

Everything later (Phase 3 island widths, stickiness, Poisson statistics) is measured against these.

Units: all three potentials have unit small-oscillation frequency, so the period of small oscillations
is $2\pi$ and energies are in the same units as $\Phi$. HH orbits are bound for $E < 1/6$ (the energy of
its three saddle points); Toda is bound at all $E$.

## 1. Common physics

### 1.1 Surface of section

With two degrees of freedom and fixed energy $E$, phase space is 3-dimensional. We record each time an
orbit crosses the plane $x=0$ moving in the $+x$ direction ($p_x>0$), and plot the crossing point in the
$(y, p_y)$ plane. Given $(y, p_y)$ and $E$, $p_x = +\sqrt{2[E-\Phi(0,y)] - p_y^2}$ is fixed, so the
section is a 2-D map $P:(y,p_y)\mapsto(y',p_y')$ (the **Poincaré return map**). It is area-preserving.
The allowed region of the section is $p_y^2 \le 2[E-\Phi(0,y)]$; its boundary is the orbit moving along
the plane itself ($p_x = 0$).

How orbits look on the section:

* **regular (quasi-periodic) orbit** — lies on a 2-torus; its crossings fill a smooth closed curve
  (an *invariant curve*);
* **periodic orbit** crossing the section $n$ times per period — $n$ isolated points (a fixed point of
  $P^n$); all orbits here are **period-1** ($n=1$, one crossing with $p_x>0$ per period);
* **chaotic orbit** — scatters over a 2-D area (the *chaotic sea*).

Convention (fixed across the whole project, same as `FrontiersPython`): section $x=0$, $p_x>0$, axes
$(y, p_y)$.

### 1.2 Chaos indicators: SALI and the Lyapunov exponent

Classifying orbits by eye does not scale to $10^4$ orbits. `todahh/fastint.py` integrates each orbit
together with two *deviation vectors* $u_1, u_2$ (the linearised flow, i.e. the tangent map), renormalising
them every 10 steps.

* **SALI** (Smaller ALignment Index, Skokos 2001): $\mathrm{SALI} = \min(|\hat u_1+\hat u_2|, |\hat u_1-\hat u_2|)$.
  For a chaotic orbit both vectors are pulled towards the most unstable direction, so they align (or
  anti-align) and SALI $\to 0$ exponentially, $\propto e^{-(\lambda_1-\lambda_2)t}$. For a regular orbit in
  2 degrees of freedom the two vectors stay in the 2-D tangent space of the torus at different angles,
  and SALI fluctuates around a positive $O(1)$ value. The code records **SALI$_\text{min}$**, the
  smallest value reached by $t_\text{end}$; an orbit is called **chaotic if SALI$_\text{min} < 10^{-8}$**
  (`SALI_CHAOS`). The gap between the two classes is many orders of magnitude, so the threshold is not
  delicate — the colour scale of the maps shows this directly.
* **mLCE** (finite-time maximal Lyapunov exponent): $\lambda(t) = \frac1t \ln |u_1(t)|/|u_1(0)|$. For
  regular orbits it decays like $\ln t / t$ (deviation grows only linearly); for chaotic orbits it
  converges to $\lambda>0$. It is stored alongside SALI but SALI is used for classification because it
  separates the classes much faster.

**Stickiness.** A chaotic orbit can spend a long time trapped close to the boundary of a regular island
(near *cantori*, broken invariant curves), and during that time it behaves almost regularly. Such orbits
need long integrations before SALI collapses. Hence any "regular fraction" depends on $t_\text{end}$, and
the project quotes it at more than one $T$.

### 1.3 Periodic orbits, monodromy matrix and Greene's residue

A period-$n$ orbit is a fixed point of $P^n$. Linearising about it gives the $2\times2$ **monodromy matrix**
$M = DP^n$, with $\det M = 1$ (area preservation). Its eigenvalues are $\lambda, 1/\lambda$ with
$\lambda + 1/\lambda = \mathrm{Tr}\,M$. **Greene's residue**

$$R = \frac{2-\mathrm{Tr}\,M}{4}$$

classifies the orbit:

| R | Tr M | eigenvalues | type | on the section |
|---|---|---|---|---|
| $0<R<1$ | $-2<\mathrm{Tr}M<2$ | $e^{\pm 2\pi i\rho}$ on the unit circle | **stable (elliptic)** | centre of a regular island; $R=\sin^2(\pi\rho)$, $\rho$ = rotation number of nearby invariant curves around it |
| $R<0$ | $>2$ | real, positive, $\lambda>1$ | **unstable (hyperbolic)** | X-point; its stable/unstable manifolds form the separatrix, seeded with chaos |
| $R>1$ | $<-2$ | real, negative | **unstable (reflection-hyperbolic)** | X-point with flipping |
| $R=0$ | $2$ | double eigenvalue 1 | parabolic | e.g. every point of a resonant torus of an integrable system |

Transitions: when a stable orbit's $R$ passes through **1** (eigenvalues reach $-1$) it undergoes a
**period-doubling** bifurcation — it becomes reflection-hyperbolic and a stable period-2 orbit is born
next to it. When $R$ passes through **0** (eigenvalues reach $+1$) the bifurcation is of saddle-node or
pitchfork type (orbits are created/destroyed or exchange stability). In practice, an island centre whose
$R$ leaves $(0,1)$ means the island around it is destroyed or reorganised.

### 1.4 Poincaré–Birkhoff: what HH does to a Toda resonant torus

In an integrable system, on a torus with rational rotation number every orbit is periodic, so on the
section there is a whole continuous curve of fixed points of $P^n$, each with $R = 0$ (parabolic). The
Poincaré–Birkhoff theorem says that a generic small perturbation leaves only an even number of them:
alternately stable (elliptic, $R>0$) and unstable (hyperbolic, $R<0$). The stable ones become centres of a
chain of islands, the unstable ones the X-points between them, and the separatrix through the X-points is
where the first thin chaotic layer appears. For Toda the relevant torus is $I = 0$ (fully resonant: every
orbit on it is periodic with $T = 5.9497$ at $E=1/12$, Phase 2); HH breaks it into **3 stable + 3
unstable** period-1 orbits — the "stable triple" and "unstable triple" families below.

## 2. `scripts/sos_compare.py` → `figures/01_hh_phase_space/sos_compare.png`

### Question
How does the HH surface of section differ from that of the integrable Toda potential at the same energy?
This is the first, qualitative look at "HH = Toda + small $\Delta$": at low $E$ the two should look alike,
and the differences show where perturbation theory has work to do.

### Method
* For each $E$ (default $0.05$ and $1/12$) and each potential, 14 orbits are launched on the line
  $p_y = 0$ of the section, at $y_0$ evenly spaced across the allowed interval (`launch_grid`: interior
  points of $\{y : \Phi(0,y)<E\}$).
* Each orbit is integrated with `todahh.orbits.sos_points` (scipy DOP853, `rtol=1e-11`, `atol=1e-12`; event
  detection of $x=0$ with $p_x>0$) to $t = 1500$, i.e. ~240 crossings.
* Colour = value of Hénon's integral $I$ (`todahh.potentials.henon_integral`) at the launch point. In Toda
  $I$ is conserved, so it labels the torus: the two loop orbits (circulating clockwise and anticlockwise)
  are the extreme values $\pm I_\text{max}$, and $I = 0$ is the resonant torus. In HH, $I$ is *not*
  conserved; the colour is then only a label of the launch point (and tells you which Toda torus the HH
  orbit started on). The colour scale is symmetric about 0 and shared by the two panels of a row.

Why launch on $p_y = 0$: by the time-reversal symmetry $(t, p_y) \to (-t, -p_y)$ at $x=0$, every invariant
curve that is symmetric about $p_y=0$ crosses it, so one line of launch points samples every family.

### Code walkthrough
* `launch_grid(E, phi, n=14)` — launch $y_0$ values.
* `section_data(E, pot)` — runs the 14 orbits, records $y_0$, $I(y_0)$ and the section points; caches them
  in `results/sos_compare_<pot>_E<E>.npz` (~5 s per orbit, so ~5 min for the default figure on a busy
  machine; afterwards the figure redraws in seconds). `--recompute` ignores the cache.
* `main(energies)` — draws the grid of panels (one row per energy: Toda left, HH right).
* Run: `python scripts/sos_compare.py [E1 E2 ...] [--recompute]`.

### How to read the figure
* Axes: $y$ on the section (horizontal) and $p_y$ (vertical), equal scale. Grey curve: boundary of the
  allowed region, $p_y^2 = 2[E-\Phi(0,y)]$. Triangles on $p_y=0$: launch points.
* **Toda panels (left):** each colour is one smooth curve — integrability. The nested ovals on the right
  surround the section point of one loop orbit; the small oval on the left surrounds the point where the
  opposite-sense loop crosses; the crescent-shaped curves in between are the intermediate tori (the grey one is next to $I = 0$). (Phase 2
  showed these are all one family of tori, $I\in[-I_\text{max}, I_\text{max}]$; the oval/crescent
  distinction is only how the tori cut the plane $x=0$, not a separatrix.)
* Colour: Hénon's $I$ at the launch point, blue ($I<0$) – grey ($I\approx0$) – red ($I>0$); one colourbar
  per row (the range of $I$ grows with $E$).
* **HH panels (right):** the same overall pattern — most tori survive (KAM) but are deformed. The
  important new structure is near $I=0$: islands around the stable triple orbits at $(0, \pm0.20)$, bounded
  by a thin chaotic separatrix through the unstable triple orbits. With launch points only on $p_y = 0$
  this sample barely shows it; it is seen properly in the $E = 1/12$ panel of `figures/01_hh_phase_space/chaos_maps_hh.png`. These are
  the islands Phase 3 tries to predict.
* Rings that look dashed (in both Toda and HH) are tori whose rotation number is close to rational, not
  yet filled in by $t=1500$; they are not by themselves evidence of island chains.

### Caveats
* 14 orbits is a picture, not a census: small islands between launch lines are missed. Quantitative
  classification is the job of the chaos maps.
* In HH the colour is not a conserved quantity; do not read colour differences between Toda and HH
  panels as a physical result.

## 3. `scripts/phase1_demo.py`

Three experiments share this script. All expensive results are cached in `results/` and re-used, so by
default the script only redraws:

| cache file | contents | how produced | cost to recompute |
|---|---|---|---|
| `results/chaos_maps_hh.npz` | for each map energy, key `E<E:.5f>` → array `[Y, PY, log10 SALI_min, mLCE]`, 110×110 | `compute_maps()` → `todahh.grid.chaos_map(E, "hh", n=110, t_end=2000)` | several min per energy |
| `results/periodic_scan_hh.txt` | `E y py T residue` of every period-1 orbit found at each map energy | `compute_scan()` → `todahh.periodic.scan_periodic(E, n=1, grid=15, threshold=0.03, max_seeds=25)` | 0.5–1.5 min per energy |
| `results/regular_fraction_hh.txt` | `E`, regular fraction, 60×60 grid, $T=3000$ | `compute_fraction(3000)` | ~15–20 min |
| `results/regular_fraction_hh_T500.txt` | same, $T=500$ | `compute_fraction(500)` | ~5 min |

`periodic_scan_hh.txt` and `regular_fraction_hh_T500.txt` were added when the script was split into
compute/plot steps (the original script recomputed them on every run and did not save them); they
reproduce exactly what the original figures showed (same calls, same arguments).

Run: `python scripts/phase1_demo.py [maps] [fraction] [orbits] [--recompute]` (no names = all three
figures). `--recompute` ignores the caches.

### 3.1 Chaos maps → `figures/01_hh_phase_space/chaos_maps_hh.png`

**Question.** Where on the section is HH chaotic, and how does that change with energy? This is the
quantitative version of `figures/01_hh_phase_space/sos_compare.png`: every point of the section is classified, so island
boundaries and areas can be measured.

**Method.**
* `todahh.grid.section_grid` lays a uniform $110\times110$ grid over the rectangle enclosing the allowed
  region of the section (padding 0.01) and keeps the points inside it (~8,500–8,750 orbits per energy).
  Each grid point $(y, p_y)$ becomes an initial condition $(0, y, p_x, p_y)$ with $p_x>0$ fixed by $E$.
* All orbits are integrated in lock-step by `todahh.fastint.run` (Yoshida 4th-order symplectic scheme,
  $dt = 0.02$, energy error $|\Delta E| \lesssim 10^{-8}$) to $t = 2000$ (~320 orbital periods), together
  with their two deviation vectors; SALI$_\text{min}$ and mLCE are returned per orbit. The symplectic
  fixed-step scheme is used here (rather than DOP853) because it vectorises over thousands of orbits and
  its tangent map is exact for the discrete map.
* Classification: chaotic iff SALI$_\text{min} < 10^{-8}$. Because grid points are uniform in $(y, p_y)$,
  the fraction of grid points that are regular **is** the regular fraction of the section area.
  (Section area is the natural measure: the return map preserves it.)
* Periodic orbits: `scan_periodic` evaluates the return map at a 15×15 grid of seeds, keeps those that
  return within 0.03 of themselves, Newton-refines the best 25 (`find_periodic`), and removes duplicates.
  It is a quick search; it misses orbits whose seeds return poorly (see caveats).
* Energies: $1/12, 1/10, 1/8, 0.14, 1/6.5 \approx 0.1538$ — from almost fully regular to mostly chaotic.

**How to read it.** Five map panels + a key panel.
* Axes: $y$ (section $x=0$, $p_x>0$) and $p_y$, equal scale. White outside the coloured region is
  energetically forbidden.
* Colour: $\log_{10}$ SALI$_\text{min}$ (shared colourbar, fixed range −12…0 in every figure of the
  project). Pale yellow/orange ≈ 0 to −4: regular. Black ≲ −8: chaotic. The cyan line on the colourbar
  marks the threshold −8. Almost no pixels fall between −8 and −4: the classification is clean.
  Speckle within regular regions (−1 to −3) is the normal fluctuation of SALI on tori, not chaos.
* Cyan open circles: stable period-1 orbits ($0<R<1$, island centres). Cyan crosses: unstable ($R<0$ or
  $R>1$, X-points).
* Panel titles: $E$ and the regular area fraction.

**Results** (from `results/chaos_maps_hh.npz`):

| E | regular area | median mLCE of chaotic orbits (t = 2000) | period-1 orbits found by the scan |
|---|---|---|---|
| 1/12 = 0.0833 | 99.5% | 0.017 | 7: 2 loop (stable, R = 0.338), 3 unstable triple (R = −0.130), 2 stable triple (R = 0.170) |
| 1/10 | 91.4% | 0.026 | 3: loop (stable, R = 0.478), 2 unstable triple (R = −0.239) |
| 1/8 | 44.8% | 0.050 | 1: anticlockwise loop, crossing at y = −0.372 (stable, R = 0.726) |
| 0.14 | 29.0% | 0.075 | 3: loop (stable, R = 0.895), 2 unstable triple (R = −0.745) |
| 1/6.5 = 0.1538 | 15.3% | 0.104 | 1: unstable triple (R = −1.028) |

(Regular orbits have mLCE ≈ 0.003 at $t = 2000$ at every $E$ — the $\ln t/t$ floor, not a real exponent.)

* $E=1/12$: essentially regular. The only chaos is a hair-thin layer along the separatrix through the
  three unstable triple X-points (at $(-0.120, 0)$ and $(0.211, \pm0.278)$) — exactly the Poincaré–Birkhoff
  picture of §1.4. The stable triple orbits at $(0, \pm 0.204)$ are the centres of the islands it encloses;
  the loop orbit is at $(0.255, 0)$ (clockwise) and $(-0.304, 0)$ (anticlockwise).
* $E=1/10$: the separatrix layer has thickened into a visible chaotic band; secondary island chains appear.
* $E=1/8$: the classic HH picture — a connected chaotic sea, the large loop island on the right, the
  crescent island on the left, and the triple-orbit islands breaking into smaller islands.
* $E=0.14, 0.154$: the sea dominates; only the loop island and a thin crescent survive.
  The chaotic orbits' Lyapunov exponent grows ×6 from $E=1/12$ to $0.154$.

**Caveats.**
* $T=2000$ is not converged for sticky orbits (see 3.2): the regular fractions are upper bounds.
* `scan_periodic` finds fewer orbits as $E$ grows (the 15×15 seed grid is too coarse once the map is
  strongly twisted, and Newton fails from poor seeds). The missing orbits do exist — they are found by
  continuation in `periodic_families.py`. So "no marker" does not mean "no periodic orbit".
* The stable triple member that moves along the $y$-axis lies *in* the plane $x=0$, never crosses it
  transversally, and so never appears on this section.

### 3.2 Regular fraction vs energy → `figures/01_hh_phase_space/regular_fraction_hh.png`

**Question.** How much of HH phase space is regular, as a function of $E$ — the classic Hénon–Heiles
(1964) curve — and how much does the answer depend on integration time?

**Method.** `chaos_map(E, "hh", n=60, t_end=T)` at 14 energies from 0.06 to $1/6-0.002$, for $T = 500$ and
$T = 3000$. A coarser grid (60×60, ~2,600 orbits) than the maps because only the fraction is needed; the
grid quantisation error on the fraction is well below 1%.

**How to read it.** $x$: energy. $y$: regular fraction of the section area. Black circles: $T=3000$;
grey squares: $T=500$. The orange band between them is the fraction of the section occupied by **sticky
chaotic orbits** — chaotic, but not yet detected as such by $T=500$. Dotted vertical line: escape energy
$1/6$. Dashed blue vertical lines: the five energies of the chaos maps.

**Results** (`results/regular_fraction_hh.txt`, `results/regular_fraction_hh_T500.txt`):

| E | regular, T = 500 | regular, T = 3000 | difference (sticky orbits) |
|---|---|---|---|
| 0.0600 | 1.000 | 1.000 | 0.000 |
| 0.0681 | 1.000 | 1.000 | 0.000 |
| 0.0761 | 1.000 | 1.000 | 0.000 |
| 0.0842 | 1.000 | 0.991 | 0.009 |
| 0.0922 | 0.999 | 0.965 | 0.034 |
| 0.1003 | 0.990 | 0.896 | 0.094 |
| 0.1083 | 0.950 | 0.779 | 0.171 |
| 0.1164 | 0.843 | 0.641 | 0.202 |
| 0.1244 | 0.688 | 0.449 | 0.239 |
| 0.1325 | 0.507 | 0.374 | 0.132 |
| 0.1405 | 0.362 | 0.261 | 0.101 |
| 0.1486 | 0.227 | 0.178 | 0.049 |
| 0.1566 | 0.189 | 0.144 | 0.045 |
| 0.1647 | 0.094 | 0.038 | 0.056 |

* Fully regular below $E \approx 0.08$ (at $T=3000$ chaos first appears between 0.076 and 0.084); the
  regular fraction then falls steeply, through 0.45 at $E\approx 1/8$, to 4% at $E = 0.165$.
* The $T=500$ curve lies systematically higher. The gap is largest (0.17–0.24) at $E\approx0.11$–0.125,
  where large islands with long, sticky boundaries coexist with a sea that is still small. At
  $E\approx1/8$ 43% of the orbits classified chaotic at $T=3000$ (0.239 of 0.551) were still "regular" at $T=500$.
  Even $T=3000$ is an upper bound.
* The $T=3000$, 60² values agree with the 110², $T=2000$ maps to within the expected small $T$ and grid
  differences (e.g. 0.449 at $E=0.1244$ vs 0.448 at $E=0.125$).
* Cost note: the $T=500$ curve was not stored by the original version of the script; it was recomputed
  (deterministic: same grid, same random seed for the deviation vectors) in ~5 min when the script was
  refactored. The $T=3000$ curve is the original stored result.

**Caveat.** "Regular" means "not flagged chaotic by time $T$"; the curve converges from above as $T$ grows.
The project uses $T \ge 2000$ for this reason and quotes the $T$-dependence.

### 3.3 Periodic-orbit shapes → `figures/01_hh_phase_space/periodic_orbits_hh.png`

**Question.** What do the period-1 orbits look like in configuration space? This connects section
points (circles and crosses on the maps) to physical orbits and identifies the families.

**Method.** For each orbit in `results/periodic_scan_hh.txt` at $E = 1/12$ and $1/8$, `orbit_points`
integrates one period $T$ (DOP853, `rtol=1e-12`) from its section point. Each orbit is assigned to a
family by its period, matching the continuation table `results/periodic_families_hh.txt` (`family_of`;
the families' periods differ by ≥ 0.4, so this is unambiguous).

**How to read it.** Axes: configuration-space $x$ and $y$, equal scale. Dark grey: zero-velocity curve
$\Phi(x,y) = E$ (the orbit cannot go outside it). Light grey: $\Phi = 1/6$, the escape contour through the
three saddles (it includes the straight line $y=-1/2$). Colour = family; the legend gives stability, $T$
and $R$. Markers on the dotted line $x=0$: where each orbit crosses the section with $p_x>0$ (the points
marked on the chaos maps): circle = stable, cross = unstable. Green dotted line along the $y$-axis: the
third stable-triple orbit, which cannot be found on this section; it is drawn from the symmetry (straight
line between the turning points $\Phi(0,y)=E$), not computed. Note boxes explain the overlapping loop
orbits and the missing orbits at $E = 1/8$.

**Results.**
* **Loop orbit** (blue, $T = 6.135$, $R = 0.338$ at $E=1/12$): a rounded triangle circulating around the
  origin; the clockwise and anticlockwise versions trace the same curve, so they overlap, but they cross
  the section at different points ($y = 0.255$ and $y = -0.304$).
* **Stable triple** (green, $T = 6.902$, $R = 0.170$): three straight-line librations through the origin
  along the three symmetry axes of HH (the $y$-axis and the two lines through the origin at $\pm 30°$ to
  the $x$-axis; $\Phi_{HH} = r^2/2 + (r^3/3)\sin 3\theta$). Only two
  cross $x=0$ transversally; the one along the $y$-axis lies in the section plane. These are Toda's line
  orbits on the $I=0$ resonant torus, kept stable by $\Delta$.
* **Unstable triple** (red, $T = 6.716$, $R = -0.130$): three curved librations, each crossing one symmetry
  axis at right angles. These are the X-points of the triple-orbit island chain.
* At $E = 1/8$ the scan finds only the loop orbit ($T = 6.076$, $R = 0.726$); the others exist (see 4)
  but are not found from the coarse seed grid.

## 4. `scripts/periodic_families.py` → `figures/01_hh_phase_space/periodic_families_hh.png`, `results/periodic_families_hh.txt`

### Question
How does the stability of each period-1 family change with energy? An island exists around a stable
orbit; when its residue leaves $(0,1)$, the island is destroyed or reorganised. This gives energies at which
specific islands should disappear from the chaos maps, and the residue curves $R(E)$ are a sharp test of
perturbation theory (Phase 3: the pendulum model predicts the libration frequency about an island centre,
hence $R(E)$).

### Method
* Seeds: `scan_periodic` at $E_0 = 1/12$, where it finds all 7 period-1 section points. Orbits related by
  the 3-fold symmetry or by reversing the sense of rotation have identical $T$ and $R$; one representative
  of each $(T, R)$ class is kept → 3 families.
* **Natural-parameter continuation** (`continue_family`): step $E$ (40 steps up to $1/6 - 0.001$, 20 steps
  down to 0.02); at each step Newton (`find_periodic`) starts from a linear extrapolation of the previous
  two solutions. Continuation stops if Newton fails or the solution jumps by > 0.1 (no family stopped here).
  This is why continuation finds orbits at high $E$ that the grid scan misses: it always starts Newton
  within a small distance of the solution.
* Newton details (`todahh/periodic.py`): the return map $P^n$ is computed with DOP853, `rtol=1e-12`,
  `atol=1e-13`, by event detection; the monodromy $M = DP$ is a central finite-difference Jacobian with
  step $h = 10^{-6}$ (accurate to ~$10^{-5}$, sufficient for both Newton and $R$); steps are damped to
  length ≤ 0.05; convergence at $|P(z)-z| < 10^{-10}$.
* Output table: `family E y py T residue` per row (161 rows). This table is read by
  `islands_compare.py`, `loop_chains.py`, `phase3_summary.py`, `stability_compare.py`,
  `sticky_attribution.py`, so its format must not change.

### Code walkthrough
* `compute()` — seeding + continuation + writes the table (~10–20 min; only with `--compute` or if the table
  is missing).
* `plot()` — reads the table and draws the figure; `crossings()` finds where $R$ crosses 0 or 1 by linear
  interpolation and prints them (used for the annotations).
* Run: `python scripts/periodic_families.py` (plot only, seconds) or `... --compute`.

### How to read the figure
* **Left: Greene residue $R$ vs $E$.** Green band $0<R<1$: stable. Above 1: reflection-hyperbolic (crossing
  $R=1$ is a period-doubling). Below 0: hyperbolic. Thin grey line at $E=1/12$: where the families were
  seeded. Dotted line: escape energy.
* **Right: period $T$ vs $E$.** Dotted horizontal line $T = 2\pi$: the harmonic small-oscillation limit.
* Colours/markers: blue circles = loop, red crosses (dashed) = unstable triple, green squares = stable triple.

### Results (energies of stability changes by linear interpolation of the table)
* All three families: $R \to 0$ and $T \to 2\pi$ as $E \to 0$ (the potential becomes a 1:1 isotropic
  oscillator, which is degenerate: every orbit is periodic, $R = 0$).
* **Loop orbit:** stable from $E\to0$ up to $E \approx 0.149$ ($R$ crosses 1 between 0.1471 and 0.1492);
  beyond, reflection-hyperbolic (period-doubling). $R = 0.338$ at $E = 1/12$, 0.533 at 0.106, 0.720 at
  0.1245, 1.22 at 0.1657. Period decreases slightly, 6.24 → 6.02. This is why the loop island breaks up
  between the $E=0.14$ and $0.154$ maps.
* **Unstable triple:** hyperbolic ($R<0$) throughout, $R = -0.0014$ at $E = 0.02$, $-0.130$ at $1/12$,
  $-1.32$ at 0.1657.
* **Stable triple:** stable up to $E \approx 0.135$ ($R$ crosses 1); reflection-hyperbolic for
  $0.135 < E < 0.152$ (max $R = 1.139$ at $E = 0.145$); stable again from 0.152 until $R$ crosses 0 at
  $E \approx 0.1616$; $R < 0$ (hyperbolic) at the next table point $E = 0.1636$ ($R = -0.156$). The
  period grows rapidly (6.90 at $1/12$ → 10.08 at 0.1636) as the line orbit runs up towards the escape
  saddles, where it would take infinite time.

### Caveats
* **Last point of the stable-triple family** ($E = 0.1657$: $R = 0.835$, $T = 11.19$): $T$ jumps by 1.1 in
  one step while the previous steps changed it by ≤ 0.5, and $R$ jumps from −0.156 back into the stable
  band. Near a bifurcation ($R$ crossing 0) and close to the saddle, natural-parameter continuation can
  step onto a different branch. Treat this point as unverified (PLAN.md does not mention a re-stabilisation).
* The bifurcations are located only to the step size (0.002 in $E$); the products of the bifurcations
  (period-2 orbits born at $R=1$, orbits created at $R=0$) are not followed.
* Only period-1 orbits. The island chains seen at $E\ge 0.1$ (e.g. the 5-island chain around the loop at
  $E=1/8$) are higher-period orbits.
* The monodromy is a finite-difference Jacobian (not the variational equations as PLAN.md's Phase 1.1
  item says); its accuracy (~$10^{-5}$ in $M$) is ample for the residues quoted to 3 decimals.

## 5. Results summary (Phase 1)

* HH is ≥ 99% regular below $E\approx0.084$; regular fraction 0.90 at $E = 0.10$, 0.45 at 0.124, 0.26 at
  0.14, 0.04 at 0.165 ($T = 3000$). Shorter integrations overestimate it because of sticky orbits.
* At $E = 1/12$: 2 stable loop crossings ($R = 0.338$), 3 unstable triple ($R = -0.130$), 2 visible stable
  triple ($R = 0.170$, third member in the section plane).
* Toda at $E = 1/12$ has a continuum of $R \approx 0$ fixed points with $T = 5.9497$ (the $I=0$ resonant
  torus); HH breaks it into the stable + unstable triples — Poincaré–Birkhoff, and the first island Phase 3
  must predict.
* Loop family stable until a period-doubling at $E \approx 0.149$; stable triple loses stability at 0.135,
  regains it at 0.152, loses it again ($R<0$) at ≈ 0.162; unstable triple hyperbolic throughout.
* Chaotic-sea Lyapunov exponent (median, $t=2000$) rises from 0.017 ($E=1/12$) to 0.05 ($1/8$) and 0.10
  ($0.154$).
