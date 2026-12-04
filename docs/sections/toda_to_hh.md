# From Toda to Hénon–Heiles: how chaos grows along interpolating paths (item 5)

> **Figures (updated 2026-12-04).** The figures were moved into `figures/<folder>/`, relabelled, and some were split into several files (`<name>__<part>.png`). The current panel-by-panel reading guide is [docs/figures/05_origin_of_chaos.md](../figures/05_origin_of_chaos.md). Where this document refers to panel letters of a figure that has since been split, the figure guide is authoritative.

Scripts covered: `scripts/toda_to_hh.py`, `scripts/truncation_onset.py`.
Figures: `figures/05_origin_of_chaos/toda_to_hh_maps__{mixing,truncation}.png`, `figures/05_origin_of_chaos/toda_to_hh_scaling__{mixing,truncation}.png`, `figures/05_origin_of_chaos/toda_to_hh_order__{distance,fractional,vs_energy}.png`.
Results: `results/toda_to_hh.txt`, `results/truncation_onset.txt`, chaos maps `results/chaosmap_{toda,hh,mix*,toda<N>,ord*}_E*_n100_T3000.npz`.
Library: `todahh/family.py` (the interpolating potentials, documented in full here), `todahh/grid.py` and
`todahh/fastint.py` (chaos maps; documented in depth in `docs/sections/library.md`), `todahh/plotstyle.py`.

---

## 0. The question and why it matters

The project treats HH as Toda plus a perturbation,
$\Phi_{HH} = \Phi_T + \Delta$, $\Delta = O(r^4)$. Perturbation theory in $\Delta$ (Phases 2–3) predicts
individual islands. This part asks the global question that sits behind all of it:

1. **How does chaos appear as we move from Toda (integrable, no chaos) to HH?** Is the chaotic area
   exponentially small for a weak perturbation, as KAM theory leads one to expect, and where does it take off?
2. **How many terms of Toda's Taylor series are needed to suppress HH's chaos?** HH *is* Toda's Taylor
   series cut at third order. If the fourth-order term is put back, is the system nearly Toda-like again?
   (PLAN item 5: "Toda truncated at $n$ terms: how much resonance overlap?")
3. **Is the amount of chaos set only by how far the potential is from Toda?** If so, a single number
   $\delta$ ("distance from Toda") would predict the chaotic fraction on every path.

This matters for the main theme of the project: if chaos depended only on the distance from Toda,
Toda would be *the* natural integrable reference for HH. The answer turns out to be no — the
*angular shape* of the departure matters, and some truncations are closer to a *different*
integrable system (a central potential) than to Toda.

Units throughout: unit small-oscillation frequency (period $2\pi$); $E$ in the units of $\Phi$.
HH is bound for $E<1/6$; Toda is bound at every $E$.

---

## 1. Physics

### 1.1 Toda's Taylor series in polar coordinates

Toda is a sum of three exponentials, $\Phi_T = \frac1{24}\sum_{j=1}^3 e^{u_j} - \frac18$ with
$u_j = \mathbf d_j\cdot(x,y)$, $\mathbf d_1 = (2\sqrt3, 2)$, $\mathbf d_2 = (-2\sqrt3, 2)$, $\mathbf d_3 = (0,-4)$:
three unit-strength walls at 120° to each other. Expanding each exponential,
$\Phi_T = \sum_{n\ge2} P_n$ with $P_n = \frac1{24\,n!}\sum_j u_j^n$ (the $n=0,1$ terms cancel the $-1/8$ and each other).
With $x = r\cos\theta$, $y = r\sin\theta$ (verified with sympy):

$$
\Phi_T = \underbrace{\tfrac12 r^2}_{P_2} + \underbrace{\tfrac13 r^3\sin3\theta}_{P_3}
+ \underbrace{\tfrac12 r^4}_{P_4} + \underbrace{\tfrac13 r^5\sin3\theta}_{P_5}
+ \underbrace{\left(\tfrac29 - \tfrac1{45}\cos6\theta\right) r^6}_{P_6}
+ \underbrace{\tfrac{2}{15} r^7 \sin3\theta}_{P_7}
+ \underbrace{\left(\tfrac1{18} - \tfrac4{315}\cos6\theta\right) r^8}_{P_8} + \dots
$$

- $P_2 + P_3 = \Phi_{HH}$ exactly ($\tfrac13 r^3\sin3\theta = x^2y - y^3/3$). So $\Delta = \Phi_{HH}-\Phi_T = -(P_4+P_5+\dots)$.
- Only harmonics $m = 0, 3, 6, \dots$ appear: **every truncation keeps the 3-fold (120°) symmetry**
  and the reflection $x\to-x$ of both HH and Toda. Truncation changes radial profile and anisotropy,
  not symmetry.
- Even orders are **mostly central**: $P_4 = r^4/2$ is exactly isotropic; $P_6$ and $P_8$ have
  isotropic parts with a $\cos6\theta$ modulation of relative size 10% and 23%.
- Odd orders are **purely anisotropic**: $\propto\sin3\theta$ (for $n\le7$; from $n=9$ also $\sin9\theta$),
  i.e. positive in three directions and negative in the three opposite ones.

### 1.2 The truncated potentials $\Phi_N = \sum_{n=2}^{N} P_n$ (`toda<N>`)

$N=3$ is HH, $N\to\infty$ is Toda. What each truncation looks like:

- **Odd $N$ (3, 5, 7): unbounded.** The leading term $\propto r^N\sin3\theta$ goes to $-\infty$ in three
  directions, so there are three escape saddles, like HH. Escape energies (`family.escape_energy`, lowest
  maximum of $\Phi_N(0,y)$): $N=3$: $1/6$; $N=5$: $0.359$; $N=7$: $0.649$.
- **$N=4$: $\Phi_4 = \Phi_{HH} + r^4/2 = \tfrac12 r^2 + \tfrac13 r^3\sin3\theta + \tfrac12 r^4$.**
  Central at small $r$ ($r^2/2$) *and* at large $r$ ($r^4/2$); the only anisotropy is the cubic term, whose
  ratio to the central part, $\tfrac13 r^3/(\tfrac12 r^2 + \tfrac12 r^4)$, never exceeds $1/3$ (at $r=1$).
  Along the worst direction $\sin3\theta=-1$, $d\Phi_4/dr = r(1 - r + 2r^2) > 0$ for all $r>0$: **no saddle
  points at any energy**. $\Phi_4$ is therefore close to a central potential — which is integrable
  (angular momentum is conserved) — at every energy, so it is near-integrable for a reason that has
  nothing to do with Toda. Prediction: little or no chaos up to high energy.
- **Even $N\ge6$: bounded but anisotropic.** The leading term is positive in every direction
  (bounded, no escape), but carries a $\cos6\theta$ modulation (hexagonal equipotentials at high $E$).
  At low $E$ these potentials are very close to Toda (the difference starts at $r^{N+1}$); at high $E$ the
  leading term dominates and its anisotropy can produce chaos.

### 1.3 The mixing path $\Phi_\lambda = \Phi_T + \lambda\Delta$ (`mix<λ>`)

$\Phi_\lambda = (1-\lambda)\Phi_T + \lambda\Phi_{HH}$, $\lambda = 0$ Toda, $\lambda = 1$ HH. $\lambda$ is exactly the
bookkeeping parameter of Toda-based perturbation theory ($H = H_T + \lambda\Delta$): first-order quantities
scale with $\lambda$, island widths with $\sqrt\lambda$. The *shape* of the departure from Toda is the same
for all $\lambda$, only its strength changes. Since $\Delta = O(r^4)$ and the orbit size grows with $E$
($r^2\sim E$), the relative size of the perturbation is roughly $\lambda\Delta/E \sim \lambda E$: chaos should
need larger $\lambda$ at lower $E$.

### 1.4 The fractional-order path $\Phi_s = \Phi_{HH} + (s-3)P_4$, $s\in[3,4]$ (`ord<s>`)

Slides the isotropic quartic term $r^4/2$ into HH: $s=3$ is HH, $s=4$ is $\Phi_4$. It isolates the
effect of the one term that distinguishes HH from the near-central $\Phi_4$. (General form in code:
$\Phi_s = \Phi_N + f\,P_{N+1}$, $N=\lfloor s\rfloor$, $f = s-N$, written as $(1-f)\Phi_N + f\Phi_{N+1}$.)

### 1.5 KAM expectation for small $\lambda$

Toda is integrable, so for small $\lambda$ KAM theory says most invariant tori survive; the measure of
destroyed tori goes to zero as $\lambda\to0$. Each resonance $\mathbf k\cdot\boldsymbol\Omega = 0$ of Toda turns
into a pendulum-like island of width $\propto\sqrt{\lambda|h_{\mathbf k}|}$ (Phase 3), with libration
frequency $\omega_0\propto\sqrt\lambda$. The chaos for small $\lambda$ lives only in thin layers around these
islands' separatrices. A separatrix driven at frequency $\Omega$ splits by an amount
$\propto e^{-\pi\Omega/2\omega_0}$ (Melnikov / Chirikov), so the chaotic layer area is expected to scale as

$$ f_{\rm chaos}(\lambda) \sim A\, e^{-c/\sqrt\lambda}, \qquad\text{i.e.}\quad \log f_{\rm chaos}\ \text{linear in}\ 1/\sqrt\lambda .$$

When $\lambda$ is large enough for neighbouring islands to overlap (Chirikov), chaos becomes widespread
and this law no longer applies: the chaotic fraction rises steeply and saturates. Panel (b) of
`figures/05_origin_of_chaos/toda_to_hh_scaling__{mixing,truncation}.png` tests the exponential law.

### 1.6 What is measured on each potential

All measurements come from a **SALI chaos map** of the surface of section $x=0$, $p_x>0$, plotted in
$(y,p_y)$ (`todahh/grid.chaos_map`; full description in `library.md`):

- **Chaotic fraction** $f_{\rm chaos}$: fraction of allowed grid points with $\min_t \mathrm{SALI} < 10^{-8}$
  by $T=3000$. The section map is area-preserving in $(y,p_y)$, so a uniform grid samples the invariant
  measure on the section; $f_{\rm chaos}$ is the fraction of the section's (Liouville) area that is chaotic.
  SALI (Smaller Alignment Index, Skokos 2001) is $\min(|u_1+u_2|,|u_1-u_2|)$ for two unit deviation vectors:
  it stays $O(1)$ (fluctuates about a positive value) on regular orbits and falls to 0 exponentially,
  $\propto e^{-\chi t}$, on chaotic orbits in 2 degrees of freedom (the second Lyapunov exponent is 0).
- **Lyapunov exponent of the sea** $\chi$ (code: `lam` / column `lambda_sea`; called $\chi$ in figures to
  avoid a clash with the mixing strength $\lambda$): the median over chaotic grid points of the finite-time
  maximal Lyapunov exponent at $T=3000$. Only computed when $\ge 5$ points are chaotic. $1/\chi$ is the
  Lyapunov time (time for a small error to grow by $e$). For regular orbits the finite-time exponent decays
  like $\ln t/t \approx 0.003$ at $T=3000$, well below any sea value measured here (medians $\ge 0.01$).
- **Stickiness proxy** (mixing path only): fraction of chaotic points whose detection time $t_{\rm chaos}$
  (first time SALI $<10^{-8}$) exceeds 40 Lyapunov times, $\chi\,t_{\rm chaos} > 40$. A chaotic orbit that
  starts on or gets trapped near an island boundary (cantori) behaves regularly for a long time before
  SALI collapses; measuring the delay in Lyapunov times removes the trivial effect that a more
  chaotic sea (larger $\chi$) is detected faster. Same definition as `scripts/stickiness.py`.
- **Distance from Toda** $\delta = \max|\Phi-\Phi_T|/E$ on the equipotential $\Phi = E$
  (`truncation_onset.delta_toda`): the largest relative change of the potential, measured where it is
  felt most, the edge of the allowed region at this energy.

---

## 2. Method and parameter choices

| choice | value | reason |
|---|---|---|
| grid | $100\times100$ over the bounding box of the section; ≈7,200–8,200 allowed points | 1 pixel ≈ $1.3\times10^{-4}$ of the area: resolves fractions down to $\sim10^{-4}$ at a few CPU-minutes per map |
| integration time | $T = 3000$ (≈480 small-oscillation periods) | Phase 1: $T\ge2000$ needed because sticky orbits are misclassified as regular at $T=500$ |
| chaos threshold | SALI $<10^{-8}$ | regular orbits never get near it; chaotic ones reach it in a few hundred Lyapunov times at most |
| integrator | Yoshida 4th order, $dt=0.02$, tangent map of the same scheme | $\max|\Delta E| \lesssim 3\times10^{-8}$ at $E\le0.163$, $\le 8\times10^{-6}$ for the high-$E$ truncations ($N=8$, $E=1.5$) |
| energies, `toda_to_hh.py` | $1/12, 0.125, 0.15, 0.163$ | all $< 1/6$, so every potential on both paths is bound and the same energies can be compared; span "HH almost regular" (0.6% chaotic) to "HH almost all chaotic" (95%) |
| mixing steps | $\lambda = 0, 0.05, \dots, 1$ | 21 points resolve onset and rise |
| truncation orders | $N = 3,4,5,6,7,8,10,\infty$ | $N=10$ is indistinguishable from Toda at these $E$ |
| fractional order | $s = 3.0, 3.1, \dots, 4.0$ at $E = 0.125, 0.15, 0.163$ | where HH has substantial chaos to remove |
| onset scan | $N=3$: $E = 0.1$–$0.163$; $N=4$: 0.15–1.0; $N=5$: 0.2–0.35 (below its escape at 0.359); $N=6$: 0.2–1.2; $N=8$: 0.3–1.5 | bracket the energy where each order becomes chaotic |
| escape radius | $R_{\rm esc}=2$ (`toda_to_hh`), 4 for high-$E$ bound truncations (`truncation_onset`) | bound potentials at $E\sim1$ reach $r\approx1.4$; all runs are below escape energies, so no orbit actually escapes |
| $\delta$ | 720 rays, first crossing of $\Phi=E$ on $r\in(0,3]$ by bracketing + Brent | 0.5° resolution; first crossing avoids the far side of HH-like saddles |

---

## 3. Code walkthrough

### 3.1 `todahh/family.py` — the interpolating potentials

Every potential is a triple `(phi, force, hess)` of vectorised functions of `(x, y)`; `register(name)` inserts
it into the global registries `potentials.POTENTIALS` and `fastint.HESSIANS`, after which every tool
(`fastint.run`, `grid.chaos_map`, `periodic`, …) can use it by name. Names:

| name | potential | constructor |
|---|---|---|
| `toda<N>` (e.g. `toda5`) | $\Phi_N$, Toda's exponentials replaced by their order-$N$ Taylor polynomials | `truncated(N)` |
| `mix<λ>` (e.g. `mix0.350`) | $(1-\lambda)\Phi_T + \lambda\Phi_{HH}$ | `mixed(lam)` |
| `ord<s>` (e.g. `ord3.20`) | $(1-f)\Phi_N + f\Phi_{N+1}$, $N=\lfloor s\rfloor$, $f=s-N$ | `fractional(s)` |
| `harm…` | harmonic channels (other section, `todahh/harmonics.py`) | |

- `_S(u, m)`: Taylor polynomial $\sum_{n\le m} u^n/n!$ by Horner's rule.
- `truncated(N)`: $\Phi_N = \frac1{24}\sum_j S_N(u_j) - \frac18$. Because $dS_N/du = S_{N-1}$, the force is
  $-\frac1{24}\sum_j S_{N-1}(u_j)\,\mathbf d_j$ and the Hessian $\frac1{24}\sum_j S_{N-2}(u_j)\,\mathbf d_j\mathbf d_j^{T}$ — exact, no
  finite differences (the Hessian is needed for the SALI tangent map).
- `mixed(lam)`: linear combination of Toda's and HH's phi, force, Hessian.
- `fractional(s)`: linear combination of `truncated(N)` and `truncated(N+1)`.
- `escape_energy(name)`: lowest local maximum of $\Phi(0,y)$ on $0<y\le3$ (the symmetry axis through a
  saddle); `inf` if none (bounded).
- Tests (`tests/test_family.py`): `toda3` equals HH and large $N$ approaches Toda; forces and Hessians
  agree with finite differences; escape energies.

### 3.2 `todahh/grid.py` — chaos maps (summary; details in `library.md`)

`section_grid(E, pot, n)` builds an $n\times n$ grid over the allowed $(y,p_y)$ region on $x=0$ (only the
connected interval containing $y=0$) and the start vectors with $p_x = \sqrt{2(E-\Phi)-p_y^2}$.
`chaos_map` integrates them with `fastint.run` (SALI + finite-time Lyapunov exponent + detection time) and
returns grids `log_sali`, `mlce`, `chaotic`, `t_chaos`, `mask`. `chaos_map_cached` stores each map as
`results/chaosmap_<pot>_E<E:.5f>_n<n>_T<T>.npz` and reloads it on later calls. Note: the cache key
contains only `pot, E, n, T` — changing `dt`, the threshold, or `R_ESCAPE` does not invalidate it.

### 3.3 `scripts/toda_to_hh.py`

Data flow:

```
tasks()  ->  (E, path, p) for 4 energies x (21 mixing λ + 6 truncations + Toda), duplicates removed
work()   ->  register potential, chaos_map_cached(E, pot, n=100, T=3000), metrics()
metrics()->  chaotic fraction, median Lyapunov exponent χ of chaotic pixels, stickiness proxy
main()   ->  results/toda_to_hh.txt   (columns: E potential chaotic_fraction lambda_sea slow_detect_frac)
plot()   ->  plot_scaling() -> figures/05_origin_of_chaos/toda_to_hh_scaling__{mixing,truncation}.png
             plot_maps()    -> figures/05_origin_of_chaos/toda_to_hh_maps__{mixing,truncation}.png  (reads the cached maps)
```

- `pot_name(path, p)`: maps `("mix", 0)`→`toda`, `("mix", 1)`→`hh`, `("trunc", 3)`→`hh`, `("trunc", inf)`→`toda`, else `mix<λ>`/`toda<N>`.
- `load_results()` reads `results/toda_to_hh.txt` back; `load(E, name)` reads a cached map and refuses
  to compute a missing one (so replotting can never start an integration).

How to run:

```
python scripts/toda_to_hh.py --plot-only   # redraw both figures from the txt + cached maps (~1 min)
python scripts/toda_to_hh.py               # full run: 108 maps on a 14-process Pool; missing maps
                                           # are computed (minutes each), present ones reloaded
```

### 3.4 `scripts/truncation_onset.py`

```
tasks()      -> 33 fractional-order maps (s = 3.0..4.0 x 3 energies) + 29 onset maps (N = 3,4,5,6,8)
work()       -> get_map() (sets fastint.R_ESCAPE, chaos_map_cached), metrics() from toda_to_hh
             + the 84 mixing maps of toda_to_hh (reused from the cache)
delta_toda() -> δ for every (potential, E)
main()       -> results/truncation_onset.txt (E kind param potential chaotic_fraction lambda_sea delta_toda)
plot()       -> figures/05_origin_of_chaos/toda_to_hh_order__{distance,fractional,vs_energy}.png
```

`name_for(kind, p)` maps `order 3.0`→`hh`, `order 4.0`→`toda4`, other $s$→`ord<s>`; `trunc 3`→`hh`.
It imports `metrics, pot_name, LAMS, _zero_band` from `toda_to_hh.py`.

How to run:

```
python scripts/truncation_onset.py --plot-only   # redraw from results/truncation_onset.txt (seconds)
python scripts/truncation_onset.py               # full run, 14 processes; last full run 59 min wall
                                                 # (results/logs/truncation_onset.log)
```

---

## 4. Figures: how to read them

### 4.1 `figures/05_origin_of_chaos/toda_to_hh_maps__{mixing,truncation}.png` — where on the section the chaos is

Eight rows in four pairs, one pair per energy (row labels on the left). In each pair the **top row** is the
mixing path $\lambda = 0, 0.2, 0.4, 0.5, \dots, 1$ (Toda → HH, left → right); the **bottom row** is the
truncation path $N = \infty$ (Toda), 10, 8, 7, 6, 5, 4 (the $N=3$ panel would be HH, which is the $\lambda=1$
panel above it; the empty slot explains this). Each panel is the section $x=0$, $p_x>0$: horizontal $y$,
vertical $p_y$, with the same axes within a pair. Colour is $\log_{10}$ SALI on the colourbar at the right:
black ($<-8$, below the cyan mark) = chaotic, pale yellow ($\approx 0$) = regular. Panel titles give the
chaotic area fraction ("<1%" means non-zero but below 1%).

What to look for: in Toda and all truncations every panel is pale (no chaos). Along the mixing path the
chaos first appears as thin black threads through X-points of the triple-orbit island chain
(e.g. $\lambda=0.5$ at $E=0.163$, $\lambda=0.6$ at $E=0.15$), then thickens into a connected sea. The orange
arcs in otherwise regular panels are tori where SALI is lowered to $10^{-3}$–$10^{-2}$ (slowly
converging, near-resonant tori); they are 5–6 decades above the chaos threshold and are not chaos.

### 4.2 `figures/05_origin_of_chaos/toda_to_hh_scaling__{mixing,truncation}.png` — chaos indicators along the two paths

Curve colour = energy (colourbar at right and legend in (a); markers ○ □ △ ◇ also distinguish the four energies).

- **(a)** chaotic fraction vs mixing strength $\lambda$ (linear axes). Read off where chaos appears and how
  fast it grows.
- **(b)** the same data, $\log_{10}$ chaotic fraction vs $1/\sqrt\lambda$ ($\lambda=1$, HH, at the left;
  weaker perturbation to the right). The KAM/separatrix-layer law $f\propto e^{-c/\sqrt\lambda}$ would be a
  straight line of slope $-c/\ln10$. Zeros cannot be drawn on a log axis and are omitted; the lowest
  points (~$10^{-4}$) are 1–4 pixels.
- **(c)** median Lyapunov exponent $\chi$ of the chaotic orbits vs $\lambda$ — how violently the sea mixes.
- **(d)** stickiness proxy vs $\lambda$; hollow markers are points resting on fewer than 50 chaotic pixels
  (statistically noisy).
- **(e)** chaotic fraction vs truncation order $N$ (log axis with a grey band for exact zeros; Toda at the
  left so the direction Toda → HH matches (a)).
- **(f)** $\chi$ vs $N$: only $N=3$ has a defined value.

### 4.3 `figures/05_origin_of_chaos/toda_to_hh_order__{distance,fractional,vs_energy}.png` — how many Toda terms suppress chaos, and the $\delta$ test

- **(a)** chaotic fraction vs fractional order $s$ (Φ_s = HH + (s−3)·r⁴/2), three energies (colour = energy, as elsewhere).
- **(b)** chaotic fraction vs energy (log axis) for each truncation order $N$ (colour = $N$, legend).
  Dotted vertical lines: escape energies of the unbounded orders (HH 1/6, $N=5$ 0.359); even $N$ never escape.
- **(c)** chaotic fraction vs $\delta$ on log–log axes, every map from all three paths. Grey circles:
  mixing; purple triangles: fractional order; squares (colour = $N$, as in (b)): truncations. Points with
  no chaotic pixel are drawn hollow in the grey band at "0". If chaos depended only on $\delta$, all
  points would lie on one curve.

---

## 5. Results

### 5.1 Mixing path (`results/toda_to_hh.txt`)

Chaotic fraction (rounded):

| $\lambda$ | 0–0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 | 1 (HH) |
|---|---|---|---|---|---|---|---|---|
| $E=1/12$ | 0 | 0 | 0 | 0 | 0 | 0 | 0.0010 | 0.0058 |
| $E=0.125$ | 0 | 0 | 0.0005 | 0.0015 | 0.023 | 0.096 | 0.29 | 0.57 |
| $E=0.15$ | 0 | 0 | 0.0038 | 0.034 | 0.16 | 0.39 | 0.61 | 0.82 |
| $E=0.163$ | 0 | 0.0011 | 0.012 | 0.076 | 0.28 | 0.57 | 0.79 | 0.95 |

- **No chaos is detected for $\lambda\le0.3$ at any energy.** First chaotic pixels: $\lambda=0.85$ ($E=1/12$),
  $0.5$ ($E=0.125$), $0.35$ ($E=0.15$, 2 pixels; none again at 0.4), $0.4$ ($E=0.163$). The product
  $\lambda E$ at onset is roughly constant, 0.05–0.07, as expected if the relative perturbation strength
  is $\sim\lambda E$ (§1.3). (Observation from the table, not a fit.)
- Above onset the fraction rises steeply and roughly sigmoidally: e.g. at $E=0.163$ it goes 1% → 57% between
  $\lambda=0.5$ and $0.8$ — the resonance-overlap regime.
- **Small-$\lambda$ test (panel b).** The curves are concave at large $\lambda$ (overlap regime) and become
  roughly straight only in their tails: at $E=0.163$ over $1/\sqrt\lambda = 1.24$–$1.58$ ($\lambda=0.65$–$0.4$)
  the slope of $\log_{10}f$ is $\approx-6$ to $-8$ per unit $1/\sqrt\lambda$, i.e. $c\approx15$–$18$; at $E=0.15$
  similar ($\approx-7$ to $-10$) over $\lambda = 0.6$–$0.45$. At $E=0.125$ the tail has a kink where the count
  falls to ≤11 pixels. So the data are *compatible* with the exponential law over 1.5–2 decades, but the
  range before hitting the pixel floor is too short to call it a confirmation.
- **Lyapunov exponent of the sea** rises with both $\lambda$ and $E$: near onset $\chi\approx0.011$–$0.014$
  (Lyapunov time ~80); at HH ($\lambda=1$) $\chi = 0.015, 0.050, 0.097, 0.119$ for $E = 1/12, 0.125, 0.15, 0.163$.
  Near onset the chaos is a thin layer of weak chaos; the sea becomes both larger and more strongly chaotic.
- **Stickiness proxy**: 0–0.27, noisy (hollow points). For $E=0.15$ and $0.163$ it peaks (~0.25) at
  $\lambda\approx0.6$–$0.8$, where the sea is still interleaved with many islands, and falls to 0.07–0.12 at HH
  where few islands are left; at $E=0.125$ it keeps rising to 0.25 at $\lambda=0.95$ (0.19 at HH).
  At HH the values (0.10, 0.19, 0.07, 0.11) match the trend in `stickiness.py` (decline from 0.125 to 0.15,
  rise again at 0.163).

### 5.2 Truncation path at $E<1/6$

**Every truncation with $N\ge4$ is regular at all four energies.** The only chaotic pixels are $N=5$:
2 of 7,478 at $E=0.15$ and 4 of 7,498 at $E=0.163$ (symmetric pairs $\pm p_y$ — a real thin layer, not
noise, since the dynamics is reversible). At $E=0.163$ HH is 95% chaotic while $N=4$ — HH plus one term,
$r^4/2$ — has no chaotic pixel. Toda's quartic term alone removes essentially all of HH's chaos in this
energy range.

### 5.3 Fractional order $s\in[3,4]$ (`results/truncation_onset.txt`)

| $s$ | 3.0 (HH) | 3.1 | 3.2 | 3.3 | ≥3.4 |
|---|---|---|---|---|---|
| $E=0.125$ | 0.57 | 0.16 | 0.012 | 0.0001 | 0 |
| $E=0.15$ | 0.82 | 0.54 | 0.092 | 0.0019 | 0 |
| $E=0.163$ | 0.95 | 0.61 | 0.18 | 0.0038 | 0 |

Adding 10% of $r^4/2$ removes one third ($E\ge0.15$) to three quarters ($E=0.125$) of the chaos; 20% leaves
1–18%; 40% leaves nothing. A small *central* addition is enough because it stiffens the potential where
HH's cubic anisotropy is largest (near the saddles) and removes the saddles altogether.

### 5.4 Onset energy vs order

| $N$ | chaotic fraction vs $E$ | onset (fraction $>10^{-3}$) |
|---|---|---|
| 3 (HH) | 0.0058 (1/12), 0.097 (0.10), 0.27 (0.11), 0.47 (0.12), 0.60 (0.13), 0.73 (0.14), 0.82 (0.15), 0.95 (0.163) | below $E=1/12$ |
| 4 | 0 at 0.15, 0.2, 0.3, 0.4, 0.55, 1.0; 1 pixel of 7,978 ($1.3\times10^{-4}$) at 0.75 | none up to $E=1$ |
| 5 | 0.016 (0.2), 0.18 (0.25), 0.49 (0.3), 0.70 (0.33), 0.73 (0.35); escapes at 0.359 | between 0.163 and 0.2 |
| 6 | 0 (0.2), 0.0007 (0.3), 0.025 (0.45), 0.13 (0.65), 0.25 (0.9), 0.30 (1.2) | between 0.3 and 0.45 |
| 8 | 0 (0.3), 0.0073 (0.6), 0.36 (1.0), 0.64 (1.5) | between 0.3 and 0.6 |

Interpretation, using §1.2:

- Odd $N$ (3, 5) become chaotic below their escape saddle, like HH: the anisotropic $\sin3\theta$ leading term
  produces the saddles and the chaos around them. $N=5$'s onset ($\approx0.2$) is above HH's because $P_4$ makes
  the potential more central at intermediate $r$.
- $N=4$ stays regular to $E=1$: it is near-central at all $r$ and has no saddles (§1.2).
- Even $N\ge6$ become chaotic at high $E$, where the anisotropic ($\cos6\theta$) leading term dominates;
  higher $N$ pushes that regime to higher $E$ (onset 0.3–0.45 for $N=6$, 0.3–0.6 for $N=8$), but once
  chaotic $N=8$ grows faster (36% at $E=1$ vs 25% for $N=6$ at 0.9) — its leading term is more anisotropic (23% vs 10%).
- So "chaos onset rises with $N$" (PLAN's prediction) holds only per parity class; $N=4$ is the exception that
  sits above all of them.

### 5.5 Is chaos set by the distance from Toda?

Panel (c) of `figures/05_origin_of_chaos/toda_to_hh_order__{distance,fractional,vs_energy}.png`:

- **Same-shape paths collapse.** Mixing points at four energies and fractional-order points at three
  energies fall on one curve: no chaos for $\delta\lesssim0.13$–$0.2$, then a steep rise to $f\approx0.5$ at
  $\delta\approx0.5$ and $f\to1$ at $\delta\approx1.4$. On these paths the departure from Toda has (nearly) the
  same shape as HH's $\Delta$ and only its size changes, so one size measure suffices.
- **Truncations do not.** $N=5,6,8$ at high $E$ are strongly chaotic at much smaller $\delta$ (e.g. $N=8$,
  $E=1$: $\delta=0.13$, 36% chaotic; $N=6$, $E=0.45$: $\delta=0.11$, 2.5%, where mixing points at the same
  $\delta$ have none), while $N=4$ stays regular up to $\delta=0.46$.
- Why: $\delta$ is a single sup-norm number. It does not see the *angular content* of the departure.
  A central change of the potential only shifts frequencies (a central potential is integrable),
  whereas the anisotropic $m=3,6$ harmonics drive resonances. $\Phi_4$ is far from Toda but close to a
  *different* integrable system (a central potential), so it is regular despite large $\delta$; the high-$E$
  even truncations are close to Toda in sup-norm but their dominant term is anisotropic in a way Toda's
  is not. A distance from Toda alone does not set the chaos; distance from the nearest integrable system
  and the harmonic content of the departure do. (Which harmonic channel of $\Delta$ drives HH's chaos is
  tested directly in `scripts/harmonic_channels.py`, documented separately.)

---

## 6. Caveats

- **Finite-time classification.** SALI $<10^{-8}$ by $T=3000$. Sticky chaotic orbits that have not yet
  left an island boundary are counted as regular, so fractions are lower bounds; Phase 1 found the HH
  regular fraction still drifting between $T=500$ and $2000$. Weakly chaotic orbits with $\chi\lesssim0.006$ cannot
  reach the threshold at all (SALI $\sim e^{-\chi T}$ needs $\chi T \gtrsim 18$).
- **Grid resolution** $100^2$ (≈7,500 allowed points): one pixel ≈ $1.3\times10^{-4}$ of the section. Chaotic
  layers thinner than a pixel are found only if a grid point happens to fall inside them, so values of
  order $10^{-4}$–$10^{-3}$ are a few pixels and non-monotonic (e.g. $E=0.15$: 2 pixels at $\lambda=0.35$, 0 at
  0.4). "Onset" means "first $\ge$1 pixel" or "$>10^{-3}$"; the true onset is lower.
- **Section, not phase space.** The fraction is of the $x=0$, $p_x>0$ section area, which equals the
  fraction of the energy surface's invariant measure (both are Liouville measure), but orbits that never
  cross $x=0$ with $p_x>0$ would be missed (none are expected in these 3-fold-symmetric potentials).
- **$\chi$ and stickiness** use only maps with $\ge5$ chaotic pixels; near onset they rest on tens of
  pixels and are noisy (hollow markers in (d)). The stickiness proxy uses one $\chi$ (the median) per map.
- **$\delta$** is computed on the equipotential only and is a sup norm; other norms (e.g. orbit-averaged
  $|\Delta|$) were not tried.
- **Energies differ between paths in panel (c)**: truncation points are at $E$ up to 1.5, mixing points at
  $E\le0.163$, so part of the non-collapse could be an energy effect (Toda itself is more nonlinear at
  high $E$); the angular-content explanation is the one supported by $N=4$ vs $N\ge6$, but it is not a
  controlled test.
- **Cache keys** ignore `dt`, threshold, seed and `R_ESCAPE` (see `library.md`). Several mixing maps were
  computed with `R_ESCAPE = 2` and reused by `truncation_onset.py` with 4; irrelevant here since no orbit
  reaches $r=2$ below the escape energies.
- Odd $N\ge9$ have additional $\sin9\theta$ harmonics; the statements about the $\sin3\theta$ form hold for $N\le7$.
