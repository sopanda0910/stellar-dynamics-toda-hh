# Toda / Hénon–Heiles project plan

## Layout

```
Toda/
  toda.pdf            the note this project implements
  todahh/             shared code: potentials, Hénon integral, integrator, SoS
  tests/              pytest checks (forces, Delta = O(r^4), conservation of E and I)
  scripts/            one script per figure/experiment
  figures/            output
  FrontiersPython/    binneyox/FrontiersPython (reference; same x,y convention as todahh)
  Agama/              TW299/Agama fork (AGAMA + Binney's new torus generator, agamab)
  .venv/              Windows venv: numpy, scipy, matplotlib, pytest, ipykernel
```

Run tests: `.venv/Scripts/python -m pytest tests` · SoS figure: `.venv/Scripts/python scripts/sos_compare.py 0.05 0.0833`

**Agama** cannot load on Windows here (Smart App Control blocks self-compiled DLLs), so
it is built in WSL: `wsl ~/toda-venv/bin/python` (source copy in `~/Agama-build`).
The fork needed missing `#include <cmath>` (headers in `src/`) and `<ctime>`
(`tests/example_stream.cpp`) to compile with GCC — MSVC tolerates their absence. These
patches are only in the WSL copy; the clone in `Agama/` is untouched. Exposed in Python:
`TorusGenerator.fitTorus/interpTorus`, `Torus.J/freqs/fromAngles/zSoS`, `ActionFinder`, `ActionMapper`.
Agama's tori are for *axisymmetric 3D* potentials, so it cannot construct Toda/HH tori
directly. Its role here is (a) reference implementation of the perturbation machinery we
need — `TorusGenerator::get_pH` / `eTorus` in `Agama/src/actions_newtorus.*` compute
exactly the `h_k(J)` of the note — and (b) the galactic application later.

## Conventions

- `Phi_HH = (x²+y²)/2 + x²y − y³/3`, `Phi_Toda = [e^{2y+2√3x}+e^{2y−2√3x}+e^{−4y}]/24 − 1/8`.
- Section: `x = 0, p_x > 0`, plotted in `(y, p_y)` (matches FrontiersPython).
- `Delta = Phi_HH − Phi_Toda`, leading term quartic (tested).
- Integrator: DOP853, rtol 1e-11. FrontiersPython's rtol=1e-5 is too loose for actions.

---

## Phase 1 — shared tooling (needed by every item below) — BUILT

| Tool | Module | Notes |
|------|--------|-------|
| Vectorised integrator + SALI/mLCE | `todahh/fastint.py` | Yoshida-4 symplectic, all orbits in lock-step; tangent map of the same scheme; Hermite-interpolated section crossings; escape guard. dt=0.02 → \|ΔE\| ≲ 1e-8. ~2.5k orbits × T=2000 in ~40 s. |
| Grid driver / chaos map | `todahh/grid.py` | `chaos_map(E, pot, n, t_end)` → log SALI, mLCE, chaotic mask, regular area fraction. Chaotic ⇔ SALI_min < 1e-8. |
| Periodic orbits | `todahh/periodic.py` | Newton on P^n with DOP853 (rtol 1e-12); Greene residue → stable / unstable / parabolic (Toda resonant tori). `scan_periodic` seeds from a coarse grid. |
| Frequency analysis | `todahh/freq.py` | NAFF (Hann window, ~1e-8 accuracy on test signals); Laskar frequency-diffusion indicator. |

Findings so far:
- HH regular fraction (T=2000, 60² grid): E=1/12 → 0.995, 1/8 → 0.45, 0.154 → 0.15. **Not converged in T**
  at intermediate E (1/8: 0.67 at T=500 → 0.45 at T=2000) because of sticky orbits — use T ≥ 2000 and quote the T-dependence.
- HH period-1 orbits at E=1/12: 2 stable loops (R=0.338), 3 unstable (R=−0.130), stable triple (R=0.170; the
  member along the y-axis lies in the section plane and is not seen).
- Toda at E=1/12: a continuum of R≈0 fixed points with T=5.9497 — a resonant torus. In HH it breaks into the
  stable + unstable triples above (Poincaré–Birkhoff), the simplest instance of what Phase 3 must predict.
- Finite-time mLCE: regular orbits decay ∝ ln t / t, the HH chaotic sea at E=1/8 has λ ≈ 0.05–0.06.
- Regular fraction vs E (`figures/regular_fraction_hh.png`): T=3000 gives 0.99 (E=0.084), 0.90 (0.10), 0.45 (0.124),
  0.26 (0.14), 0.04 (0.165); T=500 is systematically higher — sticky orbits.
- Grid-seeded `scan_periodic` misses orbits at higher E; use `continue_family` from E=1/12 instead
  (`scripts/periodic_families.py`, `figures/periodic_families_hh.png`). Results: loop family stable until a
  period-doubling at E≈0.150 (R crosses 1); unstable triple hyperbolic throughout; stable triple loses stability
  ≈0.135, regains ≈0.153, lost again ≈0.163, period → ∞ as E → 1/6 (approaches the saddles); all R → 0, T → 2π as E → 0.
- **New Phase 3 test:** the pendulum predicts the libration frequency about each island centre, hence the residue
  R(E) of the stable orbit. Compare predicted vs measured R(E) curves — sharper than comparing island areas.

1. **Periodic-orbit finder.** Fixed points of the n-th return map on the section,
   by Newton iteration with the 2×2 monodromy matrix (integrate variational eqs).
   Output: position, period, stability (residue `R = (2 − Tr M)/4`, Greene).
2. **Chaos indicator.** Max Lyapunov exponent or (cheaper, sharper) SALI/GALI₂,
   plus frequency-map diffusion (Laskar): NAFF frequency in two time windows, `log|ΔΩ/Ω|`.
3. **Frequency analysis.** NAFF / windowed FFT of `x(t)`, `y(t)`; this is also check #1 in the note.
4. **Grid driver.** Launch a grid of `(y, p_y)` on the section at fixed E, classify every
   point → maps of chaos indicator over the section. All later area/fraction numbers come from this.

## Stickiness, item 4 (Poisson) and item 6 (real-space orbits) — first results

Data: `scripts/make_data.py E` → chaos map (120², T=3000) + 16 chaotic orbits × T=1e5 (~239k crossings)
at E = 0.105, 0.115, 0.125, 0.135, 0.145, 0.155, 0.163. Analyses: `scripts/stickiness.py`,
`scripts/poisson_counts.py`; shared geometry in `todahh/sea.py`.

**Stickiness** (`figures/stickiness.png`, `figures/sticky_zones.png`, `results/stickiness.txt`)
- Sticky episodes sit on island boundaries at every E (sticky_zones), as the cantorus picture predicts.
- Trapping-time survival has power-law tails P(τ>t) ~ t^-γ with γ ≈ 1.1–1.6 at all E ≥ 0.115 — no exponential cutoff
  appears: stickiness does not switch off while islands survive.
- Sea Lyapunov exponent grows ×4 (0.028 → 0.119). Raw chaos-detection times therefore overstate the decline of
  stickiness; in Lyapunov times, the fraction of chaotic ICs needing >40 λ⁻¹ to be detected falls 0.20 → 0.07
  (E 0.115 → 0.155), and the fraction of orbit time in long traps (τ>300) falls 0.13±0.02 → 0.05±0.02.
- **Both measures rise again at E=0.163** (0.11, 0.12±0.02). Candidate cause, not yet tested: the stability changes of
  the stable-triple period-1 family between E≈0.153 and 0.166 (`figures/periodic_families_hh.png`).
- E=0.105: the sea is a thin separatrix layer; the distance-based "core" fails there (no long excursions found).
  Needs a different trapping definition (e.g. windowed rotation number).
- Flight times between sticky episodes / island-switching statistics are too noisy (~100–200 episodes per E)
  to test "faster transitions between resonances" directly. Labelling episodes by resonance (Phase 2–3 actions,
  or windowed frequency ratios) is the way to do it properly.

**Poisson counts** (`figures/poisson_summary.png`, `figures/poisson_maps.png`, `results/poisson_summary.txt`)
- Interior cells of the sea: dispersion D falls from 1.7–4.3 (m=1, correlated successive crossings) to 1.0–1.15
  by m≈32–64 for E ≥ 0.115 → counts consistent with Poisson once thinned: the bulk sea is ergodic and well mixed.
  D(m=1) shrinks with E (4.3 → 1.7, E 0.115 → 0.155) = faster decorrelation; rises again at 0.163 (3.6).
- Local dispersion across the 16 orbits: ≈1.1–1.5 far from islands, 1.4–18 within 3 px of islands → the sea is
  non-Poisson exactly at island edges (sticky layers). Strongest at E=0.163 (D≈18) and 0.145.

**Real-space orbits** — interactive explorer (`explorer/index.html` + `maps.json`, built by
`scripts/export_explorer.py`; published as a private artifact) and static `figures/orbit_gallery_E*.png`.

## Phase 2 — Toda actions & angles (toda.pdf, page 1–2)

1. Actions from section curves: `J = (1/2π) ∮ p_y dy` = area of a Toda invariant curve / 2π.
   A second, independent cycle (polar cut, or the `y = const` cut) gives `J₂`.
   Cross-check against the stepping method in the note.
2. **Map the Toda orbit families first.** The Toda SoS has ≥2 families separated by
   separatrices (see `figures/sos_compare.png`). `J(H, I)` is smooth only within each;
   fit one spline per family.
3. Frequencies `Ω = ∂H/∂J` from the spline; verify against NAFF (note's check 1).
4. Angles: `θ = θ₀ + Ωt` along an orbit; plot θ₂ vs θ₁, slope Ω₂/Ω₁ (note's check 2).

## Phase 3 — perturbation theory for HH (toda.pdf, "after checks pass")

1. `h_k(J)` = FFT amplitude of `Delta(x(t), y(t))` along a Toda orbit at frequency `k·Ω`.
   Include `h_0(J)`: it is the same order as `h_k` and shifts frequencies, so resonances are
   where `k·(Ω + ∂h₀/∂J) = 0`.
2. For each small `k` (−1,1), (1,−2), (2,−3), (1,−3) …: find `(E, I)` of the resonance,
   build the pendulum `H = ½G J_s² + 2|h_K| cos θ_s`, predict island half-width `2√(2|h_K|/|G|)`
   **and its location** (the phase of `h_K` fixes where the stable/unstable orbits sit).
3. Compare against the HH section at the same E, and against the periodic orbits from Phase 1:
   the stable orbit should sit at the island centre, the unstable one at the X-point.
4. Energy scan: run the comparison for E = 0.02 … 0.16 and find where it breaks down.
   Benchmark against Gustavson's (1966) Birkhoff normal form for HH, i.e. perturbation theory
   about the harmonic oscillator instead of Toda — **does Toda do better, and by how much?**

---

## Your list, mapped onto the phases

| # | Item | Plan | Depends on |
|---|------|------|-----------|
| 1 | **Finding closed orbits** | Phase 1.1. Then a bifurcation diagram: track each family vs E (period, residue). Poincaré–Birkhoff: each Toda resonant torus breaks into exactly one stable + one unstable HH periodic orbit (per chain) — count them and check. | 1.1 |
| 2 | **Empty regions of HH** (= holes in the chaotic sea) | The holes are regular islands a chaotic orbit never enters. (i) Run one long chaotic orbit on the section and bin its points; empty cells mark the holes. (ii) Classify a grid of launch points (grid driver) to get each hole's boundary and the regular-area fraction vs E — the classic Hénon–Heiles curve. (iii) Identify every hole with a periodic orbit at its centre (Phase 1.1) and a Toda resonance `k` (Phase 3), and compare its measured area with the pendulum-predicted island size. | 1.1, 1.2, 1.4, 3 |
| 3 | **Toda–HH perturbation** | Phases 2–3 (the PDF). | — |
| 4 | **Do filled regions follow a Poisson distribution?** (classical) | Take N section points from one long chaotic orbit and grid the chaotic region (holes from item 2 masked out). If the orbit fills it ergodically and uniformly in area (the invariant measure on the section is uniform in (y, p_y)), counts per cell are Poisson with mean N·A_cell/A_chaotic. Tests: variance/mean ratio (=1 for Poisson), χ² of the count histogram, and how both behave vs cell size and N. Caveats to control: successive crossings are correlated, so thin the orbit (keep every m-th point, choose m from the autocorrelation time) or the counts will look over-dispersed for the wrong reason; cells cut by an island edge need area weighting. Expected physics: over-dispersion near island boundaries from stickiness (cantori). Companion test: Poincaré recurrence-time distribution to a cell — exponential (Poisson process) if mixing, power-law tail if sticky. Run vs E: the departure from Poisson should shrink as the islands shrink near E = 1/6. | 1.2, 1.4, item 2 |
| 5 | **Toda truncated at n terms: how much resonance overlap?** | Truncate Toda's Taylor series at order n (n=3 is HH). `Delta_n = O(r^{n+1})`, so it can reuse Phase 3 with no new machinery: compute island widths and Chirikov overlap `s = (w₁+w₂)/separation` for neighbouring resonances, vs (n, E). Easy computational cross-check: chaotic-area fraction from the grid driver vs (n, E). Watch out: odd-n truncations are unbound (escape energy), even-n are bound. Prediction to test: chaos onset energy rises with n. | 3, 1.4 |
| 6 | **What chaotic / trapped orbits look like, low vs high E** | For orbits picked from the grid: (x, y) trajectories, time-averaged density images, and running NAFF frequencies vs time (trapped orbits librate about `k·Ω = 0`; chaotic ones wander and stick). Low E: thin islands, near-Toda orbits; near E = 1/6: mostly chaos, escape channels. | 1.2, 1.3, 1.4 |

## Further questions worth posing

1. **Is Toda the best integrable reference?** Compare residual `|h_k|` and island predictions for
   (a) Toda, (b) Gustavson normal form, (c) a numerically fitted integrable `H₀(J)`
   (Kaasalainen–Binney style torus fit to HH itself).
2. **Scaling laws.** `Delta ∝ r⁴ ∝ E²` predicts `|h_K| ∝ E²` and island width `∝ E · (…)`;
   check the measured widths fall on the predicted power law, and where they peel off.
3. **Second-order effects / island-chain secondary resonances**: when does the
   pendulum approximation (single K) fail, and does keeping the extra terms Kaasalainen (1994)
   advocated fix it?
4. **Chirikov overlap vs measured chaos onset**: the overlap criterion is known to overestimate
   the threshold (≈ 2/3 rule); measure the factor for HH with the Toda-based widths.
5. **Escape above E = 1/6**: Toda is bound at all E and HH is not — how do escape rates relate
   to which Toda tori sit near the HH saddles?
6. **Galactic tie-in**: the pendulum machinery here is what Binney, Wright & Vasiliev (2026) use
   in Agama's `eTorus` for bar resonances (with an `rTorus` class planned). The Toda/HH case is a
   clean 2D test bed where the exact answer is known — a good validation for that code.

## References

- Hénon & Heiles 1964; Ford, Stoddard & Turner 1973; Hénon 1974 (Toda integral); Flaschka 1974;
  Flaschka & McLaughlin 1976 (Toda action-angle variables); Gustavson 1966 (HH normal form).
- Chirikov 1979 (resonance overlap); Greene 1979 (residue criterion); Laskar 1990–93 (NAFF/frequency maps).
- McGill & Binney 1990; Kaasalainen & Binney 1994; Kaasalainen 1994 thesis; Binney 2016, 2018, 2020.
- Vasiliev 2019, MNRAS 482, 1525 (AGAMA). Binney, Wright & Vasiliev 2026, MNRAS 550 (new torus generator for agama).
- Benettin & Ponno 2013 and later (FPU as perturbed Toda — the closest analogue in the literature).
