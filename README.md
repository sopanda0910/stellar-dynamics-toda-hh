# Hénon–Heiles as a perturbed Toda lattice

This repository asks whether the Hénon–Heiles (HH) system is better understood as a perturbation of the
**integrable Toda lattice** than as the usual perturbed harmonic oscillator. It then uses that Toda-based
picture to predict HH's resonance islands, their stability, and the chaotic layer around them.

It started from the note `toda.pdf` and grew in stages. Each stage was prompted by what the previous one got wrong.
This README gives a collaborator three things:
- the line of reasoning in order, including dead ends and corrections;
- the current results;
- how to reproduce them.

Details live in:

| Document | What it is |
|---|---|
| [r_updates/UPDATE.md](r_updates/UPDATE.md) | **Progress report (2026-12-16)**: the shortest complete account, with derivations and tests |
| [docs/GUIDE.md](docs/GUIDE.md) | Project guide: physics primer, every figure, reproduction table, symbols, limitations |
| [docs/EXPLAINER.md](docs/EXPLAINER.md) | One long readable walk-through of the early and middle stages |
| [docs/sections/](docs/sections/) | One document per stage: method, code walkthrough, figures, numbers, caveats |
| [docs/figures/README.md](docs/figures/README.md) | **Every figure**, by folder, with a guide per folder: what is numerical vs which order of perturbation theory, which energy and units, how to read each panel |
| [docs/sections/method_checks.md](docs/sections/method_checks.md) | **Methodology audit**: independent checks of every step of the theory (§8 below) |
| [docs/sections/torus_mapping_plan.md](docs/sections/torus_mapping_plan.md) | **Chirikov's criterion with mapped tori (done, E = 0.105–0.125).** Non-perturbative torus mapping (Toda member as toy, plus a point transformation) reproduces HH's 1/5 and 1/8 resonant amplitudes to ≤ 1.8%; s(1/5, 1/8) reaches 2/3 at E ≈ 0.119, where HH's last separating torus breaks. Also states exactly how the older code puts Toda tori into HH phase space, and the toy-potential class `todahh/toda_aa.py` |
| [docs/sections/collaborator_comparison.md](docs/sections/collaborator_comparison.md) | Comparison with the collaborator's FrontierFellowship_Projects notebooks (cloned into the gitignored `external/`): their method, a numerical cross-check (tori, frequencies, h₀, H₂ agree to 1e-5), what each side can use |
| [PLAN.md](PLAN.md) | The lab notebook: every result in the order it was obtained, including later corrections |

---

## 1. The systems

$$\Phi_{HH}=\tfrac12(x^2+y^2)+x^2y-\tfrac13y^3,\qquad
\Phi_T=\tfrac1{24}\left[e^{2y+2\sqrt3x}+e^{2y-2\sqrt3x}+e^{-4y}\right]-\tfrac18 .$$

- **Toda.** Toda is integrable, with Hénon's cubic-in-momenta second integral I.
- **Overlap.** Toda's Taylor series reproduces HH exactly through cubic order. So Δ = Φ_HH − Φ_T is O(r⁴), and is
  90–96% central (−r⁴/2 − …).
- **HH.** HH escapes at E = 1/6. It is mostly regular below E ≈ 0.1 and mostly chaotic by 0.15.

**Conventions.** Everything is plotted on the surface of section x = 0, p_x > 0, in (y, p_y). "Rotation number ρ"
means the rotation per section crossing about a central orbit. Areas are section areas, i.e. 2π × an action.

## 2. The line of reasoning

**1. Tools for HH (Phase 1;** [phase1](docs/sections/phase1.md)**).**
- Built a vectorised symplectic integrator with SALI and Lyapunov exponents, chaos maps, a periodic-orbit finder
  with Greene residues, and NAFF frequency analysis.
- Main facts used later:
  - The HH loop orbits are stable.
  - The triple orbits come in a stable/unstable pair. They bound a 3-fold island.
  - Toda at the same energy has a whole *resonant torus* there, with every orbit periodic.

**2. Toda's tori, exactly (Phase 2;** [toda_phase3](docs/sections/toda_phase3.md) §1, `todahh/toda_torus.py`**).**
- **Method.** H and I commute, so their flows sweep out each torus. The set of (t, s) that returns a point to
  itself is a 2-D *period lattice*. A basis of it gives, with no sections, splines or numerical derivatives:
  - the actions J (integrals of p·dq along the two cycles);
  - ∂J/∂(E, I) exactly, hence the frequencies Ω = ∂H/∂J;
  - the angles θ, as a combined flow from an origin z₀ on the line x = 0, p_y = 0.
- **h_k.** The Fourier coefficients h_k of Δ on each torus come from an FFT on the angle grid.
- **A correction to the note.** The note's frequency formula Ωᵢ = 2δE/(Jᵢ₊ − Jᵢ₋) is wrong: at fixed I, both
  actions change. Ω must come from inverting the full Jacobian.
- **Toda has no separatrix.** Its tori are one family, u = I/I_max ∈ [−1, 1], running from one loop orbit to
  the other. u = 0 is the resonant torus.

**3. First-order perturbation theory about Toda (Phase 3).**
- **Averaged Hamiltonian.** H̄ = H_T + h₀. Resonances are where K·Ω̄ = 0, and each is modelled as a pendulum.
- **Triple island.** By the 3-fold symmetry only the 3θ₂ harmonics act on the u = 0 torus. So HH must break it
  into 3 stable + 3 unstable orbits. Theory puts this island exactly where HH has it and gets its width to
  3–8% up to E ≈ 0.125.
- **Frequencies are not converged.** Δ changes Toda's slow frequency by ~100%, so first-order frequencies are
  poor.

**4. Head-to-head with the oscillator normal form (Birkhoff–Gustavson, orders N = 4–10;** [head_to_head](docs/sections/head_to_head.md)**).**
- First-order Toda beats N ≤ 6.
- It loses to N = 8–10 on the global integral, on residues and on frequencies.
- Diagnosis: first-order Toda theory is not converged.

**5. Where HH's chaos comes from (**[toda_to_hh](docs/sections/toda_to_hh.md), [harmonics](docs/sections/harmonics.md), [twist](docs/sections/twist.md)**).**
- We moved continuously from Toda to HH (mixing, Taylor truncation, angular harmonics).
- Toda's quartic term cancels the precession its cubic anisotropy causes. HH keeps the anisotropy but loses that
  r⁴/2, so its rotation numbers reach the strong 1/5–1/3 resonances.
- Restoring 20–40% of Toda's quartic term removes HH's chaos at E = 0.125.

**6. A better integrable starting point (**[better_reference](docs/sections/better_reference.md)**).**
- **The structural member.** Only the A₂ Toda family κΦ_T(a·x) has HH's 1:1 linear structure; other affine Todas
  were tried and rejected. A per-energy *structural member* is fitted to HH over the allowed region.
- **Exact rescaling.** x = X/a, p = √κ P maps HH to exactly member + Δ″ at energy E/κ. Section areas scale by √κ/a.
- **Gain.** Its first-order errors are 3–5× smaller than plain Toda's.
- **Second order.** Added the average H₂ = −½Σk·∂(|h_k|²/k·Ω) and the second-order resonant amplitude C₍₀,₃₎.
  With these, the member ties the oscillator normal form at N = 8 and beats it at low E. The unstable triple's
  residue is then essentially exact.
- **Robustness.** A sensitivity study (±5% in a, κ) shows the gain over plain Toda is robust.

**7. An integrable Hamiltonian that contains the island: H_ref (**`scripts/resonant_reference.py`**).**
- **The limitation.** Any reference built on Toda's foliation has no separatrix.
- **The construction.** H_ref = H̄(J) + 2A(J) cos 3θ₂, with H̄ = H_m + h₀ + H₂ and A = |h₍₀,₃₎ + C₍₀,₃₎|.
  - θ₁ is cyclic, so H_ref is *exactly integrable*.
  - It has the triple-orbit separatrix built in.
  - Its own action-angle variables come from 1-D quadrature at fixed J₁.
- **The test.** Rotation number vs enclosed area. This is coordinate-free, and it is compared directly with
  ~1000 regular HH orbits per energy.
- **Result.** At E = 1/12 it predicts the separatrix on both sides to 1–2%. From E = 0.105 HH's regular region
  ends *inside* H_ref's separatrix: that gap is the chaotic layer.

**8. The chaotic layer from perturbation theory about H_ref (**`chaotic_layer.py`, `second_order_layer.py`**).**
- **Chains.** The remainder H − H_ref is Fourier-projected onto H_ref's own tori. Each p/q resonance of the
  section map is a chain of islands.
- **The layer edge** is where chains overlap (Chirikov's 2/3 rule on the primary chains).
- **Selection rules match HH.** On the loop side only q ≡ 2 (mod 3) chains appear at first order: 1/5, 1/8,
  1/11, …, which are exactly HH's strong ones.
- **Fixes along the way:**
  - The FFT window was slightly short, which created spurious forbidden chains.
  - The k₁ ≤ 3 truncation missed the largest harmonics, which peak at k₁ = 4. Hence `structural_rows_k7.pkl` and
    the `--k7` flag.
  - The HH chain-width measurement had been matching the wrong chains.

**9. Chains seemed too wide — they were not.**
- **The puzzle.** Predicted widths of the strong chains looked ~1.5× too large.
- **The test.** We measured HH's *barrier* directly: the action difference between its stable and unstable
  q-periodic orbits (`chain_barrier.py`). The first-order widths turned out to be right (loop 1/5: 0.034 vs 0.033).
- **The real cause.** The HH "width" had been the gap between unlocked tori. That gap is the angle-averaged
  separatrix width, (2/π) × the maximum width.

**10. The island side, and a calibration (**`calibrated_reference.py`**).**
- **The residual.** H_ref's island interior is off by a ρ error growing with E (third order).
- **The calibration.** Three smooth, mirror-symmetric corrections are fixed per energy by three HH numbers: the
  actions of the stable and unstable triple orbits, and the stable triple's residue:
  - H̄ + a;
  - A → (1 + α) A e^{−b x²}.

  Nothing else is fitted.
- **Island errors.** They drop from −0.005 / −0.017 to −0.0004 / −0.002 (E = 1/12 / 0.105).
- **Cost.** 0.002–0.004 on the 1/12 and 0.105 loop edges.

**11. A corrupt grid at E = 0.125 (**`fix_mirror_rows.py`**).**
- 21 member tori at E = 0.125, u < 0, had jumped lattice basis during continuation. Every earlier 0.125 anomaly
  came from that.
- They were rebuilt from the exact mirror symmetry u → −u. The mirror formula was verified to 1e-12 on the clean
  energies.
- All 0.125 results were then rerun.

**12. A methodology audit (**[method_checks](docs/sections/method_checks.md)**).**
- **Motivation.** After the 0.125 bug, every step of the theory was checked against something computed
  independently (§8 below).
- **What checked out.**
  - The action-angle variables are canonical on both sides of the resonant torus.
  - The section's cycle class changes at u = 0 (crossing frequency Ω₁ + Ω₂ vs Ω₁), and H_ref's formulas
    respect that.
  - The h_k match orbit time averages.
  - The perturbation series behaves as an expansion: tested with H_ε = member + εΔ″ for ε = 1 … 1/8, the
    first-order error falls ∝ ε².
- **Finding 1: the k₁ ≤ 3 truncation leaves an ε² error.** The loop-side second-order error also fell only ∝ ε²
  with k₁ ≤ 3, so a term was missing: the fast harmonics k₁ = 4–7 in H₂. With them it falls ∝ ε³. Everything was
  rerun with k₁ ≤ 7 (`rows_k7.py` adds the harmonics to the same tori; `--k7` on every script).
  - H_ref's loop-side ρ error against HH dropped 4–5×.
  - The structural member's second-order loop ρ error dropped from −1.3 / −2.2 / −4.1% to −0.3 / −0.9 / −2.5%.
- **Finding 2: the 0.125 corruption was not unique.** A mirror scan of every stored grid found it in three more
  files (E = 0.13–0.15 dense rows, the 0.125 sensitivity members, the 1/12 deformation-fit member). All were
  repaired and rerun.

## 3. Current results: the chaotic-layer edge

These are the last regular tori, as enclosed section area (HH units). Theory is second order about H_ref with
harmonics k₁ ≤ 7, using the 2/3 rule on primary chains (`results/second_order_layer_k7*.txt`).

| E, side | H_ref | Calibrated H_ref | HH |
|---|---|---|---|
| 1/12 loop | 0.2040 | 0.2020 | 0.2035 |
| 1/12 island | 0.0425 | 0.0420 | 0.0428 |
| 0.105 loop | 0.2014 | 0.1977 | 0.2013 |
| 0.105 island | 0.0432 | 0.0440 | 0.0456 |
| 0.125 loop | 0.0859 | 0.0954 | 0.1006 |
| 0.125 island | 0.0514 | 0.0158 | 0.0218 |

- **Below 0.125.** The uncalibrated reference is within 0.0005 on the loop side and 0.002 on the island side.
- **At 0.125.** Only the calibrated reference gets the island right.

## 4. Open issues

- **Fast harmonics are required.** With only k₁ ≤ 3 harmonics the second-order average misses an ε² term. Use
  `--k7`. Outputs without the `_k7` suffix are the k₁ ≤ 3 versions, kept for comparison
  ([better_reference.md §9](docs/sections/better_reference.md)).
- **Stable triple orbit.** Its residue is still 8 / 15 / 23% low at second order (E = 1/12 / 0.105 / 0.125).
  This is beyond second order: the ε test shows no missing ε² term on the island side. Only the calibrated
  H_ref fixes it.
- **Plain-Toda comparator at E = 0.145, second order:** not computable with k₁ ≤ 7. The stable fixed point lies
  just beyond that E_T grid.
- **New torus grids:** run `fix_mirror_rows.py --scan` after building any. The lattice continuation can jump at
  u < 0.
- **Calibration reach.** The calibration's Gaussian in A reaches the loop-side separatrix and costs 0.002–0.004
  there. A one-sided or narrower correction may avoid this.
- **Edge recipe.** The recipe (2/3 rule on primary chains, inner separatrix of the bounding chain) was fixed after
  looking at E = 0.105. It is predictive at 1/12 and 0.125.
- **The island 1/7 chain at 0.105** has no hyperbolic orbit found by `chain_barrier.py`.

## 5. Repository layout

```
toda.pdf          the originating note
todahh/           shared library: potentials, integrators, periodic orbits, NAFF, Toda tori (toda_torus.py)
scripts/          one script per experiment/figure (each has a docstring with usage)
tests/            pytest suite
results/          cached data and text tables (*.txt are the human-readable results)
figures/          output figures, one folder per stage (01_hh_phase_space ... 09_method_checks; archive_k1le3 = superseded)
docs/             guide, explainer, per-stage section documents
explorer/, explorer3d/   interactive HTML viewers (click a section point, see the orbit)
FrontiersPython/, Agama/ reference code (Agama is built in WSL; see PLAN.md "Layout")
```

## 6. Setup and reproducing

- **Interpreter.** Use the project venv: `.venv/Scripts/python` (numpy, scipy, matplotlib, pytest). Do not use a
  system Python. Its newer SciPy returns shape-(1,) arrays from `RectBivariateSpline.ev` on scalars, which breaks
  `resonances.Grid` with a misleading matmul error.
- **Tests.** `.venv/Scripts/python -m pytest tests` (about 3 min).
- **Expensive inputs are cached in `results/`.**
  - Torus grids: `structural_rows.pkl` (structural member, six energies), `dense_rows.pkl` (ten more energies for
    the chaos-onset scan) and `resonance_rows.pkl` (plain Toda). They are built by `structural_toda.py`,
    `chirikov_dense.py` and `resonances.py --recompute`, which are slow and use a process pool.
  - Integrity: check them with `fix_mirror_rows.py --scan` and repair with `fix_mirror_rows.py <file>`.
    `*.pkl.bak` are the pre-repair copies.
  - `rows_k7.py` adds k₁ ≤ 7 harmonics to the same tori, giving `*_k7.pkl` (~1 min).
- **`--k7`** is handled centrally in `scripts/resonances.py`, which sets K1_MAX = 7 and loads the `*_k7.pkl`
  grids. Outputs get the suffix `_k7`.
- **Main pipeline,** in order:

```
.venv/Scripts/python scripts/fix_mirror_rows.py --scan            # grid integrity
.venv/Scripts/python scripts/rows_k7.py                           # k1 <= 7 harmonics on the stored tori
.venv/Scripts/python scripts/resonant_reference.py --k7           # H_ref vs HH: rho(area)
.venv/Scripts/python scripts/chaotic_layer.py --k7                # first order about H_ref (then --plot --k7)
.venv/Scripts/python scripts/calibrated_reference.py --k7         # calibration from HH triple orbits
.venv/Scripts/python scripts/second_order_layer.py --k7           # second order, layer edges (then --plot --k7)
.venv/Scripts/python scripts/second_order_layer.py --k7 --cal     # same with the calibrated H_ref
# structural member across energies (better_reference.md), each with --k7:
#   chirikov_overlap, structural_toda, second_order_resonant, asymmetric_resonance,
#   second_order_two_harmonic, chirikov_dense, second_order_full, chains_second_order, chaotic_fraction
.venv/Scripts/python scripts/chain_barrier.py E p q side y py results/second_order_layer_k7_E<E>.pkl
.venv/Scripts/python scripts/method_checks.py grid canon cross fourier eps   # methodology audit
```

`--plot` redraws or reports from saved pickles where a script supports it. The full reproduction table for
every figure is in [docs/GUIDE.md §5](docs/GUIDE.md).

## 7. Units and conversions (a common source of confusion)

- **Member and HH units.** Theory runs in structural-member units: X = a x, P = p/√κ, E″ = E/κ, time τ = a√κ t.
  - Areas convert to HH by sc = √κ/a.
  - Energies convert by H_HH = κ H″.
  - Rotation numbers are unchanged.
  - (a, κ) per energy are in `results/toda_family_fit.txt`.
- **u.** u = I/I_max. u = +1 is the cw loop orbit (where J₂ → J₁); u = 0 is the resonant torus.
- **Loop-side area.** It is 2π(J₁ − J₂).
- **The section's cycle class changes at u = 0.** The section is crossed at Ω₁ + Ω₂ on u > 0 and at Ω₁ on u < 0.
  The u < 0 tori appear on the p_x > 0 section as C-shaped arcs, not closed curves. H_ref's loop side therefore
  uses only u > 0.

## 8. How the methodology was verified

`scripts/method_checks.py` tests each step against something computed independently. The write-up is
[docs/sections/method_checks.md](docs/sections/method_checks.md).

| Step | Independent check | Result |
|---|---|---|
| Tori: actions vs frequencies | Spline derivatives of stored J across tori × stored lattice frequencies = identity | ≤ 1e-5 (median 1e-7) |
| Basis continuation, sign at u < 0 | Mirror relation u → −u on every node | ≤ 4e-10 |
| Angle–action variables | Poisson brackets of (θ(z), J(z)) from fresh tori through displaced points, both sides of u = 0, both signs of p_x | canonical to ≤ 1e-6 |
| Section rotation-number formulas | Crossing frequency and loop rotation of actual orbits | Ω₁+Ω₂ (u > 0), Ω₁ (u < 0); ρ to 1e-6 |
| Fourier coefficients h_k | Windowed time averages along orbits, phases included | ≤ 2e-7 |
| Stored torus grids | Mirror relation on every file (`fix_mirror_rows.py --scan`) | 4 files had basis-jump nodes; repaired; all ≤ 2e-10 |
| Perturbation theory itself | H_ε = member + εΔ″, ε = 1 … 1/8: error vs ε | 1st order ∝ ε²; 2nd order ∝ ε³ on the loop side **with k₁ ≤ 7** (k₁ ≤ 3 leaves an ε² term); island 2nd order beats ε² |
