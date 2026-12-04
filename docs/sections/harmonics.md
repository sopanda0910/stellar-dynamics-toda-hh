# Which angular part of Δ makes Hénon–Heiles chaotic?

> **Figures (updated 2026-12-04).** The figures were moved into `figures/<folder>/`, relabelled, and some were split into several files (`<name>__<part>.png`). The current panel-by-panel reading guide is [docs/figures/05_origin_of_chaos.md](../figures/05_origin_of_chaos.md). Where this document refers to panel letters of a figure that has since been split, the figure guide is authoritative.

Code: `todahh/harmonics.py` (the potential family), `scripts/harmonic_channels.py` (chaos maps and figures), `tests/test_harmonics.py`.
Figures: `figures/05_origin_of_chaos/harmonic_channels.png`, `figures/05_origin_of_chaos/harmonic_channels_maps__{hh_minus,toda_plus}.png`.
Data: `results/harmonic_channels.txt`, chaos maps `results/chaosmap_harm*_E*.npz`.

## 1. Question and motivation

The truncation experiments ([toda_to_hh.md](toda_to_hh.md)) showed that the distance from Toda, $\delta=\max|\Phi-\Phi_T|/E$, does not by itself decide how chaotic a potential is. Keeping Toda's quartic term ($N=4$, i.e. $\Phi_{HH}+r^4/2$) removes all chaos at every energy tested, while $N=5,6,8$ are chaotic at high E. The polar Taylor series explains why:

$$\Phi_T=\tfrac{r^2}{2}+\tfrac{r^3}{3}\sin3\theta+\tfrac{r^4}{2}+\tfrac{r^5}{3}\sin3\theta+\left(\tfrac29r^6-\tfrac1{45}r^6\cos6\theta\right)+\dots$$

The terms are of two kinds:
- **central terms** ($r^n$), which conserve angular momentum and are integrable on their own;
- **anisotropic terms** ($\sin3\theta$, $\cos6\theta$, …), which couple radial and angular motion.

So $\Delta=\Phi_{HH}-\Phi_T$ splits naturally into angular channels. The question is **which channel turns integrable Toda into chaotic HH**. Equivalently: what is HH "missing" relative to Toda that makes it chaotic?

## 2. Physics: the exact angular split (Jacobi–Anger)

Toda is a sum of three exponentials $e^{\mathbf d_j\cdot\mathbf x}/24$ with $|\mathbf d_j|=4$, pointing at −90°, 30° and 150°. Each one expands as
$$e^{z\cos\varphi}=I_0(z)+2\sum_{n\ge1}I_n(z)\cos n\varphi .$$
Summing over the three directions keeps only $n=3m$, so
$$\Phi_T=\underbrace{\frac{I_0(4r)-1}{8}}_{T_0(r)}+\underbrace{\frac{I_3(4r)}{4}}_{T_3(r)}\sin3\theta+\frac14\sum_{m\ge2}I_{3m}(4r)\cos\!\big(3m(\theta+\tfrac\pi2)\big).$$
Here $I_n$ is the modified Bessel function. Expanding $I_0$ and $I_3$ reproduces the Taylor series above: $T_0=r^2/2+r^4/2+2r^6/9+\dots$ and $T_3=r^3/3+r^5/3+\dots$.

HH has only $r^2/2+\tfrac13r^3\sin3\theta$, so Δ splits exactly into three channels:

| Channel | Definition | Leading terms | Character |
|---|---|---|---|
| $D_0$ | $r^2/2-T_0(r)$ | $-r^4/2-2r^6/9-\dots$ | central: Toda's extra (exponentially stiff) radial confinement, removed |
| $D_3$ | $[r^3/3-T_3(r)]\sin3\theta$ | $-\tfrac13r^5\sin3\theta-\dots$ | Toda's extra 3-fold anisotropy, removed |
| $D_{6+}$ | −(Toda's $m\ge2$ harmonics) | $+\tfrac1{45}r^6\cos6\theta+\dots$ | 6-fold and higher anisotropy, removed |

The family studied is
$$\Phi(\lambda_0,\lambda_3,\lambda_6)=\Phi_T+\lambda_0D_0+\lambda_3D_3+\lambda_6D_{6+},$$
with $(0,0,0)$ = Toda and $(1,1,1)$ = HH. Two combinations matter for interpretation:
- **$(0,1,1)$** = Toda's central part with **HH's full anisotropy** (just $\tfrac13r^3\sin3\theta$);
- **$(1,0,1)$** = HH's central part $r^2/2$ with **Toda's full anisotropy** ($T_3\sin3\theta$, growing like $e^{4r}$).

**Size of each channel** (`results/harmonic_channels.txt`). This is $\max|D_m|/E$ over HH's bounded region at energy E:

| E | $D_0$ | $D_3$ | $D_{6+}$ |
|---|---|---|---|
| 1/12 | 0.42 | 0.14 | 0.005 |
| 0.125 | 1.01 | 0.44 | 0.021 |
| 0.15 | 1.87 | 0.97 | 0.057 |

The maximum is taken at the far corners of the region, near the saddles at $r\to1$. At typical radii ($r=0.3$–0.5) $D_0$ is 90–96% of $|\Delta|$.

## 3. Method

For each energy $E\in\{1/12,\,0.125,\,0.15\}$ the script runs two paths for each channel, then makes a chaos map for every potential along them:
- **Switch on in Toda (path A).** Set one $\lambda_c\in\{0.25,0.5,0.75,1\}$ and the others to 0.
- **Switch off in HH (path B).** Set one $\lambda_c\in\{0,0.25,0.5,0.75\}$ and the others to 1.
- **Chaos map.** A SALI map of the section $x=0,\ p_x>0$ (100×100 launch points, integrated to $t=3000$; chaotic if SALI < 10⁻⁸), exactly as in `toda_to_hh.py`. The chaotic fraction is the fraction of the allowed section area that is chaotic.
- **Unbound potentials are skipped.** Some combinations are unbound: their potential has escape saddles. Above the saddle energy the allowed region is open, the chaotic fraction is undefined, and nothing is computed. `family.escape_energy` finds the lowest saddle on the +y axis, which is the escape direction by symmetry. A potential is skipped if $E\ge0.98\,E_{esc}$.

**Implementation** (`todahh/harmonics.py`). $T_0(s)$ and $T_3(r)/r^3$ are entire power series in $s=r^2$:
$$T_0=\sum_{k\ge1}\frac{4^k s^k}{8\,k!^2},\qquad \frac{T_3}{r^3}=\sum_{k\ge0}\frac{2^{2k+1}s^k}{k!\,(k+3)!}.$$
So the potential, the force and the Hessian (needed for SALI's tangent map) are smooth at $r=0$ and evaluated by Horner's rule (18 terms; exact to ~1e-15 for $r<1.2$). $r^3\sin3\theta$ is the polynomial $3x^2y-y^3$. Because the family is linear in the λ's, it is evaluated as
$$(1-\lambda_6)\Phi_T+(\lambda_6-\lambda_0)T_0+(\lambda_6-\lambda_3)T_3\sin3\theta+\lambda_0\tfrac{r^2}{2}+\lambda_3\tfrac{r^3}{3}\sin3\theta,$$
which skips the terms whose coefficients vanish. Potentials are registered by name as `harm<l0>_<l3>_<l6>` (`family.register`).

**Tests** (`tests/test_harmonics.py`) check:
- the endpoints reproduce Toda and HH to 1e-12;
- $D_0$ is exactly central, $D_3$ is exactly $\propto\sin3\theta$, and $D_{6+}$ has no $m=0$ or $m=3$ content but a non-zero $\cos6\theta$ component;
- the leading coefficient of $D_0$ is right;
- force and Hessian agree with finite differences.

**Run.** `python scripts/harmonic_channels.py` takes ~3 h with 14 processes; the maps with Bessel series are ~2.5× slower than Toda's. `--plot` redraws from the saved results in ~30 s.

## 4. Figures: how to read them

**`figures/05_origin_of_chaos/harmonic_channels.png`**: chaotic fraction (vertical) against the strength λ of one channel (horizontal), one curve per energy (colour and marker as in the legend).
- **Top row (switch on in Toda).** Each panel starts from Toda (λ = 0, no chaos) and adds one channel; the box gives the channel's formula. × below the axis marks potentials that are unbound at that energy, staggered by energy.
- **Bottom row (switch off in HH).** Each panel starts from HH (λ = 1, right edge) and scales one channel down; λ = 0 means that part of HH has been replaced by Toda's.

**`figures/05_origin_of_chaos/harmonic_channels_maps__{hh_minus,toda_plus}.png`**: the section maps behind those numbers. Rows are energies; colour is log₁₀ SALI (black/purple = chaotic, cream = regular; the −8 threshold is marked on the colourbar). The chaotic fraction is printed in each panel. The columns are:
- **Toda.**
- **Toda + ½ central part.** Toda's anisotropy with weakened confinement. The full central swap is unbound at all three energies, so half of it is shown.
- **Toda + sin 3θ part.**
- **Toda + cos 6θ+ part.**
- **HH − central part**, i.e. HH's anisotropy with Toda's confinement.
- **HH − cos 6θ+ part.**
- **HH.**

The faint arcs in the regular maps are the slowest-converging tori (SALI ~10⁻²–10⁻³), not chaos.

## 5. Results (`results/harmonic_channels.txt`)

Chaotic fraction; "unbound" = above the escape saddle (saddle energy in brackets).

**Path A: switch one channel on in Toda**

| λ | Toda + λ$D_0$: E = 1/12 | 0.125 | 0.15 | Toda + λ$D_3$ (any E) | Toda + λ$D_{6+}$ (any E) |
|---|---|---|---|---|---|
| 0.25 | 0 | 0.05% | 0.9% | 0 | 0 |
| 0.5 | 0.05% | **32%** | unbound (0.153) | 0 | 0 |
| 0.75 | **14%** | unbound (0.104) | unbound | 0 | 0 |
| 1 | unbound (0.079) | unbound | unbound | 0 | 0 |

**Path B: switch one channel off in HH** (λ = 1 is HH: 0.6%, 57%, 82%)

| λ | HH, central part λ$D_0$: 1/12 | 0.125 | 0.15 | HH, sin 3θ part λ$D_3$: 1/12 | 0.125, 0.15 | HH, cos 6θ+ part λ$D_{6+}$: 1/12 | 0.125 | 0.15 |
|---|---|---|---|---|---|---|---|---|
| 0 | 0 | 0 | 0 | unbound (0.078) | unbound | 0.2% | 40% | 69% |
| 0.25 | 0 | 0 | 0 | **58%** | unbound | 0.4% | 45% | 73% |
| 0.5 | 0 | 0 | 0 | 30% | unbound | 0.4% | 49% | 80% |
| 0.75 | 0 | 0 | 0 | 8% | unbound | 0.6% | 55% | 81% |
| 1 (HH) | 0.6% | 57% | 82% | 0.6% | 57%, 82% | 0.6% | 57% | 82% |

**What the numbers say.**
1. **The central channel controls the chaos.**
   - Replacing even a quarter of HH's central part by Toda's ($\lambda_0=0.75$) removes all detectable chaos at every energy, including E = 0.15, where HH is 82% chaotic.
   - Toda's confinement plus HH's anisotropy, $(0,1,1)$, has no chaos at any energy tested.
2. **The anisotropic channels alone never create chaos in Toda.** Toda with its sin 3θ part reduced to HH's $r^3/3$, or with its higher harmonics removed, stays at 0 at every strength and energy.
3. **What matters is how confinement compares with anisotropy.**
   - Weakening Toda's confinement while keeping Toda's strong anisotropy makes chaos: 14% at E = 1/12, 32% at 0.125. Then the potential becomes unbound, because the $e^{4r}$ anisotropy overwhelms the weakened confinement.
   - In HH, giving back part of Toda's sin 3θ anisotropy *increases* the chaos (0.6% → 58% at E = 1/12) and soon unbinds the potential.
   - Toda's strong anisotropy is harmless only when paired with Toda's own strong confinement. That pairing is exactly what makes Toda integrable.
4. **The 6-fold and higher harmonics are a secondary effect.** Removing them from HH lowers the chaos noticeably (57% → 40% at E = 0.125, 82% → 69% at 0.15) but nowhere near removes it.

## 6. Interpretation

- **Why the central part matters** (tested in [twist.md](twist.md); an earlier "Toda adds twist that detunes resonances" reading was tested and is wrong in direction).
  - In a 1:1 system the tori at fixed E differ only by a slow precession frequency. Their section rotation numbers span $[0,\rho_\text{loop}]$.
  - The cubic anisotropy makes the orbits precess (second order, $\propto c_3^2E$). A central quartic term precesses them the other way ($\propto -c_4E$).
  - Toda's $r^4/2$ ($c_4/c_3^2=4.5$) cancels most of that precession. Its tori span only $\rho\le0.08$–0.13, where only weak high-order resonances fit.
  - HH lacks the term, so its rotation numbers reach 1/5–1/3 (0.198 at E = 1/12, 0.325 at 0.125), where strong low-order chains exist and overlap.
  - Across 96 potentials × energies, none with $\rho_\text{loop}<0.19$ has a chaotic fraction above 10⁻³.
  - The $N=4$ truncation result is the same mechanism.
- **What this means for the main question.**
  - HH − Toda is dominated by the central channel, which undoes this cancellation. The perturbation therefore changes the *frequencies* of the Toda tori by order 100% (loop rotation number ×2.4 at E = 1/12), not just their shape.
  - This matches the head-to-head finding: frequencies and residues come out wrong at first order, while the island geometry, set by the anisotropic $h_{(0,3)}$, comes out right.
  - Folding the averages of Δ into the unperturbed Hamiltonian ($H_T+h_0+\bar H_2$, [twist.md](twist.md) §4) halves the frequency errors.
- **Can the central swap be undone without destroying integrability?** No. $\Phi_T+D_0$ (HH's confinement with Toda's anisotropy) is non-integrable and unbound above E ≈ 0.079. The opposite mix, $(0,1,1)$, is not integrable either, but it shows no detectable chaos up to E = 0.15. It is a natural candidate reference for HH's anisotropy, though not an integrable one.

## 7. Caveats

- **"No chaos" means none detected.** SALI < 10⁻⁸ was not reached by $t=3000$ anywhere on a 100² grid. Thin chaotic layers narrower than a pixel (~1.3×10⁻⁴ of the area) would be missed. Non-integrable potentials such as $(0,1,1)$ certainly have *some* chaos.
- **Energy grid.** Only three energies, and four λ values per path. The onset λ in the central channel is bracketed, not measured.
- **Escape test.** `escape_energy` searches only the +y axis. For these 3-fold-symmetric potentials the escape saddles lie on the +y axis and its two 120° images, as HH's do; a saddle off these axes would be missed. The 0.98 margin avoids maps of nearly-open regions.
- **Path B for $D_3$ at E ≥ 0.125** is entirely unbound, so the anisotropy channel can only be scanned at E = 1/12.
