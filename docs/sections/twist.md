# What decides the chaos, and can Toda be corrected for it?

> **Figures (updated 2026-12-04).** The figures were moved into `figures/<folder>/`, relabelled, and some were split into several files (`<name>__<part>.png`). The current panel-by-panel reading guide is [docs/figures/05_origin_of_chaos.md](../figures/05_origin_of_chaos.md). Where this document refers to panel letters of a figure that has since been split, the figure guide is authoritative.

Scripts: `scripts/twist_test.py` (→ `figures/05_origin_of_chaos/twist_test.png`, `results/twist_test.txt`) and `scripts/second_order.py` (→ `figures/05_origin_of_chaos/second_order__{loop,triple}.png`, `results/second_order.txt`, `results/second_order_triple.txt`). High-energy Toda loop data: `results/toda_loop_highE.txt`.

## 1. Questions

[harmonics.md](harmonics.md) showed that replacing HH's central part by Toda's removes HH's chaos. I first interpreted this as: Toda's stiff central part adds twist (amplitude-dependent frequencies), and the twist detunes resonances. This section tests that interpretation against alternatives. It then asks whether Toda can be modified to carry HH's frequency structure while staying integrable, giving a better starting point for perturbation theory.

## 2. Physics: what "twist" means in a 1:1 system

All potentials here are $\tfrac12r^2+O(r^3)$, so near the origin both oscillation frequencies equal 1 (the 1:1 resonance). The tori at fixed E are not distinguished by their fast frequency, which is ≈1 for all of them. They are distinguished by a slow precession frequency $\Omega_2$, which is $O(E)$.
- On the section, a torus's rotation number is $\rho=\Omega_2/(\Omega_1+\Omega_2)$.
- It runs from 0 on the resonant torus (Toda's $I=0$, HH's triple-orbit island) to $\rho_\text{loop}$ at the loop orbit.

So $\rho_\text{loop}$ is the **span of rotation numbers available on the energy surface**. It measures the twist of the whole torus family, and it can be read off the loop orbit's residue: $R=\sin^2\pi\rho_\text{loop}$.

The three hypotheses make different predictions:
- **H0, "twist detunes".** Potentials without chaos have the *larger* $\rho_\text{loop}$.
- **H1, "frequency range".** A resonance $k_1\Omega_1+k_2\Omega_2=0$ with $k_1\neq0$ needs $\rho=1/q$ inside $[0,\rho_\text{loop}]$, and Fourier amplitudes fall steeply with $q$. A small $\rho_\text{loop}$ admits only weak high-order chains; a large one admits strong low-order chains (1/5, 1/4, 1/3) that can overlap. Prediction: chaos grows with $\rho_\text{loop}$.
- **H2, "amplitude".** Extra confinement shrinks orbits at fixed E, so the angle-dependent part of the potential is smaller. Prediction: chaos is a function of $\varepsilon=\max|\Phi-\langle\Phi\rangle_\theta|/E$ over the allowed region.

## 3. Test (`scripts/twist_test.py`)

The test covers 96 (potential, energy) pairs: every potential with a cached chaos map, at E = 1/12, 0.125, 0.15 and 0.163. The potentials are:
- HH + βr⁴/2 for β = 0 … 1, i.e. HH plus a fraction of Toda's quartic term;
- all the angular-channel potentials;
- Toda and HH.

For each pair the script:
- finds the loop orbit as the symmetric fixed point of the section map on $p_y=0$ (Newton iteration, `todahh/periodic.py`);
- converts its residue to $\rho_\text{loop}$, setting $\rho=1/2$ once $R>1$, i.e. after the loop orbit has period-doubled;
- computes $\varepsilon$ on a polar grid over the allowed region.

Run time is ~3 min on 14 processes; `--plot` redraws the figure.

**Figure `figures/05_origin_of_chaos/twist_test.png`.** Each point is one potential at one energy (colour = E, marker = family). The vertical axis is the chaotic fraction (log scale; the grey band means exactly 0). Left: against $\rho_\text{loop}$, with the 1/5, 1/4 and 1/3 positions marked. Right: against $\varepsilon$.

**Results** (`results/twist_test.txt`):
- **H0 is rejected.** The direction is the opposite of what it predicts.
  - Every potential without chaos has a *small* frequency span.
  - Toda: $\rho_\text{loop}$ = 0.083–0.132.
  - Toda's central part with HH's anisotropy: 0.051–0.053.
  - HH has the *large* one: 0.198 at E = 1/12, 0.325 at 0.125, and above 1/2 (period-doubled) from E ≈ 0.147.
  - Adding Toda's quartic term to HH *reduces* the span steadily: at E = 0.125, β = 0, 0.1, 0.3, 0.5, 1 give $\rho_\text{loop}$ = 0.325, 0.274, 0.204, 0.154, 0.069.
- **H1 holds as a threshold.**
  - No potential with $\rho_\text{loop}<0.188$ has a chaotic fraction above 10⁻³ (one at 0.1895 has 0.9%). Two points at 0.15–0.16 have 5×10⁻⁴.
  - Every potential with $\rho_\text{loop}>0.27$ has more than 9%.
  - In between (0.19–0.27, around the 1/5 and 1/4 resonances), the chaos ranges from 0 to 58%.
- **The anisotropy strength decides within the threshold band.**
  - At $\rho_\text{loop}\approx0.20$ (E = 1/12), HH (ε = 0.49) is 0.6% chaotic.
  - At the same $\rho_\text{loop}$, Toda + ¾ of its central part (Toda's stronger anisotropy, ε = 0.67) is 14% chaotic.
  - So chaos needs both: low-order resonances inside the frequency span (H1), and an anisotropy strong enough to make them wide.
- **H2 alone fails.** Toda itself has ε = 0.40–0.67 and no chaos (it is integrable). Several channel potentials with ε up to 0.63 also have none.

**Why Toda's quartic term shrinks the span.** For a potential $\tfrac12r^2+c_3r^3\sin3\theta+c_4r^4$:
- The cubic term contributes to the precession rate at second order, $\propto c_3^2E$.
- The central quartic term contributes at first order, $\propto -c_4E$, with the opposite sign.

HH has $c_4=0$. Toda has $c_4/c_3^2=(1/2)/(1/3)^2=4.5$, and its quartic term cancels most of the cubic precession. The HH + βr⁴/2 data agree: $\rho_\text{loop}$ falls roughly linearly in β. This is the precise sense in which Δ's main part, $-r^4/2$, "removes Toda's twist cancellation".

## 4. Can Toda be modified to carry HH's frequencies and stay integrable?

### 4.1 Potential level: no
The integrable 3-fold-symmetric potentials known here are central potentials and the Toda family (Bogoyavlensky's classification of integrable exponential potentials; the integrable cubic Hénon–Heiles variants are not 3-fold symmetric). The Toda family includes rescalings $\Phi_a(\mathbf x)=\Phi_T(a\mathbf x)/a^2=\tfrac12r^2+\tfrac a3r^3\sin3\theta+\tfrac{a^2}{2}r^4+\dots$, which are integrable for every a. Every member has the same ratio $c_4/c_3^2=4.5$, so the cancellation above is built into Toda's integrability.

$\Phi_a$ at energy E behaves as Toda at energy $a^2E$. Toda's loop rotation number grows slowly with energy (`results/toda_loop_highE.txt`):

| Toda energy | 1/12 | 0.25 | 0.5 | 1 | 2 | 8 |
|---|---|---|---|---|---|---|
| $\rho_\text{loop}$ | 0.083 | 0.170 | 0.236 | 0.301 | 0.356 | 0.431 |

To match HH's $\rho_\text{loop}$ the rescaling would need $a^2\approx4$ at E = 1/12 and $a^2\approx11$ at E = 0.125. That rescaled Toda has a cubic anisotropy 2–3.4 times HH's, so the perturbation would contain a cubic term larger than HH's whole anisotropy. Within the Toda family one cannot match HH's frequencies and HH's anisotropy at the same time.

### 4.2 Action level: Toda's Hamiltonian plus the averages of Δ
Any function of Toda's actions alone is integrable. The natural "Toda with HH's frequencies" is therefore
$$H_\text{tw}(J)=H_T(J)+h_0(J)+\bar H_2(J),\qquad \bar H_2=-\tfrac12\sum_{k\neq0}k\cdot\partial_J\!\left(\frac{|h_k|^2}{k\cdot\Omega}\right).$$
- $h_0$ is the first-order average of Δ, already used in Phase 3.
- $\bar H_2$ is the second-order average. It comes from a Lie transform with generator $w=\sum h_ke^{ik\cdot\theta}/(ik\cdot\Omega)$: $\bar H_2=\tfrac12\langle\{\tilde H_1,w\}\rangle$, which reduces to the expression above and needs only $|h_k|$.

(Called $H_\text{tw}$, the twist-corrected Toda, to keep it distinct from the *resonant* reference $H_\text{ref}=\bar H+2A\cos3\theta_2$ used from `resonant_reference.py` on, which also contains the triple-orbit island.) Using $H_\text{tw}$ as the unperturbed Hamiltonian is the same as doing second-order perturbation theory for the frequencies.

**Implementation** (`scripts/second_order.py`).
- It reuses the cached Toda tori and complex $h_k$ ($|k_1|\le3$, $|k_2|\le30$) on the (E_T, u) grid of `scripts/resonances.py`.
- It sums $Q_j=\sum_k k_j|h_k|^2/(k\cdot\Omega)$ on the nodes, splines Q, and computes $\bar H_2=-\nabla_J\cdot Q$ with the chain rule $\partial_J=(\partial_E,\partial_I)\,\partial(E,I)/\partial J$.
- Resonant terms are left out: those whose divisor changes sign on the region used. They belong to the pendulum (resonant normal form), not to the average.
- Run time ~2 min.

**Results** (`results/second_order.txt`, `results/second_order_triple.txt`, `figures/05_origin_of_chaos/second_order__{loop,triple}.png`):

| E | HH ρ_loop | Toda | + h₀ | + h₀ + H̄₂ |
|---|---|---|---|---|
| 0.03 | 0.0694 | 0.036 | 0.0669 (−3.6%) | 0.0688 (−0.9%) |
| 1/12 | 0.198 | 0.083 | 0.172 (−13%) | 0.188 (−5%) |
| 0.105 | 0.258 | 0.098 | 0.211 (−18%) | 0.235 (−9%) |
| 0.125 | 0.325 | 0.111 | 0.244 (−25%) | 0.279 (−14%) |
| 0.145 | 0.432 | 0.123 | 0.276 (−36%) | 0.322 (−25%) |

- **Loop rotation number.** The second order halves the first-order error at every energy (panel a).
- **Rotation-number profile** across the loop side. It moves toward HH's everywhere (panels b, c).
- **The 1/5 chain** around the loop orbit. Predicted at y = 0.150 instead of 0.228 at E = 0.105 (HH: 0.066), and at 0.093 instead of 0.141 at E = 0.125 (HH: −0.011).
- **Stable-triple stability is not fixed** (panel d). At the resonant torus the second-order twist changes G by only 3–7% (36.9 → 39.1 at E = 1/12). The predicted libration rotation number stays far below HH's: 0.087 vs 0.135 at E = 1/12, and 0.149 vs 0.342 at E = 0.125.
  - Two candidate causes are ruled out. The missing piece is not twist, and not the higher resonant harmonics: $|h_{(0,6)}|,|h_{(0,9)}|\approx0$ on the resonant torus.
  - The ratio HH/prediction (1.17, 1.31, 1.64, 1.97, 2.49 for E = 0.03 … 0.125) extrapolates to ≈1 as E → 0, so the first-order theory is right in the limit. The error grows like E.
  - That points to the **second-order resonant terms**: corrections to the amplitude $h_{(0,3)}$ itself from products $h_kh_{k'}$ with $k+k'=(0,3)$, which have small divisors $\sim\Omega_2=O(E)$. Computing them needs a second-order *resonant* normal form. That has not been done.

## 5. Conclusions

1. **The original interpretation is wrong in direction.**
   - Toda's central part does not suppress chaos by adding twist. It *cancels* most of the precession that the cubic anisotropy produces.
   - That leaves Toda's tori with only a narrow range of rotation numbers, which only weak high-order resonances can occupy.
   - HH lacks the cancelling $r^4/2$ term. Its rotation numbers reach 1/5–1/3, where strong low-order chains exist and overlap.
2. **The cancellation is tied to integrability.** Every member of the Toda family (Toda and its rescalings) has $c_4/c_3^2=4.5$, so no Toda-type *potential* can share HH's frequencies and HH's anisotropy.
3. **The better integrable reference lives in action space.** $H_T+h_0+\bar H_2$ is exactly integrable and halves the first-order errors in every frequency-type prediction: loop rotation number, rotation profile, chain location.
4. **The remaining failure is the strength of the main resonance.** The triple-orbit libration frequency needs the second-order resonant normal form (second-order corrections to $h_{(0,3)}$). This is now the most specific next step.

## 6. Caveats
- **Correlation across potentials.** §3 compares many potentials; it is not a controlled single-parameter experiment. The threshold in $\rho_\text{loop}$ is clear, but within the band 0.19–0.27 the chaos also depends on anisotropy strength.
- **Extrapolated loop values.** $\rho_\text{loop}$ for the Toda-based references is extrapolated from $u\in[0.9,0.97]$ to $u=1$ with a quadratic. The Toda value obtained this way (0.0828 at E = 1/12) differs by 0.002 from the direct residue (0.083–0.085).
- **Truncated second order.** $\bar H_2$ is truncated at $|k_1|\le3$, $|k_2|\le30$. Dropping the $k_1=0$ terms on the loop side changes $\rho_\text{loop}$ by < 10⁻⁴. On the full family they must be dropped because they are resonant at u = 0.
- **Placement of the profile curves.** The second-order profile in panels (b, c) is placed on the line $p_y=0$ through the first-order torus position at the same u. The second-order shift of torus positions is not included.
