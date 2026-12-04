# Figure conventions

These conventions apply to every figure in `figures/`. The intended reader knows galactic dynamics at the level
of Binney & Tremaine, *Galactic Dynamics*: orbits, surfaces of section, action–angle variables, tori,
resonances and resonant trapping, perturbation theory, KAM. The reader does **not** know this project. A figure
plus its guide entry (`docs/figures/<folder>.md`) must be understandable without reading the code.

## 1. Say what kind of result every curve or point is

Every plotted quantity is one of the kinds below, and the legend or the caption must make clear which.

| Kind | What it is | Legend wording (use these words) |
|---|---|---|
| **Numerical HH** | Orbits of the Hénon–Heiles Hamiltonian integrated numerically. Yoshida-4 for maps; DOP853 for periodic orbits, tori and measurements. | "HH (numerical orbits)", "HH periodic orbit (numerical)" |
| **Numerical Toda / member** | Orbits or tori of the integrable Toda Hamiltonian, or of its rescaled member κΦ_T(a x), computed numerically. These are exact tori, with no approximation. | "Toda tori (exact, numerical)" |
| **Zeroth order** | The integrable reference alone: Toda or member frequencies, with Δ ignored. | "0th order (Toda)" |
| **First-order PT** | Averaged Hamiltonian H̄ = H_T + h₀(J), plus pendulum models of individual resonances. | "1st-order PT" |
| **Second-order PT** | Adds the second-order average H₂ and, for resonances, the amplitude correction C_K. | "2nd-order PT" |
| **Resonant PT / H_ref** | The integrable resonant reference H_ref = H̄(J) + 2A(J) cos 3θ₂, which contains the triple-orbit island. Or perturbation theory carried out *about* H_ref (island chains, chaotic layer). | "H_ref (resonant, 2nd order)", "chains about H_ref, 1st/2nd order" |
| **Calibrated H_ref** | H_ref with three parameters per energy fitted to two HH periodic orbits. | "calibrated H_ref (3 HH inputs)" |
| **Oscillator normal form** | Birkhoff–Gustavson perturbation theory about the harmonic oscillator, order N. | "oscillator normal form, N = 8" |

**Visual encoding.** Use it where it is cheap. Don't redesign a figure only for this.
- Numerical HH: black or grey markers, or a solid black line.
- Perturbation theory: coloured lines.
- Zeroth order: dotted. First order: dashed. Second order: solid.

## 2. Energies and units: always say which

- **E** is always the **HH energy**, H_HH = E (escape at E = 1/6). Write "HH energy E" in axis labels and titles,
  unless the figure is only about HH.
- **Toda energy E_T.** The Toda tori are built at Toda energy E_T. To first order an HH orbit of energy E sits on
  the torus with H̄ = E_T + h₀ = E. If a Toda energy is plotted, label it "Toda energy E_T".
- **Structural member.** The member is κΦ_T(a x), fitted to HH per energy (a, κ in `results/toda_family_fit.txt`).
  Its theory runs in member units: X = a x, P = p/√κ, E″ = E/κ, τ = a√κ t.
  - Section areas convert to HH units by ×√κ/a. Energies convert by H_HH = κ H″.
  - Rotation numbers and residues are unit-free.
  - Plot areas in **HH units** and say so ("enclosed section area (HH units)"). If member units are unavoidable,
    say "member units".
- **Plain Toda.** a = κ = 1. Say "plain Toda" when it is compared with the structural member.
- **Harmonics.** Results use the k₁ ≤ 7 harmonics (`--k7`). Do not mention k₁ in figures unless the figure is
  about it.

## 3. Sections, rotation numbers, areas

- **Section.** The section is always x = 0, p_x > 0, plotted in (y, p_y). Say so in the first figure of each folder
  and in every guide entry.
- **Rotation number ρ.** ρ is the rotation per section crossing about a named central orbit: the loop orbit, or
  the stable triple orbit at an island centre. Name the centre.
- **Enclosed area.** The section area enclosed by an invariant curve equals 2π × the action of that cycle
  (Binney & Tremaine, Ch. 3). "ρ vs enclosed area" is therefore the coordinate-free way to compare tori.
- **Island names.**
  - The "triple-orbit island" comes from the resonant Toda torus I = 0 (K = (0,3) in Toda's angles).
  - A "p/q chain" is a resonance of the section map with rotation number p/q.
- **SALI.** log₁₀ SALI < −8 means chaotic by t = 3000. That is finite-time classification.

## 4. Clutter

- **Panels.** At most about 6 per figure. A figure with more, or with panels answering different questions, is
  split into several files.
  - Name the parts `<original>__<part>.png`, e.g. `chaotic_layer__loop.png`. `todahh.plotstyle.figpath` files
    them automatically next to the original.
  - Delete the old combined file.
- **Legends.** At most about 5 entries per panel. Move explanations into the guide, not into text boxes on the
  plot.
- **Titles.** State the question or the content, not the script name, e.g. "Rotation number vs enclosed area,
  loop side, HH energy E = 0.105".
- **Axis labels.** Give units or "(HH units)" where relevant.
- **Readability.** Font sizes come from `ps.use()`. Do not go below them.

## 5. Saving

- Always `fig.savefig(ps.figpath("<name>.png"))` (or `f"<name>{SUF}.png"` for `--k7`-capable scripts).
- Never write to `figures/` directly.
- The folder for each name is set in `todahh/plotstyle.py` (`FOLDERS`).

## 6. Guide entries (`docs/figures/<folder>.md`)

One section per figure, with:
1. **File** and **made by**: the script and the exact redraw command.
2. **What is computed:** which Hamiltonian; numerical vs which order of perturbation theory; which energy, and in
   which units.
3. **How to read it:** panel by panel, with what each axis, marker and line is.
4. **What it shows:** the result, with the key numbers.
5. **Caveats:** finite-time effects, fitted inputs, energies where the theory fails, and so on.

Link the section documents (`docs/sections/*.md`) for the physics instead of repeating it.
