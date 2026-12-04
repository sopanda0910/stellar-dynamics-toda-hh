# Figures 02 — Toda's tori, computed exactly

Folder: `figures/02_toda_tori/`. Physics and method: [toda_phase3](../sections/toda_phase3.md) §1 (Hénon's
integral I, action–angle variables, the period-lattice construction, the (fast, slow) basis, the resonant
torus) and §2.1 (`toda_actions.py`). Conventions: [STYLE.md](STYLE.md).

Everything in this folder is **Toda tori (exact, numerical)**: tori of the integrable Toda Hamiltonian
H_T = ½(p_x² + p_y²) + Φ_T, with no perturbation and no HH. The energies are **Toda energies E_T**. (An HH orbit
of HH energy E sits, to first order, on the torus with H̄ = E_T + h₀ = E, so E_T is not E; that link is used
from folder 03 on.)

How a torus is built (`todahh/toda_torus.py`): H_T and I commute, so their flows sweep out the torus through a
point z₀. The (t, s) that return z₀ to itself form a 2-D period lattice. A basis of the lattice gives the two
actions J = (1/2π)∮p·dq, their exact derivatives ∂J/∂(E_T, I), the frequencies Ω = ∂H/∂J, and the angles θ as
a combined flow from z₀. The three `note_*` figures check this construction against independent methods: the
spectrum of an orbit, angles recovered point by point, and actions summed along cuts. The checks are those
asked for in the project's starting note `toda.pdf`.

The **surface of section is x = 0, p_x > 0**, plotted in (y, p_y), as everywhere in the project.
All commands are run from the repository root with the venv interpreter.

| Figure | Question |
|---|---|
| `toda_actions.png` | What do the actions, frequencies and rotation numbers look like across Toda's torus family? |
| `note_check1_spectrum.png` | Are the lattice frequencies Ω the frequencies of real orbits? |
| `note_check2_angles.png` | Do the lattice angles advance as θ = Ωt along an orbit? |
| `note_actions_stepping.png` | Do the lattice actions equal ∮p·dq summed along cuts round the torus? |

---

## toda_actions.png

**File:** `figures/02_toda_tori/toda_actions.png`.
**Made by:** `scripts/toda_actions.py`: `.venv/Scripts/python scripts/toda_actions.py --plot` (seconds, from
`results/toda_tori_E<E>.npz`). Without `--plot` the script rebuilds all the tori (about 1000 tori, ~1
core-hour).

**What is computed.** Toda tori (exact, numerical) at six Toda energies E_T = 0.050, 0.083, 0.105, 0.125,
0.145, 0.163.
- At each E_T, 160 points on the line p_y = 0 of the section x = 0, p_x > 0, across the allowed range of y.
  Every torus crosses this line, so the scan visits every torus.
- For each point: the torus through it (I, J, Ω, Ω^I) from the period lattice, and ω_x, the rate of upward
  x = 0 crossings, from NAFF of x + i p_x along a Toda orbit of length 600.
- The lattice basis is continued from torus to torus starting at the I = +I_max end, so J(E_T, I) is smooth.
- Section rotation number ρ = Ω₂ / ω_x.

**How to read it.** Line colour = Toda energy E_T (colour bar). In (a)–(c) the x-axis is u = I / I_max(E_T),
the position across the torus family: u = −1 is the counter-clockwise loop orbit, u = +1 the clockwise loop
orbit, u = 0 the resonant torus.
- **(a) Actions.** Solid: J₁, the fast action. Dashed: J₂, the slow action. Both in HH units (Toda and HH
  share units).
- **(b) Fast frequency Ω₁ = ∂H/∂J₁.** It is 1 in the harmonic limit.
- **(c) Section rotation number ρ = Ω₂/ω_x.** It is the rotation per section crossing about the loop orbit
  at u = +1 (u > 0) or u = −1 (u < 0). Dotted horizontal lines and right-hand labels: ±1/q for
  q = 8, 10, 12, 16, 20. The arrow marks the resonant torus u = 0, where Ω₂ = 0.
- **(d) Scan geometry.** Each dot is one launch point: its y on the line p_y = 0 (x-axis) against the u of
  the torus built there (y-axis). The maximum and minimum of u along the line are the two loop orbits, the
  centres of the nested curves in `01_hh_phase_space/sos_compare.png`.

**What it shows.**
- **Toda has no separatrix.** At each energy all tori form one family, from one loop orbit to the other.
  Closed ovals vs C-shaped section curves are only geometry of the section.
- **(a)** J₁ ≈ E_T/ω is nearly constant across the family (0.049 at E_T = 0.05 to 0.155 at 0.163). J₂ runs from
  0 at the counter-clockwise loop (u = −1) to J₁ at the clockwise loop (u = +1).
- **(b)** Ω₁ rises above 1 with E_T, to 1.17 at E_T = 0.163. It is not symmetric in u: the basis is continued
  from u = +1, so near u = −1 the same lattice vector is the loop's "fast + slow" combination. This is a choice
  of basis (a GL(2, Z) change), not physics.
- **(c)** ρ is nearly linear in u, zero at u = 0. At the loops |ρ| = 0.055 (E_T = 0.05) up to 0.13
  (E_T = 0.163). Toda's own section-map resonances are therefore only 1/q with q ≳ 8. For comparison, HH's loop
  has ρ ≈ 0.20 at E = 1/12 against Toda's ≈ 0.085: Δ changes the slow frequency by O(100%)
  ([toda_phase3](../sections/toda_phase3.md) §2.1).
- **(d)** Most tori are crossed twice by the line p_y = 0. Tori with u ≲ −0.5 (left end) and u ≲ 0.25 (right
  end) are crossed again near the edges of the allowed region.

**Caveats.**
- The rotation number uses ω_x from NAFF on a finite orbit (t = 600); its accuracy is far better than the line
  width, but it is not an exact lattice quantity.
- The actions and frequencies depend on the choice of lattice basis. Only k·Ω and the enclosed section areas
  (2π × an action) are basis-independent.
- The section is crossed at Ω₁ + Ω₂ on u > 0 and at Ω₁ on u < 0 (README §7). Panel (c) uses the measured ω_x,
  which handles this automatically.

---

## note_check1_spectrum.png

**File:** `figures/02_toda_tori/note_check1_spectrum.png`.
**Made by:** `scripts/toda_note_checks.py`, function `fig_spectrum`:
`.venv/Scripts/python scripts/toda_note_checks.py --only spectrum` (about a minute). Numbers are logged to
`results/note_checks.txt` when the full script is run.

**What is computed.** Toda tori (exact, numerical) checked against one numerically integrated Toda orbit.
- The torus at Toda energy E_T = 1/12 through the section point (y, p_y) = (0.25, 0.05) (I = +1.112). Its
  lattice frequencies are Ω = (1.0080, 0.0875).
- A Toda orbit from that point is integrated to t = 2000 (40,001 samples).
- The complex signal x + i p_x is analysed in two ways: a windowed FFT, and NAFF, which extracts the 10
  strongest lines to high precision.
- Each NAFF frequency ω is matched to the nearest integer combination k₁Ω₁ + k₂Ω₂ with |k| ≤ 8.

**How to read it.**
- **Left:** |amplitude| (log) against angular frequency ω. Grey: the windowed FFT. Red verticals: the NAFF
  lines, labelled with their (k₁, k₂).
- **Right:** for each NAFF line, |ω − (k₁Ω₁ + k₂Ω₂)| on a log scale.

**What it shows.**
- Every line of the orbit's spectrum is an integer combination of the two lattice frequencies. The strongest
  line is (−1, −1) at ω = −1.0955 = −(Ω₁ + Ω₂), amplitude 0.28: on this u > 0 torus the section is crossed at
  Ω₁ + Ω₂ (README §7). Next come (−1, 0) and (−2, −2) (amplitudes ≈ 0.04), then the slow lines (0, ±1) at
  ±0.0875.
- The residuals are 10⁻¹⁰–2 × 10⁻⁸, at NAFF's own precision for this orbit length. So the frequencies from the
  period lattice are the true frequencies of the motion.

**Caveats.** One torus only. A systematic check over many tori is in `tests/test_phase2.py` (1e-7 to 1e-10)
and in `09_method_checks`.

---

## note_check2_angles.png

**File:** `figures/02_toda_tori/note_check2_angles.png`.
**Made by:** `scripts/toda_note_checks.py`, function `fig_angles`:
`.venv/Scripts/python scripts/toda_note_checks.py --only angles` (about a minute).

**What is computed.** Toda tori (exact, numerical). The same torus as in check 1 (E_T = 1/12, through
(y, p_y) = (0.25, 0.05)).
- 320 points along the Toda orbit starting from the torus origin z₀, over 1.6 slow periods (t ≈ 115).
- For each point the angles θ = (θ₁, θ₂) are recovered from the phase-space point alone: Newton's method on
  the map θ → z(θ) of the torus. The guess Ωt is only a starting value.
- They are compared with the straight line θ = Ωt that action–angle theory predicts.

**How to read it.**
- **Left:** the recovered angles (dots) on the angle torus [0, 2π)², with θ₁ (fast) across and θ₂ (slow) up.
  Thin lines: the predicted line θ = Ωt, wrapped.
- **Middle:** the unwrapped angles θ₁(t), θ₂(t) (coloured) and Ω₁t, Ω₂t (black dotted).
- **Right:** |θ − Ωt| for each angle on a log scale. The title gives the fitted slope / Ω − 1.

**What it shows.**
- The recovered angles lie exactly on parallel straight lines of slope Ω₂/Ω₁ = 0.0868.
- They advance linearly in time at the lattice frequencies. The deviation is ≤ 2 × 10⁻⁹ rad over 1.6 slow
  periods, and the fitted slopes agree with Ω to 1.3 × 10⁻¹¹ (θ₁) and 2.0 × 10⁻¹⁰ (θ₂).
- So the angles from the combined H- and I-flows are true angle variables.

**Caveats.**
- The deviation grows slowly and in steps; this is accumulated integration error of the reference orbit, not
  a property of the angles.
- The first few points are exact to machine precision (they plot below 10⁻¹⁵).

---

## note_actions_stepping.png

**File:** `figures/02_toda_tori/note_actions_stepping.png`.
**Made by:** `scripts/toda_note_checks.py`, function `fig_stepping`:
`.venv/Scripts/python scripts/toda_note_checks.py --only stepping` (about 10 minutes; it recomputes the cuts, there is no cache). It also rewrites
`results/note_checks.txt`.

**What is computed.** Toda tori (exact, numerical), checked against the action recipe of the starting note:
walk round the torus along a cut and sum p·dq.
- Seven tori at Toda energy E_T = 1/12, built through points y = −0.22 … 0.30 on the line p_y = 0 of the
  section. Their basis is continued from the first one.
- Four kinds of cut, i.e. curves on the torus along which one configuration-space function is held fixed:
  - dy = 0, summing p_x dx;
  - dx = 0, summing p_y dy;
  - fixed R = √(x² + y²), summing p_φ dφ;
  - fixed polar angle φ, summing p_R dR.
- Each cut is traced from five start points on each torus by an ODE that stays on the torus and keeps the cut
  function fixed, until the curve closes. Along it the script accumulates (1/2π)∮p·dq and the angle change
  Δθ/2π. Δθ/2π is an integer vector n that says which cycle the closed cut is.
- The stepping sum is then compared with n·J from the period lattice.

**How to read it.**
- **Left:** one torus (I = +0.725), projected onto (x, y) (grey dots), with one example of each kind of cut.
  - Solid: a cut that wraps the torus (n ≠ 0); its stepping sum is a real action.
  - Dotted: a contractible cut (n = 0); ∮p·dq must be 0 on a Lagrangian torus.
  - Stars: start points. Legend: the cut and its n.
- **Right:** |(1/2π)∮p·dq − n·J| / J₁ (log) against Hénon's integral I of the torus. Colour = kind of cut;
  ● wrapping cuts, × contractible cuts. Small labels: the n of each wrapping cut.

**What it shows.**
- In the run that produced the cached log, 114 cuts closed: 59 wrap the torus and 55 are contractible.
- Every stepping sum equals n·J, an integer combination of the period-lattice actions, to
  |Δ| / J₁ ≤ 4 × 10⁻¹². Contractible cuts give 0 to the same precision.
- So the note's stepping recipe and the period lattice give the same actions. Which cycle a cut measures
  depends on the cut and on the torus: e.g. the fixed-R cut gives n = (1, −2), and dy = 0 gives (0, −1) or
  (−1, 1).

**Caveats.**
- Some cuts cannot be traced: where the cut level passes near a critical level of the cut function on the
  torus, the tracing field vanishes. In the cached run 26 cuts failed this way (fixed φ on three tori, and most
  cuts on the torus nearest the loop orbit, I = +1.142). They are logged and left out of the plot.
- The stepping method depends on choosing a good cut; the period lattice does not. This is why the project
  uses the lattice ([toda_phase3](../sections/toda_phase3.md) §1.4).
- The basis here is continued from the I < 0 end (y = −0.22). So near I_max, J₂ → 0 here, whereas in
  `toda_actions.png` (continued from I = +I_max) J₂ → J₁ there. The two are related by a GL(2, Z) change of
  basis.
