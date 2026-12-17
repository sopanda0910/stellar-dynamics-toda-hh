# How resonance overlap makes Hénon–Heiles chaotic

The claim: **every chaotic region of the HH section is a place where island chains predicted by perturbation theory about
Toda overlap, and every regular region is a place where they do not.** Chirikov's criterion turns "overlap" into a number,
s, and the chaos switches on where s passes about 2/3.

This folder makes that argument in six steps, one or two figures each. The figures in [figures/](figures/) are copies,
numbered in reading order. Refresh them with `.venv/Scripts/python scripts/collect_overlap_story.py`; each one's own
script is named under it.

Conventions:
- E is always the HH energy.
- Section: x = 0, p_x > 0, plotted in (y, p_y).
- A closed curve on the section encloses area 2π × action, so "enclosed area" labels a torus.
- ρ is the rotation number of a torus about the orbit it circles (the loop orbit, or the stable triple orbit).
- **Theory** means perturbation theory or torus mapping built on Toda. **HH (numerical)** means integrated orbits; it is
  the test.

---

## Step 0: what a resonance is, physically

![](figures/01_chain_orbits.png)

*`scripts/chain_orbits.py`; E = 0.105.*

A loop-side torus is an orbit that circles the potential's centre while its radial oscillation runs ρ times per circuit.
When ρ = p/q is rational, the orbit closes after q circuits; this is a periodic orbit. Two such orbits survive the
perturbation:
- a stable one (the island centre);
- an unstable one (the X point).

An orbit near the stable one is *trapped*: its radial and angular motions stay phase-locked, and the orbit outline in (x, y)
keeps the same q-fold pattern, wobbling about it.

On the section this is a chain of q islands. The 1/5 chain has 5 islands and the 1/8 chain has 8.

**Why it matters.** Inside an island the orbit has lost the torus it would have had in Toda. Its rotation number is pinned
at p/q, not at its own value. Every island chain is a band of Toda tori that has been destroyed and replaced.

## Step 1: one resonance on its own makes islands, not chaos

![](figures/02_one_resonance.png)

*`scripts/overlap_story.py` (`one_resonance`); torus mapping from `scripts/resonance_overlap_map.py`.*

**Theory: the pendulum (a).** Close to the resonant torus, the slow angle ψ = K·θ′ + arg h_K and the area offset ΔA
obey a pendulum Hamiltonian. Two inputs set it:
- the resonance's Fourier amplitude h_K, from torus mapping of HH onto the Toda toy;
- the twist dρ/dA.

The pendulum's separatrix (blue) bounds the librating, trapped orbits. Its full width is
W = 8√(π|h_K| / (ω|dρ/dA|)). Above and below it the circulating curves are intact tori.

**HH (numerical) (b).** The orbits are:
- trapped orbits round the five island centres (●);
- intact tori just inside and just outside the chain (grey);
- an orbit started exactly at an X point (×), shown in black.

The predicted separatrix (blue line) runs through the X points and round the islands. The X-point orbit is chaotic, but it
stays in a **thin layer** hugging the separatrix and never leaves the neighbourhood of the chain.

**HH (numerical) (c).** ρ against enclosed area:
- tori run smoothly down through ρ = 0.2;
- the chain's orbits lock at exactly 0.2;
- a gap opens where the islands sit.

The gap is the width theory predicts: the dark band is (2/π)W, the area the islands take out of the torus family.

**The point.** An isolated resonance costs a band of tori of width ≈ W and replaces it with islands. Its chaos is confined
to a thin layer at its separatrix, because intact tori on both sides wall that layer in.

## Step 2: overlap removes the walls, and Chirikov's s measures it

The walls in step 1 are the tori *between* one chain and the next. Two neighbouring chains, at areas A₁ and A₂ with
widths W₁ and W₂, leave tori between them only if their islands do not reach each other. Chirikov's overlap parameter is
the ratio

  s = ½(W₁ + W₂) / |A₁ − A₂|.

- **s = 1:** the islands just touch.
- **Below s = 1:** the last tori between them break somewhat earlier, because the thinner higher-order chains (e.g. 2/13
  between 1/5 and 1/8) and the chaotic layers of steps 1–2 fill the gap first. The standard empirical threshold is s ≈ 2/3.
- **Above that threshold:** there is no torus between the two chains. An orbit's chaotic layer at one X point connects to
  the next chain's, and it can wander from one resonance to the other.

### Why the chaos is next to the triple-orbit separatrix

![](figures/03_s_along_chains.png)

*`scripts/overlap_story.py` (`s_along_chains`); numbers in `results/overlap_story_s_along_chains.txt`.*

Second-order perturbation theory about H_ref gives the primary chains on both sides of the triple-orbit separatrix:
- **loop side:** 1/5, 1/8, 1/11, … in steps of 3, because only k₁ + k₂ ≡ 0 (mod 3) harmonics exist;
- **island side:** 1/6, 1/7, 1/8, ….

H_ref is the integrable reference that already contains the triple-orbit island. Approaching its separatrix, ρ → 0, so the
chains crowd together. Their widths shrink more slowly than their spacing, so **s between neighbours rises without bound**.

The figure plots s for each neighbouring pair against distance from the separatrix. Every curve crosses 2/3 at some
distance. Closer than that, every chain overlaps the next and no torus can survive; farther out, the chains are separated by
tori.

**Prediction.** The chaotic layer's outer edge is where s passes 2/3 (triangles). This is the inner edge of the innermost
chain of the overlapping cluster.

**HH (numerical).** The last regular torus is the dashed line.

Edges in enclosed area (HH units):

| E | side | separatrix | 2/3-rule edge | HH last torus |
|---|---|---|---|---|
| 0.0833 | loop | 0.2053 | 0.2040 | 0.2035 |
| 0.0833 | island | 0.0437 | 0.0425 | 0.0428 |
| 0.105 | loop | 0.2467 | 0.2014 | 0.2013 |
| 0.105 | island | 0.0650 | 0.0432 | 0.0456 |
| 0.125 | loop | 0.2797 | 0.0859 | 0.1006 |
| 0.125 | island | 0.0886 | 0.0514 | 0.0218 |

At E = 0.0833 and 0.105 the rule places the edge within 0.0025 of HH's. At 0.125 the island side is off: the uncalibrated
H_ref puts the island's separatrix and chains in slightly the wrong place, and HH's surviving core is smaller than
predicted (see the caveats).

**This is the mechanism.** A separatrix has ρ → 0. Infinitely many resonances pile up against it. Their overlap grows
without bound. So every separatrix carries a chaotic layer, and its thickness is set by where s falls back to 2/3. Raising
E strengthens the perturbation and so widens every chain. The s = 2/3 crossing then moves out, from 1e-3 of the
separatrix at E = 0.0833 to most of the loop side at 0.125.

## Step 3: the same thing as a staircase

![](figures/04_staircase.png)

*`scripts/resonance_staircase.py`.*

These panels are the ρ–A plane at three energies, on both sides of the separatrix:
- **HH (numerical):** tori are grey points, orbits locked in chains are orange.
- **Theory:** each chain is a bar at ρ = p/q, as wide as its islands. Blue means isolated, red means overlapping its
  neighbours. Boxes are the 1/5, 2/13 and 1/8 widths from torus mapping.

The bars form a staircase down to the separatrix (solid line):
- where the steps are separated, HH has tori between them;
- where they overlap (pink), HH has no tori at all.

At E = 0.125 the overlap has reached the 1/5 chain, and HH's loop-side tori stop at its inner edge (dotted line).

## Step 4: on the section, predicted overlap is where HH is chaotic

![](figures/05_pixel_map_E0.105.png)
![](figures/06_pixel_map_E0.125.png)

*`scripts/overlap_chaos_map.py` (about 80 s per energy with 8 workers).*

The test is done pixel by pixel. Every pixel of the HH section is a starting point.

**Theory (a).** Each pixel is mapped onto its H_ref torus: its enclosed area and which side of the separatrix it is on.
From that it gets one of three classes:
- **red:** inside the overlap zone of step 2 (predicted chaotic);
- **blue:** inside the islands of an isolated chain;
- **grey:** on an intact torus.

**HH (numerical) (b).** Each orbit's SALI says whether it is chaotic (black) or regular (grey). The red outline is the edge
of the predicted zone from (a).

| E | pixels classified alike | HH-chaotic pixels inside the predicted zone | predicted-zone pixels that HH finds chaotic |
|---|---|---|---|
| 0.105 | 91% | 94% | 66% |
| 0.125 | 77% | 79% | 80% |

**Reading the table.**
- Almost all of HH's chaos lies where theory says chains overlap. Nearly nowhere is HH chaotic where theory has isolated
  chains or intact tori.
- What the zone contains but HH does not are small regular islands inside it: high-order chains that are locally isolated.
- At E = 0.125 the main miss is the regular core round the triple-orbit island: uncalibrated H_ref predicts too small a
  core (step 2 table).

![](figures/07_bands_on_section.png)

*`scripts/resonance_overlap_figs.py`.*

This figure draws the same zone together with the three strongest loop-side chains, mapped onto the section:
- **Theory (left):** the pink pixel-map zone, plus the 1/5 (blue), 2/13 (purple) and 1/8 (red) bands of destroyed tori from
  torus mapping.
- **HH (numerical, right):** SALI map, tori and locked orbits, with the theory outlines.

At E = 0.105 the three bands are separate, and HH has tori between them. At 0.125 the bands lie on top of one another; the
region they cover is the chaotic sea round the loop orbit's regular core.

## Step 5: raising E: watching the walls between 1/5 and 1/8 break

![](figures/08_breakup_sections.png)
![](figures/09_breakup_rho.png)

*`scripts/chirikov_sequence.py`.*

This step follows the walls between the 1/5 and 1/8 chains as E rises. Torus mapping gives the widths; s comes from the
table below.

| E | W(1/5) | W(2/13) | W(1/8) | s(1/5, 2/13) | s(2/13, 1/8) | s(1/5, 1/8) |
|---|---|---|---|---|---|---|
| 0.105 | 0.0333 | 0.0050 | 0.0296 | 0.31 | 0.45 | 0.32 |
| 0.115 | | | | 0.60 | 0.81 | 0.55 |
| 0.125 | 0.0913 | 0.0265 | 0.0701 | 0.99 | 1.37 | 0.85 |

**HH (numerical).** The sections show tori between the chains at 0.105–0.115. They thin out at 0.1175 and are gone by
0.120. Interpolated between the scan energies, that is where s(1/5, 1/8) passes 2/3 (≈ 0.62 at 0.1175, ≈ 0.70 at 0.120)
and s(2/13, 1/8) reaches about 1. In the ρ–A panels, at every energy HH's surviving
tori end at the edges of the predicted (2/π)W bands.

![](figures/10_chaos_vs_s.png)

*`scripts/overlap_vs_chaos.py`.*

**Panel (b): the direct test.** The panel shows the fraction of orbits launched *between* the two chains that are chaotic,
against s(1/5, 1/8):

| s(1/5, 1/8) | fraction of orbits between the chains that are chaotic |
|---|---|
| below ≈ 0.45 | 0 |
| 0.62 | 0.35 |
| 0.66–0.69 | 0.56–0.73 |

**Panel (c).** The whole-section chaotic fraction against the first-order s rises over the same range.

## Step 6: what a chaotic orbit actually does

![](figures/11_orbit_bounces.png)

*`scripts/resonance_overlap_figs.py` (`plot_bounce`).*

This is one HH orbit at E = 0.125, started between the chains and integrated to t = 40000. Left: its section points on
top of the predicted island bands, coloured by where they fall. Right: its running rotation number (mean over 24
crossings) against time.

The orbit does not wander uniformly. It **sticks** to a resonance for hundreds to thousands of time units, with ρ
pinned at 1/5, 2/13 or 1/8. It then slides along the connected layers to the next resonance, or out into the outer sea
(ρ ≈ 0, not circling the loop orbit) and back.

Share of the time:

| where | time fraction |
|---|---|
| near 1/5 | 4% |
| near 2/13 | 9% |
| near 1/8 | 8% |
| between the chains | 32% |
| outer sea | 47% |

**Physically.** While stuck, the orbit has the shape of a 5-, 13- or 8-fold rosette (step 0). It changes shape whenever it
switches resonance. This switching is exactly what overlap permits and isolation (step 1) forbids.

![](figures/12_chaotic_orbit.png)

*`scripts/chaotic_orbit_overlap.py`.*

This is the same kind of orbit in more detail:
- the time spent at each ρ, which peaks at the chain values;
- its divergence from a neighbour started 1e-9 away, at about 0.02 per time unit (it is chaotic);
- its (x, y) shape while near 1/5 and near 1/8, against the periodic orbits at those chains' island centres.

## Animation

[animation/index.html](animation/index.html) plays the orbits of the steps above. Open it through a local server
(`python -m http.server` in `animation/`), because it fetches `data.json`. It also exists as a private claude.ai artifact,
"Resonance overlap orbits". Data: `scripts/overlap_animation_data.py` (a few minutes).

It has six orbits:
- **E = 0.105, s(1/5, 1/8) = 0.32:**
  - a torus between the chains (ρ 0.159–0.164);
  - an orbit trapped in 1/5;
  - an orbit started 1e-5 from a 1/5 X point. It is chaotic, but its ρ stays at 0.191–0.202 for t = 6000.
  - an orbit trapped in 1/8.
- **E = 0.125, s = 0.85:**
  - the same X-point start. It leaves the 1/5 chain between t ≈ 2000 and 10000 (ρ down to 0.15) and is then recaptured.
  - the bouncing orbit of step 6.

Each orbit is drawn three ways:
- in (x, y);
- on the section, over the island bands, with the predicted overlap zone and HH's chaotic pixels as optional layers;
- as running ρ against time.

---

## Summary of the argument

1. A single resonance replaces a band of tori, width W from its pendulum, with islands. Its chaos is a thin layer walled
   in by tori on both sides.
2. The walls between two resonances are gone once s = ½(W₁+W₂)/ΔA passes about 2/3. Orbits can then move from one
   resonance to the next.
3. Approaching any separatrix, ρ → 0 and s rises without bound. HH's chaotic layer is the set of tori where s > 2/3, and
   its edge matches HH's last torus at E = 0.0833 and 0.105.
4. Mapped pixel by pixel onto the section, the predicted overlap zone contains 94% (0.105) and 79% (0.125) of HH's
   chaotic orbits.
5. Between the 1/5 and 1/8 chains, chaos switches on as s rises through 0.5–0.7. The tori there vanish between E = 0.1175
   and 0.120.
6. A chaotic orbit in the overlap zone is a sequence of temporary captures by the overlapping resonances.

## Caveats

- **Pendulum widths are local.** Above s ≈ 1 the islands are no longer separate pendula. Bands drawn there (E = 0.125)
  show which tori are destroyed, not the islands' shapes.
- **The 2/3 rule is empirical.** It is the standard threshold for "chaos fills the gap", and it absorbs the effect of
  higher-order chains and layer thickness. Here it is applied to primary (p = 1) chains only.
- **Uncalibrated H_ref at E = 0.125.** H_ref places the triple-orbit separatrix and the island-side chains less accurately
  at the highest energy. That is why the island-side edge (0.051 predicted, 0.022 HH) and the core in the pixel map miss.
  The calibrated H_ref (PLAN.md, "Calibrated H_ref") fixes the island's geometry with three fitted numbers.
- **Finite-time chaos indicators.** SALI to t = 3000. Sticky orbits near island edges can be classed regular.
- **Theory chains.** The chains in steps 2–4 come from second-order perturbation theory about H_ref (k₁ ≤ 7). The 1/5,
  2/13 and 1/8 bands in steps 1, 4, 5 and 6 come from torus mapping with the fitted Toda member as toy. The two methods
  agree to a few percent where both apply (`docs/figures/10_torus_mapping.md`, widths).
