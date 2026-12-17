# 11 — How resonance overlap makes HH chaotic

Folder: `figures/11_resonance_overlap/`. The explainer that uses these and other figures, in reading order:
[../resonance_overlap/README.md](../resonance_overlap/README.md). Both figures: `scripts/overlap_story.py`.

## overlap_story__one_resonance.png

**What is computed.** The 1/5 chain at E = 0.105.
- **(a) Theory:** its pendulum in (ψ, ΔA), from torus mapping (h_K, twist).
- **(b) HH (numerical):** trapped orbits, the tori just inside and outside the chain, and an orbit from the X point. On
  top, the separatrix predicted by torus mapping.
- **(c) HH (numerical):** ρ against enclosed area, with the W and (2/π)W bands.

**What it shows.** One resonance gives islands bounded by a separatrix. Its chaos is a thin layer walled in by intact tori,
and the gap it cuts in the tori is the predicted (2/π)W.

## overlap_story__s_along_chains.png

**What is computed.** s = ½(W₁+W₂)/|A₁−A₂| for each pair of neighbouring primary chains about H_ref (second order,
k₁ ≤ 7), against distance from H_ref's separatrix. E = 0.0833, 0.105 and 0.125, loop and island sides.
- Triangles: the 2/3-rule edge.
- Dashed lines: HH's last regular torus (numerical).
- Numbers: `results/overlap_story_s_along_chains.txt`.

**What it shows.** s rises without bound towards the separatrix, so every separatrix carries a chaotic layer. The rule's
edge matches HH's to within 0.0025 in area at E = 0.0833 and 0.105.

**Caveat.** At 0.125 the island side misses: 0.051 predicted, 0.022 HH (uncalibrated H_ref).
