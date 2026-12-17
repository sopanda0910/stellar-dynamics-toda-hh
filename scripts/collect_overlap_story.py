"""Copy the figures of the resonance-overlap explainer into docs/resonance_overlap/figures/, numbered in reading order.

The figures are made by their own scripts (listed in docs/resonance_overlap/README.md); this only gathers copies so the
explainer folder is self-contained. Rerun after redrawing any of them.

    .venv/Scripts/python scripts/collect_overlap_story.py
"""
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
F = ROOT / "figures"
STORY = [
    ("01_chain_orbits.png", "01_hh_phase_space/chain_orbits__loop.png"),
    ("02_one_resonance.png", "11_resonance_overlap/overlap_story__one_resonance.png"),
    ("03_s_along_chains.png", "11_resonance_overlap/overlap_story__s_along_chains.png"),
    ("04_staircase.png", "07_resonant_reference_and_layer/resonance_staircase.png"),
    ("05_pixel_map_E0.105.png", "07_resonant_reference_and_layer/overlap_chaos_map__E0.105.png"),
    ("06_pixel_map_E0.125.png", "07_resonant_reference_and_layer/overlap_chaos_map__E0.125.png"),
    ("07_bands_on_section.png", "10_torus_mapping/torus_mapping__overlap_theory_vs_hh.png"),
    ("08_breakup_sections.png", "10_torus_mapping/torus_mapping__breakup_sections.png"),
    ("09_breakup_rho.png", "10_torus_mapping/torus_mapping__breakup_rho.png"),
    ("10_chaos_vs_s.png", "10_torus_mapping/torus_mapping__overlap_vs_chaos.png"),
    ("11_orbit_bounces.png", "10_torus_mapping/torus_mapping__overlap_bounce.png"),
    ("12_chaotic_orbit.png", "10_torus_mapping/torus_mapping__chaotic_orbit.png"),
]

if __name__ == "__main__":
    out = ROOT / "docs" / "resonance_overlap" / "figures"
    out.mkdir(parents=True, exist_ok=True)
    for name, src in STORY:
        shutil.copy2(F / src, out / name)
        print(f"{src} -> {name}")
