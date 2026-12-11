"""Offline tests for the projected 2D diagram, residue circles and colour presets."""
import os
import sys
import xml.etree.ElementTree as ET

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import avw_analysis as A


def _ben_diagram(opts=None):
    from rdkit import Chem
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    lines = open(os.path.join(here, "examples", "3PTB.pdb")).read().splitlines()
    prot = [l for l in lines if l.startswith("ATOM")]
    ben = [l for l in lines if l.startswith("HETATM") and l[17:20] == "BEN"]
    mol = Chem.MolFromPDBBlock("\n".join(ben + ["END"]) + "\n", removeHs=True)
    return A.diagram_svg(mol, prot, "Benzamidine (BEN) in trypsin 3PTB", opts)


def test_diagram_is_valid_svg_with_circles_and_legend():
    svg, inter = _ben_diagram()
    ET.fromstring(svg)  # must stay valid XML for SVG/PNG export
    assert inter, "expected interactions for the crystal pose"
    assert "Asp189:A" in svg and "Val213:A" in svg
    assert "Hydrogen bond" in svg and "Other pocket residue" in svg
    assert 'r="48.0"' in svg  # big interacting-residue circles, not capsules
    assert 'r="42.0"' in svg  # other pocket residues: slightly smaller dashed circles
    assert 'rx="18.5"' not in svg  # no residue capsules any more
    assert "2.9 A" in svg  # distance pills


def test_diagram_palette_is_calm():
    svg, _ = _ben_diagram()
    for garish in ("#d946ef", "#f472b6", "#a855f7", "#6d3fc9"):
        assert garish not in svg.lower()
    assert A.COLORS["hbond"] == "#0e7c86"


def test_diagram_dark_background():
    svg, _ = _ben_diagram({"bg": "dark"})
    ET.fromstring(svg)
    assert "#0b1526" in svg


def _centres(svg):
    import re
    return {m.group(1): (float(m.group(2)), float(m.group(3)), float(m.group(4)))
            for m in re.finditer(r'data-residue="([^"]+)" data-layout="projected" cx="([0-9.]+)" cy="([0-9.]+)" r="([0-9.]+)"', svg)}


def test_residues_follow_real_projected_pocket_not_a_ring():
    svg, _ = _ben_diagram()
    c = _centres(svg)
    assert len(c) >= 15
    # Real relative directions in 3PTB/BEN after projection into the ligand plane.
    assert c["Asp189:A"][0] > c["Gly219:A"][0] > c["Val213:A"][0]
    assert c["Ser190:A"][1] > c["Gly219:A"][1]          # Ser190 is below Gly219
    assert c["Ser195:A"][0] < c["Val213:A"][0]          # Ser195 is left of the ring
    assert c["Gly193:A"][1] > c["Ser195:A"][1]          # Gly193 is lower-left
    assert c["Val227:A"][1] < c["Ser217:A"][1] < c["Tyr228:A"][1]
    # A ring would put nearly every centre at one radius; the pocket layout must not.
    import math
    radii = [math.hypot(x - 550, y - 425) for x, y, _r in c.values()]
    assert max(radii) - min(radii) > 180
    # Large circles do not overlap each other.
    items = list(c.items())
    for i, (a, (x1, y1, r1)) in enumerate(items):
        for b, (x2, y2, r2) in items[i + 1:]:
            assert math.hypot(x2 - x1, y2 - y1) >= r1 + r2 + 2, (a, b)


def test_colour_presets_and_custom_colours_reach_svg_export():
    svg, _ = _ben_diagram({"preset": "navy_gold"})
    for colour in ("#0b1526", "#c9a45c", "#35b6ac", "#402d38"):
        assert colour in svg.lower()
    svg, _ = _ben_diagram({"preset": "custom", "col_bg": "#123456",
                           "col_circle_polar": "#abcdef", "col_circle_border": "#fedcba",
                           "col_hbond": "#010203"})
    for colour in ("#123456", "#abcdef", "#fedcba", "#010203"):
        assert colour in svg.lower()


def test_diagram_colour_settings_are_validated_and_saved_shape():
    import vina_gui as G
    out = G.clean_diagram({"preset": "navy_gold", "col_bg": "#ABC", "col_circle_polar": "#a1b2c3",
                           "col_hbond": "not-a-colour", "unknown": "#000000"})
    assert out["preset"] == "navy_gold"
    assert out["col_bg"] == "#aabbcc"
    assert out["col_circle_polar"] == "#a1b2c3"
    assert out["col_hbond"] == G.DIAGRAM_DEFAULTS["col_hbond"]
    assert "unknown" not in out
    assert G.clean_diagram({"preset": "party"})["preset"] == "calm"


def test_gui_offers_presets_and_circle_colour_pickers():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    html = open(os.path.join(here, "gui", "index.html"), encoding="utf-8").read()
    for token in ('id="d2preset"', 'value="navy_gold"', 'value="publication"',
                  'data-d2c="bg"', 'data-d2c="circle_hydrophobic"', 'data-d2c="circle_polar"',
                  'data-d2c="circle_positive"', 'data-d2c="circle_negative"',
                  'data-d2c="circle_pocket"', 'data-d2c="circle_border"'):
        assert token in html
