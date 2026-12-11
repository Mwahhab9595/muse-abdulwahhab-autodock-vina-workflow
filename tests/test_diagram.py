"""Offline tests for the redesigned 2D interaction diagram (calm palette, capsules)."""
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


def test_diagram_is_valid_svg_with_capsules_and_legend():
    svg, inter = _ben_diagram()
    ET.fromstring(svg)  # must stay valid XML for SVG/PNG export
    assert inter, "expected interactions for the crystal pose"
    assert "Asp189:A" in svg and "Val213:A" in svg
    assert "Hydrogen bond" in svg and "Other pocket residue" in svg
    assert 'rx="18.5"' in svg  # residue capsules, not circles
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
