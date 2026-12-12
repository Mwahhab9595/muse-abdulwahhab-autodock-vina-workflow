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
    svg, inter = _ben_diagram({"style": "classic", "preset": "calm"})
    ET.fromstring(svg)  # must stay valid XML for SVG/PNG export
    assert inter, "expected interactions for the crystal pose"
    assert "Asp189:A" in svg and "Val213:A" in svg
    assert "Hydrogen bond" in svg and "Other pocket residue" in svg
    assert 'r="40.0"' in svg  # interacting-residue circles, a little smaller
    assert 'r="35.0"' in svg  # other pocket residues: slightly smaller dashed circles
    assert 'rx="18.5"' not in svg  # no residue capsules any more
    assert "2.9 A" in svg  # distance pills


def test_diagram_palette_is_calm():
    svg, _ = _ben_diagram()
    for garish in ("#d946ef", "#f472b6", "#a855f7", "#6d3fc9"):
        assert garish not in svg.lower()
    assert A.COLORS["hbond"] == "#0e7c86"


def test_diagram_dark_background():
    svg, _ = _ben_diagram({"style": "classic", "preset": "calm", "bg": "dark"})
    ET.fromstring(svg)
    assert "#0b1526" in svg


def _centres(svg):
    import re
    return {m.group(1): (float(m.group(2)), float(m.group(3)), float(m.group(4)))
            for m in re.finditer(r'data-residue="([^"]+)" data-layout="projected"[^>]*? cx="([0-9.]+)" cy="([0-9.]+)" r="([0-9.]+)"', svg)}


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
    for colour in ("#0b1526", "#c9a45c", "#35b6ac", "#d84f42"):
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
    assert G.clean_diagram({"preset": "party"})["preset"] == "journal"


def test_gui_offers_presets_and_circle_colour_pickers():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    html = open(os.path.join(here, "gui", "index.html"), encoding="utf-8").read()
    assert 'radar:1' in html  # nested radar settings never render as [object Object]
    assert "['string','number','boolean'].includes(typeof j.defaults[k])" in html
    for token in ('id="d2preset"', 'value="navy_gold"', 'value="publication"',
                  'data-d2c="bg"', 'data-d2c="circle_hydrophobic"', 'data-d2c="circle_polar"',
                  'data-d2c="circle_positive"', 'data-d2c="circle_negative"',
                  'data-d2c="circle_pocket"', 'data-d2c="circle_border"'):
        assert token in html


def test_circle_colours_are_vivid_by_residue_type_with_legend():
    svg, _ = _ben_diagram({"style": "classic", "preset": "calm"})
    # vivid but harmonious calm palette, distinct per residue type
    for colour in ("#f0b84a", "#2db3a4", "#4a90d9", "#e85d4f"):
        assert colour in svg.lower()
    assert "Circle = residue type:" in svg
    assert 'data-colour-mode="residue-type"' in svg


def test_circle_colours_by_interaction_type_with_legend():
    svg, _ = _ben_diagram({"style": "classic", "preset": "calm", "rescolor": "inter"})
    ET.fromstring(svg)
    assert "Circle = interaction:" in svg
    assert 'data-colour-mode="interaction"' in svg
    # Asp189 H-bonds benzamidine in the crystal pose: that interaction colours its circle
    import re
    m = re.search(r'data-residue="Asp189:A"[^>]*data-fill="([^"]+)"', svg)
    assert m and m.group(1) == A.COLORS["hbond"]


def test_uniform_ligand_scale_preserves_proportions_any_size():
    # small molecule: standard median bond length, aspect ratio untouched
    sc = A._uniform_ligand_scale(834, 413, 238.2)
    assert abs(238.2 * sc - 54.0) < 0.01
    assert abs((834 * sc) / (413 * sc) - 834 / 413) < 1e-9
    # large molecule: shrunk proportionally to fit, never stretched
    sc = A._uniform_ligand_scale(934, 671, 83.0)
    assert 934 * sc <= 380.01 and 671 * sc <= 280.01
    assert abs((934 * sc) / (671 * sc) - 934 / 671) < 1e-9
    assert 83.0 * sc < 54.0  # bonds shorter only because the whole drawing shrank


def test_diagram_small_and_large_ligands_use_one_uniform_scale():
    import re
    from rdkit import Chem
    from rdkit.Chem import AllChem
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    lines = open(os.path.join(here, "examples", "3PTB.pdb")).read().splitlines()
    prot = [l for l in lines if l.startswith("ATOM")]
    for smi in ("NC(=N)c1ccccc1",  # small: benzamidine
                "CC1=C2C(C(=O)C3(C(CC4C(C3C(C(C2(C)C)(CC1OC(=O)C(C(C5=CC=CC=C5)"
                "NC(=O)C6=CC=CC=C6)O)O)OC(=O)C7=CC=CC=C7)(CO4)OC(=O)C)O)C)OC(=O)C"):  # large
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        AllChem.EmbedMolecule(mol, randomSeed=42)
        mol = Chem.RemoveHs(mol)
        svg, _ = A.diagram_svg(mol, prot, "size check")
        ET.fromstring(svg)
        m = re.search(r'transform="translate\([0-9.]+ [0-9.]+\) scale\(([0-9.]+)\)', svg)
        assert m, "ligand must be placed with a single uniform scale factor"
        assert "scale(" in svg and "," not in m.group(0).split("scale(")[1]


def _ligand_box(svg):
    import re
    m = re.search(r'data-ligand-box="([0-9.]+) ([0-9.]+) ([0-9.]+) ([0-9.]+)"', svg)
    assert m, "diagram must publish its ligand drawing box"
    return tuple(float(v) for v in m.groups())


def _assert_no_circle_over_ligand(svg):
    box = _ligand_box(svg)
    centres = _centres(svg)
    assert centres, "expected residue circles"
    for label, (x, y, r) in centres.items():
        gap = A._circle_box_gap(x, y, r, box)
        assert gap >= A.LIGAND_CIRCLE_CLEARANCE - 0.11, (label, gap, box)
    return centres, box


def test_no_residue_circle_overlaps_ligand_3ptb_ben():
    # Strict rule: not one circle may come over the compound, at any font scale.
    for opts in (None, {"font": 1.6}, {"preset": "navy_gold"}, {"rescolor": "inter"}):
        svg, _ = _ben_diagram(opts)
        ET.fromstring(svg)
        _assert_no_circle_over_ligand(svg)


def test_no_residue_circle_overlaps_large_ligand():
    from rdkit import Chem
    from rdkit.Chem import AllChem
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    lines = open(os.path.join(here, "examples", "3PTB.pdb")).read().splitlines()
    prot = [l for l in lines if l.startswith("ATOM")]
    smi = ("CC1=C2C(C(=O)C3(C(CC4C(C3C(C(C2(C)C)(CC1OC(=O)C(C(C5=CC=CC=C5)"
           "NC(=O)C6=CC=CC=C6)O)O)OC(=O)C7=CC=CC=C7)(CO4)OC(=O)C)O)C)OC(=O)C")
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(mol, randomSeed=42)
    mol = Chem.RemoveHs(mol)
    svg, _ = A.diagram_svg(mol, prot, "large ligand clearance check")
    ET.fromstring(svg)
    _assert_no_circle_over_ligand(svg)


def test_circle_text_size_colour_bold_and_name_formats():
    import re
    # Upper-case format, bigger bold custom-coloured text; canonical data-residue is unchanged.
    svg, _ = _ben_diagram({"labelfont": 1.3, "labelbold": "on", "labelformat": "upper",
                           "labelcolormode": "custom", "labelcolorvalue": "#10233f"})
    ET.fromstring(svg)
    assert 'data-residue="Asp189:A"' in svg
    m = re.search(r'data-circle-label="ASP189:A"[^>]*font-size="([0-9.]+)" font-weight="800"[^>]*fill="#10233f"', svg)
    assert m and float(m.group(1)) > 15.0
    _assert_no_circle_over_ligand(svg)
    # One-letter format, normal weight, auto contrast colour.
    svg, _ = _ben_diagram({"labelbold": "off", "labelformat": "one"})
    assert 'data-circle-label="D189:A"' in svg and 'data-label-format="one"' in svg
    assert 'font-weight="400"' in svg
    _assert_no_circle_over_ligand(svg)
    # Even the largest text scale is shrunk to fit its circle and never moves a circle
    # onto the ligand.
    svg, _ = _ben_diagram({"labelfont": 1.8, "labelformat": "upper"})
    _assert_no_circle_over_ligand(svg)


def test_circle_text_settings_validated_and_gui_controls():
    import vina_gui as G
    out = G.clean_diagram({"labelfont": 9, "labelbold": "off", "labelformat": "one",
                           "labelcolormode": "custom", "labelcolorvalue": "#ABC"})
    assert out["labelfont"] == 1.8 and out["labelbold"] == "off"
    assert out["labelformat"] == "one" and out["labelcolormode"] == "custom"
    assert out["labelcolorvalue"] == "#aabbcc"
    bad = G.clean_diagram({"labelfont": "big", "labelformat": "long", "labelcolorvalue": "red"})
    assert bad["labelfont"] == 1.0 and bad["labelformat"] == "title"
    assert bad["labelcolorvalue"] == G.DIAGRAM_DEFAULTS["labelcolorvalue"]
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    html = open(os.path.join(here, "gui", "index.html"), encoding="utf-8").read()
    assert 'radar:1' in html  # nested radar settings never render as [object Object]
    assert "['string','number','boolean'].includes(typeof j.defaults[k])" in html
    for token in ('data-d2="labelfont"', 'data-d2="labelformat"', 'value="upper"',
                  'value="one"', 'data-d2="labelbold"', 'data-d2="labelcolormode"',
                  'data-d2="labelcolorvalue"'):
        assert token in html


def test_journal_panel_style_one_compound():
    # Default: one clean compound panel like a journal figure.
    svg, inter = _ben_diagram({"rescolor": "inter", "distlabels": "off", "labelformat": "upper"})
    ET.fromstring(svg)
    assert 'data-style="journal"' in svg and 'r="28.0"' in svg  # small circles
    assert 'data-circle-line="1"' in svg and 'data-circle-line="2"' in svg
    assert ">ASP<" in svg and ">A:189<" in svg  # name, then chain:number
    assert 'data-aromatic-ring' not in svg  # Kekule double bonds only, no dashed inner polygon
    assert 'data-interaction-line="hbond"' in svg
    assert ">Interactions<" in svg and "Hydrogen bond" in svg  # legend below
    for colour in ("#35d435", "#a9df9b", "#b7e6a8"):
        assert colour in svg.lower()
    _assert_no_circle_over_ligand(svg)


def test_2d_panel_same_size_as_3d_panel():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    html = open(os.path.join(here, "gui", "index.html"), encoding="utf-8").read()
    assert 'class="grid2 results-grid"' in html
    assert "grid-template-columns:minmax(0,1fr) minmax(0,1fr)" in html
    assert ".results-grid .viewer,.results-grid .svgbox{width:100%;height:560px" in html
    assert "@media(max-width:1100px){.results-grid{grid-template-columns:minmax(0,1fr)}" in html
    assert 'value="journal">Journal panel (one compound)' in html


_WEIRD_RINGS = [
    ("adamantane", "C1C2CC3CC1CC(C2)C3", 0),
    ("memantine", "CC12CC3CC(C)(C1)CC(N)(C3)C2", 0),
    ("cubane", "C12C3C4C1C5C4C3C25", 0),
    ("bridged norbornane", "O=C(O)C1CC2CCC1C2", 0),
    ("spiro", "O=C(O)C1CCC2(C1)CCCCC2", 0),
    ("macrocycle", "O=C1CCCCCCCCCCCCCCO1", 0),
    ("fused cholesterol", "CC(C)CCCC(C)C1CCC2C3CC=C4CC(O)CCC4(C)C3CCC12C", 0),
    ("fused aromatic", "CN(C)C1C(O)=C(C(N)=O)C(O)C2(O)C1C(O)C1C(O)=C(O)c3c(O)cccc3C1C2=O", 1),
    ("large paclitaxel",
     "CC1=C2C(C(=O)C3(C(CC4C(C3C(C(C2(C)C)(CC1OC(=O)C(C(C5=CC=CC=C5)"
     "NC(=O)C6=CC=CC=C6)O)O)OC(=O)C7=CC=CC=C7)(CO4)OC(=O)C)O)C)OC(=O)C", 3),
]


def _embedded(smi):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    mol = Chem.AddHs(Chem.MolFromSmiles(smi))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    return Chem.RemoveHs(mol)


def test_weird_ring_depictions_are_not_distorted():
    # Cage systems used to draw with bonds stretched 2-3x (cubane as a ladder of
    # squares, adamantane flattened). The chosen depiction must keep bond lengths
    # near-equal for every weird ring system.
    import math
    for name, smi, _arom in _WEIRD_RINGS:
        m2 = A._depiction_2d(_embedded(smi))
        conf = m2.GetConformer()
        xy = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y)
              for i in range(m2.GetNumAtoms())]
        bl = [math.hypot(xy[b.GetBeginAtomIdx()][0] - xy[b.GetEndAtomIdx()][0],
                         xy[b.GetBeginAtomIdx()][1] - xy[b.GetEndAtomIdx()][1])
              for b in m2.GetBonds()]
        assert max(bl) / min(bl) < 1.7, (name, min(bl), max(bl))


def test_weird_ring_diagrams_keep_circles_off_ligand_and_aromatic_honest():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    lines = open(os.path.join(here, "examples", "3PTB.pdb")).read().splitlines()
    prot = [l for l in lines if l.startswith("ATOM")]
    ben = [l for l in lines if l.startswith("HETATM") and l[17:20] == "BEN"]
    centre = [sum(float(l[a:b]) for l in ben) / len(ben)
              for a, b in ((30, 38), (38, 46), (46, 54))]
    from rdkit import Chem
    for name, smi, arom in _WEIRD_RINGS:
        mol = _embedded(smi)
        pos = mol.GetConformer().GetPositions()
        shift = [centre[k] - float(pos[:, k].mean()) for k in range(3)]
        conf = mol.GetConformer()
        for i in range(mol.GetNumAtoms()):
            p = conf.GetAtomPosition(i)
            conf.SetAtomPosition(i, Chem.rdGeometry.Point3D(
                p.x + shift[0], p.y + shift[1], p.z + shift[2]))
        svg, _inter = A.diagram_svg(mol, prot, name,
                                    {"rescolor": "inter", "distlabels": "off",
                                     "labelformat": "upper"})
        ET.fromstring(svg)
        _assert_no_circle_over_ligand(svg)
        # Aromatic rings are Kekule double bonds only: never a dashed inner polygon.
        assert 'data-aromatic-ring' not in svg, name


def test_circle_line_distance_customisation_and_gui_regressions():
    import re
    svg, _ = _ben_diagram({"distlabels": "on", "circlesize": 2.2, "linewidth": 5.5,
                           "distfont": 1.8, "distweight": 900,
                           "distcolormode": "custom", "distcolorvalue": "#123456"})
    ET.fromstring(svg)
    assert 'r="61.6"' in svg
    assert 'stroke-width="5.50"' in svg
    assert re.search(r'data-distance-label="1"[^>]*font-size="23\.4" font-weight="900" fill="#123456"', svg)
    _assert_no_circle_over_ligand(svg)
    import vina_gui as G
    out = G.clean_diagram({"circlesize": 99, "linewidth": 99, "distfont": 99,
                           "distweight": 99, "distcolormode": "custom",
                           "distcolorvalue": "#ABC"})
    assert (out["circlesize"], out["linewidth"], out["distfont"], out["distweight"]) == (2.2, 6.0, 2.0, 300)
    assert out["distcolorvalue"] == "#aabbcc"
    radar = G.clean_radar({"fill": "#ABC", "size": 999, "showvalues": "on", "fontweight": 999})
    assert radar["fill"] == "#aabbcc" and radar["size"] == 420 and radar["fontweight"] == 900
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    html = open(os.path.join(here, "gui", "index.html"), encoding="utf-8").read()
    # 3D: no clipping when surface/cut is off, and cut controls never force surface on.
    assert "setSlab(-1000,1000)" in html and "setSlab(0,1000)" not in html
    assert "$('surf').checked=true" not in html and "$('cut').checked=true" not in html
    # Pose pill hover cannot clip its top border inside the scrolling pill bar.
    assert "#poselist .pill:hover{transform:none" in html
    # Report/Table follow the selected pose and say so in their titles.
    assert "showTable(false)" in html and "showReport(false)" in html
    assert "Interactions table - " in html and "Report - " in html
    assert 'radar:1' in html  # nested radar settings never render as [object Object]
    assert "['string','number','boolean'].includes(typeof j.defaults[k])" in html
    for token in ('data-d2="circlesize"', 'data-d2="linewidth"', 'data-d2="distfont"',
                  'data-d2="distweight"', 'data-radar="fill"', 'Save radar SVG',
                  'Save radar PNG', 'Radar + data SVG', 'Radar + data PNG',
                  'function radarDataSVG', 'radar inside '):
        assert token in html


def test_kekule_aromatic_rings_diverse_and_pdb_like():
    from rdkit import Chem
    cases = {
        "benzene": ("c1ccccc1", 3), "pyridine": ("c1ccncc1", 3),
        "furan": ("c1ccoc1", 2), "imidazole": ("c1c[nH]cn1", 2),
        "naphthalene": ("c1ccc2ccccc2c1", 5), "indole": ("c1ccc2[nH]ccc2c1", 4),
        "benzothiazole": ("c1ccc2scnc2c1", 4),
    }
    for name, (smi, doubles) in cases.items():
        mol = _embedded(smi)
        dep = A._kekulized_depiction(A._depiction_2d(mol), mol.GetConformer().GetPositions())
        assert sum(b.GetBondTypeAsDouble() == 2 for b in dep.GetBonds()) == doubles, name
        assert not any(a.GetIsAromatic() for a in dep.GetAtoms()), name
        # PDB-like: every bond single, no aromatic flags, flat 3D ring.
        q = Chem.RWMol(Chem.Mol(mol))
        for b in q.GetBonds(): b.SetBondType(Chem.BondType.SINGLE)
        for a in q.GetAtoms(): a.SetIsAromatic(False)
        q = q.GetMol(); Chem.SanitizeMol(q)
        dep = A._kekulized_depiction(A._depiction_2d(q), q.GetConformer().GetPositions())
        assert sum(b.GetBondTypeAsDouble() == 2 for b in dep.GetBonds()) == doubles, name


def test_whole_ligand_colour_and_fixed_2d_orientation_note():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    html = open(os.path.join(here, "gui", "index.html"), encoding="utf-8").read()
    assert "Ligand colour (whole ligand)" in html
    assert 'data-d="lcolormode"' in html
    assert "Chosen colour for whole ligand" in html
    assert "Carbon chosen; heteroatoms by element" in html
    assert "lcolormode:'all'" in html
    assert "if(DISP.lcolormode!=='element')return chosen" in html
    assert "By element (CPK: carbon grey)" in html
    assert "C:'#909090'" in html and "O:'#ff0d0d'" in html and "N:'#3050f8'" in html
    assert "if(DISP.lcolormode==='cpk')return ELCOL[el]" in html
    assert 'data-dchk="showhydrogens"' in html and "Ligand + protein H" in html
    assert "showhydrogens:'on'" in html
    assert "const visible=a=>DISP.showhydrogens!=='off'||(a.elem||'C')!=='H'" in html
    assert "2D ligand orientation is fixed for every pose" in html
    assert "residues, interactions and distances follow the selected pose" in html
    import vina_gui as G
    assert G.DISPLAY_DEFAULTS["lcolormode"] == "all"
    assert G.clean_display({"lcarbon": "magenta"})["lcolormode"] == "all"
    assert G.clean_display({"lcarbon": "cyan", "lcolormode": "element"})["lcolormode"] == "element"
    assert G.clean_display({"lcolormode": "cpk"})["lcolormode"] == "cpk"
    assert G.DISPLAY_DEFAULTS["showhydrogens"] == "on"
    assert G.clean_display({"showhydrogens": "off"})["showhydrogens"] == "off"
    assert G.clean_display({})["showhydrogens"] == "on"


def test_header_and_favicon_use_app_icon():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    html = open(os.path.join(here, "gui", "index.html"), encoding="utf-8").read()
    assert '<link rel="icon" type="image/png" sizes="512x512" href="/icon.png">' in html
    assert '<div class="logo"><img src="/icon.png" alt="Abdulwahhab Vina Workflow icon"></div>' in html
    assert '.logo img{width:100%;height:100%;display:block;object-fit:contain' in html
    assert os.path.isfile(os.path.join(here, "assets", "icon.png"))


# --- stereo the input never declared must not be drawn (invented H on cage atoms) -----------
def _cage_pose(smi):
    """A molecule read back from a 3D mol block, the way a docked pose reaches the diagram."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    ps = AllChem.ETKDGv3(); ps.randomSeed = 0xf00d
    AllChem.EmbedMolecule(m, ps)
    return Chem.MolFromMolBlock(Chem.MolToMolBlock(m))


def _prot():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    return [l for l in open(os.path.join(here, "examples", "3PTB.pdb")).read().splitlines()
            if l.startswith("ATOM")]


def test_cage_hydrogens_are_not_invented_when_the_input_declares_no_stereo():
    from rdkit import Chem
    mol = _cage_pose("NCC12CC3CC(CC(C3)C1)C2")      # 1-adamantyl amine: the cage has no stereocentre
    assert [a.GetIdx() for a in mol.GetAtoms()
            if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED], \
        "RDKit is expected to read chiral tags off the 3D pose coordinates"
    # the docked SMILES carries no @, so nothing about this cage is declared stereo
    assert A._declared_stereo_atoms(mol, "NCC12CC3CC(CC(C3)C1)C2") == set()
    drawn = A._stereo_for_drawing(mol, "NCC12CC3CC(CC(C3)C1)C2")
    assert all(a.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED for a in drawn.GetAtoms())
    svg, _ = A.diagram_svg(mol, _prot(), "cage", None, declared_smiles="NCC12CC3CC(CC(C3)C1)C2")
    ET.fromstring(svg)
    assert svg.count("class='atom-") == 3           # the amine nitrogen only: no invented H labels
    # with no input record the old behaviour is kept rather than guessed away
    svg_old, _ = A.diagram_svg(mol, _prot(), "cage", None)
    assert svg_old.count("class='atom-") == 6       # the three added H are still drawn


def test_declared_stereo_survives_the_rule():
    from rdkit import Chem
    mol = _cage_pose("C[C@H](N)C(=O)O")             # alanine, stereo declared in the input
    assert A._declared_stereo_atoms(mol, "C[C@H](N)C(=O)O") == {1}
    kept = A._stereo_for_drawing(mol, "C[C@H](N)C(=O)O")
    assert [a.GetIdx() for a in kept.GetAtoms()
            if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED] == [1]
    # the mirror image is a different declaration but still declared
    assert A._declared_stereo_atoms(mol, "C[C@@H](N)C(=O)O") == {1}
    # no record at all: leave the tags alone
    assert A._declared_stereo_atoms(mol, "") is None
