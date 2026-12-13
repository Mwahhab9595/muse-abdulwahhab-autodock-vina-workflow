"""Structure analysis helpers for Abdulwahhab Vina Workflow:
chain suggestions, pocket suggestions, box preview, and 2D interaction diagrams."""
import math, re
from html import escape
import numpy as np
from scipy.spatial import cKDTree

AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I",
       "LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
HYDROPHOBIC = {"ALA","VAL","LEU","ILE","MET","PHE","TRP","PRO","CYS","TYR"}
POS = {"LYS","ARG","HIS"}; NEG = {"ASP","GLU"}
AROM = {"PHE":["CG","CD1","CD2","CE1","CE2","CZ"], "TYR":["CG","CD1","CD2","CE1","CE2","CZ"],
        "TRP":["CG","CD1","CD2","NE1","CE2","CE3","CZ2","CZ3","CH2"], "HIS":["CG","ND1","CD2","CE1","NE2"]}
NOT_LIGAND = {"HOH","WAT","DOD","SO4","PO4","GOL","EDO","PEG","PGE","MPD","DMS","ACT","ACE","NAG","BMA","MAN","FMT","TRS",
              "EPE","MES","CL","NA","K","MG","ZN","CA","MN","FE","CU","NI","CO","CD","IOD","BR","NO3","SCN","IMD","BME",
              "CIT","TAR","MLI","PG4","1PE"}

def _xyz(l): return [float(l[30:38]), float(l[38:46]), float(l[46:54])]

def chain_sequences(text):
    seq = {}; seen = set()
    for l in text.splitlines():
        if l.startswith("ENDMDL"): break
        if l.startswith("ATOM") and l[16] in " A" and l[12:16].strip() == "CA":
            key = (l[21], l[22:27])
            if key in seen: continue
            seen.add(key); seq.setdefault(l[21], []).append(AA3.get(l[17:20], "X"))
    return {c: "".join(v) for c, v in seq.items()}

def suggest_chains(info, text):
    """Rule-based chain suggestion. info = inspect result (chains, ligands). Returns dict(chains, reason, groups)."""
    seqs = chain_sequences(text); ids = [c["id"] for c in info["chains"]]
    groups = {}
    for c in ids: groups.setdefault(seqs.get(c, c), []).append(c)
    groups = list(groups.values())
    if len(ids) == 1:
        return {"chains": ids, "reason": f"Only one protein chain ({ids[0]}) in this structure.", "groups": groups}
    ligs = info.get("ligands") or []
    if ligs:
        lg = ligs[0]; tot = sum(lg["contacts"].values()) or 1
        share = {c: n / tot for c, n in lg["contacts"].items()}
        main = [c for c, s in share.items() if s >= 0.30]
        if len(main) >= 2:
            return {"chains": sorted(main), "groups": groups, "reason":
                    f"Ligand {lg['res']} contacts chains {', '.join(sorted(main))} with at least 30% of its contact residues each, so its site is shared between them. Both are suggested. Check this in the 3D view."}
        if main:
            c = main[0]
            same = [g for g in groups if c in g and len(g) > 1]
            extra = f" Chains {', '.join(same[0])} have identical sequences (copies); the one with the ligand was chosen." if same else ""
            return {"chains": [c], "groups": groups, "reason":
                    f"Ligand {lg['res']} sits mostly in chain {c} ({round(share[c]*100)}% of its contact residues within 4 A).{extra}"}
    for g in groups:
        if len(g) > 1 and len(groups) == 1:
            return {"chains": [g[0]], "groups": groups, "reason":
                    f"Chains {', '.join(g)} have identical sequences, so they are copies. The first ({g[0]}) is suggested. If the active site is built from two chains (dimer), select both."}
    big = max(info["chains"], key=lambda c: c["residues"])
    return {"chains": [big["id"]], "groups": groups, "reason":
            f"No ligand found and the chains differ in sequence. The largest chain ({big['id']}, {big['residues']} residues) is suggested. Please check which chain holds your site of interest."}

def pocket_suggestions(prot_lines, find_pockets, lining_residues, top=3):
    pk = find_pockets(np.array([_xyz(l) for l in prot_lines]), top=top)
    out = []
    for i, p in enumerate(pk):
        pts = p["points"]; ext = pts.max(0) - pts.min(0)
        res = lining_residues(prot_lines, pts, 4.5)
        out.append({"rank": i + 1, "points": int(p["n_points"]), "volume_A3": int(round(p["n_points"] * 1.5 ** 3)),
                    "center": [round(float(x), 2) for x in p["center"]],
                    "extent": [round(float(x), 1) for x in ext],
                    "residues": res[:40], "n_residues": len(res)})
    return out

# ------------------------------------------------------------------ interactions
def _ring_info(coords):
    c = coords.mean(0); u, s, vt = np.linalg.svd(coords - c); return c, vt[2]

def detect_interactions(mol, prot_lines):
    """mol: RDKit heavy-atom mol with a conformer; prot_lines: PDB ATOM lines. Returns list of dicts."""
    pos = mol.GetConformer().GetPositions()
    P = np.array([_xyz(l) for l in prot_lines]); tree = cKDTree(P)
    res_of = [(l[21], l[22:27].strip(), l[17:20]) for l in prot_lines]
    names = [l[12:16].strip() for l in prot_lines]; el = [(l[76:78].strip() or l[12:16].strip()[0]).upper() for l in prot_lines]
    out = []; seen = set()
    def add(kind, ai, rk, d, pp=None, lp=None):
        k = (kind, ai, rk)
        if k in seen: return
        seen.add(k); out.append({"type": kind, "lig_atom": int(ai), "res": f"{rk[2]}{rk[1]}", "chain": rk[0],
                                  "resname": rk[2], "dist": round(float(d), 2),
                                  "lpos": [round(float(x), 3) for x in (pos[ai] if lp is None else lp)],
                                  "ppos": [round(float(x), 3) for x in pp]})
    charged_lig = {}
    for a in mol.GetAtoms():
        i = a.GetIdx(); s = a.GetSymbol()
        if s in ("N", "O"):
            for j in tree.query_ball_point(pos[i], 3.5):
                if el[j] in ("N", "O"):
                    d = np.linalg.norm(P[j] - pos[i])
                    if d >= 2.4: add("hbond", i, res_of[j], d, P[j])
        if s == "C":
            for j in tree.query_ball_point(pos[i], 4.0):
                if el[j] == "C" and res_of[j][2] in HYDROPHOBIC and names[j] not in ("C", "CA", "O", "N"):
                    d = np.linalg.norm(P[j] - pos[i]); add("hydrophobic", i, res_of[j], d, P[j])
        # ionic: ligand N+ or acidic O with opposite protein charge
        pos_lig = (s == "N" and (a.GetFormalCharge() > 0 or any(n.GetSymbol() == "C" and any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(n).GetSymbol() == "N" for b in n.GetBonds()) for n in a.GetNeighbors()) and not a.GetIsAromatic()))
        neg_lig = (s == "O" and a.GetFormalCharge() < 0) or (s == "O" and any(n.GetSymbol() in ("C", "S", "P") and sum(1 for m in n.GetNeighbors() if m.GetSymbol() == "O") >= 2 for n in a.GetNeighbors()) and a.GetTotalNumHs() == 0 and a.GetDegree() == 1)
        for j in tree.query_ball_point(pos[i], 4.0):
            rn = res_of[j][2]; d = np.linalg.norm(P[j] - pos[i])
            if pos_lig and rn in NEG and el[j] == "O" and names[j] not in ("O", "OXT"): add("ionic", i, res_of[j], d, P[j])
            if neg_lig and rn in POS and el[j] == "N" and names[j] not in ("N",): add("ionic", i, res_of[j], d, P[j])
    # pi stacking
    ri = mol.GetRingInfo()
    prot_rings = {}
    for idx, l in enumerate(prot_lines):
        rn = l[17:20]
        if rn in AROM and names[idx] in AROM[rn]: prot_rings.setdefault((l[21], l[22:27].strip(), rn), []).append(P[idx])
    for ring in ri.AtomRings():
        if not all(mol.GetAtomWithIdx(k).GetIsAromatic() for k in ring): continue
        c1, n1 = _ring_info(pos[list(ring)])
        for rk, pts in prot_rings.items():
            if len(pts) < 5: continue
            c2, n2 = _ring_info(np.array(pts)); d = np.linalg.norm(c1 - c2)
            if d > 5.5: continue
            ang = math.degrees(math.acos(min(1, abs(float(np.dot(n1, n2))))))
            if ang < 30 or ang > 60: add("pi", ring[0], rk, d, c2, c1)
    return out

COLORS = {"hbond": "#0e7c86", "hydrophobic": "#b7791f", "pi": "#64748b", "ionic": "#b3402e"}
LABELS = {"hbond": "Hydrogen bond", "hydrophobic": "Hydrophobic", "pi": "Pi stacking", "ionic": "Ionic / salt bridge"}
def _rescolor(rn):
    if rn in HYDROPHOBIC: return "#f0b84a"
    if rn in POS: return "#4a90d9"
    if rn in NEG: return "#e85d4f"
    return "#2db3a4"

def pocket_residues(mol, prot_lines, cutoff=5.5):
    """Protein residues with at least one atom within `cutoff` A of the ligand (the pocket).
    Returns [{chain, res, resname, min_dist, pos}] sorted by distance; pos is the closest contact atom."""
    pos = mol.GetConformer().GetPositions()
    P = np.array([_xyz(l) for l in prot_lines]); tree = cKDTree(P)
    best = {}; bestp = {}
    for i in range(len(pos)):
        for j in tree.query_ball_point(pos[i], cutoff):
            l = prot_lines[j]
            k = (l[21], l[22:27].strip(), l[17:20])
            d = float(np.linalg.norm(P[j] - pos[i]))
            if k not in best or d < best[k]:
                best[k] = d; bestp[k] = P[j]
    return [{"chain": k[0], "res": k[1], "resname": k[2], "min_dist": round(best[k], 2),
             "pos": [round(float(x), 3) for x in bestp[k]]}
            for k in sorted(best, key=lambda k: best[k])]


def _lig_frame(pos, draw_xy):
    """Ligand centroid plus the two axes of the plane we look through for the 2D diagram.
    The axis is one of the ligand's own principal axes: the one whose projection looks most like the
    ligand as it is drawn (a flat ring seen along its long axis collapses into a fan). Residue angles
    are then measured in that same plane, so a residue on the left of the picture stays on the left."""
    P = np.asarray(pos, float); c = P.mean(0)
    _, sv, vt = np.linalg.svd(P - c)
    B = np.asarray(draw_xy, float); Bc = B - B.mean(0)
    best = None
    for cand in vt:
        u = cand / (np.linalg.norm(cand) or 1.0)
        e1, e2 = _perp(u)
        Ap = np.array([_proj_xy(P[i], c, e1, e2) for i in range(len(P))])
        Ac = Ap - Ap.mean(0)
        den = float(np.trace(Ac.T @ Ac))
        if den <= 1e-12 or float(np.linalg.norm(Bc)) <= 1e-12: continue
        U, s_, Vt = np.linalg.svd(Ac.T @ Bc)
        R = Vt.T @ U.T
        scl = float(np.trace(R @ Ac.T @ Bc)) / den
        res = float(np.linalg.norm(scl * (R @ Ac.T) - Bc.T)) / float(np.linalg.norm(Bc))
        if best is None or res < best[0] - 1e-9: best = (res, u)
    axis = best[1] if best else vt[0] / (np.linalg.norm(vt[0]) or 1.0)
    e1, e2 = _perp(axis)
    return c, e1, e2


def _perp(a):
    """Two unit vectors spanning the plane perpendicular to a."""
    ref = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(ref, a))) > 0.9: ref = np.array([0.0, 1.0, 0.0])
    e1 = np.cross(a, ref); e1 = e1 / (np.linalg.norm(e1) or 1.0)
    e2 = np.cross(a, e1)
    return e1, e2


def _proj_xy(p, c, e1, e2):
    """Drop a 3D point onto that plane; returns its (x, y) in the plane's own axes."""
    r = np.asarray(p, float) - c
    return np.array([float(np.dot(r, e1)), float(np.dot(r, e2))])


def _draw_rot(A, B):
    """2x2 rotation that best maps the projected 3D atoms A onto the 2D drawing B, so the ring keeps
    the same left/right sense as the ligand as it is drawn (a mirror fit is allowed)."""
    A = np.asarray(A, float); B = np.asarray(B, float)
    Ac = A - A.mean(0); Bc = B - B.mean(0)
    if np.linalg.norm(Ac) < 1e-9 or np.linalg.norm(Bc) < 1e-9: return np.eye(2)
    U, s, Vt = np.linalg.svd(Ac.T @ Bc)
    return Vt.T @ U.T



# ------------------------------------------------------------------ 2D diagram colours
DIAGRAM_PRESETS = {
    "journal": {"bg": "#ffffff", "circle_hydrophobic": "#a9df9b", "circle_polar": "#f4a9c8",
                "circle_positive": "#b678e8", "circle_negative": "#f28bbd", "circle_pocket": "#b7e6a8",
                "circle_border": "#7ab648", "hbond": "#35d435", "hydrophobic": "#a9df9b",
                "ionic": "#b678e8", "pi": "#f28bbd"},
    "calm": {"bg": "#fbfcfe", "circle_hydrophobic": "#f0b84a", "circle_polar": "#2db3a4",
             "circle_positive": "#4a90d9", "circle_negative": "#e85d4f", "circle_pocket": "#aebfd2",
             "circle_border": "#33507c", "hbond": "#0e7c86", "hydrophobic": "#b7791f",
             "ionic": "#b3402e", "pi": "#64748b"},
    "navy_gold": {"bg": "#0b1526", "circle_hydrophobic": "#d99a2b", "circle_polar": "#1f9e93",
                  "circle_positive": "#3d7fc4", "circle_negative": "#d84f42", "circle_pocket": "#33506e",
                  "circle_border": "#c9a45c", "hbond": "#35b6ac", "hydrophobic": "#d9a441",
                  "ionic": "#e0655a", "pi": "#8fb3d9"},
    "sage": {"bg": "#f7f8f2", "circle_hydrophobic": "#d9a83f", "circle_polar": "#3da58c",
             "circle_positive": "#5b8fc4", "circle_negative": "#d96a4f", "circle_pocket": "#9fb4a4",
             "circle_border": "#5c7161", "hbond": "#3f7d6b", "hydrophobic": "#a67c2e",
             "ionic": "#b3543f", "pi": "#718355"},
    "slate_plum": {"bg": "#f8f7fa", "circle_hydrophobic": "#e0aa4e", "circle_polar": "#35a3a5",
                   "circle_positive": "#5b84c9", "circle_negative": "#d95d6a", "circle_pocket": "#a7b0c2",
                   "circle_border": "#4b5875", "hbond": "#4f7fa8", "hydrophobic": "#a97a3f",
                   "ionic": "#b04a5a", "pi": "#7a6a9c"},
    "publication": {"bg": "#ffffff", "circle_hydrophobic": "#e69f00", "circle_polar": "#009e8c",
                    "circle_positive": "#0072b2", "circle_negative": "#d55e00", "circle_pocket": "#b9c4cf",
                    "circle_border": "#334155", "hbond": "#0072b2", "hydrophobic": "#e69f00",
                    "ionic": "#d55e00", "pi": "#666666"},
    "midnight_teal": {"bg": "#071a1f", "circle_hydrophobic": "#d99a2b", "circle_polar": "#1fae9d",
                      "circle_positive": "#3f8fd2", "circle_negative": "#e05a4a", "circle_pocket": "#2c5468",
                      "circle_border": "#5fb3ad", "hbond": "#45c4b0", "hydrophobic": "#d2a24c",
                      "ionic": "#e07a63", "pi": "#93b8cc"},
}
DIAGRAM_COLOR_KEYS = ("bg", "circle_hydrophobic", "circle_polar", "circle_positive",
                      "circle_negative", "circle_pocket", "circle_border",
                      "hbond", "hydrophobic", "ionic", "pi")

def _hex_color(v, fallback):
    if isinstance(v, str):
        v = v.strip().lower()
        if re.fullmatch(r"#[0-9a-f]{6}", v): return v
        if re.fullmatch(r"#[0-9a-f]{3}", v): return "#" + "".join(c * 2 for c in v[1:])
    return fallback

def _luminance(hex_color):
    h = _hex_color(hex_color, "#ffffff")[1:]
    rgb = [int(h[i:i + 2], 16) / 255.0 for i in (0, 2, 4)]
    rgb = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in rgb]
    return 0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2]

def _contrast_text(hex_color):
    return "#f4f7fb" if _luminance(hex_color) < 0.32 else "#12233f"

def diagram_palette(opts=None):
    """Resolve a named preset plus any custom colour overrides into one palette."""
    o = dict(opts or {})
    preset = str(o.get("preset") or ("classic" if o.get("style") == "classic" else "journal"))
    pal = dict(DIAGRAM_PRESETS.get(preset, DIAGRAM_PRESETS["calm"]))
    # Backwards compatibility: the old light/dark background switch still works when no
    # custom background was chosen. Dark keeps the familiar deep-navy canvas.
    if preset == "calm" and o.get("bg") == "dark" and not o.get("col_bg"):
        pal["bg"] = "#0b1526"
    for k in DIAGRAM_COLOR_KEYS:
        pal[k] = _hex_color(o.get("col_" + k), pal[k])
    return pal

def _circle_box_gap(cx, cy, r, box):
    """Signed gap between a circle and an axis-aligned box (negative = overlap)."""
    dx = max(box[0] - cx, 0.0, cx - box[2])
    dy = max(box[1] - cy, 0.0, cy - box[3])
    return math.hypot(dx, dy) - r


def _ligand_drawing_box(atoms_px, pad_x=36.0, pad_y=32.0):
    """Box around the drawn ligand, padded for bond strokes and heteroatom labels."""
    atoms = np.asarray(atoms_px, float)
    return (float(atoms[:, 0].min() - pad_x), float(atoms[:, 1].min() - pad_y),
            float(atoms[:, 0].max() + pad_x), float(atoms[:, 1].max() + pad_y))


# Hard rule for the 2D diagram: no residue circle may touch the ligand drawing.
# This clearance is in addition to the label padding already in the ligand box.
LIGAND_CIRCLE_CLEARANCE = 8.0


def _projected_layout(spots, atoms_px, bonds, bounds):
    """Place residue circles where the residues really project around the ligand.

    spots carry proj=(x, y) in Angstrom in the ligand plane. Their preferred position is
    that projection, scaled once to fit the canvas (never remapped onto a ring). Each
    circle is then placed at the nearest feasible position to its projection, subject to
    hard constraints, in priority order:

    1. the circle must not overlap the ligand drawing box at all (strict rule, with
       LIGAND_CIRCLE_CLEARANCE px to spare beyond the box's label padding);
    2. the circle must stay inside the usable canvas;
    3. circles must not overlap each other.

    Searching outward from the projected target keeps the irregular pocket shape,
    directions and relative distances visible while guaranteeing rule 1 by construction:
    a candidate that touches the ligand is never accepted. Interacting residues are
    placed first so background pocket residues yield to them.
    bounds is (left, top, right, bottom) for the usable area.
    Returns the ligand drawing box used for the hard constraint.
    """
    atoms = np.asarray(atoms_px, float)
    ligand_box = _ligand_drawing_box(atoms)
    if not spots:
        return ligand_box
    centre = atoms.mean(0)
    proj = np.array([sp["proj"] for sp in spots], float)
    rad = np.array([sp["lr"] for sp in spots], float)
    left, top, right, bottom = bounds
    # One honest scale for x and y. Cap it so a compact pocket is not blown up to the edges.
    scale = 58.0
    for vals, lo, hi, c in ((proj[:, 0], left, right, centre[0]), (proj[:, 1], top, bottom, centre[1])):
        pos = vals[vals > 0.05]; neg = vals[vals < -0.05]
        if len(pos): scale = min(scale, (hi - c) / float(pos.max()))
        if len(neg): scale = min(scale, (c - lo) / float(-neg.min()))
    scale = max(24.0, scale)
    target = centre + proj * scale
    target[:, 0] = np.clip(target[:, 0], left + rad, right - rad)
    target[:, 1] = np.clip(target[:, 1], top + rad, bottom - rad)

    placed = []  # (x, y, r) already committed, in placement order

    def feasible(cands, r):
        """Vectorised hard-constraint check for candidate centres."""
        x, y = cands[:, 0], cands[:, 1]
        ok = ((x >= left + r) & (x <= right - r) & (y >= top + r) & (y <= bottom - r))
        dx = np.maximum(np.maximum(ligand_box[0] - x, x - ligand_box[2]), 0.0)
        dy = np.maximum(np.maximum(ligand_box[1] - y, y - ligand_box[3]), 0.0)
        ok &= np.hypot(dx, dy) - r >= LIGAND_CIRCLE_CLEARANCE
        for px_, py_, pr in placed:
            ok &= np.hypot(x - px_, y - py_) >= r + pr + 4.0
        return ok

    def nearest_feasible(tgt, r):
        if feasible(tgt[None, :], r)[0]:
            return tgt.copy()
        # Preferred direction: from the ligand centre through the projected target, so a
        # circle pushed out of the ligand keeps its real direction around the pocket.
        direction = tgt - centre
        base_ang = math.atan2(direction[1], direction[0]) if np.linalg.norm(direction) > 1e-6 else 0.0
        # Search expanding rings around the target; within a ring prefer the candidate
        # closest to the target, mildly favouring the original direction.
        for ring in range(4, 920, 4):
            n = int(min(220, max(28, ring * 1.4)))
            angs = base_ang + np.linspace(0.0, 2.0 * math.pi, n, endpoint=False)
            # Interleave angles outward from the preferred direction.
            order = np.argsort(np.abs((angs - base_ang + math.pi) % (2.0 * math.pi) - math.pi))
            angs = angs[order]
            cands = tgt + ring * np.column_stack([np.cos(angs), np.sin(angs)])
            ok = feasible(cands, r)
            if ok.any():
                cand = cands[ok]
                dev = np.abs((np.arctan2(cand[:, 1] - centre[1], cand[:, 0] - centre[0])
                              - base_ang + math.pi) % (2.0 * math.pi) - math.pi)
                score = np.hypot(cand[:, 0] - tgt[0], cand[:, 1] - tgt[1]) + 30.0 * dev
                return cand[int(np.argmin(score))]
        # Last resort (extremely crowded canvas): scan a grid and take the nearest point
        # that still satisfies the ligand rule, even if circles must then touch each other.
        xs = np.arange(left + r, right - r + 1, 4.0)
        ys = np.arange(top + r, bottom - r + 1, 4.0)
        gx, gy = np.meshgrid(xs, ys)
        cands = np.column_stack([gx.ravel(), gy.ravel()])
        dx = np.maximum(np.maximum(ligand_box[0] - cands[:, 0], cands[:, 0] - ligand_box[2]), 0.0)
        dy = np.maximum(np.maximum(ligand_box[1] - cands[:, 1], cands[:, 1] - ligand_box[3]), 0.0)
        ok = np.hypot(dx, dy) - r >= LIGAND_CIRCLE_CLEARANCE
        cand = cands[ok]
        if len(cand) == 0:  # cannot happen on the real canvas; fail loudly, never overlap
            raise RuntimeError("no space for a residue circle outside the ligand drawing")
        return cand[int(np.argmin(np.hypot(cand[:, 0] - tgt[0], cand[:, 1] - tgt[1])))]

    order = sorted(range(len(spots)), key=lambda i: 0 if spots[i]["kind"] == "inter" else 1)
    pos = np.zeros_like(target)
    for i in order:
        pos[i] = nearest_feasible(target[i], float(rad[i]))
        placed.append((float(pos[i, 0]), float(pos[i, 1]), float(rad[i])))
    # Verify the hard rule before anything is drawn; a violation is a bug, not a layout.
    for i in range(len(spots)):
        gap = _circle_box_gap(pos[i, 0], pos[i, 1], float(rad[i]), ligand_box)
        if gap < LIGAND_CIRCLE_CLEARANCE - 1e-6:
            raise RuntimeError(f"residue circle overlaps the ligand drawing (gap {gap:.1f}px)")
    for sp, xy, txy in zip(spots, pos, target):
        sp["x"], sp["y"] = float(xy[0]), float(xy[1])
        sp["tx"], sp["ty"] = float(txy[0]), float(txy[1])
        sp["a"] = math.atan2(sp["y"] - centre[1], sp["x"] - centre[0])
        sp["r"] = float(math.hypot(sp["x"] - centre[0], sp["y"] - centre[1]))
    return ligand_box

_AA_ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
           "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
           "LEU": "L", "LYS": "K", "MET": "M", "MSE": "M", "PHE": "F",
           "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y",
           "VAL": "V", "SEC": "U", "PYL": "O"}

def _res_label(resname, resnum, chain, fmt="title"):
    """Residue label in the chosen style: Asp189 (title), ASP189 (upper) or D189 (one)."""
    rn = str(resname).strip().upper()
    if fmt == "upper":
        lab = rn + str(resnum)
    elif fmt == "one":
        lab = _AA_ONE.get(rn, rn.capitalize()) + str(resnum)
    else:
        lab = rn.capitalize() + str(resnum)
    return lab + (":" + chain if chain.strip() else "")


def _uniform_ligand_scale(bbox_w, bbox_h, median_bond_px, target_bond_px=54.0,
                          max_w=380.0, max_h=280.0):
    """One scale for both axes: correct proportions for any molecule size.

    Small/medium ligands are drawn at a consistent median bond length; a large
    ligand is shrunk proportionally only as much as needed to fit the box.
    The same factor is applied to x and y, so aspect ratio, bond-length ratios
    and angles from the RDKit 2D depiction are never distorted."""
    bw = max(float(bbox_w), 1.0); bh = max(float(bbox_h), 1.0)
    bond = max(float(median_bond_px), 1.0)
    return min(float(target_bond_px) / bond, float(max_w) / bw, float(max_h) / bh)


# Cage ring systems (adamantane, cubane) are drawn badly by both stock depiction
# engines: bonds stretched to 2-3x their neighbours and the cage flattened into a
# ladder of squares. These templates give RDKit's depictor a sane cage layout to
# start from, so substituted cages (amantadine, memantine, cubane derivatives)
# keep the cage shape with near-equal bond lengths.
_CAGE_TEMPLATES = (
    "C1C2CC3CC1CC(C2)C3 |(0.285,-2.161,0;-1.058,-1.496,0;-1.696,-0.152,0;"
    "-0.543,0.989,0;0.792,0.332,0;1.441,-1.018,0;1.661,0.326,0;0.311,0.991,0;"
    "-0.856,-0.156,0;-0.337,2.345,0)|",
    "C12C3C4C1C5C4C3C25 |(0.179,1.174,0;-0.567,-0.127,0;0.731,-0.874,0;"
    "1.479,0.425,0;0.576,0.126,0;-0.181,-1.168,0;-1.487,-0.426,0;-0.731,0.870,0)|",
)
_cage_templates_loaded = False


def _load_cage_templates(rdDepictor):
    global _cage_templates_loaded
    if _cage_templates_loaded:
        return
    import os, tempfile
    fd, path = tempfile.mkstemp(suffix=".cxsmiles", prefix="avw_ring_templates_")
    try:
        with os.fdopen(fd, "w") as fh:
            fh.write("\n".join(_CAGE_TEMPLATES) + "\n")
        rdDepictor.AddRingSystemTemplates(path)
        _cage_templates_loaded = True
    finally:
        try: os.unlink(path)
        except OSError: pass


def _depiction_quality(m2):
    """Penalty score for a 2D depiction (lower is better): stretched bonds, bond
    crossings and atoms drawn on top of each other are what make a ligand drawing
    unreadable, especially for cage, bridged and macrocyclic systems."""
    if m2.GetNumConformers() == 0 or m2.GetNumAtoms() == 0:
        return 1e9
    conf = m2.GetConformer()
    xy = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y]
                   for i in range(m2.GetNumAtoms())], float)
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m2.GetBonds()]
    if not bonds:
        return 0.0
    bl = np.array([math.hypot(*(xy[a] - xy[b])) for a, b in bonds])
    if bl.min() <= 1e-9:
        return 1e9
    ratio = float(bl.max() / bl.min())
    bonded = {(min(a, b), max(a, b)) for a, b in bonds}
    mind = min((math.hypot(*(xy[i] - xy[j]))
                for i in range(len(xy)) for j in range(i + 1, len(xy))
                if (i, j) not in bonded), default=float(np.median(bl)))
    min_ratio = mind / float(np.median(bl))

    def _cross(p1, p2, p3, p4):
        def orient(a, b, c):
            v = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
            return 0 if abs(v) < 1e-9 else (1 if v > 0 else -1)
        return (orient(p1, p2, p3) != orient(p1, p2, p4)
                and orient(p3, p4, p1) != orient(p3, p4, p2))

    crossings = sum(1 for i, (a, b) in enumerate(bonds) for c, d in bonds[i + 1:]
                    if len({a, b, c, d}) == 4 and _cross(xy[a], xy[b], xy[c], xy[d]))
    return (1.5 * crossings + 2.0 * max(0.0, ratio - 1.25)
            + 3.0 * max(0.0, 0.65 - min_ratio))


def _depiction_2d(mol):
    """Best 2D depiction of the ligand from the available engines.

    CoordGen handles most complex ring systems (cages, macrocycles, large
    ligands) far better than RDKit's depictor, but occasionally crosses bonds
    where RDKit does not; RDKit with cage ring templates wins for substituted
    adamantane/cubane. Both are generated and the cleaner drawing (see
    _depiction_quality) is used, so no single engine's failure mode reaches
    the diagram."""
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdDepictor
    candidates = []
    # RDKit first: on a quality tie its familiar depiction wins (a round macrocycle,
    # the approved benzamidine panel); CoordGen only takes over when it is clearly
    # cleaner, as it is for cages and large ligands.
    for order, mode in enumerate(("rdkit", "coordgen")):
        m2 = Chem.Mol(mol)
        m2.RemoveAllConformers()
        prev = None
        try:
            prev = rdDepictor.GetPreferCoordGen()
            if mode == "coordgen":
                if not rdDepictor.IsCoordGenSupportAvailable():
                    continue
                rdDepictor.SetPreferCoordGen(True)
                rdDepictor.Compute2DCoords(m2, useRingTemplates=True)
            else:
                _load_cage_templates(rdDepictor)
                rdDepictor.SetPreferCoordGen(False)
                rdDepictor.Compute2DCoords(m2, useRingTemplates=True, forceRDKit=True)
        except Exception:
            try:
                m2.RemoveAllConformers()
                AllChem.Compute2DCoords(m2)
            except Exception:
                continue
        finally:
            if prev is not None:
                try: rdDepictor.SetPreferCoordGen(prev)
                except Exception: pass
        candidates.append((_depiction_quality(m2), order, m2))
    if not candidates:  # pragma: no cover - both engines failing is not expected
        m2 = Chem.Mol(mol)
        m2.RemoveAllConformers()
        AllChem.Compute2DCoords(m2)
        return m2
    candidates.sort(key=lambda t: (t[0], t[1]))
    return candidates[0][2]


def _kekulized_depiction(m2, pos3=None):
    """Return a depiction copy whose aromatic rings use alternating double bonds.

    RDKit kekulizes molecules that carry aromatic flags.  A PDB-derived pose can
    instead arrive with every bond single and no aromatic flags; for a flat
    5/6-membered C/N/O/S ring we search for the largest chemically valid set of
    non-adjacent ring double bonds and let RDKit sanitization judge valence.
    Non-aromatic systems with known bond orders are returned unchanged, so an
    enol ring is never dressed up as aromatic.  Coordinates are preserved."""
    from itertools import combinations
    from rdkit import Chem, RDLogger
    out = Chem.Mol(m2)
    if any(a.GetIsAromatic() for a in out.GetAtoms()) or any(
            b.GetBondType() == Chem.BondType.AROMATIC for b in out.GetBonds()):
        try:
            Chem.Kekulize(out, clearAromaticFlags=True)
            return out
        except Exception:
            return Chem.Mol(m2)
    if any(b.GetBondTypeAsDouble() > 1.0 for b in out.GetBonds()):
        return out
    if pos3 is None:
        return out
    rings = []
    for ring in out.GetRingInfo().AtomRings():
        if len(ring) not in (5, 6):
            continue
        if not all(out.GetAtomWithIdx(k).GetSymbol() in ("C", "N", "O", "S")
                   and out.GetAtomWithIdx(k).GetDegree() <= 3 for k in ring):
            continue
        pts = np.asarray(pos3, float)[list(ring)]
        if len(pts) != len(ring):
            continue
        sv = np.linalg.svd(pts - pts.mean(0), compute_uv=False)
        if float(sv[2]) < 0.35:
            rings.append(tuple(ring))
    if not rings:
        return out
    ring_bonds = []
    seen = set()
    for ring in rings:
        for a, b in zip(ring, ring[1:] + ring[:1]):
            key = tuple(sorted((a, b)))
            if key not in seen and out.GetBondBetweenAtoms(a, b) is not None:
                seen.add(key); ring_bonds.append(key)
    if not ring_bonds or len(ring_bonds) > 24:
        return out
    # Largest valid Kekule assignment first.  Adjacent double bonds in a ring
    # and valence violations are rejected; fused rings share bonds naturally.
    for count in range(len(ring_bonds), 0, -1):
        for chosen in combinations(ring_bonds, count):
            used = [a for bond in chosen for a in bond]
            if len(set(used)) != len(used):
                continue
            if any(sum(1 for a, b in chosen if a in ring and b in ring) < 2
                   for ring in rings):
                continue
            cand = Chem.RWMol(Chem.Mol(m2))
            for a, b in chosen:
                cand.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.DOUBLE)
            for atom in cand.GetAtoms():
                atom.SetIsAromatic(False)
            try:
                RDLogger.DisableLog("rdApp.*")
                Chem.SanitizeMol(cand, sanitizeOps=Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_SETAROMATICITY)
            except Exception:
                continue
            finally:
                RDLogger.EnableLog("rdApp.*")
            return cand.GetMol()
    return out


def _declared_stereo_atoms(mol, smiles):
    """Pose atom indices whose tetrahedral stereo the ligand input actually declared.

    Our rule, and it is a rule of this program rather than of RDKit: stereo counts as declared
    only when the SMILES that was actually docked carries it, i.e. that atom is marked @ or @@
    in the input. Everything else the pose shows is derived by RDKit from the 3D coordinates,
    and on a symmetric cage (a 1-adamantyl group, for example) those tags are meaningless: the
    bridgehead carbons are equivalent and there is no stereocentre there at all. RDKit's drawing
    then invents an explicit H with a wedge on each of them, which is what the diagram used to
    show. Tags that were never declared are dropped before drawing, so the invented H disappears,
    while a ligand whose input really does fix a stereocentre keeps its wedge.

    Returns the set of pose atom indices to keep, or None when there is no input record to judge
    by; in that case the caller leaves the tags alone instead of guessing them away."""
    from rdkit import Chem
    smi = (smiles or "").strip()
    if not smi:
        return None
    ref = Chem.MolFromSmiles(smi)
    if ref is None:
        return None
    declared = [a.GetIdx() for a in ref.GetAtoms()
                if a.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)]
    if not declared:
        return set()          # the input declared no stereo at all: drop every 3D-derived tag
    try:
        match = mol.GetSubstructMatch(ref)
    except Exception:
        match = ()
    if not match or len(match) != ref.GetNumAtoms():
        return None           # cannot line the input up with the pose: leave it alone
    return {match[i] for i in declared}


def _frame_fit(a, b, n):
    """Scale and translation that carry drawing b onto drawing a (same molecule, same canvas).
    RDKit fits each drawing to the canvas, so the two differ by a uniform scale and a shift."""
    ax = np.array([a[i].x for i in range(n)], float); ay = np.array([a[i].y for i in range(n)], float)
    bx = np.array([b[i].x for i in range(n)], float); by = np.array([b[i].y for i in range(n)], float)
    vb = float(np.var(bx) + np.var(by))
    if vb <= 0:
        return 1.0, (float(ax.mean() - bx.mean()), float(ay.mean() - by.mean()))
    s = float((np.cov(bx, ax, bias=True)[0, 1] + np.cov(by, ay, bias=True)[0, 1]) / vb)
    if not np.isfinite(s) or s <= 0:
        s = 1.0
    return s, (float(ax.mean() - s * bx.mean()), float(ay.mean() - s * by.mean()))


def _chiral_h_carbons(mol):
    """Carbon atoms that RDKit will draw an explicit H on, with a wedge, to show stereo.

    RDKit adds that H itself in PrepareMolForDrawing, and only where the atom carries a specified
    tetrahedral tag and sits in a ring system; an acyclic centre is drawn with a wedge on a
    heavy-atom bond instead. Measured on a copy rather than guessed, so the two cases can be told
    apart: this returns the atoms whose stereo ink is the H bond."""
    from rdkit import Chem
    from rdkit.Chem.Draw import rdMolDraw2D
    probe = Chem.Mol(mol)
    tagged = {a.GetIdx() for a in probe.GetAtoms()
              if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
    if not tagged:
        return set()
    try:
        drawn = rdMolDraw2D.PrepareMolForDrawing(Chem.Mol(probe))
    except Exception:
        return set()
    out = set()
    for a in drawn.GetAtoms():
        if a.GetAtomicNum() != 1:
            continue
        for n in a.GetNeighbors():
            if n.GetIdx() >= probe.GetNumAtoms() or n.GetAtomicNum() != 6 or n.GetIdx() not in tagged:
                continue
            # a stereocentre that carries exactly one H: the case the drawing marks with that H.
            # (a tagged CH2 cannot be a stereocentre, and the renderer draws no H for it)
            o = probe.GetAtomWithIdx(n.GetIdx())
            if o.GetDegree() == 3 and o.GetTotalNumHs() == 1:
                out.add(n.GetIdx())
    return out


def _hide_carbon_stereo_h(mol):
    """Hide the carbon-bound H that carries stereo, and the wedge that belongs to that H.

    The tag is cleared on exactly those carbon atoms, so RDKit draws neither the H nor its wedge.
    Nothing is relocated: a stereocentre whose stereo is already carried by a heavy-atom bond keeps
    its wedge, because that atom is not in _chiral_h_carbons. Heteroatoms are never touched, so the
    H drawn on N, O and S stays exactly as it was."""
    from rdkit import Chem
    out = Chem.Mol(mol)
    for i in _chiral_h_carbons(out):
        out.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return out


def _stereo_for_drawing(m2, declared_smiles):
    """Keep only the stereo the 2D drawing should show.

    Stereo counts as declared only when the SMILES that was actually docked carries it, i.e. that
    atom is marked @ or @@ in the input. Anything else the pose shows came from the 3D coordinates
    and is dropped before drawing (see _declared_stereo_atoms)."""
    from rdkit import Chem
    out = Chem.Mol(m2)
    keep = _declared_stereo_atoms(out, declared_smiles)
    if keep is None:
        return out
    for a in out.GetAtoms():
        if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED and a.GetIdx() not in keep:
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return out


# Diagnostics: final atom positions (SVG user units) of the last diagram_svg call, indexed by
# the pose molecule's atom order. Used by the depiction-integrity tests; never read by the app.
LAST_ATOM_PX = []


def diagram_svg(mol, prot_lines, title="", opts=None, declared_smiles=None):
    # hcarbon: "hide" drops the carbon-bound H that carries stereo together with its own wedge.
    # The default, "keep", is the existing depiction.
    """2D interaction diagram.

    Residues are placed by projecting their real pocket coordinates into the ligand plane.
    opts: style journal (default; one clean compound panel with small two-line residue
    circles) or classic; preset (see DIAGRAM_PRESETS) or custom colours; bg light|dark
    for compatibility; rest and distlabels on|off; font scale; rescolor type|inter|mono;
    circle-text labelfont, labelbold, labelformat and label colour options."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem.Draw import rdMolDraw2D
    o = dict(opts or {})
    PAL = diagram_palette(o)
    COL = {k: PAL[k] for k in COLORS}
    BG = PAL["bg"]
    DARK_BG = _luminance(BG) < 0.32
    TX = _contrast_text(BG)
    SUB = "#9fb0c9" if DARK_BG else "#5a6d85"
    try: FS = max(0.7, min(1.6, float(o.get("font") or 1.0)))
    except Exception: FS = 1.0
    SHOW_REST = o.get("rest", "on") != "off"
    SHOW_DIST = o.get("distlabels", "on") != "off"
    MONO = o.get("rescolor") == "mono"
    INTERCOL = o.get("rescolor") == "inter"      # colour the circles by interaction type
    try: LABEL_FS = max(0.6, min(1.8, float(o.get("labelfont") or 1.0)))
    except Exception: LABEL_FS = 1.0
    LABEL_BOLD = o.get("labelbold", "on") != "off"
    LABEL_FMT = o.get("labelformat") if o.get("labelformat") in ("title", "upper", "one") else "title"
    SHOW_CHAIN = o.get("labelchain", "on") != "off"
    LABEL_CUSTOM = _hex_color(o.get("labelcolorvalue"), "#12233f") if o.get("labelcolormode") == "custom" else None
    try: CIRCLE_FS = max(0.5, min(2.2, float(o.get("circlesize") or 1.0)))
    except Exception: CIRCLE_FS = 1.0
    try: LINE_W = max(0.5, min(6.0, float(o.get("linewidth") or 2.0)))
    except Exception: LINE_W = 2.0
    try: DIST_FS = max(0.6, min(2.0, float(o.get("distfont") or 1.0)))
    except Exception: DIST_FS = 1.0
    try: DIST_W = max(300, min(900, int(float(o.get("distweight") or 600))))
    except Exception: DIST_W = 600
    DIST_CUSTOM = _hex_color(o.get("distcolorvalue"), "#12233f") if o.get("distcolormode") == "custom" else None
    def label_fill(circle_fill):
        return LABEL_CUSTOM or _contrast_text(circle_fill)
    JOURNAL = o.get("style") != "classic"
    RAD = (28.0 if JOURNAL else 40.0) * FS * CIRCLE_FS       # journal: small residue circles like a paper panel
    RAD_REST = (25.0 if JOURNAL else 35.0) * FS * CIRCLE_FS
    def rescol(rn):
        if MONO: return PAL["circle_pocket"]
        if rn in HYDROPHOBIC: return PAL["circle_hydrophobic"]
        if rn in POS: return PAL["circle_positive"]
        if rn in NEG: return PAL["circle_negative"]
        return PAL["circle_polar"]
    inter = detect_interactions(mol, prot_lines)
    pocket = pocket_residues(mol, prot_lines, 5.5)
    m2 = _kekulized_depiction(_depiction_2d(mol), mol.GetConformer().GetPositions())
    # Only stereo the input declared survives; a tag RDKit read off the 3D pose coordinates is
    # dropped here, which is what stops the invented H on cage atoms (see _declared_stereo_atoms).
    m2 = _stereo_for_drawing(m2, declared_smiles)
    _hide_h = str((opts or {}).get("hcarbon", "")).strip().lower() in ("hide", "hidden", "off", "0")
    if _hide_h and not _chiral_h_carbons(m2):
        _hide_h = False              # nothing carries stereo through an H: leave the drawing alone
    m2_full = Chem.Mol(m2)          # the frame is always measured on this one, so hiding the H
    if _hide_h:                      # never rescales or shifts an atom that stays on the drawing
        m2 = _hide_carbon_stereo_h(m2)
    # wedges: "hide" draws the stereochemical wedge/hash bonds as ordinary lines. Bond orders,
    # ring shapes and the geometry of double bonds are untouched; only the wedge marks go.
    _hide_wedges = str((opts or {}).get("wedges", "")).strip().lower() in ("hide", "hidden", "off", "0")
    W, H = 1100, 860
    # the title at the top and the legend at the bottom are part of the picture, so no label may be
    # placed where they are: the usable area starts below the title and stops above the legend
    _present = [k for k in COLORS if any(i["type"] == k for i in inter)]
    _rows = len(_present) + (1 if (pocket and SHOW_REST) else 0)
    TOP = 34.0 if JOURNAL else 66.0
    LEGH = 96.0 if JOURNAL else (108.0 if _rows else 24.0)
    HUSE = H - LEGH
    def draw(target, pad, line_w=3.4, font_px=36):
        dr = rdMolDraw2D.MolDraw2DSVG(W, H)
        opts_ = dr.drawOptions()
        opts_.padding = pad; opts_.addAtomIndices = False
        opts_.bondLineWidth = line_w
        try: opts_.fixedFontSize = int(round(font_px))
        except Exception: pass
        try:  # muted, print-friendly heteroatom colours
            _carbon = (0.88, 0.92, 0.97) if DARK_BG else (0.10, 0.14, 0.24)
            opts_.updateAtomPalette({6: _carbon, 7: (0.45, 0.68, 1.0) if DARK_BG else (0.14, 0.34, 0.65),
                                     8: (0.75, 0.22, 0.18), 16: (0.72, 0.55, 0.10),
                                     15: (0.85, 0.45, 0.12), 9: (0.15, 0.55, 0.45),
                                     17: (0.15, 0.55, 0.35), 35: (0.55, 0.20, 0.16)})
        except Exception: pass
        try: opts_.clearBackground = False   # the diagram supplies its own background
        except Exception: pass
        if _hide_wedges:
            prep = rdMolDraw2D.PrepareMolForDrawing(Chem.Mol(target), kekulize=False,
                                                    addChiralHs=True, wedgeBonds=False)
            try: opts_.prepareMolsBeforeDrawing = False
            except Exception: pass
            dr.DrawMolecule(prep)
        else:
            dr.DrawMolecule(target)
        dr.FinishDrawing()
        pxs = {i: dr.GetDrawCoords(i) for i in range(target.GetNumAtoms())}
        return dr.GetDrawingText(), pxs
    svg, px = draw(m2_full, 0.06)
    # Centre the ligand at a consistent bond length (see _uniform_ligand_scale):
    # proportions are correct whatever the molecule size, never stretched to fill a box.
    # The RDKit drawing is wrapped in the same transform.
    class _Pt:
        __slots__ = ("x", "y")
        def __init__(self, x, y): self.x, self.y = x, y
    _xs = [px[i].x for i in px] or [W / 2]; _ys = [px[i].y for i in px] or [H / 2]
    _bw = max(max(_xs) - min(_xs), 1.0); _bh = max(max(_ys) - min(_ys), 1.0)
    _cx, _cy = (min(_xs) + max(_xs)) / 2.0, (min(_ys) + max(_ys)) / 2.0
    _bond_px = [math.hypot(px[b.GetBeginAtomIdx()].x - px[b.GetEndAtomIdx()].x,
                           px[b.GetBeginAtomIdx()].y - px[b.GetEndAtomIdx()].y)
                for b in m2.GetBonds()]
    _bond_px.sort()
    _median_bond = _bond_px[len(_bond_px) // 2] if _bond_px else max(_bw, _bh)
    _scale = _uniform_ligand_scale(_bw, _bh, _median_bond, target_bond_px=62.0 if JOURNAL else 54.0, max_w=470.0 if JOURNAL else 380.0, max_h=350.0 if JOURNAL else 280.0)
    # Redraw once with stroke/font compensated for the uniform scale, so a large
    # molecule shrunk to fit does not get hairline bonds or tiny heteroatom labels,
    # and a small molecule at standard bond length does not get bloated strokes.
    _line_w = max(2.0, min(9.0, 3.4 / _scale)); _font_px = max(24, min(90, round(36 / _scale)))
    _tf_prefix = ""
    if _hide_h:
        # RDKit fits the molecule to the canvas, so a drawing without the H would be scaled and
        # centred slightly differently. Measure that difference and undo it: the same atoms keep the
        # same place and the same stroke weight whether the H are drawn or not.
        # the reference frame is the full drawing drawn with the same stroke and font as the one
        # that is used, so the fit below cancels the drawer's own centring exactly
        _, _px_ref = draw(m2_full, 0.06, line_w=_line_w, font_px=_font_px)
        svg, px_h = draw(m2, 0.06, line_w=_line_w, font_px=_font_px)
        _s_h, _t_h = _frame_fit(_px_ref, px_h, m2.GetNumAtoms())
        svg, px_h = draw(m2, 0.06, line_w=_line_w / _s_h, font_px=int(round(_font_px / _s_h)))
        # the compensated stroke and font change the fit slightly, so measure it once more on the
        # drawing that is actually used
        _s_h, _t_h = _frame_fit(_px_ref, px_h, m2.GetNumAtoms())
        px = {i: _Pt(_s_h * px_h[i].x + _t_h[0], _s_h * px_h[i].y + _t_h[1]) for i in px_h}
        _tf_prefix = f"translate({_t_h[0]:.1f} {_t_h[1]:.1f}) scale({_s_h:.5f}) "
    else:
        svg, px = draw(m2_full, 0.06, line_w=_line_w, font_px=_font_px)
    _xs = [px[i].x for i in px] or [W / 2]; _ys = [px[i].y for i in px] or [H / 2]
    _cx, _cy = (min(_xs) + max(_xs)) / 2.0, (min(_ys) + max(_ys)) / 2.0
    _tx, _ty = W / 2.0, (TOP + HUSE) / 2.0
    # the frame correction acts on the drawer's own coordinates, so it is the innermost transform
    _tf = f"translate({_tx:.1f} {_ty:.1f}) scale({_scale:.4f}) translate({-_cx:.1f} {-_cy:.1f})" + _tf_prefix
    px = {i: _Pt(_tx + (px[i].x - _cx) * _scale, _ty + (px[i].y - _cy) * _scale) for i in px}
    LAST_ATOM_PX[:] = [(px[i].x, px[i].y) for i in range(m2.GetNumAtoms())]
    byres = {}
    for it in inter:
        byres.setdefault((it["chain"], it["res"]), []).append(it)
    have = set(byres)
    rest = [r for r in pocket if (r["chain"], r["resname"] + r["res"]) not in have]
    # ---- where each residue really sits around the ligand. Project the residue contact atom
    #      into the ligand plane (the plane whose projection best matches the drawn ligand),
    #      rotate that projection into drawing coordinates, and place the circle at those
    #      projected x/y coordinates with one common scale. This is deliberately NOT a ring:
    #      clustered residues stay clustered and empty sides of the pocket stay empty.
    pos3 = mol.GetConformer().GetPositions()
    gc, ge1, ge2 = _lig_frame(pos3, [[px[i].x, px[i].y] for i in range(len(pos3))])
    Rdraw = _draw_rot([_proj_xy(pos3[i], gc, ge1, ge2) for i in range(len(pos3))],
                      [[px[i].x, px[i].y] for i in range(len(pos3))])
    def projected(p3):
        xy = Rdraw @ _proj_xy(p3, gc, ge1, ge2)
        return (float(xy[0]), float(xy[1]))
    spots = []
    for (ch, rs), its in byres.items():
        best = min(its, key=lambda i: i["dist"])
        pts = np.array([i["ppos"] for i in its], float)
        spots.append({"kind": "inter", "proj": projected(pts.mean(0)), "ch": ch, "rs": rs,
                      "its": its, "best": best, "rn": best["resname"],
                      "num": rs[len(best["resname"]):], "lr": RAD,
                      "ax": float(px[best["lig_atom"]].x), "ay": float(px[best["lig_atom"]].y)})
    if SHOW_REST:
        for r in rest:
            spots.append({"kind": "rest", "proj": projected(r["pos"]), "ch": r["chain"], "rs": r["res"],
                          "rn": r["resname"], "num": r["res"], "lr": RAD_REST})
    atoms_px = np.array([[px[i].x, px[i].y] for i in range(len(px))], float)
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    ligand_box = _projected_layout(spots, atoms_px, bonds, (18.0, TOP, W - 18.0, HUSE))
    def label_fs(text, base, rad):
        """Shrink a label until it fits inside its circle."""
        w = 0.58 * base * max(1, len(text))
        lim = 2 * rad * 0.88
        return base if w <= lim else max(6.0, base * lim / w)

    for sp in spots:
        sp["label"] = _res_label(sp["rn"], sp["num"], sp["ch"])  # canonical id, format-independent
        sp["display_label"] = _res_label(sp["rn"], sp["num"], sp["ch"] if SHOW_CHAIN else "", LABEL_FMT)
        if JOURNAL:
            _name = sp["rn"].capitalize() if LABEL_FMT == "title" else sp["rn"] if LABEL_FMT == "upper" else _AA_ONE.get(sp["rn"], sp["rn"].capitalize())
            sp["line1"] = _name
            sp["line2"] = (sp["ch"].strip() + ":" if SHOW_CHAIN and sp["ch"].strip() else "") + str(sp["num"])
            sp["tfs"] = label_fs(max(sp["line1"], sp["line2"], key=len), 12.5 * FS * LABEL_FS, sp["lr"])
        else:
            sp["tfs"] = label_fs(sp["display_label"],
                                 (15.0 if sp["kind"] == "inter" else 13.5) * FS * LABEL_FS, sp["lr"])
        _w = 0.62 * sp["tfs"] * max(1, len(sp["label"])); _h = 1.15 * sp["tfs"]
        sp["rl"] = max(sp["lr"], math.hypot(_w / 2.0, _h / 2.0))

    body = []
    placed_pills = []
    def clip_start(cx, cy, ax, ay):
        """The leader line starts on the ligand atom itself. Only a stretch that would run over the
        drawn ligand body (another atom's blob) is skipped, so the line touches its atom and still
        never crosses the picture."""
        n = 90
        cut = 0.0
        for k in range(1, n + 1):
            t = k / n
            x = ax + (cx - ax) * t; y = ay + (cy - ay) * t
            if float(np.min(np.hypot(atoms_px[:, 0] - x, atoms_px[:, 1] - y))) < 8.0:
                cut = t                                  # this point is still on the drawn body
        if cut <= 0.0: return ax, ay                     # clear path: start on the atom
        t = min(1.0, cut + 1.5 / n)
        return ax + (cx - ax) * t, ay + (cy - ay) * t
    _drag_tags = str((opts or {}).get("drag", "")).strip() in ("1", "true", "True", "on")
    _line_i = 0
    for s in spots:
        if s["kind"] != "inter": continue
        cx, cy = s["x"], s["y"]; ch, rs, its, best0 = s["ch"], s["rs"], s["its"], s["best"]
        kinds = sorted({i["type"] for i in its}, key=lambda t: list(COLORS).index(t))
        rn = s["rn"]; label = s["label"]; _lfs = s["tfs"]; display_label = s["display_label"]
        for ki, kind in enumerate(kinds):
            ii = [i for i in its if i["type"] == kind]; best = min(ii, key=lambda i: i["dist"])
            p = px[best["lig_atom"]]
            sx, sy = clip_start(cx, cy, float(p.x), float(p.y))
            vx, vy = cx - sx, cy - sy; ln = math.hypot(vx, vy)
            if ln < 14: continue          # label already sits against the molecule: no leader line
            ux, uy = vx / ln, vy / ln
            off = 3.5 * (ki - (len(kinds) - 1) / 2)
            ox, oy = -uy * off, ux * off
            ex, ey = cx - ux * s["lr"] + ox, cy - uy * s["lr"] + oy        # stop at the circle edge
            dash = (' stroke-dasharray="6,4"' if kind == "hbond" else ' stroke-dasharray="2,4"' if kind == "hydrophobic" else ' stroke-dasharray="8,4"' if kind == "ionic" else ' stroke-dasharray="4,4"') if JOURNAL else (' stroke-dasharray="7,5"' if kind in ("hbond", "pi") else ' stroke-dasharray="2,4"' if kind == "hydrophobic" else "")
            _line_i += 1
            _ids = f' data-line-i="{_line_i}" data-line-residue="{s["label"]}"' if _drag_tags else ""
            body.append(f'<line data-interaction-line="{kind}"{_ids} x1="{sx+ox:.1f}" y1="{sy+oy:.1f}" x2="{ex:.1f}" y2="{ey:.1f}" stroke="{COL[kind]}" stroke-width="{LINE_W:.2f}" stroke-linecap="round"{dash} opacity="0.92"/>')
            if SHOW_DIST:
                dtxt = f'{best["dist"]:.1f} A'; dfs = 13 * FS * DIST_FS
                dw = 0.62 * dfs * len(dtxt); dh = 1.15 * dfs
                pos = None
                # Search along the leader line and to either side of it. A pill must clear
                # every residue circle, the ligand atoms and pills already placed.
                for tt in (0.68, 0.56, 0.80, 0.44, 0.32, 0.90, 0.22, 0.12):
                    for side in (0.0, 20.0, -20.0, 38.0, -38.0, 56.0, -56.0, 76.0, -76.0):
                        mx = sx + (ex - sx) * tt - uy * side + ox
                        my = sy + (ey - sy) * tt + ux * side + oy
                        b = (mx - dw / 2.0 - 7.0, my - 3 - dh / 2.0 - 4.0,
                             mx + dw / 2.0 + 7.0, my - 3 + dh / 2.0 + 4.0)
                        if b[0] < 2 or b[1] < TOP or b[2] > W - 2 or b[3] > HUSE: continue
                        if any(_circle_box_gap(q["x"], q["y"], q["lr"], b) < 3.0 for q in spots): continue
                        if float(np.min(np.hypot(atoms_px[:, 0] - mx, atoms_px[:, 1] - my))) < 26.0: continue
                        if any(not (b[2] < q[0] or b[0] > q[2] or b[3] < q[1] or b[1] > q[3])
                               for q in placed_pills): continue
                        pos = (mx, my); placed_pills.append(b); break
                    if pos: break
                if pos:
                    mx, my = pos
                    _pw = dw + 14.0; _ph = dh + 7.0
                    _cid = f' data-chip-i="{_line_i}"' if _drag_tags else ""
                    body.append(f'<rect{_cid} x="{mx-_pw/2:.1f}" y="{my-3-_ph/2:.1f}" width="{_pw:.1f}" height="{_ph:.1f}" rx="{_ph/2:.1f}" fill="{BG}" stroke="{COL[kind]}" stroke-width="1.1" opacity="0.96"/>')
                    body.append(f'<text data-distance-label="1"{_cid} x="{mx:.1f}" y="{my-3+0.36*dfs:.1f}" font-size="{dfs:.1f}" font-weight="{DIST_W}" fill="{DIST_CUSTOM or COL[kind]}" text-anchor="middle" font-family="Arial">{dtxt}</text>')
        _prio = ("ionic", "hbond", "pi", "hydrophobic")  # strongest interaction colours the circle
        fill = COL[next(k for k in _prio if k in kinds)] if INTERCOL else rescol(rn)
        body.append(f'<circle data-residue="{label}" data-layout="projected" data-style="{"journal" if JOURNAL else "classic"}" data-colour-mode="{"interaction" if INTERCOL else "residue-type"}" data-fill="{fill}" cx="{cx:.1f}" cy="{cy:.1f}" r="{s["lr"]:.1f}" fill="{fill}" stroke="{PAL["circle_border"]}" stroke-width="{1.1 if JOURNAL else 1.6}"/>')
        if JOURNAL:
            _w = 800 if LABEL_BOLD else 400
            body.append(f'<text data-circle-label="{display_label}" data-residue-owner="{label}" data-label-format="{LABEL_FMT}" data-circle-line="1" x="{cx:.1f}" y="{cy-2:.1f}" font-size="{_lfs:.1f}" font-weight="{_w}" text-anchor="middle" fill="{label_fill(fill)}" font-family="Arial">{s["line1"]}</text>')
            body.append(f'<text data-circle-line="2" data-residue-owner="{label}" x="{cx:.1f}" y="{cy+_lfs+1:.1f}" font-size="{_lfs:.1f}" font-weight="{_w}" text-anchor="middle" fill="{label_fill(fill)}" font-family="Arial">{s["line2"]}</text>')
        else:
            body.append(f'<circle data-residue-owner="{label}" cx="{cx:.1f}" cy="{cy-s["lr"]+11:.1f}" r="5" fill="{COL[kinds[0]]}"/>')
            body.append(f'<text data-circle-label="{display_label}" data-residue-owner="{label}" data-label-format="{LABEL_FMT}" x="{cx:.1f}" y="{cy+9+0.36*_lfs:.1f}" font-size="{_lfs:.1f}" font-weight="{800 if LABEL_BOLD else 400}" text-anchor="middle" fill="{label_fill(fill)}" font-family="Arial">{display_label}</text>')
    # ---- the rest of the pocket: same geometry-driven placement, drawn smaller and dashed
    for s in spots:
        if s["kind"] != "rest" or not SHOW_REST: continue
        cx, cy = s["x"], s["y"]
        rl = s["label"]; rfs = s["tfs"]; display_label = s["display_label"]
        _rfill = PAL["circle_pocket"] if JOURNAL else rescol(s["rn"])
        _style = "journal" if JOURNAL else "classic"
        _dash = "" if JOURNAL else ' stroke-dasharray="5,4"'
        body.append(f'<circle data-residue="{rl}" data-layout="projected" data-style="{_style}" cx="{cx:.1f}" cy="{cy:.1f}" r="{s["lr"]:.1f}" fill="{_rfill}" fill-opacity="0.9" stroke="{PAL["circle_border"]}" stroke-opacity="0.55" stroke-width="1.0"{_dash}/>')
        if JOURNAL:
            _w = 700 if LABEL_BOLD else 400
            body.append(f'<text data-circle-label="{display_label}" data-residue-owner="{rl}" data-label-format="{LABEL_FMT}" data-circle-line="1" x="{cx:.1f}" y="{cy-2:.1f}" font-size="{rfs:.1f}" text-anchor="middle" fill="{label_fill(_rfill)}" font-family="Arial" font-weight="{_w}">{s["line1"]}</text>')
            body.append(f'<text data-circle-line="2" data-residue-owner="{rl}" x="{cx:.1f}" y="{cy+rfs+1:.1f}" font-size="{rfs:.1f}" text-anchor="middle" fill="{label_fill(_rfill)}" font-family="Arial" font-weight="{_w}">{s["line2"]}</text>')
        else:
            body.append(f'<text data-circle-label="{display_label}" data-residue-owner="{rl}" data-label-format="{LABEL_FMT}" x="{cx:.1f}" y="{cy+0.36*rfs:.1f}" font-size="{rfs:.1f}" text-anchor="middle" fill="{label_fill(rescol(s["rn"]))}" font-family="Arial" font-weight="{700 if LABEL_BOLD else 400}">{display_label}</text>')
    # ---- title and legend panel
    title = escape(str(title))
    _panel = "#101f38" if DARK_BG else "#eef3f7"
    _pline = PAL["circle_border"]
    if JOURNAL:
        leg = [f'<text data-panel-caption="1" x="28" y="30" font-size="{16*FS:.1f}" font-weight="700" font-family="Arial" fill="{TX}">{title}</text>']
    else:
        leg = [f'<text x="28" y="38" font-size="{19*FS:.1f}" font-weight="700" font-family="Arial" fill="{TX}">{title}</text>',
               f'<line x1="28" y1="50" x2="118" y2="50" stroke="#c9a45c" stroke-width="3" stroke-linecap="round"/>']
    present = [k for k in COLORS if any(i["type"] == k for i in inter)]
    rows = [("line", k) for k in present] + ([("dash", "pocket")] if (rest and SHOW_REST) else [])
    if JOURNAL:
        leg.append(f'<text x="28" y="{H-72:.1f}" font-size="{13*FS:.1f}" font-weight="700" font-family="Arial" fill="{TX}">Interactions</text>')
        _items = [(COL[k], LABELS[k]) for k in present]
        if rest and SHOW_REST: _items.append((PAL["circle_pocket"], "Other pocket residue"))
        for _i, (_col, _txt) in enumerate(_items):
            _lx = 28.0 + (_i % 3) * 330.0; _ly = H - 48 + (_i // 3) * 24
            leg.append(f'<rect x="{_lx:.1f}" y="{_ly-11:.1f}" width="24" height="13" fill="{_col}" stroke="{PAL["circle_border"]}"/>')
            leg.append(f'<text x="{_lx+32:.1f}" y="{_ly:.1f}" font-size="{12.5*FS:.1f}" font-family="Arial" fill="{TX}">{_txt}</text>')
    elif rows:
        leg.append(f'<rect x="18" y="{H-LEGH+10:.1f}" width="{W-36}" height="{LEGH-20:.1f}" rx="14" fill="{_panel}" stroke="{_pline}"/>')
        _lx = 42.0; _ly = H - LEGH + 34
        for kind, k in rows:
            _txt = LABELS[k] if kind == "line" else "Other pocket residue (within 5.5 A)"
            _iw = 52 + 7.2 * FS * len(_txt) + 26
            if _lx + _iw > W - 30 and _lx > 42:
                _lx = 42.0; _ly += 24
            if kind == "line":
                _dash = ' stroke-dasharray="7,5"' if k in ("hbond", "pi") else ' stroke-dasharray="2,4"' if k == "hydrophobic" else ""
                leg.append(f'<line x1="{_lx:.1f}" y1="{_ly-4:.1f}" x2="{_lx+34:.1f}" y2="{_ly-4:.1f}" stroke="{COL[k]}" stroke-width="2.6" stroke-linecap="round"{_dash}/>')
            else:
                leg.append(f'<circle cx="{_lx+17:.1f}" cy="{_ly-4:.1f}" r="11" fill="{PAL["circle_pocket"]}" fill-opacity="0.8" stroke="{PAL["circle_border"]}" stroke-dasharray="4,3"/>')
            leg.append(f'<text x="{_lx+44:.1f}" y="{_ly:.1f}" font-size="{13*FS:.1f}" font-family="Arial" fill="{TX}">{_txt}</text>')
            _lx += _iw
        # Second legend row explains the circle colours in the active mode.
        _ly2 = H - 26
        _lx2 = 42.0
        if INTERCOL:
            leg.append(f'<text x="{_lx2}" y="{_ly2}" font-size="{12.5*FS:.1f}" font-weight="700" font-family="Arial" fill="{TX}">Circle = interaction:</text>')
            _lx2 += 132 * FS
            for k in present:
                leg.append(f'<circle cx="{_lx2+9:.1f}" cy="{_ly2-4:.1f}" r="9" fill="{COL[k]}" stroke="{PAL["circle_border"]}"/>')
                leg.append(f'<text x="{_lx2+24:.1f}" y="{_ly2}" font-size="{12.5*FS:.1f}" font-family="Arial" fill="{TX}">{LABELS[k]}</text>')
                _lx2 += 24 + 7.0 * FS * len(LABELS[k]) + 22
        elif not MONO:
            leg.append(f'<text x="{_lx2}" y="{_ly2}" font-size="{12.5*FS:.1f}" font-weight="700" font-family="Arial" fill="{TX}">Circle = residue type:</text>')
            _lx2 += 142 * FS
            for _lab, _key in (("Hydrophobic", "circle_hydrophobic"), ("Polar", "circle_polar"),
                               ("Positive", "circle_positive"), ("Negative", "circle_negative")):
                leg.append(f'<circle cx="{_lx2+9:.1f}" cy="{_ly2-4:.1f}" r="9" fill="{PAL[_key]}" stroke="{PAL["circle_border"]}"/>')
                leg.append(f'<text x="{_lx2+24:.1f}" y="{_ly2}" font-size="{12.5*FS:.1f}" font-family="Arial" fill="{TX}">{_lab}</text>')
                _lx2 += 24 + 7.0 * FS * len(_lab) + 22
    # Assemble: clean background with a faint dot grid, the centred/scaled RDKit ligand drawing
    # (its own white background rect removed), then interactions, residue circles, title and legend.
    _i = svg.index(">", svg.index("<svg")) + 1
    _inner = svg[_i:].replace("</svg>", "")
    _inner = re.sub(r"<rect[^>]*width='1000\.0'[^>]*/>|<rect[^>]*width=\"1000\.0\"[^>]*/>", "", _inner, count=1)
    _inner = re.sub(r"<rect[^>]*>\s*</rect>", "", _inner, count=1)
    _dots = "#22365a" if DARK_BG else "#dbe5ef"
    svg = (svg[:_i]
           + f'<defs><pattern id="avwdots" width="34" height="34" patternUnits="userSpaceOnUse">'
             f'<circle cx="2" cy="2" r="1.6" fill="{_dots}"/></pattern></defs>'
           + f'<rect x="0" y="0" width="{W}" height="{H}" fill="{BG}"/>'
           + ("" if JOURNAL else f'<rect x="0" y="0" width="{W}" height="{H}" fill="url(#avwdots)" opacity="0.55"/>')
           + f'<g data-ligand-box="{ligand_box[0]:.1f} {ligand_box[1]:.1f} {ligand_box[2]:.1f} {ligand_box[3]:.1f}" transform="{_tf}">{_inner}</g>'
           + "".join(body + leg) + "</svg>")
    return svg, inter
