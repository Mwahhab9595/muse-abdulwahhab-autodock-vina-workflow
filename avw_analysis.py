"""Structure analysis helpers for Abdulwahhab Vina Workflow:
chain suggestions, pocket suggestions, box preview, and 2D interaction diagrams."""
import math, re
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
    res_of = [(l[21], l[22:26].strip(), l[17:20]) for l in prot_lines]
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
        if rn in AROM and names[idx] in AROM[rn]: prot_rings.setdefault((l[21], l[22:26].strip(), rn), []).append(P[idx])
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
    if rn in HYDROPHOBIC: return "#e7efe1"
    if rn in POS: return "#e1eaf6"
    if rn in NEG: return "#f6e4df"
    return "#e9e7f0"

def pocket_residues(mol, prot_lines, cutoff=5.5):
    """Protein residues with at least one atom within `cutoff` A of the ligand (the pocket).
    Returns [{chain, res, resname, min_dist, pos}] sorted by distance; pos is the closest contact atom."""
    pos = mol.GetConformer().GetPositions()
    P = np.array([_xyz(l) for l in prot_lines]); tree = cKDTree(P)
    best = {}; bestp = {}
    for i in range(len(pos)):
        for j in tree.query_ball_point(pos[i], cutoff):
            l = prot_lines[j]
            k = (l[21], l[22:26].strip(), l[17:20])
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


def _minsep(labels, radius, circle=0.0, pad=6.0, per_char=6.4):
    """Smallest angle that stops two labels at this radius from touching: the drawn circle, or the
    text when it is wider than the circle, plus a little air."""
    if not labels: return 0.0
    half = max(circle + 5.0, (max(len(l) for l in labels) * per_char) / 2.0 + pad)
    if radius <= half: return 2 * math.pi / 6.0
    return 2 * math.asin(min(1.0, half / radius))


def _relax(angs, minsep):
    """Keep every residue at its true projected angle and push apart only neighbours whose labels
    would collide. Order is kept, so the layout stays irregular; even spacing is a last resort."""
    n = len(angs)
    if n <= 1: return [float(x) for x in angs]
    if minsep <= 0 or n * minsep >= 2 * math.pi:
        base = min(float(x) for x in angs); return [base + k * 2 * math.pi / n for k in range(n)]
    a = sorted(float(x) % (2 * math.pi) for x in angs)
    for _ in range(600):
        moved = False
        for i in range(n):
            j = (i + 1) % n
            gap = (a[j] - a[i]) % (2 * math.pi)
            if gap < minsep - 1e-9:
                push = (minsep - gap) / 2.0
                a[i] = (a[i] - push) % (2 * math.pi)
                a[j] = (a[j] + push) % (2 * math.pi)
                a.sort(); moved = True
        if not moved: break
    return a


def _res_label(resname, resnum, chain):
    lab = resname.capitalize() + resnum
    return lab + (":" + chain if chain.strip() else "")


def diagram_svg(mol, prot_lines, title="", opts=None):
    """2D interaction diagram. opts (all optional, defaults keep the old look):
    bg 'light'|'dark', rest 'on'|'off' (the grey pocket residues), distlabels 'on'|'off',
    font scale, rescolor 'type'|'mono', and col_hbond / col_hydrophobic / col_ionic / col_pi."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem.Draw import rdMolDraw2D
    o = dict(opts or {})
    COL = dict(COLORS)
    for k in list(COLORS):
        v = o.get("col_" + k)
        if isinstance(v, str) and v.startswith("#") and len(v) in (4, 7): COL[k] = v
    BG = "#0b1526" if o.get("bg") == "dark" else "#fbfcfe"
    TX = "#eef3fa" if o.get("bg") == "dark" else "#12233f"
    SUB = "#9fb0c9" if o.get("bg") == "dark" else "#5a6d85"
    try: FS = max(0.7, min(1.6, float(o.get("font") or 1.0)))
    except Exception: FS = 1.0
    SHOW_REST = o.get("rest", "on") != "off"
    SHOW_DIST = o.get("distlabels", "on") != "off"
    MONO = o.get("rescolor") == "mono"
    INTERCOL = o.get("rescolor") == "inter"      # colour the circles by interaction type
    RAD = 48.0 * FS                              # interacting-residue circle radius (grows with font)
    RAD_REST = 42.0 * FS                         # other pocket residues: slightly smaller circles
    def rescol(rn): return "#cfd8ea" if MONO else _rescolor(rn)
    inter = detect_interactions(mol, prot_lines)
    pocket = pocket_residues(mol, prot_lines, 5.5)
    m2 = Chem.Mol(mol); m2.RemoveAllConformers(); AllChem.Compute2DCoords(m2)
    W, H = 1100, 860
    # the title at the top and the legend at the bottom are part of the picture, so no label may be
    # placed where they are: the usable area starts below the title and stops above the legend
    _present = [k for k in COLORS if any(i["type"] == k for i in inter)]
    _rows = len(_present) + (1 if (pocket and SHOW_REST) else 0)
    TOP = 66.0
    LEGH = 76.0 if _rows else 24.0
    HUSE = H - LEGH
    R2 = (W / 2 - 30, (TOP + HUSE) / 2 - 20)          # outer ring: the rest of the pocket
    R1 = (R2[0] - 108, R2[1] - 100)        # inner ring: residues that interact
    def draw(pad):
        dr = rdMolDraw2D.MolDraw2DSVG(W, H)
        opts_ = dr.drawOptions()
        opts_.padding = pad; opts_.addAtomIndices = False
        opts_.bondLineWidth = 3.4   # stays readable at the smaller ligand scale
        try: opts_.fixedFontSize = 36   # heteroatom labels stay readable at the smaller scale
        except Exception: pass
        try:  # muted, print-friendly heteroatom colours
            _carbon = (0.88, 0.92, 0.97) if o.get("bg") == "dark" else (0.10, 0.14, 0.24)
            opts_.updateAtomPalette({6: _carbon, 7: (0.14, 0.34, 0.65),
                                     8: (0.75, 0.22, 0.18), 16: (0.72, 0.55, 0.10),
                                     15: (0.85, 0.45, 0.12), 9: (0.15, 0.55, 0.45),
                                     17: (0.15, 0.55, 0.35), 35: (0.55, 0.20, 0.16)})
        except Exception: pass
        try: opts_.clearBackground = False   # the diagram supplies its own background
        except Exception: pass
        dr.DrawMolecule(m2); dr.FinishDrawing()
        pxs = {i: dr.GetDrawCoords(i) for i in range(m2.GetNumAtoms())}
        return dr.GetDrawingText(), pxs
    svg, px = draw(0.06)
    # Centre the ligand in the usable area at a modest, consistent size: big enough to read,
    # small enough that the large residue circles around it carry equal visual weight.
    # The RDKit drawing is wrapped in the same transform.
    class _Pt:
        __slots__ = ("x", "y")
        def __init__(self, x, y): self.x, self.y = x, y
    _xs = [px[i].x for i in px] or [W / 2]; _ys = [px[i].y for i in px] or [H / 2]
    _bw = max(max(_xs) - min(_xs), 1.0); _bh = max(max(_ys) - min(_ys), 1.0)
    _cx, _cy = (min(_xs) + max(_xs)) / 2.0, (min(_ys) + max(_ys)) / 2.0
    _scale = min(330.0 / _bw, 250.0 / _bh)
    _scale = max(0.3, min(1.15, _scale))
    _tx, _ty = W / 2.0, (TOP + HUSE) / 2.0
    _tf = f"translate({_tx:.1f} {_ty:.1f}) scale({_scale:.4f}) translate({-_cx:.1f} {-_cy:.1f})"
    px = {i: _Pt(_tx + (px[i].x - _cx) * _scale, _ty + (px[i].y - _cy) * _scale) for i in px}
    byres = {}
    for it in inter:
        byres.setdefault((it["chain"], it["res"]), []).append(it)
    have = set(byres)
    rest = [r for r in pocket if (r["chain"], r["resname"] + r["res"]) not in have]
    # ---- where each residue really sits around the ligand: project its contact atom into the plane
    #      we look through, centred on the ligand centroid, then line that plane up with the ligand as
    #      it is drawn. Angle AND distance both come from the 3D pose, so the layout is as irregular as
    #      the pocket really is: a residue 4 A away sits close in, one 9 A away sits further out. The
    #      old fixed ring radius made every residue land on a circle.
    pos3 = mol.GetConformer().GetPositions()
    gc, ge1, ge2 = _lig_frame(pos3, [[px[i].x, px[i].y] for i in range(len(pos3))])
    Rdraw = _draw_rot([_proj_xy(pos3[i], gc, ge1, ge2) for i in range(len(pos3))],
                      [[px[i].x, px[i].y] for i in range(len(pos3))])
    def ring_angle_dist(p3):
        xy = Rdraw @ _proj_xy(p3, gc, ge1, ge2)
        return math.atan2(float(xy[1]), float(xy[0])), float(math.hypot(float(xy[0]), float(xy[1])))
    # one layout for every label: interacting residues big and solid, the rest small and dashed
    spots = []
    for (ch, rs), its in byres.items():
        best = min(its, key=lambda i: i["dist"])
        # The label is placed in the direction of the LIGAND atoms this residue really touches, not in the
        # direction of the residue itself. A residue whose contact atom is on the right of the drawing then
        # gets its label on the right too, so the line runs straight out of the molecule instead of crossing
        # over it. The radius still comes from the residue's own projected distance.
        pts = np.array([i["ppos"] for i in its], float)
        lps = np.array([i["lpos"] for i in its], float)
        # direction: from the middle of the drawing out through the atoms this residue really touches,
        # measured on the 2D depiction (a 2D layout is a different conformer, so the 3D projection can
        # put an atom on the other side of the picture - the drawn position cannot)
        dv = np.array([[float(px[i["lig_atom"]].x) - W / 2, float(px[i["lig_atom"]].y) - (TOP + HUSE) / 2]
                       for i in its], float)
        nv = np.linalg.norm(dv, axis=1); nv[nv == 0] = 1.0
        uv = (dv / nv[:, None]).sum(0)
        if float(np.linalg.norm(uv)) < 0.25:          # contacts all round the atom: fall back to the projection
            a, _ = ring_angle_dist(lps.mean(0))
        else:
            a = math.atan2(float(uv[1]), float(uv[0]))
        _, d = ring_angle_dist(pts.mean(0))
        spots.append({"kind": "inter", "a": a, "d": d, "ch": ch, "rs": rs, "its": its, "best": best,
                      "rn": best["resname"], "num": rs[len(best["resname"]):], "lr": RAD,
                      "ax": float(px[best["lig_atom"]].x), "ay": float(px[best["lig_atom"]].y)})
    for r in rest:
        a, d = ring_angle_dist(r["pos"])
        spots.append({"kind": "rest", "a": a, "d": d, "ch": r["chain"], "rs": r["res"],
                      "rn": r["resname"], "num": r["res"], "lr": RAD_REST})
    spots.sort(key=lambda s: s["a"])
    # far end of the scale: cut at the 92nd percentile so one far-away residue cannot squash the rest
    ds = [s["d"] for s in spots] or [0.0]
    dmax = float(np.percentile(ds, 92)) if len(ds) > 3 else max(ds)
    dmax = max(dmax, 1e-6)
    # ---- label layout: every label sits on the ray from the middle of the drawn ligand through the
    #      atoms its residue really touches, at a radius taken from the residue's own projected
    #      distance. So a leader line leaves the molecule instead of running back over it, and the
    #      spacing still follows the real pocket instead of a fixed ring.
    atoms_px = np.array([[px[i].x, px[i].y] for i in range(len(px))], float)
    LC = atoms_px.mean(0)
    hx2 = float(np.max(np.abs(atoms_px[:, 0] - LC[0])))
    hy2 = float(np.max(np.abs(atoms_px[:, 1] - LC[1])))
    for sp in spots:
        sp["a0"] = sp["a"]
    def _rlimits(a, lr):
        c, sn = math.cos(a), math.sin(a)
        off = (LC[0] - W / 2) * c + (LC[1] - H / 2) * sn           # the ligand is not centred on the canvas
        rmax = 1.0 / (math.hypot(c / R2[0], sn / R2[1]) or 1.0) - lr - 6 - off
        rmin = math.hypot(hx2 * c, hy2 * sn) + lr + 9             # keep the label off the drawing
        return max(rmin, 26.0), max(rmax, rmin + 1.0)
    def place(sp, rad, ang):
        sp["r"] = min(max(rad, sp["lo"]), sp["hi"]); sp["a"] = ang
        sp["x"] = LC[0] + sp["r"] * math.cos(ang); sp["y"] = LC[1] + sp["r"] * math.sin(ang)
    for sp in spots:
        lo, hi = _rlimits(sp["a"], sp["lr"]); sp["lo"], sp["hi"] = lo, hi
        place(sp, lo + (min(sp["d"], dmax) / dmax) * (hi - lo), sp["a"])   # true distance, scaled to fit
    minsep = _minsep([_res_label(sp["rn"], sp["num"], sp["ch"]) for sp in spots],
                     float(np.mean([sp["r"] for sp in spots])), circle=RAD)
    for sp, a in zip(spots, _relax([sp["a"] for sp in spots], minsep)):
        d0 = ((a - sp["a0"] + math.pi) % (2 * math.pi)) - math.pi
        place(sp, sp["r"], sp["a0"] + max(-1.0, min(1.0, d0)))     # never far off its own ray
    def clear_ligand(sp):
        for _ in range(80):
            gap = float(np.min(np.hypot(atoms_px[:, 0] - sp["x"], atoms_px[:, 1] - sp["y"])))
            if gap >= sp["lr"] + 16: return
            if sp["r"] >= sp["hi"] - 0.5: return
            place(sp, sp["r"] + max(3.0, sp["lr"] + 16 - gap), sp["a"])
    for _ in range(300):
        moved = False
        for sp in spots:                                          # nothing on top of the molecule
            before = (sp["x"], sp["y"]); clear_ligand(sp)
            if (sp["x"], sp["y"]) != before: moved = True
        for i in range(len(spots)):                               # nothing on top of another label
            for j in range(i + 1, len(spots)):
                p, q = spots[i], spots[j]
                need = (p["lr"] + q["lr"]) + 6.0
                dist = math.hypot(q["x"] - p["x"], q["y"] - p["y"]) or 1e-6
                if dist >= need: continue
                push = (need - dist) / 2.0 + 0.5
                for t, sgn in ((p, -1.0), (q, 1.0)):
                    if t["r"] < t["hi"] - 0.5:                    # push out along its own ray first
                        place(t, t["r"] + push, t["a"])
                    else:                                         # out of room: turn a little, still on its side
                        d0 = ((t["a"] - t["a0"] + math.pi) % (2 * math.pi)) - math.pi
                        place(t, t["r"], t["a0"] + max(-1.0, min(1.0, d0 + sgn * 0.07)))
                moved = True
        if not moved: break
    # ---- two leader lines that cross each other: swap the two labels when both stay on their own
    #      side and the picture ends up with fewer crossings
    def _cross(p, q):
        def orient(ax, ay, bx, by, cx, cy):
            v = float((bx - ax) * (cy - ay) - (by - ay) * (cx - ax))
            return 1 if v > 0 else (-1 if v < 0 else 0)
        a1 = (p["x"], p["y"]); a2 = (p["ax"], p["ay"]); b1 = (q["x"], q["y"]); b2 = (q["ax"], q["ay"])
        return (orient(*a1, *b1, *b2) * orient(*a2, *b1, *b2) < 0 and
                orient(*b1, *a1, *a2) * orient(*b2, *a1, *a2) < 0)
    def _ncross():
        n = 0
        for i in range(len(spots)):
            for j in range(i + 1, len(spots)):
                if spots[i]["kind"] != "inter" or spots[j]["kind"] != "inter": continue
                if _cross(spots[i], spots[j]): n += 1
        return n
    for _ in range(40):
        base = _ncross()
        if not base: break
        done = False
        for i in range(len(spots)):
            for j in range(i + 1, len(spots)):
                p, q = spots[i], spots[j]
                if p["kind"] != "inter" or q["kind"] != "inter" or not _cross(p, q): continue
                ap, aq = p["a"], q["a"]
                ok = True
                for t, a in ((p, aq), (q, ap)):
                    d0 = ((a - t["a0"] + math.pi) % (2 * math.pi)) - math.pi
                    if abs(d0) > 1.2: ok = False
                if not ok: continue
                place(p, p["r"], aq); place(q, q["r"], ap)
                if _ncross() < base:
                    done = True; break
                place(p, p["r"], ap); place(q, q["r"], aq)
            if done: break
        if not done: break
    def label_fs(text, base, rad):
        """Shrink a label until it fits inside its circle."""
        w = 0.58 * base * max(1, len(text))
        lim = 2 * rad * 0.88
        return base if w <= lim else max(6.0, base * lim / w)

    # ---- real collision avoidance. Each label is a circle with a text box inside it, so the space a
    #      label really needs is the box, not the circle: measure the text, then keep every circle from
    #      touching any other circle OR any other label's text, push labels out along their own ray, and
    #      only as a last resort turn them a little. Nothing is clamped onto a neighbour any more.
    def _label_of(sp):
        return _res_label(sp["rn"], sp["num"], sp["ch"])

    def _box_of(sp):
        w = 0.62 * sp["tfs"] * max(1, len(sp["label"])); h = 1.15 * sp["tfs"]
        return (sp["x"] - w / 2.0, sp["y"] - h / 2.0, sp["x"] + w / 2.0, sp["y"] + h / 2.0)

    def _circle_box_gap(cx, cy, r, b):
        dx = max(b[0] - cx, 0.0, cx - b[2]); dy = max(b[1] - cy, 0.0, cy - b[3])
        return math.hypot(dx, dy) - r

    def _worst(spots, boxes_extra=()):
        """0.0 means nothing overlaps and nothing is off the usable part of the picture."""
        bad = 0.0
        for p_ in spots:
            over = max(p_["lr"] + 4.0 - p_["x"], p_["x"] - (W - p_["lr"] - 4.0),
                       TOP + p_["lr"] + 4.0 - p_["y"], p_["y"] - (HUSE - p_["lr"] - 4.0), 0.0)
            if over > 0.0: bad = max(bad, over)
        for i, p in enumerate(spots):
            for j, q in enumerate(spots):
                if i == j: continue
                g = _circle_box_gap(p["x"], p["y"], p["lr"], _box_of(q))
                if g < 4.0: bad = max(bad, 4.0 - g)
            for b in boxes_extra:
                g = _circle_box_gap(p["x"], p["y"], p["lr"], b)
                if g < 4.0: bad = max(bad, 4.0 - g)
        for i in range(len(spots)):
            for j in range(i + 1, len(spots)):
                d = math.hypot(spots[j]["x"] - spots[i]["x"], spots[j]["y"] - spots[i]["y"])
                need = spots[i]["rl"] + spots[j]["rl"] + 6.0
                if d < need: bad = max(bad, need - d)
        return bad

    for sp in spots:
        sp["label"] = _label_of(sp)
        sp["tfs"] = label_fs(sp["label"], 17.0 * FS if sp["kind"] == "inter" else 15.0 * FS, sp["lr"])
        _w = 0.62 * sp["tfs"] * max(1, len(sp["label"])); _h = 1.15 * sp["tfs"]
        sp["rl"] = max(sp["lr"], math.hypot(_w / 2.0, _h / 2.0))

    def _shove(sp, ux, uy, push):
        """Move one label away, outward along its own ray when that is the way it is being pushed."""
        before = (sp["x"], sp["y"])
        rx, ry = math.cos(sp["a"]), math.sin(sp["a"])
        if (ux * rx + uy * ry) > 0.15:
            place(sp, sp["r"] + push, sp["a"])
        else:
            sp["x"] += ux * push; sp["y"] += uy * push
            sp["r"] = math.hypot(sp["x"] - LC[0], sp["y"] - LC[1])
            sp["a"] = math.atan2(sp["y"] - LC[1], sp["x"] - LC[0])
        return (sp["x"], sp["y"]) != before

    def _inside(sp):
        return ((sp["lr"] + 4.0 <= sp["x"] <= W - sp["lr"] - 4.0)
                and (TOP + sp["lr"] + 4.0 <= sp["y"] <= HUSE - sp["lr"] - 4.0))

    def _fit(spots, grow=1.0):
        for _round in range(7):
            for _ in range(500):
                moved = False
                for i in range(len(spots)):
                    for j in range(i + 1, len(spots)):
                        p, q = spots[i], spots[j]
                        need = p["rl"] + q["rl"] + 6.0
                        dx, dy = q["x"] - p["x"], q["y"] - p["y"]
                        d = math.hypot(dx, dy) or 1e-6
                        if d >= need: continue
                        ux, uy = dx / d, dy / d
                        push = (need - d) / 2.0 + 0.5
                        if _shove(p, -ux, -uy, push): moved = True
                        if _shove(q, ux, uy, push): moved = True
                if not moved: break
            # keep every label inside the picture by sliding it back along its own ray, never by
            # clamping x and y onto a neighbour
            for sp in spots:
                for _ in range(80):
                    if _inside(sp): break
                    if sp["r"] <= 6.0: break
                    place(sp, sp["r"] - 5.0, sp["a"])
            if _worst(spots) <= 0.0: return True
            # still tight: give the whole layout more room and try again
            for sp in spots:
                place(sp, sp["r"] * (1.0 + 0.05 * grow), sp["a"])
        return _worst(spots) <= 0.0

    def _even_ring(spots):
        """Guaranteed fallback: equal angles at a radius large enough that no two labels can touch.
        The pocket layout is kept whenever it can be made clean; this is only the last resort."""
        n = len(spots)
        if n < 2: return
        maxrl = max(sp["rl"] for sp in spots)
        r_need = maxrl / max(1e-6, math.sin(math.pi / max(n, 3))) + 10.0
        base = min(sp["a"] for sp in spots)
        for i, sp in enumerate(spots):
            r = max(r_need, sp["r"])
            r = min(r, max(sp["hi"], r_need))
            place(sp, r, base + i * 2.0 * math.pi / n)
            for _ in range(120):                      # slide in along the ray if it left the picture
                if _inside(sp): break
                place(sp, sp["r"] - 5.0, sp["a"])

    if not _fit(spots):
        _even_ring(spots)
        _fit(spots)
    for sp in spots:                                  # last word: nothing may hang off the picture
        for _ in range(200):
            if _inside(sp): break
            if sp["r"] <= 4.0: break
            place(sp, sp["r"] - 4.0, sp["a"])
    _fit(spots)
    body = []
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
    for s in spots:
        if s["kind"] != "inter": continue
        cx, cy = s["x"], s["y"]; ch, rs, its, best0 = s["ch"], s["rs"], s["its"], s["best"]
        kinds = sorted({i["type"] for i in its}, key=lambda t: list(COLORS).index(t))
        rn = s["rn"]; label = s["label"]; _lfs = s["tfs"]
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
            dash = ' stroke-dasharray="7,5"' if kind in ("hbond", "pi") else ' stroke-dasharray="2,4"' if kind == "hydrophobic" else ""
            body.append(f'<line x1="{sx+ox:.1f}" y1="{sy+oy:.1f}" x2="{ex:.1f}" y2="{ey:.1f}" stroke="{COL[kind]}" stroke-width="2.3" stroke-linecap="round"{dash} opacity="0.92"/>')
            if SHOW_DIST:
                dtxt = f'{best["dist"]:.1f} A'; dfs = 13 * FS
                dw = 0.62 * dfs * len(dtxt); dh = 1.15 * dfs
                pos = None
                for off_ in (20.0, 30.0, 42.0, 56.0, 70.0):      # slide it out until it is clear
                    mx, my = cx - ux * (s["lr"] + off_) + ox, cy - uy * (s["lr"] + off_) + oy
                    b = (mx - dw / 2.0, my - 3 - dh / 2.0, mx + dw / 2.0, my - 3 + dh / 2.0)
                    if b[0] < 2 or b[1] < 2 or b[2] > W - 2 or b[3] > H - 2: continue
                    if any(_circle_box_gap(p["x"], p["y"], p["lr"], b) < 3.0 for p in spots): continue
                    if any((abs(p["x"] - (b[0] + b[2]) / 2.0) < (b[2] - b[0]) / 2.0 + 0.62 * p["tfs"] * len(p["label"]) / 2.0
                            and abs(p["y"] - (b[1] + b[3]) / 2.0) < (b[3] - b[1]) / 2.0 + 1.15 * p["tfs"] / 2.0) for p in spots
                           if p is not s): continue
                    pos = (mx, my); break
                if pos:
                    mx, my = pos
                    _pw = dw + 14.0; _ph = dh + 7.0
                    body.append(f'<rect x="{mx-_pw/2:.1f}" y="{my-3-_ph/2:.1f}" width="{_pw:.1f}" height="{_ph:.1f}" rx="{_ph/2:.1f}" fill="{BG}" stroke="{COL[kind]}" stroke-width="1.1" opacity="0.96"/>')
                    body.append(f'<text x="{mx:.1f}" y="{my-3+0.36*dfs:.1f}" font-size="{dfs:.1f}" font-weight="600" fill="{COL[kind]}" text-anchor="middle" font-family="Arial">{dtxt}</text>')
        fill = COL[kinds[0]] if INTERCOL else rescol(rn)   # by interaction type, or by residue type
        body.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{s["lr"]:.1f}" fill="{fill}" stroke="#33507c" stroke-width="1.6"/>')
        body.append(f'<circle cx="{cx:.1f}" cy="{cy-s["lr"]+14:.1f}" r="6" fill="{COL[kinds[0]]}"/>')
        body.append(f'<text x="{cx:.1f}" y="{cy+9+0.36*_lfs:.1f}" font-size="{_lfs:.1f}" font-weight="700" text-anchor="middle" fill="#12233f" font-family="Arial">{label}</text>')
    # ---- the rest of the pocket: same geometry-driven placement, drawn smaller and dashed
    for s in spots:
        if s["kind"] != "rest" or not SHOW_REST: continue
        cx, cy = s["x"], s["y"]
        rl = s["label"]; rfs = s["tfs"]
        body.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{s["lr"]:.1f}" fill="{rescol(s["rn"])}" fill-opacity="0.55" stroke="#8fa3ba" stroke-width="1.2" stroke-dasharray="5,4"/>')
        body.append(f'<text x="{cx:.1f}" y="{cy+0.36*rfs:.1f}" font-size="{rfs:.1f}" text-anchor="middle" fill="#46586e" font-family="Arial" font-weight="600">{rl}</text>')
    # ---- title and legend panel
    _panel = "#101f38" if o.get("bg") == "dark" else "#eef3f7"
    _pline = "#22365a" if o.get("bg") == "dark" else "#d3dee9"
    leg = [f'<text x="28" y="38" font-size="{19*FS:.1f}" font-weight="700" font-family="Arial" fill="{TX}">{title}</text>',
           f'<line x1="28" y1="50" x2="118" y2="50" stroke="#c9a45c" stroke-width="3" stroke-linecap="round"/>']
    present = [k for k in COLORS if any(i["type"] == k for i in inter)]
    rows = [("line", k) for k in present] + ([("dash", "pocket")] if (rest and SHOW_REST) else [])
    if rows:
        leg.append(f'<rect x="18" y="{H-LEGH+10:.1f}" width="{W-36}" height="{LEGH-20:.1f}" rx="14" fill="{_panel}" stroke="{_pline}"/>')
        _lx = 42.0; _ly = H - LEGH / 2 + 4
        for kind, k in rows:
            _txt = LABELS[k] if kind == "line" else "Other pocket residue (within 5.5 A)"
            _iw = 52 + 7.2 * FS * len(_txt) + 26
            if _lx + _iw > W - 30 and _lx > 42:
                _lx = 42.0; _ly += 24
            if kind == "line":
                _dash = ' stroke-dasharray="7,5"' if k in ("hbond", "pi") else ' stroke-dasharray="2,4"' if k == "hydrophobic" else ""
                leg.append(f'<line x1="{_lx:.1f}" y1="{_ly-4:.1f}" x2="{_lx+34:.1f}" y2="{_ly-4:.1f}" stroke="{COL[k]}" stroke-width="2.6" stroke-linecap="round"{_dash}/>')
            else:
                leg.append(f'<circle cx="{_lx+17:.1f}" cy="{_ly-4:.1f}" r="11" fill="#e9e7f0" fill-opacity="0.7" stroke="#8fa3ba" stroke-dasharray="4,3"/>')
            leg.append(f'<text x="{_lx+44:.1f}" y="{_ly:.1f}" font-size="{13*FS:.1f}" font-family="Arial" fill="{TX}">{_txt}</text>')
            _lx += _iw
    # Assemble: clean background with a faint dot grid, the centred/scaled RDKit ligand drawing
    # (its own white background rect removed), then interactions, residue circles, title and legend.
    _i = svg.index(">", svg.index("<svg")) + 1
    _inner = svg[_i:].replace("</svg>", "")
    _inner = re.sub(r"<rect[^>]*width='1000\.0'[^>]*/>|<rect[^>]*width=\"1000\.0\"[^>]*/>", "", _inner, count=1)
    _inner = re.sub(r"<rect[^>]*>\s*</rect>", "", _inner, count=1)
    _dots = "#22365a" if o.get("bg") == "dark" else "#dbe5ef"
    svg = (svg[:_i]
           + f'<defs><pattern id="avwdots" width="34" height="34" patternUnits="userSpaceOnUse">'
             f'<circle cx="2" cy="2" r="1.6" fill="{_dots}"/></pattern></defs>'
           + f'<rect x="0" y="0" width="{W}" height="{H}" fill="{BG}"/>'
           + f'<rect x="0" y="0" width="{W}" height="{H}" fill="url(#avwdots)" opacity="0.55"/>'
           + f'<g transform="{_tf}">{_inner}</g>'
           + "".join(body + leg) + "</svg>")
    return svg, inter
