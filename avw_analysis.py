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

COLORS = {"hbond": "#2e9d4f", "hydrophobic": "#e38b1d", "pi": "#8a4fd6", "ionic": "#d8453d"}
LABELS = {"hbond": "Hydrogen bond", "hydrophobic": "Hydrophobic", "pi": "Pi stacking", "ionic": "Ionic / salt bridge"}
def _rescolor(rn):
    if rn in HYDROPHOBIC: return "#bfe6b0"
    if rn in POS: return "#a9c4f5"
    if rn in NEG: return "#f5b3b0"
    return "#d9c2ee"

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


def diagram_svg(mol, prot_lines, title=""):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem.Draw import rdMolDraw2D
    inter = detect_interactions(mol, prot_lines)
    pocket = pocket_residues(mol, prot_lines, 5.5)
    m2 = Chem.Mol(mol); m2.RemoveAllConformers(); AllChem.Compute2DCoords(m2)
    W, H = 1000, 840
    R2 = (W / 2 - 30, H / 2 - 58)          # outer ring: the rest of the pocket
    R1 = (R2[0] - 108, R2[1] - 100)        # inner ring: residues that interact
    def draw(pad):
        dr = rdMolDraw2D.MolDraw2DSVG(W, H)
        dr.drawOptions().padding = pad; dr.drawOptions().addAtomIndices = False
        dr.DrawMolecule(m2); dr.FinishDrawing()
        pxs = {i: dr.GetDrawCoords(i) for i in range(m2.GetNumAtoms())}
        hx = max([abs(pxs[i].x - W / 2) for i in pxs] or [0])
        hy = max([abs(pxs[i].y - H / 2) for i in pxs] or [0])
        return dr.GetDrawingText(), pxs, hx, hy
    svg = px = None
    for pad in (0.26, 0.33, 0.40, 0.47):    # shrink a big ligand until the residue rings have room
        svg, px, hx, hy = draw(pad)
        if hx <= R1[0] - 62 and hy <= R1[1] - 62: break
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
        # the residue sits at the average direction of the atoms it actually touches, not at one of them
        pts = np.array([i["ppos"] for i in its], float)
        a, d = ring_angle_dist(pts.mean(0))
        spots.append({"kind": "inter", "a": a, "d": d, "ch": ch, "rs": rs, "its": its, "best": best,
                      "rn": best["resname"], "num": rs[len(best["resname"]):], "lr": 31.0})
    for r in rest:
        a, d = ring_angle_dist(r["pos"])
        spots.append({"kind": "rest", "a": a, "d": d, "ch": r["chain"], "rs": r["res"],
                      "rn": r["resname"], "num": r["res"], "lr": 18.0})
    spots.sort(key=lambda s: s["a"])
    # far end of the scale: cut at the 92nd percentile so one far-away residue cannot squash the rest
    ds = [s["d"] for s in spots] or [0.0]
    dmax = float(np.percentile(ds, 92)) if len(ds) > 3 else max(ds)
    dmax = max(dmax, 1e-6)
    def _rlimits(a, lr):
        c, s = math.cos(a), math.sin(a)
        rmax = 1.0 / (math.hypot(c / R2[0], s / R2[1]) or 1.0) - lr - 6   # keep the label on the canvas
        rmin = math.hypot(hx * c, hy * s) + lr + 8                        # keep it off the ligand drawing
        return rmin, max(rmax, rmin + 1.0)
    for s in spots:
        lo, hi = _rlimits(s["a"], s["lr"])
        s["lo"], s["hi"] = lo, hi
        s["r"] = lo + (min(s["d"], dmax) / dmax) * (hi - lo)               # true distance, scaled to fit
        s["x"] = W / 2 + s["r"] * math.cos(s["a"]); s["y"] = H / 2 + s["r"] * math.sin(s["a"])
    # ---- labels must not touch: nudge the angles apart first, then push any pair that still overlaps
    minsep = _minsep([_res_label(s["rn"], s["num"], s["ch"]) for s in spots],
                     R2[0], circle=31.0)
    for s, a in zip(spots, _relax([s["a"] for s in spots], minsep)):
        if abs(a - s["a"]) > 1e-9:
            s["a"] = a
            s["x"] = W / 2 + s["r"] * math.cos(a); s["y"] = H / 2 + s["r"] * math.sin(a)
    atoms_px = np.array([[px[i].x, px[i].y] for i in range(len(px))], float)
    def place(s, rad, ang):
        s["r"] = min(max(rad, s["lo"]), s["hi"]); s["a"] = ang
        s["x"] = W / 2 + s["r"] * math.cos(ang); s["y"] = H / 2 + s["r"] * math.sin(ang)
    def clear_ligand(s):
        # the drawn ligand is not a circle, so measure the real gap to its atoms and push the label out
        # until it clears them: this is what keeps a label off the molecule itself
        for _ in range(60):
            gap = float(np.min(np.hypot(atoms_px[:, 0] - s["x"], atoms_px[:, 1] - s["y"])))
            if gap >= s["lr"] + 18: return
            if s["r"] >= s["hi"] - 0.5: return
            place(s, s["r"] + max(4.0, s["lr"] + 18 - gap), s["a"])
    for _ in range(200):
        moved = False
        for s in spots:                       # nothing on top of the molecule
            before = (s["x"], s["y"])
            clear_ligand(s)
            if (s["x"], s["y"]) != before: moved = True
        for i in range(len(spots)):           # nothing on top of another label
            for j in range(i + 1, len(spots)):
                p, q = spots[i], spots[j]
                need = (p["lr"] + q["lr"]) + 6.0
                dx, dy = q["x"] - p["x"], q["y"] - p["y"]
                dist = math.hypot(dx, dy) or 1e-6
                if dist >= need: continue
                ux, uy = dx / dist, dy / dist
                push = (need - dist) / 2.0 + 0.5
                for t, sgn in ((p, -1.0), (q, 1.0)):
                    place(t, t["r"], math.atan2(t["y"] + sgn * push * uy - H / 2,
                                              t["x"] + sgn * push * ux - W / 2))
                moved = True
        if not moved: break
    body = []
    for s in spots:
        if s["kind"] != "inter": continue
        cx, cy = s["x"], s["y"]; ch, rs, its, best0 = s["ch"], s["rs"], s["its"], s["best"]
        kinds = sorted({i["type"] for i in its}, key=lambda t: list(COLORS).index(t))
        rn = s["rn"]; label = _res_label(rn, s["num"], ch)
        for ki, kind in enumerate(kinds):
            ii = [i for i in its if i["type"] == kind]; best = min(ii, key=lambda i: i["dist"])
            p = px[best["lig_atom"]]
            vx, vy = cx - p.x, cy - p.y; ln = math.hypot(vx, vy) or 1.0
            ox = -vy / ln * 3.5 * (ki - (len(kinds) - 1) / 2); oy = vx / ln * 3.5 * (ki - (len(kinds) - 1) / 2)
            dash = ' stroke-dasharray="6,4"' if kind in ("hbond", "pi") else ' stroke-dasharray="2,3"' if kind == "hydrophobic" else ""
            body.append(f'<line x1="{p.x+ox:.1f}" y1="{p.y+oy:.1f}" x2="{cx+ox:.1f}" y2="{cy+oy:.1f}" stroke="{COLORS[kind]}" stroke-width="2.2"{dash} opacity="0.9"/>')
            if kind in ("hbond", "ionic"):
                mx, my = (p.x + cx) / 2, (p.y + cy) / 2
                body.append(f'<text x="{mx:.1f}" y="{my-3:.1f}" font-size="11" fill="{COLORS[kind]}" text-anchor="middle" font-family="Arial">{best["dist"]:.1f}</text>')
        body.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="31" fill="{_rescolor(rn)}" stroke="#555" stroke-width="1.2"/>')
        body.append(f'<text x="{cx:.1f}" y="{cy+4:.1f}" font-size="12.5" font-weight="bold" text-anchor="middle" fill="#222" font-family="Arial" stroke="#fff" stroke-width="3" paint-order="stroke">{label}</text>')
    # ---- the rest of the pocket: same geometry-driven placement, drawn smaller and dashed
    for s in spots:
        if s["kind"] != "rest": continue
        cx, cy = s["x"], s["y"]
        body.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="18" fill="{_rescolor(s["rn"])}" fill-opacity="0.45" stroke="#8d97ab" stroke-width="0.9" stroke-dasharray="3,2"/>')
        body.append(f'<text x="{cx:.1f}" y="{cy+3.4:.1f}" font-size="9.5" text-anchor="middle" fill="#3a3f4b" font-family="Arial" stroke="#fff" stroke-width="2.6" paint-order="stroke">{_res_label(s["rn"], s["num"], s["ch"])}</text>')
    # ---- legend
    leg = [f'<text x="14" y="24" font-size="14" font-weight="bold" font-family="Arial" fill="#222">{title}</text>']
    present = [k for k in COLORS if any(i["type"] == k for i in inter)]
    rows = [("line", k) for k in present] + ([("dash", "pocket")] if rest else [])
    for q, (kind, k) in enumerate(rows):
        yy = H - 18 - 19 * (len(rows) - 1 - q)
        if kind == "line":
            leg.append(f'<line x1="14" y1="{yy-4}" x2="48" y2="{yy-4}" stroke="{COLORS[k]}" stroke-width="2.4"/><text x="56" y="{yy}" font-size="12" font-family="Arial" fill="#222">{LABELS[k]}</text>')
        else:
            leg.append(f'<circle cx="31" cy="{yy-4}" r="8" fill="#dfe4ee" stroke="#8d97ab" stroke-dasharray="3,2"/><text x="56" y="{yy}" font-size="12" font-family="Arial" fill="#222">Other pocket residue (within 5.5 A, no interaction detected)</text>')
    svg = svg.replace("</svg>", "".join(body + leg) + "</svg>")
    return svg, inter
