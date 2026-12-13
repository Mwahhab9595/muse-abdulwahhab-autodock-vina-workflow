#!/usr/bin/env python3
"""Local server for Abdulwahhab Vina Workflow. Listens on 127.0.0.1 only.
Started by app.py (window) or by `python app.py --browser`."""
import csv, hmac, io, json, os, re, secrets, subprocess, sys, threading, time, zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse, parse_qs

FROZEN = bool(getattr(sys, "frozen", False))
HERE = getattr(sys, "_MEIPASS", None) or os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import version
from vina_backend import find_vina, vina_version
DATA = os.path.join(os.path.expanduser("~"), "AbdulwahhabVinaWorkflow")
RUNS = os.path.join(DATA, "runs")
SETTINGS_FILE = os.path.join(DATA, "settings.json")
PORT = int(os.environ.get("AVW_PORT", "8765"))
CSRF_TOKEN = secrets.token_urlsafe(32)  # per-process; embedded in the page, required on every POST
JOBS = {}
EXTERNAL = {}
INT_CACHE = {}
LOCK = threading.Lock()
UPDATE_LOCK = threading.Lock()
UPDATE_PROGRESS = {"stage": "idle", "percent": 0, "downloaded": 0, "total": 0, "speed": 0, "eta": None, "active": False}
_SHUTDOWN_CALLBACK = None
DISPLAY_DEFAULTS = {"pstyle": "cartoon", "pcolor": "element", "pcolor1": "#93a3c9",
                    "lstyle": "sticks", "lcarbon": "green", "lcolormode": "all",
                    "bg": "navy", "bgcolor": "#0a0f1e",
                    "labels": "on", "distlabels": "on", "surftype": "vdw", "surfcolor": "#9fb4ff", "surfbyres": "off", "surfopacity": 38, "showprot": "on", "showlig": "on", "showinter": "on", "showhydrogens": "off",
                    "pocket": 0.0, "cutdepth": 1.5,
                    "viewmode": "all", "showsurf": "on", "cutfront": "on", "wheelmode": "cut",
                    "legend": "on"}
DISPLAY_CHOICES = {"pstyle": ("cartoon", "sticks", "lines", "hidden"),
                   "pcolor": ("element", "residue", "chain", "single"),
                   "lstyle": ("sticks", "ball", "spheres", "lines"),
                   "lcarbon": ("green", "white", "cyan", "magenta", "yellow", "orange", "purple", "blue"),
                   "lcolormode": ("all", "element", "cpk"),
                   "bg": ("navy", "white", "grey", "custom"),
                   "labels": ("on", "off"), "distlabels": ("on", "off"),
                   "showprot": ("on", "off"), "showlig": ("on", "off"), "showinter": ("on", "off"),
                   "showhydrogens": ("on", "off"), "viewmode": ("all", "ligand", "pocket"),
                   "showsurf": ("on", "off"), "cutfront": ("on", "off"), "wheelmode": ("cut", "zoom"),
                   "legend": ("on", "off")}
THEMES = ("dark", "light")
DIAGRAM_PRESETS = ("journal", "calm", "navy_gold", "sage", "slate_plum", "publication", "midnight_teal", "custom")
DIAGRAM_COLOR_KEYS = ("col_bg", "col_circle_hydrophobic", "col_circle_polar", "col_circle_positive",
                      "col_circle_negative", "col_circle_pocket", "col_circle_border",
                      "col_hbond", "col_hydrophobic", "col_ionic", "col_pi")
DIAGRAM_DEFAULTS = {"style": "journal", "preset": "journal", "rescolor": "inter", "bg": "light", "font": 1.0, "rest": "on", "distlabels": "off",
                    "labelfont": 1.0, "labelbold": "on", "labelformat": "upper", "labelchain": "on", "circlesize": 1.0,
                    "linewidth": 2.0, "distfont": 1.0, "distweight": 600,
                    "distcolormode": "auto", "distcolorvalue": "#12233f",
                    "labelcolormode": "auto", "labelcolorvalue": "#12233f",
                    "col_bg": "#ffffff", "col_circle_hydrophobic": "#a9df9b", "col_circle_polar": "#f4a9c8",
                    "col_circle_positive": "#b678e8", "col_circle_negative": "#f28bbd",
                    "col_circle_pocket": "#b7e6a8", "col_circle_border": "#7ab648",
                    "col_hbond": "#35d435", "col_hydrophobic": "#a9df9b", "col_ionic": "#b678e8", "col_pi": "#f28bbd"}
RADAR_DEFAULTS = {"fill": "#2a9db8", "fillopacity": 20, "line": "#2a9db8", "linewidth": 2.0,
                  "grid": "#64748b", "optimal": "#34d399", "optimalopacity": 10,
                  "text": "#dbe4ff", "fontsize": 8.5, "fontweight": 600, "size": 220,
                  "showvalues": "off", "bg": "#101a35"}
def clean_radar(v):
    if not isinstance(v, dict): raise ValueError("Radar settings must be named values")
    out=dict(RADAR_DEFAULTS)
    for k,val in v.items():
        if k not in RADAR_DEFAULTS: continue
        if k in ("fill","line","grid","optimal","text","bg"):
            x=str(val).strip().lower()
            if re.fullmatch(r"#[0-9a-f]{6}",x): out[k]=x
            elif re.fullmatch(r"#[0-9a-f]{3}",x): out[k]="#"+''.join(c*2 for c in x[1:])
        elif k=="showvalues": out[k]="on" if str(val)=="on" else "off"
        elif k in ("fillopacity","optimalopacity"):
            try: out[k]=max(0,min(100,int(float(val))))
            except Exception: pass
        elif k=="fontweight":
            try: out[k]=max(300,min(900,int(float(val))))
            except Exception: pass
        elif k=="size":
            try: out[k]=max(160,min(420,int(float(val))))
            except Exception: pass
        else:
            try: out[k]=max(0.5,min(6.0,float(val))) if k=="linewidth" else max(6.0,min(20.0,float(val)))
            except Exception: pass
    return out
DEFAULTS = {"exhaustiveness": 8, "num_poses": 10, "seed": 42, "cpu": 0, "scoring": "vina", "energy_range": 3.0,
            "min_rmsd": 1.0, "padding": 5.0, "min_box": 20.0, "max_box": 40.0, "rmsd_cutoff": 2.0, "ph": 7.4,
            "vina_path": "", "keep_waters": 0, "keep_metals": 0, "ligand_ph": 0, "enumerate_tautomers": 0, "enumerate_stereoisomers": 0, "theme": "dark", "display": dict(DISPLAY_DEFAULTS), "diagram": dict(DIAGRAM_DEFAULTS), "radar": dict(RADAR_DEFAULTS)}
LIMITS = {"exhaustiveness": (1, 128), "num_poses": (1, 20), "seed": (0, 2**31 - 1), "cpu": (0, 256),
          "energy_range": (0.5, 10), "min_rmsd": (0, 5), "padding": (0, 15), "min_box": (10, 60),
          "max_box": (20, 60), "rmsd_cutoff": (0.5, 5), "ph": (4, 10), "keep_waters": (0, 1), "keep_metals": (0, 1), "ligand_ph": (0, 10), "enumerate_tautomers": (0, 1), "enumerate_stereoisomers": (0, 1)}

def clean_diagram(v):
    """Validate the 2D diagram settings; anything unknown or out of range falls back to the default."""
    if not isinstance(v, dict): raise ValueError("Diagram settings must be a set of named values")
    out = dict(DIAGRAM_DEFAULTS)
    for k, val in v.items():
        if k not in DIAGRAM_DEFAULTS: continue
        if k in DIAGRAM_COLOR_KEYS:
            s = str(val).strip().lower()
            if re.fullmatch(r"#[0-9a-f]{6}", s): out[k] = s
            elif re.fullmatch(r"#[0-9a-f]{3}", s): out[k] = "#" + "".join(c * 2 for c in s[1:])
            continue
        if k == "style":
            out[k] = "classic" if str(val) == "classic" else "journal"; continue
        if k == "preset":
            out[k] = str(val) if str(val) in DIAGRAM_PRESETS else "journal"; continue
        if k == "font":
            try: out[k] = max(0.7, min(1.6, float(val)))
            except (TypeError, ValueError): pass
            continue
        if k == "labelfont":
            try: out[k] = max(0.6, min(1.8, float(val)))
            except (TypeError, ValueError): pass
            continue
        if k == "circlesize":
            try: out[k] = max(0.5, min(2.2, float(val)))
            except (TypeError, ValueError): pass
            continue
        if k == "linewidth":
            try: out[k] = max(0.5, min(6.0, float(val)))
            except (TypeError, ValueError): pass
            continue
        if k == "distfont":
            try: out[k] = max(0.6, min(2.0, float(val)))
            except (TypeError, ValueError): pass
            continue
        if k == "distweight":
            try: out[k] = max(300, min(900, int(float(val))))
            except (TypeError, ValueError): pass
            continue
        if k == "distcolormode": out[k] = "custom" if str(val) == "custom" else "auto"; continue
        if k == "distcolorvalue":
            s = str(val).strip().lower()
            if re.fullmatch(r"#[0-9a-f]{6}", s): out[k] = s
            elif re.fullmatch(r"#[0-9a-f]{3}", s): out[k] = "#" + "".join(c * 2 for c in s[1:])
            continue
        if k in ("labelbold", "labelchain"): out[k] = "off" if str(val) == "off" else "on"; continue
        if k == "labelformat":
            out[k] = str(val) if str(val) in ("title", "upper", "one") else "title"; continue
        if k == "labelcolormode": out[k] = "custom" if str(val) == "custom" else "auto"; continue
        if k == "labelcolorvalue":
            s = str(val).strip().lower()
            if re.fullmatch(r"#[0-9a-f]{6}", s): out[k] = s
            elif re.fullmatch(r"#[0-9a-f]{3}", s): out[k] = "#" + "".join(c * 2 for c in s[1:])
            continue
        if k == "bg": out[k] = "dark" if str(val) == "dark" else "light"; continue
        if k == "surftype": out[k] = str(val) if str(val) in ("vdw", "ms", "sas", "ses") else "vdw"; continue
        if k == "surfbyres": out[k] = "on" if str(val) == "on" else "off"; continue
        if k == "surfcolor":
            s2 = str(val).strip()
            if len(s2) in (4, 7) and s2.startswith("#"):
                try: int(s2[1:], 16); out[k] = s2
                except ValueError: pass
            continue
        if k == "rescolor": out[k] = "inter" if str(val) == "inter" else ("mono" if str(val) == "mono" else "type"); continue
        if k in ("rest", "distlabels"): out[k] = "off" if str(val) == "off" else "on"; continue
    return out


DISPLAY_PROBLEMS = []


def clean_display(v, problems=None, base=None):
    """Validate the 3D display settings. A value that is unknown, out of range or the wrong shape
    keeps its default and is added to `problems`, so one bad value can no longer throw away every
    other display setting the user chose."""
    if not isinstance(v, dict):
        if problems is not None: problems.append("The display settings in the settings file are not a set of named values.")
        return dict(base or DISPLAY_DEFAULTS)
    # Start from what is already stored (or the defaults), so a save that carries only a few keys
    # cannot quietly reset every other display setting.
    out = dict(base or DISPLAY_DEFAULTS)
    for k, val in v.items():
        if k not in DISPLAY_DEFAULTS: continue
        try:
            if k in DISPLAY_CHOICES:
                if val not in DISPLAY_CHOICES[k]:
                    raise ValueError("Display setting '%s' must be one of: %s" % (k, ", ".join(DISPLAY_CHOICES[k])))
                out[k] = val
            elif k in ("pcolor1", "bgcolor", "surfcolor"):
                c = str(val).strip().lower()
                if not re.match(r"^#[0-9a-f]{6}$", c):
                    raise ValueError("Display setting '%s' must be a colour like #93a3c9" % k)
                out[k] = c
            elif k == "surfopacity":
                try: n = int(float(val))
                except Exception: raise ValueError("Display setting 'surfopacity' must be a number")
                out[k] = max(10, min(100, n))
            elif k == "pocket":
                # 0 = draw only the residues that touch the ligand (the look before 1.4.0); otherwise the
                # distance in A around the ligand that a residue may sit and still be drawn.
                try: n = float(val)
                except Exception: raise ValueError("Display setting 'pocket' must be a number")
                n = max(0.0, min(15.0, n))
                out[k] = 0.0 if n < 3.5 else round(n, 1)
            elif k == "cutdepth":
                try: n = float(val)
                except Exception: raise ValueError("Display setting 'cutdepth' must be a number")
                out[k] = round(max(0.0, min(30.0, n)), 1)
        except ValueError as e:
            if problems is not None: problems.append(str(e))
    return out


def load_settings():
    s = dict(DEFAULTS)
    try: s.update(json.load(open(SETTINGS_FILE, encoding="utf-8")))
    except Exception: pass
    del DISPLAY_PROBLEMS[:]
    s["display"] = clean_display(s.get("display") or {}, DISPLAY_PROBLEMS)
    try: s["diagram"] = clean_diagram(s.get("diagram") or {})
    except Exception: s["diagram"] = dict(DIAGRAM_DEFAULTS)
    try: s["radar"] = clean_radar(s.get("radar") or {})
    except Exception: s["radar"] = dict(RADAR_DEFAULTS)
    # 1.7.0: the pocket surface used to be opaque, which buried the ligand. Once, move an older
    # settings file to the new see-through defaults so upgrading actually shows the whole ligand.
    try: ver = float(s.get("settings_version") or 0)
    except Exception: ver = 0.0
    if ver < 1.7:
        s["display"]["surfopacity"] = DISPLAY_DEFAULTS["surfopacity"]
        s["display"]["cutdepth"] = DISPLAY_DEFAULTS["cutdepth"]
        s["settings_version"] = 1.7
    if ver < 1.94:
        # Replace only the old untouched garish interaction palette; a user's own colours stay.
        old = {"col_hbond": "#0f8a46", "col_hydrophobic": "#c9720a",
               "col_ionic": "#cf2f2f", "col_pi": "#6d3fc9"}
        if all(str(s["diagram"].get(k, "")).lower() == v for k, v in old.items()):
            for k in old: s["diagram"][k] = DIAGRAM_DEFAULTS[k]
        s["settings_version"] = 1.94
    if ver < 2.01:
        # One compound, journal-panel 2D look (small two-line residue circles,
        # interaction colours, legend below) becomes the default once.
        for k in ("style", "preset", "rescolor", "bg", "rest", "distlabels", "labelformat"):
            s["diagram"][k] = DIAGRAM_DEFAULTS[k]
        for k in DIAGRAM_COLOR_KEYS: s["diagram"][k] = DIAGRAM_DEFAULTS[k]
        s["settings_version"] = 2.01
    if s.get("theme") not in THEMES: s["theme"] = "dark"
    return s

def save_settings(p):
    s = load_settings()
    for k, d in DEFAULTS.items():
        if k not in p: continue
        v = p[k]
        if k == "display":
            del DISPLAY_PROBLEMS[:]
            s[k] = clean_display(v, DISPLAY_PROBLEMS, base=s.get("display")); continue
        if k == "diagram":
            s[k] = clean_diagram(v); continue
        if k == "radar":
            s[k] = clean_radar(v); continue
        if k == "theme":
            t = str(v).strip().lower()
            if t not in THEMES: raise ValueError("The theme must be dark or light")
            s[k] = t; continue
        if k in ("scoring",):
            if v not in ("vina", "vinardo"): raise ValueError("Scoring function must be vina or vinardo")
            s[k] = v
        elif k == "vina_path":
            v = str(v or "").strip()
            if v:
                # Only a real Vina executable may be configured: an existing file whose
                # name contains "vina", with no shell metacharacters. This stops the
                # settings endpoint being abused to point the engine at arbitrary programs.
                if any(c in v for c in ';&|<>$`\"\'\n\r'): raise ValueError("The Vina program path contains characters that are not allowed")
                if not os.path.isfile(v): raise ValueError("The Vina program path you entered does not exist")
                if "vina" not in os.path.basename(v).lower(): raise ValueError("The Vina program path must point to a Vina executable (its file name must contain 'vina')")
                if os.name != "nt" and not os.access(v, os.X_OK): raise ValueError("The Vina program file is not executable")
            s[k] = v
        else:
            try: v = type(d)(float(v)) if isinstance(d, float) else int(float(v))
            except Exception: raise ValueError(f"Setting '{k}' must be a number")
            lo, hi = LIMITS[k]
            if not lo <= v <= hi: raise ValueError(f"Setting '{k}' must be between {lo} and {hi}")
            s[k] = v
    os.makedirs(DATA, exist_ok=True)
    json.dump(s, open(SETTINGS_FILE, "w", encoding="utf-8"), indent=2)
    return s

def active_job():
    return next((j for j in JOBS.values() if j["state"] in ("running", "stopping")), None)

# ------------------------------------------------------------------ friendly errors
def friendly(code_text):
    t = code_text or ""
    rules = [
        (r"Vina program not found", "The Vina docking program was not found. Reinstall the app, or set its path in Settings."),
        (r"Vina failed", "Vina stopped with an error. The most common cause is a box that does not touch the protein or is too small. Check the box in step 2 and try again."),
        (r"protocol not validated", "Validation failed: the program could not put the known ligand back in its crystal position (RMSD above the limit). The results would not be trustworthy, so docking was stopped. Check the box and the chain choice, or tick 'Continue anyway (exploratory)' if you only want a rough look."),
        (r"box of .* exceeds|needs a box of", "The binding site is larger than the maximum box size. Choose a smaller site, select fewer residues, or raise the maximum box in Settings."),
        (r"no pocket found", "No binding pocket was found in this structure. Choose a structure that has a ligand, or draw the box by hand."),
        (r"None of the selected residues", "The residues you clicked are not in the selected chains. Select the chain that contains them."),
        (r"box centre/size must be", "The box numbers are not valid. Enter three numbers for the centre and three for the size, for example -1.8, 14.3, 16.7."),
        (r"Could not download", "The structure could not be downloaded from the PDB. Check the internet connection or upload the .pdb file."),
        (r"bad SMILES|embed failed", "One compound could not be read or converted to 3D. Check its SMILES or structure file."),
        (r"output directory", "The output folder is not empty. Start a new run."),
        (r"Traceback", "An unexpected error happened. Open the details below and send them to your instructor."),
    ]
    for pat, msg in rules:
        if re.search(pat, t): return msg
    return None

# ------------------------------------------------------------------ structure
PDB_CACHE = {}
def fetch_pdb_text(pdb, pdb_text):
    if (pdb_text or "").strip(): return pdb_text, "uploaded PDB file"
    pdb = (pdb or "").strip()
    if pdb.lower() == "example":
        return open(os.path.join(HERE, "examples", "3PTB.pdb"), encoding="utf-8").read(), "3PTB"
    if not re.fullmatch(r"[A-Za-z0-9]{4}", pdb):
        raise ValueError("Enter a 4-character PDB ID (for example 3PTB) or upload a .pdb file")
    pdb = pdb.upper()
    if pdb not in PDB_CACHE:
        import urllib.request
        try: PDB_CACHE[pdb] = urllib.request.urlopen(f"https://files.rcsb.org/download/{pdb}.pdb", timeout=60).read().decode()
        except Exception as e:
            raise ValueError(f"Could not download {pdb} from the PDB ({e}). Check the PDB ID and the internet connection, or upload the .pdb file")
    return PDB_CACHE[pdb], pdb

def inspect_structure(pdb, pdb_text):
    import numpy as np
    from scipy.spatial import cKDTree
    import avw_analysis as A
    text, label = fetch_pdb_text(pdb, pdb_text)
    chains, atoms, hets = {}, [], {}
    for l in text.splitlines():
        if l.startswith("ENDMDL"): break
        if len(l) < 54: continue
        if l.startswith("ATOM") and l[16] in " A":
            c = l[21]; d = chains.setdefault(c, {"residues": set(), "atoms": 0}); d["residues"].add(l[22:27]); d["atoms"] += 1
            atoms.append((c, l[22:26].strip(), [float(l[30:38]), float(l[38:46]), float(l[46:54])]))
        elif l.startswith("HETATM") and l[16] in " A":
            r = l[17:20].strip()
            if r in A.NOT_LIGAND or l[76:78].strip() == "H": continue
            hets.setdefault((r, l[21], l[22:26].strip()), []).append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    if not chains: raise ValueError("No protein atoms were found in this structure. Is this a protein PDB file?")
    xyz = np.array([a[2] for a in atoms]); tree = cKDTree(xyz)
    ligs = []
    for (r, c, n), pts in hets.items():
        if len(pts) < 6: continue
        touch = {}
        for p in pts:
            for j in tree.query_ball_point(p, 4.0): touch.setdefault(atoms[j][0], set()).add(atoms[j][1])
        ligs.append({"res": r, "chain": c, "num": n, "heavy_atoms": len(pts), "contacts": {k: len(v) for k, v in sorted(touch.items())}})
    ligs.sort(key=lambda x: -x["heavy_atoms"])
    title = " ".join(l[10:].strip() for l in text.splitlines() if l.startswith("TITLE"))[:160]
    info = {"label": label, "title": title,
            "chains": [{"id": k, "residues": len(v["residues"]), "atoms": v["atoms"]} for k, v in sorted(chains.items())],
            "ligands": ligs[:12]}
    info["suggestion"] = A.suggest_chains(info, text)
    return info

AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
       "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
       "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O", "MSE": "M"}


def seq_of(text, keep):
    """One strip per chain for the sequence viewer: residue number, one-letter code, and whether the
    residue came from a HETATM record (a non-standard residue such as a modified one)."""
    seen, order = set(), []
    for l in text.splitlines():
        if l.startswith("ENDMDL"): break
        if len(l) < 27 or l[:6] not in ("ATOM  ", "HETATM"): continue
        if l[16] not in " A" or l[21] not in keep: continue
        try: n = int(l[22:26])
        except Exception: continue
        k = (l[21], n)
        if k in seen: continue
        seen.add(k); order.append((l[21], n, l[17:20].strip(), l.startswith("HETATM")))
    chains = {}
    for ch, n, name, het in order:
        chains.setdefault(ch, []).append({"n": n, "aa": AA3.get(name, "X"), "het": het})
    return [{"chain": c, "residues": v} for c, v in chains.items()]


def filter_chains(text, keep, het=True):
    out = []
    for l in text.splitlines():
        if l.startswith("ENDMDL"): break
        if len(l) > 21 and l[21] in keep:
            if l.startswith("ATOM"): out.append(l)
            elif het and l.startswith("HETATM"): out.append(l)  # dockflow decides which het groups enter prep
    return "\n".join(out) + "\nEND\n"

def prot_lines_for(p):
    text, _ = fetch_pdb_text(p.get("pdb"), p.get("pdb_text"))
    keep = set(p.get("chains") or [])
    if not keep: raise ValueError("Choose the protein chain(s) first (step 1)")
    lines = [l for l in filter_chains(text, keep, het=False).splitlines() if l.startswith("ATOM") and l[16] in " A"]
    if not lines: raise ValueError("The selected chains contain no protein atoms")
    return text, lines

WATER_CODES = ("HOH", "WAT", "DOD", "H2O")
_POCKET_CACHE = {}


def _cache_key(p, lines):
    """A structure and a chain set identify a pocket search. The text hash keeps two different uploaded
    files apart without hashing the whole file on every switch."""
    return (str(p.get("pdb") or "").upper(), tuple(sorted(set(p.get("chains") or []))),
            len(lines), hash(tuple(lines[:40])))


def api_pockets(p):
    """Pocket detection, computed once per structure and chain set. Every pocket carries the box it would
    give, so the page can switch pockets without asking the engine again."""
    import numpy as np, dockflow as D
    text, lines = prot_lines_for(p)
    st = load_settings(); pad = float(p.get("padding") or st["padding"])
    key = _cache_key(p, lines)
    if key in _POCKET_CACHE: return _POCKET_CACHE[key]
    coords = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines])
    raw_pk = D.find_pockets(coords)
    out = []
    for i, q in enumerate(raw_pk):
        pts = q["points"]
        ext = pts.max(0) - pts.min(0)
        res = D.lining_residues(lines, pts, 4.5)
        center, size, raw = D.box_from_points(pts, pad, st["min_box"])
        step = max(1, int(len(pts) / 240))
        out.append({"rank": i + 1, "points": int(q["n_points"]),
                    "volume_A3": int(round(q["n_points"] * 1.5 ** 3)),
                    "center": [round(float(x), 2) for x in q["center"]],
                    "extent": [round(float(x), 1) for x in ext],
                    "residues": res[:40], "n_residues": len(res),
                    "cloud": [[round(float(x), 2) for x in pts[j]] for j in range(0, len(pts), step)],
                    "box": {"center": [round(float(x), 2) for x in center],
                            "size": [round(float(x), 1) for x in size],
                            "raw": [round(float(x), 1) for x in raw]}})
    res = {"pockets": out, "max_box": st["max_box"]}
    _POCKET_CACHE.clear(); _POCKET_CACHE[key] = res
    return res


def _het_groups(text, keep):
    """(code, chain, residue number) -> the heavy-atom coordinates of that copy."""
    g = {}
    for l in text.splitlines():
        if l.startswith("ENDMDL"): break
        if l.startswith("HETATM") and l[16] in " A" and l[21] in keep and l[76:78].strip() != "H":
            g.setdefault((l[17:20].strip(), l[21], l[22:26].strip()), []).append(
                [float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return g


def _peptide_context(chain, num, resnum_of_chain):
    """A het group that sits next to the residues of its own chain is part of a peptide there. Returns the
    contiguous run of residue numbers around it so the box can cover the whole peptide, not one residue."""
    try: n = int(num)
    except Exception: return None
    nums = resnum_of_chain.get(chain) or set()
    if not nums or not any(abs(m - n) <= 3 for m in nums): return None
    s = set(nums) | {n}
    run = [n]
    k = n - 1
    while k in s: run.insert(0, k); k -= 1
    k = n + 1
    while k in s: run.append(k); k += 1
    if len(run) < 3 or len(run) > 80: return None
    return {"chain": chain, "residues": run, "n": len(run)}


def api_ligands(p):
    """Every het group in the chosen chains, grouped by code, with what the box needs per copy. Nothing
    here knows about a particular protein or ligand code: water and single-atom ions are recognised by
    composition, and a het group inside a short chain of residues is offered together with that chain."""
    import numpy as np
    from scipy.spatial import cKDTree
    text, _ = prot_lines_for(p)
    keep = set(p.get("chains") or [])
    st = load_settings()
    groups = _het_groups(text, keep)
    prot, xyz = [], []
    for l in text.splitlines():
        if l.startswith("ENDMDL"): break
        if l.startswith("ATOM") and l[16] in " A" and l[21] in keep:
            prot.append((l[21], int(l[22:26])))
            xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    tree = cKDTree(np.array(xyz)) if xyz else None
    resnum_of_chain = {}
    for c, n in prot: resnum_of_chain.setdefault(c, set()).add(n)
    codes = {}
    for (res, ch, num), pts in groups.items():
        arr = np.array(pts)
        copy = {"chain": ch, "num": num, "atoms": len(pts),
                "center": [round(float(x), 2) for x in arr.mean(0)],
                "size": [round(float(x), 1) for x in (arr.max(0) - arr.min(0))], "contacts": 0}
        if tree is not None:
            touch = set()
            for q in arr:
                for j in tree.query_ball_point(q, 4.0): touch.add(prot[j])
            copy["contacts"] = len(touch)
        codes.setdefault(res, []).append(copy)
    out = []
    for res, copies in codes.items():
        copies.sort(key=lambda c: -c["atoms"])
        cen = np.array([c["center"] for c in copies])
        spread = 0.0
        if len(copies) > 1:
            spread = float(np.linalg.norm(cen[:, None, :] - cen[None, :, :], axis=2).max())
        allpts = np.vstack([np.array(groups[(res, c["chain"], c["num"])]) for c in copies])
        kind = "water" if res in WATER_CODES else ("ion" if max(c["atoms"] for c in copies) <= 2 else "ligand")
        out.append({"res": res, "n_copies": len(copies), "atoms": int(sum(c["atoms"] for c in copies)),
                    "copies": copies, "spread": round(spread, 1),
                    "agg_size": [round(float(x), 1) for x in (allpts.max(0) - allpts.min(0))],
                    "kind": kind,
                    "peptide": _peptide_context(copies[0]["chain"], copies[0]["num"], resnum_of_chain)})
    order = {"ligand": 0, "ion": 1, "water": 2}
    out.sort(key=lambda c: (order[c["kind"]], -c["atoms"], c["res"]))
    return {"codes": out[:80], "max_box": st["max_box"], "padding": st["padding"]}

def api_box(p):
    import numpy as np, dockflow as D
    text, lines = prot_lines_for(p)
    st = load_settings(); pad = float(p.get("padding") or st["padding"])
    m = p.get("method"); note = None
    used = None
    if m == "cocrystal":
        lig = (p.get("ligand_id") or "").strip(); keep = set(p.get("chains") or [])
        cands = [(k, v) for k, v in _het_groups(text, keep).items() if k[0] == lig]
        if not cands: raise ValueError(f"Ligand {lig or '(none)'} was not found in the selected chain(s)")
        want = (p.get("ligand_copy") or "").strip()
        if want:
            wc, wn = (want.split(":", 1) + [""])[:2]
            match = [c for c in cands if c[0][1] == wc.strip() and c[0][2] == wn.strip()]
            if not match:
                raise ValueError("Copy %s of %s was not found in the selected chain(s)" % (want, lig))
            pick = match[0]
        else:
            # the same rule the engine uses: the copy with the most heavy atoms, never every copy at once
            pick = max(cands, key=lambda c: len(c[1]))
        pts = np.array(pick[1])
        c, s, raw = D.box_from_points(pts, pad, st["min_box"])
        used = {"chain": pick[0][1], "num": pick[0][2], "copies": len(cands)}
    elif m == "residues":
        pts = D.residue_coords(lines, p.get("residues") or [])
        c, s, raw = D.box_from_points(pts, pad, st["min_box"])
    elif m == "pocket":
        pk = api_pockets(p)["pockets"]
        i = int(p.get("pocket_index") or 1)
        if i < 1 or i > len(pk): raise ValueError("That pocket does not exist")
        b = pk[i - 1]["box"]
        c = np.array(b["center"]); s = np.array(b["size"]); raw = np.array(b["raw"])
    elif m == "manual":
        try:
            c = np.array([float(x) for x in p["center"]]); s = np.array([float(x) for x in p["size"]]); raw = s
            assert len(c) == 3 and len(s) == 3 and (s > 0).all()
        except Exception: raise ValueError("Enter three numbers for the centre and three positive numbers for the size")
    else: raise ValueError("Unknown box method")
    if (raw > st["max_box"]).any() and m != "manual":
        note = f"This site needs a box of {', '.join(f'{x:.0f}' for x in raw)} A, above the maximum ({st['max_box']:.0f} A). Choose fewer residues or raise the limit in Settings."
    if m == "manual" and (s > 60).any(): raise ValueError("A manual box larger than 60 A is not allowed")
    return {"center": [round(float(x), 2) for x in c], "size": [round(float(x), 1) for x in s],
            "note": note, "copy": used}

# ------------------------------------------------------------------ jobs
def engine_cmd():
    if FROZEN: return [sys.executable, "--engine"]
    return [sys.executable, "-u", os.path.join(HERE, "app.py"), "--engine"]

def start_job(p):
    st = load_settings()
    comps = p.get("compounds") or []
    for c in comps:
        if c.get("level") == "reject": raise ValueError(f"'{c.get('name')}' was rejected by the input checks and cannot be docked")
        if c.get("level") == "warn" and not c.get("accepted"):
            raise ValueError(f"'{c.get('name')}' has input warnings that you have not accepted. Review its structure, then accept or remove it")
    rows = [(str(c.get("name", "")).strip(), str(c.get("smiles", "")).strip()) for c in comps if c.get("smiles")]
    rows = [r for r in rows if r[0] and r[1]]
    if not rows: raise ValueError("The compound list is empty. Add at least one compound in step 2 first")
    if len(rows) > 200: raise ValueError("Maximum 200 compounds per run")
    if not (st["vina_path"] or find_vina()): raise ValueError("The Vina docking program was not found. Reinstall the app or set its path in Settings")
    pdb = (p.get("pdb") or "").strip()
    text, label = fetch_pdb_text(pdb, p.get("pdb_text"))
    info = inspect_structure(pdb, p.get("pdb_text"))
    ids = [c["id"] for c in info["chains"]]
    keep = [c for c in (p.get("chains") or []) if c in ids]
    if not keep: raise ValueError("Choose which protein chain(s) to use in step 1")
    lig = (p.get("ligand_id") or "").strip()
    if lig:
        if not re.fullmatch(r"[A-Za-z0-9]{1,3}", lig): raise ValueError("Ligand ID is 1-3 letters/digits (for example BEN)")
        if not any(l["res"] == lig and l["chain"] in keep for l in info["ligands"]):
            raise ValueError(f"Ligand {lig} is not found in the selected chain(s) {','.join(keep)}. Pick the chain that carries it or change the Ligand ID")
    jid = time.strftime("%Y%m%d-%H%M%S"); base = os.path.join(RUNS, jid); os.makedirs(base)
    safe = re.sub(r"[^A-Za-z0-9]", "", label)[:8] or "input"
    pf = os.path.join(base, f"{safe}_chain{''.join(keep)}.pdb")
    open(pf, "w", encoding="utf-8").write(filter_chains(text, set(keep), het=True))
    lf = os.path.join(base, "library.csv")
    with open(lf, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["name", "smiles"])
        for r in rows: w.writerow(r)
    out = os.path.join(base, "results")
    with open(os.path.join(base, "input_check.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["name", "smiles", "source", "level", "warnings_accepted_by_user", "warnings", "note"])
        for c in comps:
            w.writerow([c.get("name"), c.get("smiles"), c.get("source", ""), c.get("level", ""), bool(c.get("accepted")),
                        " | ".join(c.get("warnings") or []), c.get("note", "")])
    try:
        import adme as _adme
        _res = _adme.analyse([{"name": n, "smiles": sm} for n, sm in rows])
        with open(os.path.join(base, "adme.csv"), "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=_adme.CSV_FIELDS); w.writeheader()
            for r in _adme.csv_rows(_res): w.writerow(r)
    except Exception as e:
        pass  # ADME export must never block a docking run
    def num(k, cast=float):
        v = p.get(k); return cast(float(v)) if v not in (None, "") else st[k]
    exh = num("exhaustiveness", int)
    if not 1 <= exh <= 128: raise ValueError("Exhaustiveness must be between 1 and 128")
    cmd = engine_cmd() + ["--pdb", pf, "--library", lf, "--out", out, "--exhaustiveness", str(exh),
          "--poses", str(num("num_poses", int)), "--seed", str(num("seed", int)), "--cpu", str(num("cpu", int)),
          "--scoring", p.get("scoring") or st["scoring"], "--energy-range", str(st["energy_range"]),
          "--min-rmsd", str(st["min_rmsd"]), "--padding", str(st["padding"]), "--min-box", str(st["min_box"]),
          "--max-box", str(st["max_box"]), "--rmsd-cutoff", str(st["rmsd_cutoff"]), "--ph", str(st["ph"])]
    if st["vina_path"]: cmd += ["--vina-path", st["vina_path"]]
    if st.get("keep_waters"): cmd.append("--keep-waters")
    if st.get("keep_metals"): cmd.append("--keep-metals")
    if st.get("ligand_ph"): cmd += ["--ligand-ph", str(st["ligand_ph"])]
    if st.get("enumerate_tautomers"): cmd.append("--enumerate-tautomers")
    if st.get("enumerate_stereoisomers"): cmd.append("--enumerate-stereoisomers")
    m = p.get("box_method") or "cocrystal"; boxdesc = ""
    if m == "cocrystal":
        if lig: cmd += ["--ligand-id", lig]
        cp = (p.get("ligand_copy") or "").strip()
        if cp: cmd += ["--ligand-copy", cp]
        boxdesc = "co-crystal ligand"
    elif m == "manual":
        c = p.get("box_center"); s = p.get("box_size")
        cmd += [f"--box-center={','.join(str(float(x)) for x in c)}", f"--box-size={','.join(str(float(x)) for x in s)}"]
        if lig: cmd += ["--ligand-id", lig]
        boxdesc = "manual coordinates"
    elif m == "residues":
        res = [r for r in (p.get("residues") or []) if re.fullmatch(r"[A-Za-z0-9]:-?\d+[A-Za-z]?", r)]
        if not res: raise ValueError("Click at least one residue in the 3D view to build the box")
        cmd += ["--box-residues", ",".join(res)]
        if lig: cmd += ["--ligand-id", lig]
        boxdesc = "selected residues"
    elif m == "pocket":
        cmd += ["--pocket-index", str(int(p.get("pocket_index") or 1))]
        if lig: cmd += ["--ligand-id", lig]
        boxdesc = "detected pocket"
    else: raise ValueError("Unknown box method")
    ref = (p.get("ref_smiles") or "").strip()
    if ref: cmd += ["--ref-smiles", ref, "--ref-name", (p.get("ref_name") or "reference").strip()[:40]]
    if p.get("allow_unvalidated"): cmd.append("--allow-unvalidated")
    job = {"id": jid, "state": "running", "log": [], "total": len(rows), "done": 0, "out": out,
           "target": f"{label} (chains {', '.join(keep)})", "started": time.time(), "code": None, "base": base,
           "selftest": bool(p.get("selftest"))}
    job["log"].append(f"[input] protein chains used (chosen by you): {', '.join(keep)} of {', '.join(ids)}; other chains are removed before preparation")
    job["log"].append(f"[input] box method: {boxdesc}; {len(rows)} compound(s); exhaustiveness {exh}")
    for l_ in info["ligands"]:
        if l_["chain"] in keep:
            out_c = [k for k in l_["contacts"] if k not in keep]
            if out_c: job["log"].append(f"[input] WARNING: ligand {l_['res']} also touches excluded chain(s) {', '.join(out_c)} within 4 A; part of its site is missing from this run")
    JOBS[jid] = job
    threading.Thread(target=run_proc, args=(job, cmd), daemon=True).start()
    return jid

def run_proc(job, cmd):
    try:
        kw = {"creationflags": 0x08000000} if os.name == "nt" else {}
        proc = subprocess.Popen(cmd, cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                encoding="utf-8", errors="replace", **kw)
        job["proc"] = proc
        for line in proc.stdout:
            line = line.rstrip()
            if "[dockflow] docking " in line: job["done"] += 1
            line = line.replace(job["out"], "results").replace(os.path.expanduser("~"), "~")
            if line: job["log"].append(line)
        proc.wait(); job["code"] = proc.returncode
        if job["state"] not in ("cancelled", "stopping"):
            job["state"] = "finished" if proc.returncode == 0 else "failed"
        elif job["state"] == "stopping":
            job["state"] = "stopped" if proc.returncode == 0 else "failed"
    except Exception as e:
        job["log"].append(f"ERROR: {e}"); job["state"] = "failed"
    job["ended"] = time.time()
    try: os.remove(os.path.join(job["out"], ".stop_requested"))     # a hard stop leaves the request behind
    except OSError: pass

def status(jid):
    j = JOBS.get(jid)
    if not j: return None
    fm = friendly("\n".join(j["log"][-60:])) if j["state"] == "failed" else None
    return {"id": jid, "state": j["state"], "log": j["log"][-400:], "total": j["total"],
            "done": min(j["done"], j["total"]), "target": j["target"], "friendly": fm,
            "elapsed": int((j.get("ended") or time.time()) - j["started"])}

def rd(j, n):
    p = os.path.join(j["out"], n)
    return open(p, encoding="utf-8").read() if os.path.exists(p) else None

def results(jid):
    j = JOBS.get(jid)
    if not j: return None
    res = {"restored": bool(j.get("restored")), "run_date": run_date(jid), "validation": None, "ranked": [], "report": "", "unvalidated": False, "selftest": j.get("selftest", False)}
    v = rd(j, "validation.json")
    if v: res["validation"] = json.loads(v)
    c = rd(j, "ranked.csv")
    if c: res["ranked"] = list(csv.DictReader(io.StringIO(c)))
    res["report"] = rd(j, "report.md") or ""
    res["unvalidated"] = os.path.exists(os.path.join(j["out"], "UNVALIDATED.txt"))
    af = os.path.join(j["base"], "adme.csv")
    if os.path.exists(af):
        try: res["adme"] = list(csv.DictReader(open(af, encoding="utf-8")))
        except Exception: res["adme"] = []
    return res

_DIAG_CACHE = {}
_GEOM_KEYS = ("style", "preset", "bg", "font", "rest", "distlabels", "rescolor", "labelfont", "labelbold",
              "labelformat", "labelchain", "labelcolormode", "labelcolorvalue", "circlesize", "linewidth",
              "distfont", "distweight", "distcolormode", "distcolorvalue",
              "hcarbon", "wedges", "drag") + DIAGRAM_COLOR_KEYS


def diagram(jid, comp, pose, opts=None):
    """The 2D diagram. Geometry does not depend on the colours, so a colour change re-uses the last
    picture for the same pose and only swaps the colours: changing a colour can never be slow, and it
    can never fail on a picture that was already drawn."""
    from rdkit import Chem
    import avw_analysis as A
    o = dict(opts or {})
    gkey = (jid, comp, pose) + tuple(str(o.get(k, "")) for k in _GEOM_KEYS)
    want = {k: o.get("col_" + k) for k in A.COLORS}
    hit = _DIAG_CACHE.get(gkey)
    if hit:
        svg, inter, used = hit
        for k, v in want.items():
            if not (isinstance(v, str) and v.startswith("#") and len(v) in (4, 7)): continue
            if used.get(k) and used[k] != v: svg = svg.replace(used[k], v)
            used[k] = v
        return {"svg": svg, "interactions": inter}
    j = JOBS[jid]; store = json.loads(rd(j, "poses.json") or "{}")
    if comp not in store: raise ValueError("Compound not found in this run")
    ent = next((x for x in store[comp] if x["pose"] == pose), None)
    if not ent: raise ValueError("Pose not found")
    mol = Chem.MolFromMolBlock(ent["mol"])
    prot = [l for l in (rd(j, "receptor_used.pdb") or "").splitlines() if l.startswith("ATOM")]
    # the SMILES that was actually docked: the diagram keeps stereo only where this declared it,
    # so a symmetric cage stops getting invented H with wedges (see avw_analysis._declared_stereo_atoms)
    docked_smiles = ""
    for r in csv.DictReader(io.StringIO(rd(j, "ranked.csv") or "")):
        if (r.get("compound") or "") == comp:
            docked_smiles = r.get("smiles") or ""
            break
    svg, inter = A.diagram_svg(mol, prot, f"{comp}, pose {pose}  (Vina {ent['vina']:.2f} kcal/mol)", opts,
                               declared_smiles=docked_smiles)
    used = {}
    for k in A.COLORS:
        v = want.get(k)
        used[k] = v if (isinstance(v, str) and v.startswith("#") and len(v) in (4, 7)) else A.COLORS[k]
    _DIAG_CACHE[gkey] = (svg, inter, used)
    while len(_DIAG_CACHE) > 12: _DIAG_CACHE.pop(next(iter(_DIAG_CACHE)))
    return {"svg": svg, "interactions": inter}

def interactions_table(jid, compound=None, pose=None):
    """Interaction rows. Default: best pose per compound. With compound+pose:
    only that selected pose, so the Table follows pose navigation."""
    from rdkit import Chem
    import avw_analysis as A
    j = JOBS.get(jid)
    if not j: return None
    cache_key=(jid,compound,pose)
    if cache_key in INT_CACHE: return INT_CACHE[cache_key]
    store = json.loads(rd(j, "poses.json") or "{}")
    ranked = list(csv.DictReader(io.StringIO(rd(j, "ranked.csv") or "")))
    prot = [l for l in (rd(j, "receptor_used.pdb") or "").splitlines() if l.startswith("ATOM")]
    chosen = {}
    for r in ranked:
        try: chosen[r["compound"]] = int(float(r["pose"]))
        except Exception: pass
    order = {k: i for i, k in enumerate(A.COLORS)}
    rows = []
    for comp in ([compound] if compound in store else sorted(store)):
        poses = store[comp]
        if not poses: continue
        this_pose = int(pose) if (compound and pose) else chosen.get(comp, poses[0]["pose"])
        ent = next((x for x in poses if x["pose"] == this_pose), poses[0])
        this_pose = ent["pose"]
        mol = Chem.MolFromMolBlock(ent.get("mol") or "")
        if mol is None: continue
        for it in A.detect_interactions(mol, prot):
            rows.append({"compound": comp, "pose": this_pose, "residue": it["res"], "resname": it["resname"],
                         "chain": (it["chain"] or "").strip(), "type": it["type"],
                         "type_label": A.LABELS.get(it["type"], it["type"]),
                         "distance": it["dist"], "ligand_atom": it["lig_atom"]})
    def resnum(x):
        d = re.sub(r"\D", "", x["residue"])
        return int(d) if d else 0
    rows.sort(key=lambda x: (x["compound"], order.get(x["type"], 99), resnum(x)))
    out = {"rows": rows, "count": len(rows), "compounds": [compound] if compound in store else sorted(store),
           "selected_compound": compound, "selected_pose": int(pose) if pose else None,
           "legend": [{"type": k, "label": v, "color": A.COLORS[k]} for k, v in A.LABELS.items()]}
    INT_CACHE[cache_key] = out
    return out

def pose_report(jid, compound=None, pose=None):
    """Run report, headed by the selected pose's own data. Default is the
    ranked best pose of the first ranked compound."""
    base = rd(JOBS[jid], "report.md") or "No report for this run."
    store = json.loads(rd(JOBS[jid], "poses.json") or "{}")
    ranked = list(csv.DictReader(io.StringIO(rd(JOBS[jid], "ranked.csv") or "")))
    if not compound and ranked:
        compound = ranked[0].get("compound")
        try: pose = int(float(ranked[0].get("pose") or 1))
        except Exception: pose = 1
    if compound not in store: return base
    poses = store[compound]
    ent = next((x for x in poses if x["pose"] == int(pose or 1)), poses[0] if poses else None)
    if not ent: return base
    t = interactions_table(jid, compound, ent["pose"])
    lines = [f"# Selected pose report: {compound}, pose {ent['pose']}", "",
             f"- Vina score: **{ent['vina']:.2f} kcal/mol**",
             f"- Composite: {ent.get('score', '-')}",
             f"- Polar contacts: {ent.get('polar_contacts', '-')}",
             f"- Clashes: {ent.get('clashes', '-')}", "",
             f"## Interactions for {compound}, pose {ent['pose']}", "",
             "| Residue | Chain | Bond type | Distance (A) | Ligand atom |",
             "|---|---|---|---|---|"]
    for r in t["rows"]:
        lines.append(f"| {r['residue']} | {r['chain'] or '-'} | {r['type_label']} | {r['distance']:.2f} | {r['ligand_atom']} |")
    if not t["rows"]: lines.append("| - | - | No interactions detected | - | - |")
    return "\n".join(lines) + "\n\n---\n\n" + base

def make_zip(jid):
    j = JOBS[jid]; buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for r, _, fs in os.walk(j["out"]):
            for f in fs:
                fp = os.path.join(r, f); z.write(fp, os.path.relpath(fp, j["out"]))
        for extra in ("input_check.csv", "adme.csv"):
            ic = os.path.join(j["base"], extra)
            if os.path.exists(ic): z.write(ic, extra)
    return buf.getvalue()

def check_update():
    """Newest release, with the real reason when it cannot be read."""
    import updater
    try:
        return updater.check()
    except updater.UpdateError as e:
        return {"current": version.VERSION, "error": str(e), "reason": getattr(e, "reason", "")}
    except Exception as e:
        return {"current": version.VERSION, "error": "Could not check for updates: %s" % e, "reason": "unknown"}

def _set_update_progress(state):
    with UPDATE_LOCK:
        UPDATE_PROGRESS.update(state)
        UPDATE_PROGRESS["active"] = state.get("stage") not in ("idle", "error", "done")

def update_progress():
    with UPDATE_LOCK:
        return dict(UPDATE_PROGRESS)

def register_shutdown(callback):
    """app.py registers how to close the window cleanly for an update.

    A hard os._exit() leaves WebView2 child processes holding files in the
    PyInstaller _MEI... folder, so the bootloader then fails to remove it
    and shows error dialogs.  Closing the window normally lets everything
    exit in order; the update helper waits for all of it.
    """
    global _SHUTDOWN_CALLBACK
    _SHUTDOWN_CALLBACK = callback


def _request_shutdown():
    callback = _SHUTDOWN_CALLBACK
    if callback is not None:
        try:
            callback()
            return
        except Exception:
            pass
    os._exit(0)


def install_update():
    import updater
    if active_job():
        raise ValueError("A docking run is in progress. Wait for it to finish before updating, so no result is lost.")
    if update_progress().get("active"):
        raise ValueError("An update download is already in progress.")
    _set_update_progress({"stage": "starting", "percent": 0, "downloaded": 0, "total": 0, "speed": 0, "eta": None})
    try:
        result = updater.install(progress=_set_update_progress)
    except Exception:
        _set_update_progress({"stage": "error", "percent": 0, "speed": 0, "eta": None})
        raise
    _set_update_progress({"stage": "done" if result.get("updated") else "idle",
                          "percent": 100 if result.get("updated") else 0, "speed": 0, "eta": 0})
    if result.get("updated"):
        # Give the browser time to receive this response, then close the
        # window cleanly so WebView2 and the PyInstaller bootloader can
        # finish and remove _MEI... before the helper replaces the EXE.
        # The long fallback only fires if the clean close hangs.
        threading.Timer(1.0, _request_shutdown).start()
        fallback = threading.Timer(30.0, lambda: os._exit(0))
        fallback.daemon = True
        fallback.start()
    return result

def about():
    import platform
    info = {"app": version.APP_NAME, "version": version.VERSION, "repo": version.REPO, "python": platform.python_version(),
            "vina": vina_version(load_settings()["vina_path"] or None) or "not found", "vina_path": load_settings()["vina_path"] or find_vina() or ""}
    try:
        from importlib.metadata import version as v
        info["libs"] = {k: v(k) for k in ("rdkit", "meeko", "openbabel-wheel", "numpy", "scipy") if True}
    except Exception: info["libs"] = {}
    f = os.path.join(HERE, "ABOUT.md")
    info["about_md"] = open(f, encoding="utf-8").read() if os.path.exists(f) else ""
    return info

class H(BaseHTTPRequestHandler):
    def log_message(self, *a): pass
    def _send(self, code, body, ctype="application/json; charset=utf-8", extra=None):
        if isinstance(body, (dict, list)): body = json.dumps(body, ensure_ascii=False)
        if isinstance(body, str): body = body.encode("utf-8")
        self.send_response(code); self.send_header("Content-Type", ctype); self.send_header("Content-Length", str(len(body)))
        for k, v in (extra or {}).items(): self.send_header(k, v)
        self.end_headers(); self.wfile.write(body)
    def _local_ok(self):
        return (self.headers.get("Host") or "").split(":")[0] in ("localhost", "127.0.0.1")
    def do_GET(self):
        if not self._local_ok(): return self._send(403, {"error": "forbidden"})
        u = urlparse(self.path); q = parse_qs(u.query); jid = (q.get("id") or [""])[0]
        try:
            if u.path == "/":
                html = open(os.path.join(HERE, "gui", "index.html"), encoding="utf-8").read().replace("__AVW_CSRF_TOKEN__", CSRF_TOKEN)
                return self._send(200, html, "text/html; charset=utf-8",
                                  {"X-Content-Type-Options": "nosniff", "X-Frame-Options": "DENY",
                                   "Referrer-Policy": "no-referrer"})
            if u.path.startswith("/vendor/"):
                f = os.path.join(HERE, "gui", "vendor", os.path.basename(u.path))
                if os.path.isfile(f): return self._send(200, open(f, "rb").read(), "application/javascript")
            if u.path == "/api/example":
                return self._send(200, {"library": open(os.path.join(HERE, "examples", "trypsin_library.csv"), encoding="utf-8").read()})
            if u.path == "/api/settings":
                st = load_settings()
                return self._send(200, {"settings": st, "defaults": DEFAULTS, "limits": LIMITS,
                                        "display_problems": list(DISPLAY_PROBLEMS)})
            if u.path == "/api/about": return self._send(200, about())
            if u.path == "/api/update-check": return self._send(200, check_update())
            if u.path == "/api/update-progress": return self._send(200, update_progress())
            if u.path == "/api/history": return self._send(200, {"runs": saved_runs()})
            if u.path == "/api/status":
                s = status(jid); return self._send(200 if s else 404, s or {"error": "not found"})
            if u.path == "/api/results":
                r = results(jid); return self._send(200 if r else 404, r or {"error": "not found"})
            if u.path == "/api/poses" and jid in JOBS: return self._send(200, rd(JOBS[jid], "poses.json") or "{}")
            if u.path == "/api/receptor" and jid in JOBS: return self._send(200, rd(JOBS[jid], "receptor_used.pdb") or "", "text/plain")
            if u.path == "/api/diagram" and jid in JOBS:
                d2 = {k[2:]: v[0] for k, v in q.items() if k.startswith("d_")}      # d_bg, d_font, d_col_hbond ...
                return self._send(200, diagram(jid, (q.get("compound") or [""])[0], int((q.get("pose") or ["1"])[0]), d2))
            if u.path == "/api/interactions" and jid in JOBS:
                t = interactions_table(jid, (q.get("compound") or [None])[0],
                                       int((q.get("pose") or [0])[0]) or None)
                return self._send(200 if t else 404, t or {"error": "not found"})
            if u.path == "/api/report" and jid in JOBS:
                return self._send(200, pose_report(jid, (q.get("compound") or [None])[0],
                                       int((q.get("pose") or [0])[0]) or None), "text/plain; charset=utf-8")
            if u.path in ("/icon.png", "/favicon.ico"):
                f = os.path.join(HERE, "assets", "icon.png")
                if os.path.isfile(f): return self._send(200, open(f, "rb").read(), "image/png")
            if u.path == "/api/zip" and jid in JOBS:
                return self._send(200, make_zip(jid), "application/zip", {"Content-Disposition": f'attachment; filename="AVW_{jid}.zip"'})
            if u.path == "/api/file" and jid in JOBS:
                n = (q.get("name") or [""])[0]
                if n in ("ranked.csv", "report.md", "best_poses.pdb", "all_poses_audit.csv", "validation.json", "adme.csv"):
                    fp = os.path.join(JOBS[jid]["base"], n) if n == "adme.csv" else None
                    body = open(fp, encoding="utf-8").read() if fp and os.path.exists(fp) else (rd(JOBS[jid], n) or "")
                    return self._send(200, body, "text/plain; charset=utf-8", {"Content-Disposition": f'attachment; filename="{n}"'})
            if u.path == "/api/jobs": return self._send(200, [{"id": k, "state": v["state"], "target": v["target"]} for k, v in JOBS.items()])
        except ValueError as e: return self._send(400, {"error": str(e)})
        except Exception as e: return self._send(500, {"error": f"Unexpected error: {e}"})
        self._send(404, {"error": "not found"})
    def _csrf_ok(self):
        tok = self.headers.get("X-CSRF-Token") or ""
        if not hmac.compare_digest(tok, CSRF_TOKEN): return False
        for h in ("Origin", "Referer"):
            v = self.headers.get(h)
            if v:
                host = urlparse(v).hostname or ""
                if host not in ("localhost", "127.0.0.1"): return False
        return True
    def do_POST(self):
        if not self._local_ok(): return self._send(403, {"error": "forbidden"})
        if not self._csrf_ok(): return self._send(403, {"error": "forbidden: missing or invalid CSRF token / origin"})
        n = int(self.headers.get("Content-Length") or 0)
        if n > 40_000_000: return self._send(413, {"error": "That file is too large"})
        try: p = json.loads(self.rfile.read(n) or b"{}")
        except Exception: return self._send(400, {"error": "bad json"})
        u = urlparse(self.path)
        try:
            if not isinstance(p, dict): return self._send(400, {"error": "Expected an object"})
            if u.path == "/api/history/open":
                with LOCK:
                    row = restore_job(p.get("id"))
                return self._send(200 if row else 404, row or {"error": "This run no longer has viewable saved results."})
            if u.path == "/api/external/import": return self._send(200, external_load(p))
            if u.path == "/api/external/view": return self._send(200, external_view(p))
            if u.path == "/api/run" or u.path == "/api/selftest":
                with LOCK:
                    if active_job(): return self._send(409, {"error": "A run is already in progress. Wait for it to finish or stop it."})
                    if u.path == "/api/selftest":
                        lib = list(csv.DictReader(open(os.path.join(HERE, "examples", "trypsin_library.csv"), encoding="utf-8")))[:1]
                        p = {"pdb": "example", "chains": ["A"], "ligand_id": "BEN", "box_method": "cocrystal", "selftest": True,
                             "exhaustiveness": 8, "compounds": [{"name": r["name"], "smiles": r["smiles"]} for r in lib]}
                    return self._send(200, {"id": start_job(p)})
            if u.path == "/api/parse":
                import ligand_input
                items = [(f.get("name"), f.get("text", "")) for f in (p.get("files") or [])]
                if (p.get("text") or "").strip(): items.insert(0, (None, p["text"]))
                return self._send(200, {"compounds": ligand_input.parse_many(items)})
            if u.path == "/api/pubchem":
                import pubchem
                return self._send(200, pubchem.search_by_name(p.get("query")))
            if u.path == "/api/update-install":
                return self._send(200, install_update())
            if u.path == "/api/adme":
                import adme
                comps = p.get("compounds") or []
                if len(comps) > 500: return self._send(400, {"error": "Maximum 500 compounds per ADME calculation"})
                return self._send(200, {"results": adme.analyse(comps), "warning": adme.WARNING})
            if u.path == "/api/inspect": return self._send(200, inspect_structure(p.get("pdb"), p.get("pdb_text")))
            if u.path == "/api/structure":
                text, _ = fetch_pdb_text(p.get("pdb"), p.get("pdb_text"))
                keep = set(p.get("chains") or [])
                return self._send(200, {"pdb": filter_chains(text, keep, het=True), "seq": seq_of(text, keep)})
            if u.path == "/api/ligands": return self._send(200, api_ligands(p))
            if u.path == "/api/pockets": return self._send(200, api_pockets(p))
            if u.path == "/api/box": return self._send(200, api_box(p))
            if u.path == "/api/settings":
                st = save_settings(p)
                return self._send(200, {"settings": st, "display_problems": list(DISPLAY_PROBLEMS)})
            if u.path == "/api/cancel":
                j = JOBS.get(p.get("id"))
                mode = str(p.get("mode") or "soft").strip().lower()
                if j and j["state"] in ("running", "stopping"):
                    if mode == "now":
                        # "Stop now": kill it immediately, the compound in flight is lost on purpose
                        j["state"] = "cancelled"
                        try: j["proc"].terminate()
                        except Exception as e: j["log"].append(f"could not stop the run: {e}")
                        return self._send(200, {"ok": True, "mode": "now"})
                    if j["state"] == "running":
                        # "Stop after this compound": let the compound being docked finish and keep it
                        j["state"] = "stopping"; j["stop_requested"] = True
                        try: open(os.path.join(j["out"], ".stop_requested"), "w").write("stop\n")
                        except Exception as e: j["log"].append(f"could not write the stop request: {e}")
                    return self._send(200, {"ok": True, "mode": "after_current"})
                return self._send(200, {"ok": True, "mode": "idle"})
        except ValueError as e: return self._send(400, {"error": str(e)})
        except Exception as e: return self._send(500, {"error": f"Unexpected error: {e}"})
        self._send(404, {"error": "not found"})

def run_date(jid):
    if not isinstance(jid, str) or not re.fullmatch(r"[0-9]{8}-[0-9]{6}", jid):
        return ""
    try: return time.strftime("%Y-%m-%d %H:%M:%S", time.strptime(jid, "%Y%m%d-%H%M%S"))
    except ValueError: return ""


def saved_run(jid):
    date = run_date(jid)
    if not date: return None
    job = JOBS.get(jid)
    if job and job["state"] in ("running", "stopping"): return None
    base = os.path.abspath(os.path.join(RUNS, jid))
    out = os.path.join(base, "results")
    if not os.path.isdir(base): return None
    # Don't follow manually added links or accept an unrecognized folder name as a run ID.
    if os.path.normcase(os.path.realpath(out)) != os.path.normcase(os.path.join(os.path.realpath(RUNS), jid, "results")):
        return None
    row = {"id": jid, "date": date, "target": "", "count": 0, "available": False}
    for name in ("ranked.csv", "poses.json", "receptor_used.pdb", "validation.json"):
        f = os.path.join(out, name)
        if os.path.islink(f) or (os.path.isfile(f) and os.path.normcase(os.path.realpath(f)) != os.path.normcase(os.path.join(os.path.realpath(RUNS), jid, "results", name))):
            return row
    try:
        with open(os.path.join(out, "ranked.csv"), encoding="utf-8", newline="") as f:
            ranked = list(csv.DictReader(f))
        with open(os.path.join(out, "poses.json"), encoding="utf-8") as f:
            poses = json.load(f)
        with open(os.path.join(out, "receptor_used.pdb"), encoding="utf-8") as f:
            has_protein = any(l.startswith("ATOM") for l in f)
        vp = os.path.join(out, "validation.json")
        if os.path.isfile(vp):
            with open(vp, encoding="utf-8") as f:
                validation = json.load(f)
            row["target"] = str(validation.get("target") or "")
        count = sum(bool(c in poses and isinstance(poses[c], list) and any(
            isinstance(p, dict) and p.get("pdb") and p.get("mol") for p in poses[c]))
                    for c in {r.get("compound") for r in ranked})
        row.update(count=count, available=bool(count and has_protein))
    except (OSError, ValueError, TypeError, AttributeError, csv.Error):
        pass
    return row


def saved_runs():
    try: ids = sorted(os.listdir(RUNS), reverse=True)
    except OSError: return []
    return [row for jid in ids if (row := saved_run(jid)) is not None]


def restore_job(jid):
    row = saved_run(jid)
    if not row or not row["available"]: return None
    base = os.path.join(RUNS, jid)
    if jid not in JOBS:
        JOBS[jid] = {"id": jid, "state": "finished", "log": ["[restored] saved results opened without docking"],
                     "total": row["count"], "done": row["count"], "out": os.path.join(base, "results"),
                     "base": base, "target": row["target"] or "earlier run", "started": os.path.getmtime(base),
                     "code": 0, "selftest": False, "elapsed": 0, "restored": True}
    return row


def restore_last_job():
    """Restore the newest viewable local run without invoking the engine."""
    try: ids = sorted(os.listdir(RUNS), reverse=True)
    except OSError: return None
    for jid in ids:
        if restore_job(jid): return jid
    return None


def external_load(p):
    import external_complex as E
    models = E.from_text(p.get("pdb"))
    token = secrets.token_urlsafe(18)
    with LOCK:
        EXTERNAL[token] = models
        while len(EXTERNAL) > 3: del EXTERNAL[next(iter(EXTERNAL))]
    return {"token": token, "models": [{"number": m["number"],
             "ligands": [g["label"] for g in m["ligands"]]} for m in models]}


def external_view(p):
    import external_complex as E
    import avw_analysis as A
    token = p.get("token")
    models = EXTERNAL.get(token) if isinstance(token, str) else None
    if not models: raise ValueError("Open the external PDB again; it is no longer loaded.")
    pose, ligand = p.get("pose"), p.get("ligand")
    if type(pose) is not int or type(ligand) is not int:
        raise ValueError("Choose a model and a ligand from the file.")
    model, group, orders, ligand_pdb = E.candidate(models, pose, ligand)
    ret = {"receptor": E._pdb(model["protein"]), "pdb": ligand_pdb,
           "svg": "", "interactions": [], "name": group["label"], "model": model["number"],
           "vina_remark": model["vina_remark"] if len(model["ligands"]) == 1 else None,
           "notice": "2D and contact annotations unavailable: the PDB does not give a complete, usable ligand bond graph and bond orders. The 3D view shows ligand atoms at the original coordinates without guessed bonds."}
    mol = E.ligand_chemistry(group, orders)
    if mol is None: return ret
    opts = clean_diagram(p.get("diagram") or {})
    opts["drag"] = "1"
    try:
        ret["svg"], ret["interactions"] = A.diagram_svg(mol, model["protein"],
             f'{group["label"]}, {"Model " + str(model["number"]) if model["number"] is not None else "Pose 1"} (external PDB)',
             opts, declared_smiles="")
        ret["notice"] = "Contacts are estimated by this app from the imported coordinates. This viewer does not calculate a docking score."
    except (RuntimeError, ValueError):
        ret["notice"] = "2D could not be drawn from this PDB. The 3D view uses the original coordinates."
    return ret


def make_server():
    os.makedirs(RUNS, exist_ok=True)
    restore_last_job()
    for port in range(PORT, PORT + 20):
        try: return ThreadingHTTPServer(("127.0.0.1", port), H), port
        except OSError: continue
    raise RuntimeError("No free local port found")
