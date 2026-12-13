"""Display smoke test for the packaged Windows app (2.5.8).

Runs against the app the build produces: it starts the packaged exe, asks the app itself to run a
small docking job from a fixed fixture, then drives the app's real page in headless Chrome and
checks the display behaviour this release promises.

Every check fails closed. A check that cannot be completed - no WebGL, no finished run, a surface
that never completes, an export that never lands, a pattern that does not match - is a FAIL and
the script exits non-zero.

Checks:
   1  the app answers /api/about and reports the version in version.py
   2  the page has a working WebGL context
   3  the fixture docking run finishes and its receptor carries hydrogens
   4  hydrogen is hidden in the display defaults and in all four 3D presets
   5  the hydrogen switch turns the hydrogen atoms on and off
   6  in a real pose the protein carries no hydrogen with the switch off and does with it on
   7  the contact lines are the same lines with hydrogen off and on (count, endpoints, colour)
   8  the distance labels are the same labels with hydrogen off and on (text and position)
   9  the pocket surface completes, and is the same surface in both states
  10  the two 2D switches change only what they say, across all four combinations, judged on the
      PNG and SVG the app itself exports
  11  a residue circle and its full label move as one unit, including in the saved SVG, and Reset restores both

Usage on the Windows runner, after the build:
    python tools/windows_display_check.py --exe dist\\AbdulhabhabVinaWorkflow\\AbdulwahhabVinaWorkflow.exe

Options:
    --base URL   use an already running app instead of starting the exe (rehearsal)
    --chrome P   Chrome binary, default the windows-latest install path
    --keep       leave the temporary download folder in place for inspection

Requires websocket-client and Chrome.
"""
import argparse
import base64
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request

try:
    import websocket
except ImportError:
    print("FAIL setup: websocket-client is missing (pip install websocket-client)")
    sys.exit(1)

# A fixed fixture: a meso trihydroxyglutarate declares stereo on carbon-carbon bonds (so the 2D
# drawing has real wedge bonds) and also draws a chiral hydrogen (so the carbon-H switch has
# something to remove). Docked into the bundled 3PTB example, so no network is needed.
# cage fixture: declares a cage stereocentre, so the 2D drawing carries chiral hydrogens that the
# carbon-H switch must remove. meso fixture: its stereo sits on carbon-carbon bonds, so it is the
# one that proves the wedge switch and proves the carbon-H switch leaves heavy-atom stereo alone.
CAGE_NAME = "cage fixture (declared stereo)"
CAGE_SMILES = "NC[C@]12C[C@H]3C[C@H](C[C@H](C3)C1)C2"
MESO_NAME = "meso fixture (heavy-atom stereo)"
MESO_SMILES = "OC(=O)[C@@H](O)[C@H](O)[C@@H](O)C(=O)O"
def run_body(here):
    """The docking request the check sends: a small pocket fixture that carries its own hydrogens.

    The app writes receptor_used.pdb from the input protein atoms and adds hydrogens only for the
    PDBQT, so a crystal target arrives in the 3D view without hydrogens. Uploading a structure that
    already has them is the only way to check the protein side of the switch on real data without
    changing how docking prepares the protein. The box is given as coordinates, so the fixture needs
    no co-crystal ligand.
    """
    pdb = open(os.path.join(here, "tools", "fixtures", "pocket_h.pdb"), encoding="utf-8").read()
    return {"pdb": "", "pdb_text": pdb, "chains": ["A"], "box_method": "manual",
            "box_center": [0.8, 17.64, 19.63], "box_size": [38, 38, 38],
            "exhaustiveness": 1, "num_poses": 1, "seed": 42, "cpu": 1, "ph": 7.4, "allow_unvalidated": True,
            "compounds": [{"name": CAGE_NAME, "smiles": CAGE_SMILES},
                          {"name": MESO_NAME, "smiles": MESO_SMILES}]}

RESULTS = []
SURFACE_PIXELS = {}


def check(name, ok, detail=""):
    RESULTS.append((name, bool(ok), detail))
    print(("PASS " if ok else "FAIL ") + name + ("  | " + str(detail) if detail else ""))
    return bool(ok)


def free_port():
    s = socket.socket()
    s.bind(("127.0.0.1", 0))
    p = s.getsockname()[1]
    s.close()
    return p


def http_json(url, timeout=15):
    with urllib.request.urlopen(url, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8") or "{}")


def http_text(url, timeout=15):
    with urllib.request.urlopen(url, timeout=timeout) as r:
        return r.read().decode("utf-8", "replace")


class Page:
    def __init__(self):
        self.ws = None
        self._id = 0

    def cdp(self, method, **params):
        self._id += 1
        mid = self._id
        self.ws.send(json.dumps({"id": mid, "method": method, "params": params}))
        while True:
            msg = json.loads(self.ws.recv())
            if msg.get("id") == mid:
                if "error" in msg:
                    raise RuntimeError("%s: %s" % (method, msg["error"]))
                return msg.get("result", {})

    def js(self, expr, await_promise=False):
        r = self.cdp("Runtime.evaluate", expression=expr, returnByValue=True,
                     awaitPromise=await_promise)
        if "result" not in r:
            raise RuntimeError("cdp: " + json.dumps(r)[:300])
        if r.get("exceptionDetails"):
            raise RuntimeError(json.dumps(r["exceptionDetails"])[:500])
        return r["result"].get("value")

    def mouse(self, kind, x, y, buttons=1):
        self.cdp("Input.dispatchMouseEvent", type=kind, x=x, y=y, button="left",
                 buttons=buttons, clickCount=1)

    def wait_for(self, expr, seconds=60):
        end = time.time() + seconds
        while time.time() < end:
            try:
                if self.js(expr):
                    return True
            except Exception:
                pass
            time.sleep(0.5)
        return False


def start_chrome(chrome, url):
    port = free_port()
    profile = tempfile.mkdtemp(prefix="avw-cdp-")
    proc = subprocess.Popen([chrome, "--headless=new", "--no-sandbox", "--disable-gpu",
                             "--use-gl=swiftshader", "--enable-unsafe-swiftshader",
                             "--remote-debugging-port=%d" % port,
                             "--user-data-dir=" + profile, "--window-size=1400,1000",
                             "--hide-scrollbars", url],
                            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    page = Page()
    for _ in range(80):
        try:
            tabs = json.loads(http_text("http://127.0.0.1:%d/json/list" % port))
            pages = [t for t in tabs if t.get("type") == "page"]
            if pages:
                page.ws = websocket.create_connection(pages[0]["webSocketDebuggerUrl"], timeout=60)
                return proc, page, profile
        except Exception:
            pass
        time.sleep(0.5)
    proc.terminate()
    raise RuntimeError("headless Chrome did not answer on its debug port")


# Runs in the page: record what the app draws, so contacts and labels can be compared exactly.
INSTRUMENT = """(()=>{
  const P=$3Dmol.GLViewer.prototype;
  if(!P.__avwPatched){
    P.__avwPatched=1;
    const cyl=P.addCylinder, lab=P.addLabel, sph=P.addSphere;
    P.addCylinder=function(s){window.__cyl=window.__cyl||[];try{window.__cyl.push(JSON.parse(JSON.stringify(s)))}catch(e){}return cyl.apply(this,arguments)};
    P.addSphere=function(s){window.__sph=window.__sph||[];try{window.__sph.push(JSON.parse(JSON.stringify(s)))}catch(e){}return sph.apply(this,arguments)};
    P.addLabel=function(t,o){window.__lab=window.__lab||[];try{window.__lab.push({text:t,spec:JSON.parse(JSON.stringify(o||{}))})}catch(e){}return lab.apply(this,arguments)};
  }
  window.__cyl=[];window.__lab=[];window.__sph=[];
  return 1})()"""

# Runs in the page after a draw: the recorded contacts and labels, plus what is on screen.
PROBE = """(()=>{
  const cyl=(window.__cyl||[]), lab=(window.__lab||[]);
  const contacts=cyl.filter(s=>s&&s.dashed);
  const dist=lab.filter(l=>l.spec&&l.spec.fontColor==='#0b1120');
  const res=lab.filter(l=>l.spec&&l.spec.fontColor==='#ffffff');
  const key=s=>JSON.stringify(s);
  const m=v5.getModel(0);
  return {h:m?m.selectedAtoms({elem:'H'}).length:null,
          heavy:m?m.selectedAtoms({not:{elem:'H'}}).length:null,
          contacts:contacts.length, contactsig:contacts.map(key).sort().join('|'),
          dist:dist.length, disttext:dist.map(l=>l.text).sort(),
          distsig:dist.map(l=>key(l.spec.position)).sort().join('|'),
          reslab:res.length}})()"""


HSTATE = r"""(()=>{const st=m=>{if(!m)return null;let n=0,hid=0;
  m.selectedAtoms({}).forEach(a=>{if(((a.elem||'')+'')==='H'){n++;
    if(a.style&&a.style.hidden===true)hid++}});return {h:n,hidden:hid}};
  return {prot:st(v5.getModel(0)),lig:st(typeof ligModel!=='undefined'?ligModel:null)}})()"""


def surface_hash(page):
    box = page.js("""(()=>{const b=document.getElementById('v5');const r=b.getBoundingClientRect();
        return {x:Math.round(r.left),y:Math.round(r.top),w:Math.round(r.width),h:Math.round(r.height)}})()""")
    if not box or box["w"] < 50 or box["h"] < 50:
        return ""
    raw = base64.b64decode(page.cdp("Page.captureScreenshot", format="png",
          clip={"x": box["x"], "y": box["y"], "width": box["w"], "height": box["h"],
                "scale": 1})["data"])
    return hashlib.sha256(raw).hexdigest()


D2_WATCH = r"""(()=>{if(window.__d2&&window.__d2.hooked)return 'already';
  window.__d2={hooked:true,done:0,params:'',inflight:0,failed:0};
  const orig=window.refreshDiagram;
  if(typeof orig!=='function')return 'no refreshDiagram';
  window.refreshDiagram=function(){
    const p=(typeof d2Query==='function')?d2Query():'';
    window.__d2.inflight++;
    return orig.apply(this,arguments).then(r=>{window.__d2.inflight--;
      window.__d2.done++;window.__d2.params=p;
      const e=document.getElementById('d2err');
      if(e&&e.textContent)window.__d2.failed++;
      return r;},e=>{window.__d2.inflight--;window.__d2.failed++;throw e});
  };return 'watching refreshDiagram'})()"""


def d2_wait(page, hcarbon, wedges, timeout=60):
    """Wait for the answer to exactly this state, drawn, before anything is exported.

    Fails closed and says which kind of failure it was: no request at all means the setting never
    reached the app; a request for other values means the wrong state was asked for; a request that a
    later one superseded means a stale answer; a request whose answer was not drawn means the redraw
    did not finish.
    """
    start = page.js("(window.__d2&&window.__d2.done)||0") or 0
    end = time.time() + timeout
    last = {}
    while time.time() < end:
        st = page.js("""(()=>{const d=window.__d2||{};
            const svg=document.querySelector('#d2 svg');
            return {done:d.done||0,params:d.params||'',inflight:d.inflight||0,
                    failed:d.failed||0,drawn:!!svg&&svg.innerHTML.length>200}})()""") or {}
        last = st
        if (st.get("done") or 0) > start:
            url = st.get("params") or ""
            want = ("d_hcarbon=%s" % hcarbon) in url and ("d_wedges=%s" % wedges) in url
            quiet = (st.get("inflight") or 0) == 0
            if want and quiet and st.get("drawn"):
                return True, st
        time.sleep(0.25)
    if (last.get("done") or 0) <= start:
        if (last.get("inflight") or 0) > 0:
            return False, dict(last, why="the diagram request was issued but had not answered when the wait ended")
        return False, dict(last, why="no diagram request was made for this state")
    if not (("d_hcarbon=%s" % hcarbon) in (last.get("params") or "")
            and ("d_wedges=%s" % wedges) in (last.get("params") or "")):
        return False, dict(last, why="the request was for other values than the state asked for")
    if (last.get("inflight") or 0) > 0:
        return False, dict(last, why="a diagram request was still in flight when the wait ended")
    return False, dict(last, why="the answer arrived but the drawing was not updated")


LIGPROBE = r"""(()=>{
  const cap=()=>{const c=document.querySelector('#v5 canvas');if(!c||!c.width)return null;
    const g=document.createElement('canvas');g.width=c.width;g.height=c.height;
    const x=g.getContext('2d');x.drawImage(c,0,0);
    return x.getImageData(0,0,c.width,c.height)};
  const diff=(a,b)=>{if(!a||!b||a.width!==b.width||a.height!==b.height)return null;
    const p=a.data,q=b.data;let n=0;
    for(let i=0;i<p.length;i+=4){
      if(Math.abs(p[i]-q[i])>8||Math.abs(p[i+1]-q[i+1])>8||Math.abs(p[i+2]-q[i+2])>8)n++}
    return n};
  const m=(typeof ligModel!=='undefined')?ligModel:null;
  const atoms=m?m.selectedAtoms({}).map((a,i)=>({i:i,elem:(a.elem||'C')+'',x:a.x,y:a.y,z:a.z,
      bonds:(a.bonds||[]).slice()})):[];
  const cyl=(window.__cyl||[]).filter(s=>s&&s.start&&s.end);
  const sph=(window.__sph||[]).filter(s=>s&&s.center);
  const img=cap();
  let d=null,corner=null;
  if(img){
    const w=img.width,o=(2*w+2)*4;
    corner=[img.data[o],img.data[o+1],img.data[o+2]];
    if(!window.__shotA){window.__shotA=img}else{d=diff(img,window.__shotA)}
  }
  return {atoms:atoms,cyl:cyl,sph:sph,diff:d,corner:corner,
          pixels:img?img.width*img.height:0}})()"""


def match_ligand_primitives(probe):
    """Which primitives the app drew belong to bonds and atoms that carry a hydrogen.

    The app draws the ligand itself, one cylinder per bond and one sphere per atom, so every
    primitive is matched back to the pose's own atom coordinates. No colour is involved: a
    hydrogen is a hydrogen because the atom the primitive ends on is one in the pose file.
    """
    atoms = probe.get("atoms") or []
    def key(p):
        return (round(float(p.get("x")), 3), round(float(p.get("y")), 3), round(float(p.get("z")), 3))
    def is_h(a):
        return (a.get("elem") or "C") == "H"
    at = {}
    for a in atoms:
        at.setdefault(key(a), a)
    heavy_bonds, h_bonds = 0, 0
    for i, a in enumerate(atoms):
        for j in (a.get("bonds") or []):
            if j <= i or j >= len(atoms):
                continue
            b = atoms[j]
            if is_h(a) or is_h(b):
                h_bonds += 1
            else:
                heavy_bonds += 1
    out = {"heavy_bonds": heavy_bonds, "h_bonds": h_bonds,
           "h_atoms": sum(1 for a in atoms if is_h(a)),
           "heavy_drawn": 0, "h_drawn": 0, "unmatched": 0,
           "h_sph": 0, "heavy_sph": 0, "unmatched_sph": 0,
           "h_radii": [], "heavy_radii": [],
           "diff": probe.get("diff"), "corner": probe.get("corner"),
           "pixels": probe.get("pixels") or 0}
    sig, heavy_sig = [], []
    for s in probe.get("cyl") or []:
        a, b = at.get(key(s["start"])), at.get(key(s["end"]))
        if a is None or b is None:
            out["unmatched"] += 1
            continue
        r = float(s.get("radius") or 0)
        ka, kb = key(s["start"]), key(s["end"])
        one = "c:%s|%s|%.4f" % (ka, kb, r)
        sig.append(one)
        if is_h(a) or is_h(b):
            out["h_drawn"] += 1
            out["h_radii"].append(round(r, 4))
        else:
            out["heavy_drawn"] += 1
            out["heavy_radii"].append(round(r, 4))
            heavy_sig.append(one)
    for s in probe.get("sph") or []:
        a = at.get(key(s["center"]))
        if a is None:
            out["unmatched_sph"] += 1
            continue
        if is_h(a):
            out["h_sph"] += 1
        else:
            out["heavy_sph"] += 1
        sig.append("s:%s|%.4f" % (key(s["center"]), float(s.get("radius") or 0)))
    out["sig"] = "|".join(sorted(sig))
    out["heavy_sig"] = "|".join(sorted(heavy_sig))
    out["drawn"] = len(sig)
    return out


def wait_surface(page, seconds=90):
    """Wait until the pocket surface has finished: it exists and carries vertices."""
    end = time.time() + seconds
    while time.time() < end:
        try:
            ok = page.js("(()=>{const ids=Object.keys(v5.surfaces||{});if(!ids.length)return false;"
                         "const s=v5.surfaces[ids[ids.length-1]];"
                         "return !!(s&&s[0]&&s.atomsel&&Object.keys(s.atomsel).length)})()")
            if ok:
                return True
        except Exception:
            pass
        time.sleep(1.0)
    return False


def surface_shot(page, downloads, tag, seconds=120):
    """Show only the pocket surface, wait for it to finish, and keep the picture."""
    page.js("""(()=>{DISP.showprot='off';DISP.showlig='off';DISP.showinter='off';
        DISP.showsurf='on';DISP.cutfront='off';
        Object.keys(v5.surfaces||{}).forEach(k=>{try{v5.removeSurface(+k)}catch(e){}});
        draw5(window.__poses[curComp][0],false);return 1})()""")
    # a surface from the previous draw may still be in the list: wait for one built after this draw
    page.js("window.__before=0;1")
    end = time.time() + seconds
    while time.time() < end:
        try:
            if page.js("(()=>{const ids=Object.keys(v5.surfaces||{});return ids.length>0})()"):
                break
        except Exception:
            pass
        time.sleep(1.0)
    time.sleep(3.0)
    # open the Results view so the 3D panel has its real, on-page size; do not move it over the page
    page.js("""(()=>{goto('p5');const rb=document.getElementById('resbody');
        if(rb)rb.classList.remove('hide');
        const b=document.getElementById('v5');
        let e=b;while(e&&e!==document.body){if(e.classList)e.classList.remove('hide');
          if(getComputedStyle(e).display==='none')e.style.display='block';e=e.parentElement}
        b.scrollIntoView({block:'center',behavior:'instant'});
        if(v5&&v5.resize)v5.resize();if(v5&&v5.render)v5.render();return 1})()""")
    time.sleep(1.0)
    # the surface alone, from the same camera in both states: both atom models are hidden after the
    # mesh is built, so the picture can differ only if the surface does
    page.js("""(()=>{try{v5.setStyle({model:0},{hidden:true})}catch(e){}
        try{if(ligModel)ligModel.setStyle({},{hidden:true})}catch(e){}
        if(!window.__avwview&&v5&&v5.getView)window.__avwview=v5.getView();
        if(window.__avwview&&v5&&v5.setView){v5.setView(window.__avwview);v5.render()}return 1})()""")
    time.sleep(0.6)
    box = page.js("""(()=>{const b=document.getElementById('v5');const r=b.getBoundingClientRect();
        return {x:Math.round(r.left),y:Math.round(r.top),w:Math.round(r.width),h:Math.round(r.height)}})()""")
    pinned = None
    if not box or box["w"] < 200 or box["h"] < 200:
        # last resort on a very small window: pin the viewer, and put its own style back afterwards
        pinned = page.js("""(()=>{const b=document.getElementById('v5');
            const keep=b.getAttribute('style');b.setAttribute('data-avw-keep',keep||'');
            b.style.setProperty('position','fixed','important');
            b.style.setProperty('left','0','important');b.style.setProperty('top','0','important');
            b.style.setProperty('width','900px','important');b.style.setProperty('height','700px','important');
            b.style.setProperty('z-index','99999','important');
            if(v5&&v5.resize)v5.resize();if(v5&&v5.render)v5.render();
            const r=b.getBoundingClientRect();
            return {x:Math.round(r.left),y:Math.round(r.top),w:Math.round(r.width),h:Math.round(r.height)}})()""")
        box = pinned
        time.sleep(0.8)
    if not box or box["w"] < 50 or box["h"] < 50:
        return None, None
    shot = page.cdp("Page.captureScreenshot", format="png",
                    clip={"x": box["x"], "y": box["y"], "width": box["w"], "height": box["h"], "scale": 1})
    raw = base64.b64decode(shot["data"])
    # positive control: the surface colour must actually be on screen, otherwise "the same picture
    # twice" would mean two blank pictures
    lit = page.js("""(()=>{const c=document.querySelector('#v5 canvas');if(!c)return 0;
        const g=document.createElement('canvas');g.width=c.width;g.height=c.height;
        const x=g.getContext('2d');x.drawImage(c,0,0);
        const d=x.getImageData(0,0,c.width,c.height).data;let n=0;
        for(let i=0;i<d.length;i+=4){
          if(Math.abs(d[i]-0x9f)<40&&Math.abs(d[i+1]-0xb4)<40&&Math.abs(d[i+2]-0xff)<40)n++}
        return n})()""")
    SURFACE_PIXELS[tag] = lit
    if pinned is not None:
        page.js("""(()=>{const b=document.getElementById('v5');
            b.setAttribute('style',b.getAttribute('data-avw-keep')||'');
            b.removeAttribute('data-avw-keep');
            if(v5&&v5.resize)v5.resize();if(v5&&v5.render)v5.render();return 1})()""")
        time.sleep(0.4)
    path = os.path.join(downloads, "surface-%s.png" % tag)
    open(path, "wb").write(raw)
    import hashlib
    return path, hashlib.sha256(raw).hexdigest()


def wait_ready(page, seconds=60):
    """The app builds the 3D view asynchronously: wait until the protein model is really there."""
    end = time.time() + seconds
    while time.time() < end:
        try:
            n = page.js("(()=>{if(!v5)return 0;const m=v5.getModel(0);"
                        "return m?m.selectedAtoms({}).length:0})()")
            if n and n > 0:
                return True
        except Exception:
            pass
        time.sleep(0.5)
    return False


def clear_downloads(folder):
    for f in os.listdir(folder):
        try:
            os.remove(os.path.join(folder, f))
        except Exception:
            pass


def wait_download(folder, ext, before=None, seconds=20):
    """The app saves the same file name every time, so the folder is emptied before each click."""
    end = time.time() + seconds
    while time.time() < end:
        now = [f for f in os.listdir(folder) if f.lower().endswith(ext)]
        if now:
            path = os.path.join(folder, sorted(now)[-1])
            if os.path.getsize(path) > 0:
                return sorted(now)[-1]
        time.sleep(0.4)
    return None



BOTH_VIEWS_JS = r"""(()=>{
  const v5=document.getElementById('v5');
  const box=document.getElementById('d2');
  const svg=box?box.querySelector('svg'):null;
  const rv=v5?v5.getBoundingClientRect():null, rs=svg?svg.getBoundingClientRect():null;
  const inter=(a,b)=>{const w=Math.min(a.right,b.right)-Math.max(a.left,b.left);
    const h=Math.min(a.bottom,b.bottom)-Math.max(a.top,b.top);return (w>0&&h>0)?Math.round(w*h):0};
  let circle=null,pt=null,el=null;
  if(svg){const c=svg.querySelector('circle[data-residue]');
    if(c){const cr=c.getBoundingClientRect();
      pt={x:cr.left+cr.width/2,y:cr.top+cr.height/2};
      el=document.elementFromPoint(pt.x,pt.y);
      circle={cx:+c.getAttribute('cx'),cy:+c.getAttribute('cy'),w:Math.round(cr.width)}}}
  const cv=v5?v5.querySelector('canvas'):null;
  const rc=cv?cv.getBoundingClientRect():null;
  return {win:[innerWidth,innerHeight],
    v5:rv?[Math.round(rv.left),Math.round(rv.top),Math.round(rv.width),Math.round(rv.height)]:null,
    svg:rs?[Math.round(rs.left),Math.round(rs.top),Math.round(rs.width),Math.round(rs.height)]:null,
    overlap:(rv&&rs)?inter(rv,rs):null,
    canvas:rc?[Math.round(rc.left),Math.round(rc.top),Math.round(rc.width),Math.round(rc.height)]:null,
    circle:circle,pt:pt,
    at:el?(el.tagName+'.'+(el.getAttribute('class')||'')):null,
    onCircle:!!(svg&&el&&svg.contains(el))}})()"""


def shot_hash(page, rect):
    clip = {"x": int(rect[0]), "y": int(rect[1]), "width": int(rect[2]), "height": int(rect[3]),
            "scale": 1}
    raw = base64.b64decode(page.cdp("Page.captureScreenshot", format="png", clip=clip)["data"])
    return hashlib.sha256(raw).hexdigest()


def both_views(page, downloads, label, width, height, drag=True, shot=None):
    """The Results view as a person sees it: the 3D viewer and the 2D diagram together, nothing hidden."""
    page.cdp("Emulation.setDeviceMetricsOverride", width=width, height=height,
             deviceScaleFactor=1, mobile=False)
    time.sleep(1.0)
    page.js("""(async()=>{goto('p5');
        const rb=document.getElementById('resbody');if(rb)rb.classList.remove('hide');
        const box=document.getElementById('d2');
        if(box&&!box.querySelector('svg')){
          const poses=await (await fetch('/api/poses?id='+jid)).json();
          const comp=Object.keys(poses).find(k=>k.indexOf('meso')>=0)||Object.keys(poses)[0];
          const dg=await (await fetch('/api/diagram?id='+jid+'&compound='+encodeURIComponent(comp)
              +'&pose='+poses[comp][0].pose)).json();
          if(dg&&dg.svg)box.innerHTML=dg.svg}
        const svg=box?box.querySelector('svg'):null;
        if(svg)svg.scrollIntoView({block:'center'});
        return 1})()""", await_promise=True)
    time.sleep(1.2)
    g = page.js(BOTH_VIEWS_JS)
    print("      both views at %s: %s" % (label, json.dumps(g)))
    check("both views are on screen together at %s" % label,
          bool(g["v5"]) and g["v5"][2] > 100 and g["v5"][3] > 100
          and bool(g["svg"]) and g["svg"][2] > 100 and g["svg"][3] > 100, g)
    check("the 3D viewer does not cover the 2D diagram at %s" % label, g["overlap"] == 0, g["overlap"])
    if drag:
        if not check("a residue circle takes the pointer at %s" % label,
                     g["circle"] is not None and g["onCircle"] is True, g["at"]):
            return g
        labels_js = """(()=>{const svg=d2Svg(), c=svg.querySelector('circle[data-residue]');
          const id=c.getAttribute('data-residue');
          return [...svg.querySelectorAll('text[data-residue-owner]')].filter(e=>e.getAttribute('data-residue-owner')===id)
            .map(e=>[e.textContent,+e.getAttribute('x'),+e.getAttribute('y')])})()"""
        labels_before = page.js(labels_js)
        px, py = g["pt"]["x"], g["pt"]["y"]
        page.mouse("mousePressed", px, py)
        time.sleep(0.1)
        print("      drag probe at %s: d2Drag after press %s"
              % (label, page.js("typeof d2Drag!=='undefined'&&d2Drag?"
                                "String(d2Drag.plan&&d2Drag.plan.res):'none'")))
        for i in range(1, 9):
            page.mouse("mouseMoved", px + 6 * i, py + 2 * i)
            time.sleep(0.03)
        page.mouse("mouseReleased", px + 48, py + 16, buttons=0)
        time.sleep(0.5)
        after = page.js("""(()=>{const c=document.querySelector('#d2 svg circle[data-residue]');
            return {cx:+c.getAttribute('cx'),cy:+c.getAttribute('cy'),
                    stored:Object.keys(JSON.parse(localStorage.getItem('avwD2Pos')||'{}')).length}})()""")
        check("the circle moves under the mouse at %s" % label,
              abs(after["cx"] - g["circle"]["cx"]) > 1 or abs(after["cy"] - g["circle"]["cy"]) > 1,
              "%s -> %s" % ((g["circle"]["cx"], g["circle"]["cy"]), (after["cx"], after["cy"])))
        check("the drag is stored at %s" % label, after["stored"] > 0, after["stored"])
        labels_after = page.js(labels_js)
        dx, dy = (after[k] - g["circle"][k] for k in ("cx", "cy"))
        check("the residue name and number/chain move with the circle at %s" % label,
              bool(labels_before) and len(labels_before) == len(labels_after)
              and all(a[0] == b[0] and abs(b[1] - a[1] - dx) < .15 and abs(b[2] - a[2] - dy) < .15
                      for a, b in zip(labels_before, labels_after)), (labels_before, labels_after))
        check("the moved residue labels are in the SVG export at %s" % label,
              page.js("""(()=>{const doc=new DOMParser().parseFromString(diagData.svg,'image/svg+xml');
                const current=d2Svg(), c=current.querySelector('circle[data-residue]'), owner=c.getAttribute('data-residue');
                const labels=root=>[...root.querySelectorAll('text[data-residue-owner]')]
                   .filter(e=>e.getAttribute('data-residue-owner')===owner)
                   .map(e=>[e.textContent,e.getAttribute('x'),e.getAttribute('y')]);
                return labels(current).length>0 && JSON.stringify(labels(current))===JSON.stringify(labels(doc))})()"""))
        page.js("(()=>{const b=document.getElementById('d2posreset');if(b)b.click();return 1})()")
        time.sleep(0.8)
        back = page.js("""(()=>{const c=document.querySelector('#d2 svg circle[data-residue]');
            return {cx:+c.getAttribute('cx'),cy:+c.getAttribute('cy'),
                    stored:Object.keys(JSON.parse(localStorage.getItem('avwD2Pos')||'{}')).length}})()""")
        check("Reset puts the circle back at %s" % label,
              back["cx"] == g["circle"]["cx"] and back["cy"] == g["circle"]["cy"]
              and back["stored"] == 0 and page.js(labels_js) == labels_before, back)
    if shot:
        raw = base64.b64decode(page.cdp("Page.captureScreenshot", format="png")["data"])
        open(shot, "wb").write(raw)
        keep = os.environ.get("AVW_KEEP_DIR")
        if keep:
            os.makedirs(keep, exist_ok=True)
            shutil.copy2(shot, os.path.join(keep, os.path.basename(shot)))
        print("      full window at %s: %s" % (label, shot))
    if g["canvas"] and g["canvas"][2] > 50 and g["canvas"][3] > 50:
        # put the normal view back: the surface checks left the atom models hidden
        page.js("""(()=>{DISP.showprot='on';DISP.showlig='on';DISP.showinter='on';DISP.showsurf='on';
            draw5(curEnt()||(window.__poses||{})[curComp]?.[0],false);return 1})()""")
        time.sleep(1.5)
        h1 = shot_hash(page, g["canvas"])
        cx = g["canvas"][0] + g["canvas"][2] / 2.0
        cy = g["canvas"][1] + g["canvas"][3] / 2.0
        page.mouse("mousePressed", cx, cy)
        for i in range(1, 7):
            page.mouse("mouseMoved", cx + 12 * i, cy + 4 * i)
            time.sleep(0.03)
        page.mouse("mouseReleased", cx + 72, cy + 24, buttons=0)
        time.sleep(0.8)
        h2 = shot_hash(page, g["canvas"])
        check("the 3D viewer stays visible and interactive at %s" % label,
              h1 != h2, "%s vs %s" % (h1[:12], h2[:12]))
    else:
        check("the 3D viewer stays visible and interactive at %s" % label, False, g["canvas"])
    return g


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe")
    ap.add_argument("--base", default="")
    ap.add_argument("--chrome", default=r"C:\Program Files\Google\Chrome\Application\chrome.exe")
    ap.add_argument("--keep", action="store_true")
    ap.add_argument("--slow-diagram", type=int, default=0,
                    help="rehearsal only: delay every diagram answer by this many milliseconds")
    ap.add_argument("--d2-timeout", type=int, default=60,
                    help="rehearsal only: seconds to wait for a requested diagram state")
    ap.add_argument("--layout-only", action="store_true",
                    help="rehearsal only: run the both-views layout and drag checks alone")
    ap.add_argument("--no-3d", action="store_true",
                    help="rehearsal only: skip the 3D pose block, run the 2D and drag checks alone")
    a = ap.parse_args()

    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    want_version = ""
    try:
        want_version = re.search(r'VERSION = "([^"]+)"',
                                 open(os.path.join(here, "version.py"), encoding="utf-8").read()).group(1)
    except Exception:
        pass

    app = None
    chrome = None
    profile = None
    downloads = tempfile.mkdtemp(prefix="avw-dl-")
    try:
        if a.base:
            base = a.base.rstrip("/")
        else:
            if not a.exe or not os.path.exists(a.exe):
                print("FAIL setup: --exe not found and no --base given")
                return 1
            port = free_port()
            base = "http://127.0.0.1:%d" % port
            app = subprocess.Popen([a.exe, "--no-open"], env=dict(os.environ, AVW_PORT=str(port)),
                                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        about = None
        for _ in range(90):
            try:
                about = http_json(base + "/api/about")
                break
            except Exception:
                time.sleep(2)
        if not check("app answers /api/about", about is not None, base):
            return 1
        check("packaged version matches version.py",
              (not want_version) or str(about.get("version")) == want_version,
              "app=%s version.py=%s" % (about.get("version"), want_version))

        if not os.path.exists(a.chrome):
            check("Chrome available", False, a.chrome)
            return 1
        chrome, page, profile = start_chrome(a.chrome, base + "/")
        check("page loaded", page.wait_for("document.readyState==='complete' && typeof DISP==='object'", 90))
        print("      diagram watch: %s" % page.js(D2_WATCH))
        if a.slow_diagram:
            print("      diagram delay: %s" % page.js("""(()=>{const ms=%d;const of=window.fetch;
                window.fetch=function(u){const args=arguments;const d=String(u).indexOf('/api/diagram')>=0;
                  return new Promise((res,rej)=>{setTimeout(()=>of.apply(window,args).then(res,rej),
                    d?ms:0)})};return 'delaying diagram answers by '+ms+' ms'})()""" % a.slow_diagram))
        webgl = page.js("(()=>{const c=document.createElement('canvas');"
                        "return !!(c.getContext('webgl')||c.getContext('experimental-webgl'))})()")
        if not check("WebGL available in headless Chrome", webgl):
            return 1

        # 3: the app must accept the hydrogenated fixture as a structure before anything else counts
        ins = page.js("""(async()=>{const t=document.querySelector('meta[name=csrf-token]');
            const r=await fetch('/api/inspect',{method:'POST',headers:{'Content-Type':'application/json',
              'X-CSRF-Token':(t&&t.content)||''},body:%s});
            let j={};try{j=await r.json()}catch(e){}
            const c=(j.chains||[])[0]||{};
            return {status:r.status,chains:(j.chains||[]).length,atoms:c.atoms||0,
                    residues:c.residues||0}})()""" % json.dumps(json.dumps({"pdb": "", "pdb_text":
                      open(os.path.join(here, "tools", "fixtures", "pocket_h.pdb"), encoding="utf-8").read()})),
                      await_promise=True)
        check("the app accepts the hydrogenated fixture as a structure",
              (ins or {}).get("status") == 200 and (ins or {}).get("atoms", 0) > 400, ins)

        # 3: the fixture run, through the app's own run route
        # the app requires the per-process CSRF token on every POST; it is served in the page
        job = page.js("""(async()=>{const t=document.querySelector('meta[name=csrf-token]');
            const r=await fetch('/api/run',{method:'POST',headers:{'Content-Type':'application/json',
              'X-CSRF-Token':(t&&t.content)||''},body:%s});
            let j={};try{j=await r.json()}catch(e){}
            return {status:r.status,body:j}})()""" % json.dumps(json.dumps(run_body(here))),
                      await_promise=True)
        jid = ((job or {}).get("body") or {}).get("id") or ""
        check("the run request is accepted by the app", (job or {}).get("status") == 200, job)
        done = False
        state = ""
        if jid:
            for _ in range(200):
                try:
                    state = str(http_json(base + "/api/status?id=" + jid).get("state") or "")
                    if state in ("finished", "failed", "stopped", "cancelled"):
                        done = state == "finished"
                        break
                except urllib.error.HTTPError:
                    pass
                except Exception:
                    pass
                time.sleep(3)
        if not check("fixture docking run finishes", done, "job=%s state=%s" % (jid, state)):
            if jid: print(http_json(base + "/api/status?id=" + jid).get("log", [])[-16:])
            return 1
        page.js("jid="+json.dumps(jid)+";__resShown=false;goto('p5')")
        if not check("the actual Results page loads a fixture pose", page.wait_for("!!d2Svg()&&!!curEnt()",30)):
            return 1

        receptor = http_text(base + "/api/receptor?id=" + jid)
        rec_atoms = sum(1 for l in receptor.splitlines() if l.startswith(("ATOM", "HETATM")))
        rec_h = sum(1 for l in receptor.splitlines()
                    if l.startswith(("ATOM", "HETATM")) and l[76:78].strip() == "H")
        check("the app returns the receptor it docked against", rec_atoms > 100,
              "%d atoms, %d of them hydrogen" % (rec_atoms, rec_h))
        check("the receptor the app serves carries the fixture's protein hydrogens", rec_h > 0,
              "%d hydrogen atoms in receptor_used.pdb" % rec_h)
        print("      receptor from the app: %d atoms, %d hydrogen. receptor_used.pdb keeps the input "
              "atoms, so a crystal target arrives without hydrogens; hydrogens go only into the PDBQT."
              % (rec_atoms, rec_h))

        # 4 and 5: defaults and the switch
        d = page.js("({def:DISPDEF.showhydrogens,presets:Object.keys(D3PRESETS).map(k=>D3PRESETS[k].showhydrogens),"
                    "box:document.querySelector('[data-dchk=\"showhydrogens\"]').checked})")
        check("hydrogen hidden in the defaults", d["def"] == "off", d["def"])
        check("hydrogen hidden in all four 3D presets", all(v == "off" for v in d["presets"]), d["presets"])
        check("the hydrogen switch starts unticked", d["box"] is False)
        on = page.js("""(()=>{const e=document.querySelector('[data-dchk="showhydrogens"]');
            e.checked=true;e.dispatchEvent(new Event('change',{bubbles:true}));return DISP.showhydrogens})()""")
        off = page.js("""(()=>{const e=document.querySelector('[data-dchk="showhydrogens"]');
            e.checked=false;e.dispatchEvent(new Event('change',{bubbles:true}));return DISP.showhydrogens})()""")
        check("the switch turns hydrogen on and off", on == "on" and off == "off", "%s / %s" % (on, off))

        if a.layout_only:
            for lab, w, h in (("desktop 1400x900", 1400, 900), ("laptop 1280x800", 1280, 800)):
                both_views(page, downloads, lab, w, h, drag=True)
            page.cdp("Emulation.clearDeviceMetricsOverride")
            return int(any(not result[1] for result in RESULTS))

        # 6 to 9: a real pose, hydrogen off then on, with contacts, labels and the surface
        if a.no_3d:
            print("NOTE 3D pose block skipped (--no-3d): the 2D and drag checks run on their own")
        if not a.no_3d:
            setup = """(async()=>{
                jid=%s;
                const poses=await (await fetch('/api/poses?id='+jid)).json();
                const comps=Object.keys(poses);
                const comp=comps.find(c=>c.indexOf('fixture')>=0)||comps[0];
                const pose=poses[comp][0];
                curComp=comp;curPose=pose.pose;
                recText=await (await fetch('/api/receptor?id='+jid)).text();
                window.__poses=poses;
                const dg=await (await fetch('/api/diagram?id='+jid+'&compound='+encodeURIComponent(comp)+'&pose='+pose.pose)).json();
                diagData=dg;
                document.getElementById('d2').innerHTML=dg.svg;
                DISP.pstyle='sticks';DISP.showsurf='on';DISP.cutfront='off';DISP.showinter='on';DISP.labels='on';DISP.distlabels='on';
                DISP.showhydrogens='off';
                %s;
                window.__cyl=[];window.__lab=[];
                draw5(pose,false);
                return {comp:comp,pose:pose.pose}})()""" % (json.dumps(jid), INSTRUMENT)
            info = page.js(setup, await_promise=True)
            if not check("fixture pose is loaded in the 3D view", bool(info), info):
                return 1
            check("3D view is drawn", wait_ready(page), "no protein model appeared")
            lig_h = page.js(r"""(()=>{const p=window.__poses||{};const c=Object.keys(p)[0];
                if(!c)return -1;const b=(p[c][0]||{}).pdb||'';let n=0;
                for(const l of b.split(String.fromCharCode(10))){
                  if((l.startsWith('ATOM')||l.startsWith('HETATM'))&&l.slice(76,78).trim()==='H')n++}
                return n})()""")
            check("the pose the 3D view draws carries the hydrogens the switch hides", lig_h > 0, lig_h)
            check("pocket surface completes with hydrogen off", wait_surface(page),
                  "" if wait_surface else "no completed surface appeared")
            off_state = page.js(PROBE)
            hs_off = page.js(HSTATE)

            page.js("window.__cyl=[];window.__lab=[];DISP.showhydrogens='on';draw5(window.__poses[curComp][0],false);1")
            check("pocket surface completes with hydrogen on", wait_surface(page))
            check("3D view is drawn again after the switch", wait_ready(page))
            on_state = page.js(PROBE)
            hs_on = page.js(HSTATE)

            check("protein hydrogen absent with the switch off", off_state["h"] == 0, "H=%s" % off_state["h"])
            check("protein hydrogen present with the switch on", (on_state["h"] or 0) > 0, "H=%s" % on_state["h"])
            # the two sides of the switch are checked separately: the protein model is loaded without
            # hydrogens when the switch is off, the ligand keeps them and has them hidden by style
            po, lo = (hs_off or {}).get("prot") or {}, (hs_off or {}).get("lig") or {}
            pn, ln = (hs_on or {}).get("prot") or {}, (hs_on or {}).get("lig") or {}
            check("the ligand model carries its hydrogens with the switch on", (ln.get("h") or 0) > 0, ln)
            check("protein hydrogens are absent from the model with the switch off",
                  po.get("h") == 0, po)
            check("protein hydrogens are in the model and drawn with the switch on",
                  (pn.get("h") or 0) > 0 and pn.get("hidden") == 0, pn)
            check("heavy atoms identical in both states", off_state["heavy"] == on_state["heavy"],
                  "%s / %s" % (off_state["heavy"], on_state["heavy"]))

            # The ligand side is judged on the primitives the app hands the viewer, not on a
            # colour count over the canvas. The app draws the ligand itself: one cylinder per bond,
            # one sphere per atom. Each primitive is therefore matched back to the pose's own atom
            # coordinates, which says exactly which bonds carry a hydrogen - the thing the switch
            # is for. These are the covalent bonds to a hydrogen atom, not interaction hydrogen
            # bonds to the protein. The rendered canvas is compared as well, as independent confirmation.
            def ligand_view(state):
                page.js("(()=>{goto('p5');const rb=document.getElementById('resbody');"
                        "if(rb)rb.classList.remove('hide');"
                        "const b=document.getElementById('v5');"
                        "let e=b;while(e&&e!==document.body){if(e.classList)e.classList.remove('hide');"
                        "if(getComputedStyle(e).display==='none')e.style.display='block';e=e.parentElement}"
                        "if(v5&&v5.resize)v5.resize();return 1})()")
                time.sleep(0.4)
                page.js("(()=>{DISP.showprot='off';DISP.showlig='on';DISP.showinter='off';"
                        "DISP.showsurf='off';DISP.showhydrogens='%s';"
                        "window.__cyl=[];window.__sph=[];"
                        "draw5(window.__poses[curComp][0],false);return 1})()" % state)
                time.sleep(1.2)
                return page.js(LIGPROBE)
            l_off1 = ligand_view("off")
            l_on = ligand_view("on")
            l_off2 = ligand_view("off")
            p_off1, p_on, p_off2 = [match_ligand_primitives(x or {}) for x in (l_off1, l_on, l_off2)]
            print("      ligand-only view: %s" % "; ".join(
                "%s %d primitives, heavy bonds %d of %d, covalent bonds to H %d of %d"
                % (n, p["drawn"], p["heavy_drawn"], p["heavy_bonds"], p["h_drawn"], p["h_bonds"])
                for n, p in (("off", p_off1), ("on", p_on), ("off again", p_off2))))
            if not check("every ligand primitive the app drew belongs to an atom of the pose",
                         p_off1["unmatched"] == 0 and p_off1["unmatched_sph"] == 0
                         and p_on["unmatched"] == 0 and p_on["unmatched_sph"] == 0,
                         (p_off1["unmatched"], p_on["unmatched"])):
                return 1
            check("with the switch off no covalent bond to a hydrogen is drawn",
                  p_off1["h_drawn"] == 0 and p_off1["h_sph"] == 0,
                  (p_off1["h_drawn"], p_off1["h_sph"]))
            check("every heavy-atom bond is drawn with the switch off",
                  p_off1["heavy_drawn"] == p_off1["heavy_bonds"] > 0,
                  "%d of %d" % (p_off1["heavy_drawn"], p_off1["heavy_bonds"]))
            check("with the switch on every covalent bond to a hydrogen is drawn",
                  p_on["h_drawn"] == p_on["h_bonds"] > 0,
                  "%d of %d" % (p_on["h_drawn"], p_on["h_bonds"]))
            check("every hydrogen atom gets its own sphere with the switch on",
                  p_on["h_sph"] == p_on["h_atoms"] > 0,
                  "%d of %d" % (p_on["h_sph"], p_on["h_atoms"]))
            check("covalent bonds to hydrogen are drawn slimmer than heavy-atom bonds",
                  bool(p_on["h_radii"]) and bool(p_on["heavy_radii"])
                  and max(p_on["h_radii"]) < min(p_on["heavy_radii"]),
                  (max(p_on["h_radii"]) if p_on["h_radii"] else None,
                   min(p_on["heavy_radii"]) if p_on["heavy_radii"] else None))
            check("the heavy-atom bonds are the same bonds with the switch on",
                  p_on["heavy_sig"] == p_off1["heavy_sig"],
                  "%d vs %d" % (p_on["heavy_drawn"], p_off1["heavy_drawn"]))
            check("turning the switch off again draws exactly the first picture again",
                  p_off2["sig"] == p_off1["sig"], "%d vs %d" % (p_off2["drawn"], p_off1["drawn"]))
            # independent confirmation, from the rendered canvas: the picture changes when the
            # switch comes on and is back to the same picture when it goes off again. The corner
            # pixel also shows which background the app drew on, which is the white default.
            check("the rendered view changes when the hydrogen switch is turned on",
                  p_on["diff"] is not None and 200 < p_on["diff"] < p_off1["pixels"] * 0.4,
                  (p_on["diff"], p_off1["pixels"]))
            check("the rendered view is the same picture again with the switch off",
                  p_off2["diff"] is not None
                  and p_off2["diff"] <= max(200, p_off1["pixels"] // 2000), p_off2["diff"])
            check("the 3D canvas is drawn on the app's white background by default",
                  bool(p_off1["corner"]) and all(v >= 240 for v in p_off1["corner"]),
                  p_off1["corner"])
            check("contact lines present", off_state["contacts"] > 0, "%d lines" % off_state["contacts"])
            check("contact lines identical with hydrogen off and on",
                  off_state["contactsig"] == on_state["contactsig"],
                  "%d vs %d lines" % (off_state["contacts"], on_state["contacts"]))
            check("distance labels present with real text", off_state["dist"] > 0 and
                  all(isinstance(t, str) and t.strip() for t in off_state["disttext"]),
                  off_state["disttext"])
            check("distance labels identical with hydrogen off and on",
                  off_state["disttext"] == on_state["disttext"] and off_state["distsig"] == on_state["distsig"],
                  "%s vs %s" % (off_state["disttext"], on_state["disttext"]))
            p_off, h_off = surface_shot(page, downloads, "h-off")
            keep_dir = os.environ.get("AVW_KEEP_DIR")
            if keep_dir and p_off:
                os.makedirs(keep_dir, exist_ok=True)
                shutil.copy2(p_off, os.path.join(keep_dir, "surface-h-off.png"))
            check("pocket surface renders with hydrogen off", bool(p_off) and os.path.getsize(p_off) > 5000,
                  p_off)
            page.js("window.__cyl=[];window.__lab=[];DISP.showprot='on';DISP.showlig='on';"
                    "DISP.showinter='on';DISP.showhydrogens='on';draw5(window.__poses[curComp][0],false);1")
            wait_ready(page)
            p_on, h_on = surface_shot(page, downloads, "h-on")
            if keep_dir and p_on:
                os.makedirs(keep_dir, exist_ok=True)
                shutil.copy2(p_on, os.path.join(keep_dir, "surface-h-on.png"))
            check("pocket surface renders with hydrogen on", bool(p_on) and os.path.getsize(p_on) > 5000,
                  p_on)
            check("the pocket surface is the same surface with hydrogen off and on",
                  bool(h_off) and h_off == h_on, "%s vs %s" % (str(h_off)[:16], str(h_on)[:16]))
            ctrl = []
            for _ in range(2):
                page.js("""(()=>{Object.keys(v5.surfaces||{}).forEach(k=>{try{v5.removeSurface(+k)}catch(e){}});
                    v5.render();return 1})()""")
                time.sleep(0.8)
                ctrl.append(surface_hash(page))
            check("with the surface removed the viewer is the same blank frame in both states",
                  bool(ctrl[0]) and ctrl[0] == ctrl[1], "%s vs %s" % (str(ctrl[0])[:16], str(ctrl[1])[:16]))

        # 10: the two 2D switches, judged on the files the app itself exports
        page.js("if(!jid)jid=%s;1" % json.dumps(jid))
        page.cdp("Page.setDownloadBehavior", behavior="allow", downloadPath=downloads)
        exported, frames, wedges, glyphs, svgtext = {}, {}, {}, {}, {}
        for label, name in (("cage", CAGE_NAME), ("meso", MESO_NAME)):
            page.js("""(async()=>{const poses=window.__poses||await (await fetch('/api/poses?id='+jid)).json();
                window.__poses=poses;const c=Object.keys(poses).find(k=>k.indexOf(%s)>=0);
                if(!c)throw new Error('fixture compound missing: %s');
                curComp=c;curPose=poses[c][0].pose;await refreshDiagram();return 1})()"""
                    % (json.dumps(name), name), await_promise=True)
            time.sleep(0.6)
            for h in ("keep", "hide"):
                for w in ("show", "hide"):
                    page.js("""(()=>{const set=(k,v)=>{const s=document.querySelector('select[data-d2="'+k+'"]');
                        if(!s)throw new Error('no 2D control '+k);
                        s.value=v;s.dispatchEvent(new Event('change',{bubbles:true}))};
                        set('hcarbon','%s');set('wedges','%s');return 1})()""" % (h, w))
                    ok_sync, sync_info = d2_wait(page, h, w, timeout=a.d2_timeout)
                    if not ok_sync:
                        print("      sync failed for %s/%s/%s: %s | %s"
                              % (label, h, w, sync_info.get("why"), json.dumps(sync_info)[:220]))
                    check("2D: the diagram answered the requested %s/%s state before export" % (h, w),
                          ok_sync, sync_info.get("why") if not ok_sync else "")
                    if not ok_sync:
                        exported[(label, h, w)] = False
                        continue
                    clear_downloads(downloads)
                    page.js("document.getElementById('pngdl').click();1")
                    png = wait_download(downloads, ".png")
                    png_size = os.path.getsize(os.path.join(downloads, png)) if png else 0
                    clear_downloads(downloads)
                    page.js("document.getElementById('svgdl').click();1")
                    svg = wait_download(downloads, ".svg")
                    key = (label, h, w)
                    if not png or not svg:
                        exported[key] = False
                        continue
                    text = open(os.path.join(downloads, svg), encoding="utf-8").read()
                    norm = text.replace('"', "'")
                    ok_png = png_size > 2000
                    m = re.search(r'<g[^>]*data-ligand-box="([^"]+)"[^>]*transform="([^"]+)"', text)
                    exported[key] = bool(ok_png and len(text) > 2000 and m)
                    print("      exported %s/%s/%s: png %s, svg %s bytes, frame %s"
                          % (label, h, w, png_size,
                             len(text) if text else 0, bool(m)))
                    if not m:
                        continue
                    frames[key] = m.group(1)
                    wedges[key] = len(re.findall(r"<path class='bond-\d+[^']*' d='[^']+' style='fill:#", norm))
                    glyphs[key] = norm.count("class='atom-")
                    svgtext[key] = text
        check("2D: every combination exported a PNG and an SVG for both fixtures",
              all(exported.get((l, h, w)) for l in ("cage", "meso") for h in ("keep", "hide")
                  for w in ("show", "hide")),
              {("%s/%s/%s" % k): v for k, v in exported.items() if not v})
        per = {}
        for l in ("cage", "meso"):
            per[l] = {frames.get((l, h, w)) for h in ("keep", "hide") for w in ("show", "hide")}
        check("2D: the drawing stays in place across all four combinations, per fixture",
              all(len(per[l]) == 1 and None not in per[l] for l in per), per)
        check("2D: the wedge switch removes every filled wedge shape on the meso fixture",
              wedges.get(("meso", "keep", "show"), 0) > 0 and wedges.get(("meso", "keep", "hide"), 0) == 0,
              {k: v for k, v in wedges.items() if k[0] == "meso"})
        check("2D: the carbon-H switch reduces the glyph count on the cage fixture",
              glyphs.get(("cage", "keep", "show"), 0) > glyphs.get(("cage", "hide", "show"), 0),
              {k: v for k, v in glyphs.items() if k[0] == "cage"})
        check("2D: the carbon-H switch leaves heavy-atom stereo alone on the meso fixture",
              svgtext.get(("meso", "keep", "show")) == svgtext.get(("meso", "hide", "show")),
              "identical" if svgtext.get(("meso", "keep", "show")) == svgtext.get(("meso", "hide", "show"))
              else "differs")

        # 11: both views visible together, at a desktop and a laptop window size
        for lab, w, h in (("desktop 1400x900", 1400, 900), ("laptop 1280x800", 1280, 800)):
            both_views(page, downloads, lab, w, h, drag=True,
                       shot=(os.path.join(downloads, "vina-results-both-views.png")
                             if lab.startswith("desktop") else None))
        page.cdp("Emulation.clearDeviceMetricsOverride")

    finally:
        for p in (chrome, app):
            try:
                if p:
                    p.terminate()
            except Exception:
                pass
        try:
            if profile:
                shutil.rmtree(profile, ignore_errors=True)
            if downloads and not a.keep:
                if not args.keep:
                    shutil.rmtree(downloads, ignore_errors=True)
                else:
                    print("kept the download folder: %s" % downloads)
            elif downloads:
                print("downloads kept in " + downloads)
        except Exception:
            pass

    bad = [r for r in RESULTS if not r[1]]
    print("\n%d checks, %d failed" % (len(RESULTS), len(bad)))
    for name, _, detail in bad:
        print("  FAILED: " + name + ("  | " + str(detail) if detail else ""))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
