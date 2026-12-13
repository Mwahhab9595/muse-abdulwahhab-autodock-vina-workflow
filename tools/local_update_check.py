"""Drive the real local app with Chrome. Uses only benign bundled trypsin fixtures.
Needs Chrome, websocket-client, pinned dependencies, and Vina 1.2.7 CLI via AVW_VINA.
Usage: python tools/local_update_check.py --output path
"""
import argparse
import base64
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE/'tests'))
from test_update_viewers import complex_fixture
from windows_display_check import free_port, start_chrome, run_body, wait_download


def capture(p, dest):
    result=p.cdp('Page.captureScreenshot',format='png')
    dest.write_bytes(base64.b64decode(result['data']))


def download(p, selector, folder, ext):
    folder.mkdir()
    p.cdp('Page.setDownloadBehavior',behavior='allow',downloadPath=str(folder))
    p.js(f"document.querySelector({json.dumps(selector)}).click()")
    f=wait_download(str(folder),ext,seconds=12)
    assert f, selector
    return folder/f


def load_file(p, file):
    node=p.cdp('DOM.getDocument')['root']['nodeId']
    inp=p.cdp('DOM.querySelector',nodeId=node,selector='#extfile')['nodeId']
    p.cdp('DOM.setFileInputFiles',files=[str(file)],nodeId=inp)
    p.js("$('extload').click()")
    assert p.wait_for("!$('extchoose').classList.contains('hide')",12),p.js("$('extmsg').textContent")


def api(base, path, data=None, token=None):
    headers={'Content-Type':'application/json','X-CSRF-Token':token or '', 'Origin': base} if data is not None else {}
    req=urllib.request.Request(base+path,data=json.dumps(data).encode() if data is not None else None,headers=headers)
    with urllib.request.urlopen(req,timeout=25) as r:return json.load(r)


def stop(process):
    if process:
        process.terminate()
        try: process.wait(timeout=8)
        except subprocess.TimeoutExpired: process.kill();process.wait(timeout=8)


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--chrome',default='/usr/bin/google-chrome')
    a.add_argument('--output',type=Path,required=True)
    a=a.parse_args()
    out=a.output.resolve();out.mkdir(parents=True)
    p=None;chrome=None;server=None;profile=None
    with tempfile.TemporaryDirectory(prefix='avw-update-check-') as home:
        root=Path(home)/'AbdulwahhabVinaWorkflow'; runs=root/'runs';port=free_port();base=f'http://localhost:{port}'
        env=dict(os.environ,HOME=home,PYTHONUSERBASE=str(Path.home()/'.local'),AVW_PORT=str(port))
        log=(out/'server.log').open('w')
        def start_server():
            p=subprocess.Popen([sys.executable,str(HERE/'app.py'),'--no-open'],cwd=HERE,env=env,stdout=log,stderr=subprocess.STDOUT)
            for _ in range(100):
                try: api(base,'/api/jobs');return p
                except OSError: time.sleep(.12)
            stop(p);raise RuntimeError('local app did not start')
        try:
            server=start_server()
            chrome,p,profile=start_chrome(a.chrome,base)
            p.cdp('Emulation.setDeviceMetricsOverride',width=1500,height=1100,deviceScaleFactor=1,mobile=False)
            assert p.wait_for("typeof J==='function'&&document.querySelectorAll('nav button').length===11")
            nav=p.js("Array.from(document.querySelectorAll('nav button'),b=>b.lastChild.textContent.trim())")
            assert nav==['Protein','Compounds','Validate & Set Box','Run','Results','ADME & Likeness','Run History','Viewer','Settings','Guide','About'],nav
            p.js("document.querySelector('nav button[data-p=p5]').click()")
            assert p.js("$('savedchip').classList.contains('hide')&&$('noresult').textContent.includes('No results')")
            token=p.js('CSRF')
            body=run_body(str(HERE));body['compounds']=body['compounds'][:1]
            body.update(cpu=1,num_poses=2)
            start=api(base,'/api/run',body,token); jid=start['id']
            p.js(f'startPoll({json.dumps(jid)})')
            assert p.wait_for("activeRunId===null&&!!d2Svg()&&!!$('v5').querySelector('canvas')",100),p.js("$('log').textContent")
            assert p.js("$('savedchip').classList.contains('hide')")
            orig=api(base,'/api/poses?id='+jid); before_ranks=api(base,'/api/results?id='+jid)['ranked'];assert orig and before_ranks
            assert len(next(iter(orig.values())))>=2
            files=runs/jid/'results'
            older=runs/'20261130-090500'/'results';shutil.copytree(files,older)
            stale=runs/'20261210-105959'/'results';stale.mkdir(parents=True);(stale/'ranked.csv').write_text('compound,pose\nIncomplete,1\n')
            before={str(f.relative_to(runs)):hashlib.sha256(f.read_bytes()).hexdigest() for f in runs.rglob('*') if f.is_file()}
            # A real server restart, same browser reload, same fixture/result files.
            stop(server);server=start_server();p.cdp('Page.reload',ignoreCache=True)
            assert p.wait_for(f'typeof jid!=="undefined"&&jid==={json.dumps(jid)}',15)
            p.js("document.querySelector('nav button[data-p=phist]').click()")
            assert p.wait_for("document.querySelectorAll('#historylist .runrow').length===3")
            capture(p,out/'01-run-history.png')
            p.js("Array.from(document.querySelectorAll('#historylist .runrow')).find(r=>r.textContent.includes('2026-11-30')).querySelector('button').click()")
            assert p.wait_for("$('savedchip').textContent.includes('2026-11-30')&&!!d2Svg()&&!!$('v5').querySelector('canvas')",18)
            assert p.js("!$('savedchip').classList.contains('hide')")
            p.js("document.querySelector('#poselist [data-p=\"2\"]').click()")
            assert p.wait_for("curPose===2&&diagData&&diagData.svg.includes('pose 2')",20)
            assert api(base,'/api/poses?id=20261130-090500')==orig and api(base,'/api/results?id=20261130-090500')['ranked']==before_ranks
            capture(p,out/'02-saved-results.png')
            # In externally imported fixtures, one combined file with MODEL 2 and 7, and an
            # explicit ligand bond graph; then a single-model fallback with no CONECT.
            ext=out/'fixture-models-2-and-7.pdb';ext.write_text(complex_fixture(multi=True).replace('MODEL        7', 'MODEL        7\nREMARK VINA RESULT: -7.25 0.0 0.0'))
            p.js("document.querySelector('nav button[data-p=pext]').click()")
            load_file(p,ext)
            assert p.js("Array.from($('extmodel').options,x=>x.textContent)")==['Model 2','Model 7']
            p.js("$('extview').click()")
            assert p.wait_for("diagData&&diagData.svg.includes('Model 2')&&!!$('v5').querySelector('canvas')",18)
            assert p.js("ligModel.selectedAtoms({})[0].x")==-1.853
            p.js("$('extmodel').value='2';$('extmodel').dispatchEvent(new Event('change'));$('extview').click()")
            assert p.wait_for("diagData&&diagData.svg.includes('Model 7')&&!!$('v5').querySelector('canvas')",18)
            assert abs(p.js("ligModel.selectedAtoms({})[0].x")-(-1.603))<0.001
            assert p.js("$('vt').textContent.includes('Original score in PDB (Vina): -7.25')")
            assert p.js("ligModel.selectedAtoms({}).some(a=>a.bonds.length>0)")
            assert p.js("(()=>{const a=$('v5').getBoundingClientRect(),b=$('d2').getBoundingClientRect();return a.right<b.left&&Math.abs(a.top-b.top)<2})()")
            time.sleep(.9);capture(p,out/'03-external-model7.png')
            p.js("$('d2adv').open=true;const c=document.querySelector('[data-d2=labelchain]');c.click()")
            assert p.wait_for("!!d2Svg()&&d2Svg().querySelector('text[data-circle-line=\"2\"][data-residue-owner=\"Asp189:A\"]').textContent==='189'",15)
            svg=download(p,'#svgdl',out/'svg','.svg');png=download(p,'#pngdl',out/'png','.png');assert png.stat().st_size>10000
            assert '>189</text>' in svg.read_text() and '>A:189</text>' not in svg.read_text()
            fallback=out/'fixture-no-conect.pdb';fallback.write_text(complex_fixture(conect=False))
            load_file(p,fallback);p.js("$('extview').click()")
            assert p.wait_for("$('extmsg').textContent.includes('2D and contact annotations unavailable')&&!!$('v5').querySelector('canvas')",18)
            assert p.js("$('svgdl').disabled&&$('pngdl').disabled&&ligModel.selectedAtoms({}).length===9")
            capture(p,out/'04-external-3d-only.png')
            p.js("document.querySelector('nav button[data-p=p5]').click()")
            assert p.wait_for("$('savedchip').textContent.includes('2026-11-30')&&!!d2Svg()&&!!$('v5').querySelector('canvas')",18)
            p.js("document.querySelector('nav button[data-p=padme]').click();comps=[{name:'Benzamidine',smiles:'NC(=N)c1ccccc1',level:'ok'}];$('adme-go').click()")
            assert p.wait_for("$('adme-out').textContent.includes('Benzamidine')&&!!$('adme-out').querySelector('svg')",12)
            assert download(p,'#adme-csv',out/'adme','.csv').read_text().find('Benzamidine')>=0
            after={str(f.relative_to(runs)):hashlib.sha256(f.read_bytes()).hexdigest() for f in runs.rglob('*') if f.is_file()}
            assert before==after,'Viewing a saved/imported run wrote completed run files'
            print('PASS: sidebar; new results unmarked; actual Vina docking, server restart and restored scores/poses; older run, incomplete run untouched; external models and alternate coords; PNG/SVG, hide chain; 3D-only fallback; ADME CSV; unchanged saved run files.')
        finally:
            if p:p.ws.close()
            stop(chrome);stop(server);log.close()
            if profile:shutil.rmtree(profile,ignore_errors=True)

if __name__=='__main__':main()
