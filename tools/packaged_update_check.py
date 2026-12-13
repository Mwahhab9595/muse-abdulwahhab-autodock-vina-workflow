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
from urllib.parse import urlsplit
from collections import Counter
import websocket

HERE = Path(os.environ.get('AVW_PROBE_SOURCE', Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(HERE/'tools'))
sys.path.insert(0, str(HERE/'tests'))
from windows_display_check import free_port, start_chrome, run_body, wait_download, Page, http_json, BOTH_VIEWS_JS


def capture(p, dest):
    result=p.cdp('Page.captureScreenshot',format='png')
    dest.write_bytes(base64.b64decode(result['data']))


def _dismiss_save_dialog(pid, destination):
    # pywebview 6.2.1 uses a real WinForms SaveFileDialog for WebView2 downloads.
    # Match the application PID (including the one-file child), not just the title.
    from pywinauto import Desktop
    from pywinauto.findwindows import ElementNotFoundError
    desktop=Desktop(backend='uia'); end=time.monotonic()+16
    while time.monotonic()<end:
        try:
            dialogs=[w for w in desktop.windows(class_name='#32770') if w.process_id()==pid]
            for window in dialogs:
                field=window.child_window(auto_id='1001',control_type='Edit')
                save=window.child_window(auto_id='1',control_type='Button')
                if not field.exists(timeout=.25) or not save.exists(timeout=.25):continue
                field.set_edit_text(str(destination)); save.invoke()
                return
        except (ElementNotFoundError, RuntimeError, OSError):
            pass
        time.sleep(.25)
    raise RuntimeError(f'Native Save As dialog did not accept {destination.name} (app PID {pid})')


def download(p, selector, folder, ext):
    folder.mkdir()
    if getattr(p, 'native_pid', None):
        # CDP's download path cannot answer a host-level SaveFileDialog. Use the real OS dialog.
        from concurrent.futures import ThreadPoolExecutor
        target = folder/('export'+ext)
        with ThreadPoolExecutor(max_workers=1) as bg:
            dialog = bg.submit(_dismiss_save_dialog, p.native_pid, target)
            p.js(f"document.querySelector({json.dumps(selector)}).click()")
            dialog.result(timeout=22)
        f=wait_download(str(folder),ext,seconds=15)
        assert f and folder/f == target, selector
    else:
        p.cdp('Page.setDownloadBehavior',behavior='allow',downloadPath=str(folder))
        p.js(f"document.querySelector({json.dumps(selector)}).click()")
        f=wait_download(str(folder),ext,seconds=15)
        assert f,selector
    return folder/f


def api(base, path, data=None, token=None):
    headers={'Content-Type':'application/json','X-CSRF-Token':token or '', 'Origin': base} if data is not None else {}
    req=urllib.request.Request(base+path,data=json.dumps(data).encode() if data is not None else None,headers=headers)
    with urllib.request.urlopen(req,timeout=25) as r:return json.load(r)



_INTEGRITY_ERRORS = {}


def _integrity(pid):
    """Windows integrity level of a process, recorded as evidence rather than assumed.
    A failed read also records which call failed and its Win32 error code, so a diagnostic
    never has to guess why the answer was 'unknown'."""
    if os.name != 'nt':
        return 'n/a'
    try:
        import ctypes
        import ctypes.wintypes as wt
        adv = ctypes.windll.advapi32
        errors = _INTEGRITY_ERRORS.setdefault(int(pid), {})

        def failed(step):
            errors[step] = ctypes.windll.kernel32.GetLastError()
            return 'unknown'

        h = adv.OpenProcess(0x1000, False, int(pid))
        if not h:
            return failed('OpenProcess')
        try:
            tok = wt.HANDLE()
            if not adv.OpenProcessToken(h, 0x0008, ctypes.byref(tok)):
                return failed('OpenProcessToken')
            try:
                size = wt.DWORD(0)
                if not adv.GetTokenInformation(tok, 25, None, 0, ctypes.byref(size)) \
                        and ctypes.windll.kernel32.GetLastError() != 122:  # 122 = the expected too-small buffer
                    return failed('GetTokenInformation(size)')
                buf = ctypes.create_string_buffer(size.value)
                if not adv.GetTokenInformation(tok, 25, buf, size, ctypes.byref(size)):
                    return failed('GetTokenInformation')
                rid = ctypes.cast(buf, ctypes.POINTER(wt.DWORD))[0]
                return {0: 'untrusted', 4096: 'low', 8192: 'medium',
                        12288: 'high', 16384: 'system'}.get(rid, '0x%x' % rid)
            finally:
                ctypes.windll.kernel32.CloseHandle(tok)
        finally:
            ctypes.windll.kernel32.CloseHandle(h)
    except Exception:
        return 'unknown'


def _lan_ip():
    import socket
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    try:
        s.connect(('8.8.8.8', 80))
        return s.getsockname()[0]
    except OSError:
        return ''
    finally:
        s.close()


def _debugger_is_loopback_only(port):
    """The DevTools port must answer on loopback and nowhere else."""
    import socket
    lan = _lan_ip()
    if not lan or lan.startswith('127.'):
        return False, 'no non-loopback interface to test'
    probe = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    probe.settimeout(2)
    try:
        probe.connect((lan, port))
        return False, lan
    except OSError:
        return True, lan
    finally:
        probe.close()


class _StandardUserProcess:
    """psutil handle to an app started through runas /trustlevel, which returns no PID."""
    def __init__(self, proc):
        self._p = proc
        self.pid = proc.pid

    def poll(self):
        try:
            return None if self._p.is_running() and self._p.status() != 'zombie' else 0
        except Exception:
            return 0

    def terminate(self):
        try:
            self._p.terminate()
        except Exception:
            pass

    def kill(self):
        try:
            self._p.kill()
        except Exception:
            pass


def _find_app_process(exe, after):
    """The packaged app started by runas: newest process whose executable is our target."""
    import psutil
    target = os.path.normcase(os.path.abspath(str(exe)))
    for proc in psutil.process_iter(['pid', 'exe', 'create_time']):
        try:
            info = proc.info
            if info.get('exe') and os.path.normcase(os.path.abspath(info['exe'])) == target:
                if (info.get('create_time') or 0) >= after - 1:
                    return proc
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            continue
    return None


def _process_snapshot():
    if os.name!='nt':return []
    import psutil
    out=[]
    for p in psutil.process_iter(['pid','ppid','name','cmdline']):
        try:out.append(p.info)
        except (psutil.NoSuchProcess,psutil.AccessDenied):continue
    return out


def _owned_windows_processes(root, profile):
    # The job owns only its EXE descendants and WebView subprocesses with this unique test profile.
    rows=_process_snapshot(); ids={root}; profile=str(profile).lower().replace('/', '\\')
    for row in rows:
        cmd=' '.join(row.get('cmdline') or []).lower().replace('/', '\\')
        if (row.get('name') or '').lower()=='msedgewebview2.exe' and profile in cmd:ids.add(row['pid'])
    while True:
        extra={row['pid'] for row in rows if row['ppid'] in ids} - ids
        if not extra:break
        ids.update(extra)
    return [row for row in rows if row['pid'] in ids]


def stop(process, profile=None, page=None):
    if not process:return
    if page:
        try:page.ws.close()
        except OSError:pass
        h=getattr(page,'native_hwnd',None)
        if h:
            try:
                import win32con,win32gui,win32process
                if win32gui.IsWindow(h) and win32process.GetWindowThreadProcessId(h)[1]==page.native_pid:
                    win32gui.PostMessage(h,win32con.WM_CLOSE,0,0)
                    process.wait(timeout=5)
            except (OSError,subprocess.TimeoutExpired):pass
    if os.name=='nt' and profile:
        import psutil
        rows=_owned_windows_processes(process.pid,profile)
        handles=[]
        for row in sorted(rows,key=lambda x:x['pid']==process.pid):
            try:
                item=psutil.Process(row['pid']);item.terminate();handles.append(item)
            except (psutil.NoSuchProcess,psutil.AccessDenied):pass
        _,alive=psutil.wait_procs(handles,timeout=4)
        for item in alive:
            try:item.kill()
            except (psutil.NoSuchProcess,psutil.AccessDenied):pass
        psutil.wait_procs(alive,timeout=4)
    if process.poll() is None:
        process.terminate()
        try: process.wait(timeout=8)
        except subprocess.TimeoutExpired: process.kill();process.wait(timeout=8)


def choose_target(tabs, base):
    """Match the expected local app on that exact port, not DevTools or another browser tab."""
    expected=urlsplit(base).port
    for target in tabs:
        url=urlsplit(target.get('url',''))
        ws=urlsplit(target.get('webSocketDebuggerUrl',''))
        if (target.get('type')=='page' and url.scheme=='http' and url.hostname in ('localhost','127.0.0.1','::1')
            and url.port==expected and url.path in ('','/') and ws.scheme=='ws'
            and ws.hostname in ('localhost','127.0.0.1','::1')):return target
    return None


def _native_window(process, profile, expected_title):
    import win32gui,win32process
    ids={r['pid'] for r in _owned_windows_processes(process.pid,profile)}
    found=[]
    def visit(h,_):
        pid=win32process.GetWindowThreadProcessId(h)[1]
        if pid in ids and win32gui.IsWindowVisible(h) and win32gui.GetWindowText(h)==expected_title:
            found.append((h,pid))
    win32gui.EnumWindows(visit,None)
    return found[0] if found else (None,None)


def main():
    a=argparse.ArgumentParser()
    a.add_argument('--chrome',default='/usr/bin/google-chrome')
    a.add_argument('--output',type=Path,required=True)
    a.add_argument('--exe',type=Path)
    a.add_argument('--native',action='store_true')
    a=a.parse_args()
    out=a.output.resolve();out.mkdir(parents=True)
    if a.native and (os.name != "nt" or not a.exe): raise ValueError("Native requires a Windows exe")
    p=None;chrome=None;server=None;profile=None
    with tempfile.TemporaryDirectory(prefix='avw-update-check-',ignore_cleanup_errors=True) as home:
        root=Path(home)/'AbdulwahhabVinaWorkflow'; runs=root/'runs';port=free_port();base=f'http://localhost:{port}'
        env=dict(os.environ, HOME=home, USERPROFILE=home, AVW_PORT=str(port))
        if os.name!='nt':env['PYTHONUSERBASE']=str(Path.home()/'.local')
        debug=free_port()
        native_profile=Path(home)/'isolated-webview'
        if a.native:
            env['WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS']=f'--remote-debugging-port={debug}'
            env['WEBVIEW2_USER_DATA_FOLDER']=str(native_profile)
            env.pop('WEBVIEW2_WAIT_FOR_SCRIPT_DEBUGGER',None)
            env.pop('WEBVIEW2_PIPE_FOR_SCRIPT_DEBUGGER',None)
        cmd=([str(a.exe.resolve())] if a.exe else [sys.executable,str(HERE/'app.py')])+([] if a.native else ['--no-open'])
        log=(out/'server.log').open('w')
        def start_server():
            startup=time.monotonic()+60
            host_integrity=_integrity(os.getpid()) if (a.native and os.name=='nt') else 'n/a'
            if a.native and os.name=='nt' and host_integrity!='medium':
                # One ordinary standard-user launch of the exact packaged binary: an elevated host
                # ignores browser flags that arrive through the local environment, and the runner
                # runs its steps elevated. runas /trustlevel drops to a restricted token without
                # touching any runner security setting. When the host is already a standard user
                # the EXE is started directly instead, so the app inherits that same token rather
                # than being pushed through runas a second time; the assertion in native_page that
                # the app process must be medium integrity is unchanged.
                started=time.time()
                runas=subprocess.Popen(['runas','/trustlevel:0x20000',subprocess.list2cmdline(cmd)],env=env,
                                       stdout=log,stderr=subprocess.STDOUT)
                p=None
                while time.monotonic()<startup and p is None:
                    found=_find_app_process(a.exe,started)
                    if found:p=_StandardUserProcess(found)
                    else:time.sleep(.3)
                if p is None:
                    runas.terminate()
                    raise RuntimeError('The packaged app did not appear as a standard-user process')
            else:
                p=subprocess.Popen(cmd,cwd=HERE,env=env,stdout=log,stderr=subprocess.STDOUT)
            while time.monotonic()<startup:
                if p.poll() is not None:break
                try:
                    v=http_json(base+'/api/about',2)
                    if v.get('app')=='Abdulwahhab Vina Workflow' and v.get('version')=='2.5.9':
                        print(f'App HTTP startup OK: version {v["version"]} (PID {p.pid})',flush=True)
                        return p
                    if a.exe:
                        stop(p,native_profile if a.native else None)
                        raise RuntimeError(f'Unexpected app/version for packaged target: {v.get("app")}, {v.get("version")}')
                    if v.get('app')=='Abdulwahhab Vina Workflow':return p
                except (OSError,ValueError):pass
                time.sleep(.20)
            state=p.poll();stop(p,native_profile if a.native else None)
            raise RuntimeError(f'App server did not start (PID {p.pid}, process exit {state})')
        def native_page(process):
            diag={'app_http':True,'window':False,'cdp':False,'target':False,'bridge':False}
            # The documented environment-flag behaviour only holds for a non-elevated host, so the
            # check requires a standard-user (medium integrity) app process and fails otherwise.
            diag['integrity']={'check_process':_integrity(os.getpid()),
                               'app_process':_integrity(process.pid)}
            diag['integrity_errors']={str(k):dict(v) for k,v in _INTEGRITY_ERRORS.items()}
            def write_diag():
                try:
                    (out/'native-startup-diagnostics.json').write_text(json.dumps(diag,indent=2))
                except OSError:
                    pass
            write_diag()   # the record exists even when the gate below is what fails
            if diag['integrity']['app_process']!='medium':
                raise RuntimeError('Native check needs a standard-user app process; got integrity '
                                   +repr(diag['integrity']['app_process']))
            error=None; observations=Counter(); deadline=time.monotonic()+50
            while time.monotonic()<deadline:
                if process.poll() is not None:
                    raise RuntimeError(f'Native app process exited before the window was verified ({process.returncode})')
                try:
                    hwnd,pid=_native_window(process,native_profile,'Abdulwahhab Vina Workflow 2.5.9')
                    if hwnd:diag.update(window=True, window_pid=pid)
                    observations['window_found' if hwnd else 'window_missing']+=1
                    version=http_json(f'http://127.0.0.1:{debug}/json/version',2)
                    diag.update(cdp=True, cdp_browser=version.get('Browser',''))
                    observations['cdp_available']+=1
                    tabs=http_json(f'http://127.0.0.1:{debug}/json/list',2)
                    t=choose_target(tabs,base)
                    diag['observed_targets']=[(x.get('type'),urlsplit(x.get('url','')).scheme,
                        urlsplit(x.get('url','')).hostname,urlsplit(x.get('url','')).path) for x in tabs][:8]
                    if t:
                        observations['app_target_found']+=1
                        diag['target']=True
                        page=Page()
                        try:
                            page.ws=websocket.create_connection(t['webSocketDebuggerUrl'],timeout=3,suppress_origin=True)
                            flags=page.js("(()=>({platform:window.pywebview?.platform||'',chromeBridge:typeof window.chrome?.webview?.postMessage==='function',api:typeof window.pywebview?.api?.save_results==='function',loaded:document.readyState==='complete'}))()")
                            diag['page_flags']=flags
                            # Some WebView2 runtimes use a Chromium UA on the CDP metadata endpoint.
                            # Require the actual injected edgechromium bridge and the EXE-owned native window.
                            if hwnd and flags=={'platform':'edgechromium','chromeBridge':True,'api':True,'loaded':True}:
                                # Nonmutating bridge round trip: early-return on an empty folder path.
                                result=page.js("Promise.race([window.pywebview.api.open_folder(''),new Promise((_,reject)=>setTimeout(()=>reject(Error('native bridge timeout')),1200))])",True)
                                if isinstance(result,dict) and result.get('ok') is False and 'error' in result:
                                    loopback_only,iface=_debugger_is_loopback_only(debug)
                                    diag['debugger_loopback_only']=loopback_only
                                    diag['debugger_interface']=iface
                                    if not loopback_only:
                                        raise RuntimeError('DevTools port answered beyond loopback on '+iface)
                                    diag['bridge']=True;page.native_pid=pid;page.native_hwnd=hwnd
                                    diag['observations']=dict(observations)
                                    print('Native startup diagnostics: '+json.dumps(diag,sort_keys=True),flush=True)
                                    return page
                        except (OSError,RuntimeError,websocket.WebSocketException) as e:
                            error=f'{type(e).__name__}: {e}'
                        if page.ws:page.ws.close()
                except (OSError,RuntimeError,ValueError,websocket.WebSocketException) as e:
                    error=f'{type(e).__name__}: {e}'
                time.sleep(.4)
            diag['webview_process_seen']=any((r.get('name') or '').lower()=='msedgewebview2.exe'
                                            for r in _owned_windows_processes(process.pid,native_profile))
            diag['last_error']=error
            diag['observations']=dict(observations)
            (out/'native-startup-diagnostics.json').write_text(json.dumps(diag,indent=2))
            raise RuntimeError('Native startup/attachment unverified: '+json.dumps(diag,sort_keys=True))
        def viewport():
            p.cdp('Emulation.setDeviceMetricsOverride',width=1500,height=1100,deviceScaleFactor=1,mobile=False)
        try:
            server=start_server()
            if a.native:p=native_page(server)
            else:chrome,p,profile=start_chrome(a.chrome,base)
            viewport()
            print('Host:', 'native Edge WebView2 + pywebview bridge' if a.native else ('Chromium on packaged EXE server' if a.exe else 'Chromium on source server'),flush=True)
            assert p.wait_for("typeof J==='function'&&document.querySelectorAll('nav button').length===10")
            nav=p.js("Array.from(document.querySelectorAll('nav button'),b=>b.lastChild.textContent.trim())")
            assert nav==['Protein','Compounds','Validate & Set Box','Run','Results','ADME & Likeness','Run History','Settings','Guide','About'],nav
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
            if a.native:stop(server,native_profile,p);p=None
            else:stop(server)
            server=start_server()
            if a.native:p=native_page(server);viewport()
            else:p.cdp('Page.reload',ignoreCache=True)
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
            p.js("d2Svg().scrollIntoView({block:'center',behavior:'instant'})")
            g=p.js(BOTH_VIEWS_JS);assert g['onCircle'],g
            labels_js="""(()=>{const s=d2Svg(), id=s.querySelector('circle[data-residue]').dataset.residue;
                return [...s.querySelectorAll('text[data-residue-owner]')].filter(e=>e.dataset.residueOwner===id)
                 .map(e=>[e.textContent,+e.getAttribute('x'),+e.getAttribute('y')])})()"""
            first=p.js(labels_js);assert len(first)==2,first
            x,y=g['pt']['x'],g['pt']['y'];p.mouse('mousePressed',x,y)
            for i in range(1,5):p.mouse('mouseMoved',x+7*i,y+2*i)
            p.mouse('mouseReleased',x+28,y+8,buttons=0)
            second=p.js(labels_js);d=[(b[1]-a[1],b[2]-a[2]) for a,b in zip(first,second)]
            assert len(d)==2 and all(abs(a-b)<.15 for a,b in zip(*d)) and d[0] != (0,0),d
            p.js("$('d2posreset').click()")
            assert p.js(labels_js)==first
            # The 2D label switch and the PNG/SVG the app exports, on the diagram already on screen.
            labels_2d="""(()=>{const s=d2Svg(),c=s.querySelector('circle[data-residue]');
                return [...s.querySelectorAll('text[data-residue-owner]')]
                 .filter(e=>e.dataset.residueOwner===c.dataset.residue).map(e=>e.textContent)})()"""
            chain_on=p.js(labels_2d);assert chain_on,chain_on
            p.js("$('d2adv').open=true;document.querySelector('[data-d2=labelchain]').click()")
            assert p.wait_for("(()=>{const s=d2Svg();if(!s)return false;const c=s.querySelector('circle[data-residue]');"
                              "const t=[...s.querySelectorAll('text[data-residue-owner]')].filter(e=>e.dataset.residueOwner===c.dataset.residue);"
                              "return t.length&&t.map(e=>e.textContent).join('|')!==%s})()" % json.dumps('|'.join(chain_on)),15)
            chain_off=p.js(labels_2d);assert chain_off and chain_off!=chain_on,(chain_on,chain_off)
            p.js("document.querySelector('[data-d2=labelchain]').click()")
            assert p.wait_for("(()=>{const s=d2Svg();if(!s)return false;const c=s.querySelector('circle[data-residue]');"
                              "return [...s.querySelectorAll('text[data-residue-owner]')].filter(e=>e.dataset.residueOwner===c.dataset.residue)"
                              ".map(e=>e.textContent).join('|')===%s})()" % json.dumps('|'.join(chain_on)),15)
            svg=download(p,'#svgdl',out/'svg','.svg');png=download(p,'#pngdl',out/'png','.png')
            assert png.stat().st_size>10000 and svg.stat().st_size>2000,(png.stat().st_size,svg.stat().st_size)
            assert p.js("(()=>{const a=$('v5').getBoundingClientRect(),b=$('d2').getBoundingClientRect();return a.right<b.left&&Math.abs(a.top-b.top)<2})()")
            assert p.js("!!$('v5').querySelector('canvas')&&!!ligModel&&ligModel.selectedAtoms({}).length>0")
            assert p.js("ligModel.selectedAtoms({}).some(a=>a.bonds.length>0)")
            time.sleep(.9);capture(p,out/'03-2d-label-chain-and-exports.png')
            p.js("document.querySelector('nav button[data-p=p5]').click()")
            assert p.wait_for("$('savedchip').textContent.includes('2026-11-30')&&!!d2Svg()&&!!$('v5').querySelector('canvas')",18)
            p.js("document.querySelector('nav button[data-p=padme]').click();comps=[{name:'Benzamidine',smiles:'NC(=N)c1ccccc1',level:'ok'}];$('adme-go').click()")
            assert p.wait_for("$('adme-out').textContent.includes('Benzamidine')&&!!$('adme-out').querySelector('svg')",12)
            assert download(p,'#adme-csv',out/'adme','.csv').read_text().find('Benzamidine')>=0
            after={str(f.relative_to(runs)):hashlib.sha256(f.read_bytes()).hexdigest() for f in runs.rglob('*') if f.is_file()}
            assert before==after,'Viewing a saved/imported run wrote completed run files'
            print('PASS: sidebar; new results unmarked; actual Vina docking, server restart and restored scores/poses; older run, incomplete run untouched; drag; 2D label switch and PNG/SVG export; ADME CSV; unchanged saved run files.')
        except Exception:
            # Preserve the primary failure and whatever evidence is already available.
            if p:
                try:capture(p,out/'failure-last-frame.png')
                except (OSError,RuntimeError,websocket.WebSocketException):pass
            raise
        finally:
            if a.native:
                try:stop(server,native_profile,p)
                except Exception as cleanup_error:print(f'Native cleanup warning: {cleanup_error}',file=sys.stderr,flush=True)
            else:
                if p:p.ws.close()
                stop(chrome);stop(server)
            log.close()
            if profile:shutil.rmtree(profile,ignore_errors=True)

if __name__=='__main__':main()
