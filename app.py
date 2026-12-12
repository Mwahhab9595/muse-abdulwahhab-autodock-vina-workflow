#!/usr/bin/env python3
"""Abdulwahhab Vina Workflow entry point.
  app.py                 standalone window (WebView2); falls back to the browser if the window cannot open
  app.py --browser       force the browser
  app.py --no-open       server only
  app.py --engine ...    internal: run the docking engine (used by the app itself)"""
import sys
if len(sys.argv) > 1 and sys.argv[1] == "--engine":
    import dockflow
    dockflow.main(sys.argv[2:])
    sys.exit(0)
if len(sys.argv) > 1 and sys.argv[1] == "--selftest":
    # headless check used by the build: redock 3PTB/BEN with the bundled Vina and print the result
    import os, json, tempfile, csv
    import dockflow, vina_gui
    out = os.path.join(tempfile.mkdtemp(), "st")
    lib = os.path.join(tempfile.mkdtemp(), "lib.csv"); open(lib, "w").write("name,smiles\nBenzamidine,NC(=N)c1ccccc1\n")
    pdb = os.path.join(vina_gui.HERE, "examples", "3PTB.pdb")
    try: dockflow.main(["--pdb", pdb, "--ligand-id", "BEN", "--library", lib, "--out", out, "--exhaustiveness", "8"])
    except SystemExit as e: print("engine exit:", e)
    v = json.load(open(os.path.join(out, "validation.json")))
    msg = "SELFTEST %s rmsd %s vina %s" % ("PASS" if v.get("protocol_validated") else "FAIL",
                                           v.get("redock_top_rmsd"), v.get("redock_top_score"))
    print(msg, flush=True)
    try:   # the build reads this file, so a windowed build still reports a real result
        with open(os.environ.get("AVW_SELFTEST_OUT", "selftest_result.txt"), "a", encoding="utf-8") as f:
            f.write(msg + "\n")
    except Exception as e:
        print("could not write the selftest result file:", e, flush=True)
    sys.exit(0 if v.get("protocol_validated") else 1)
import threading, webbrowser, os, time, shutil, subprocess, json
import vina_gui


def _folder_dialog_kind():
    import webview
    fd = getattr(webview, "FileDialog", None)
    return fd.FOLDER if fd is not None else webview.FOLDER_DIALOG


class Api:
    """Calls the page can make into the program window. The browser fallback does not have these, and
    the page falls back to a plain download there."""

    def save_results(self, jid):
        """Ask for a folder and copy every output of that run into a new dated folder inside it."""
        try:
            import webview
            j = vina_gui.JOBS.get(jid)
            if not j:
                return {"ok": False, "error": "This run is no longer open in the program. "
                                               "Run the docking again, or use the ZIP download."}
            win = webview.windows[0] if getattr(webview, "windows", None) else None
            if win is None:
                return {"ok": False, "error": "The program window is not available."}
            picked = win.create_file_dialog(_folder_dialog_kind())
            if not picked:
                return {"ok": False, "cancelled": True}
            parent = picked[0] if isinstance(picked, (list, tuple)) else picked
            dest = os.path.join(str(parent), "AVW_results_" + time.strftime("%Y%m%d_%H%M%S"))
            os.makedirs(dest, exist_ok=True)
            n = 0
            for root, _, files in os.walk(j["out"]):
                rel = os.path.relpath(root, j["out"])
                target = dest if rel == "." else os.path.join(dest, rel)
                os.makedirs(target, exist_ok=True)
                for f in files:
                    shutil.copy2(os.path.join(root, f), os.path.join(target, f))
                    n += 1
            ic = os.path.join(j["base"], "input_check.csv")
            if os.path.exists(ic):
                shutil.copy2(ic, os.path.join(dest, "input_check.csv")); n += 1
            return {"ok": True, "folder": dest, "count": n}
        except Exception as e:
            return {"ok": False, "error": "Could not save the results: %s" % e}

    def open_folder(self, path):
        """Open a folder in the system file manager."""
        try:
            p = str(path or "")
            if not p or not os.path.isdir(p):
                return {"ok": False, "error": "That folder is not there any more."}
            if os.name == "nt":
                os.startfile(p)
            elif sys.platform == "darwin":
                subprocess.Popen(["open", p])
            else:
                subprocess.Popen(["xdg-open", p])
            return {"ok": True}
        except Exception as e:
            return {"ok": False, "error": "Could not open the folder: %s" % e}


def _no_page_zoom():
    """WebView2 zooms the whole page on Ctrl+wheel by default, and the program window has no use for
    that: Ctrl+wheel belongs to the 3D view's pocket surface. pywebview switches zoom control on for the
    Windows backend, so wrap its settings pass and switch it off. On any other platform, or if a future
    pywebview changes shape, this quietly does nothing."""
    try:
        from webview.platforms import edgechromium as ec
    except Exception:
        return
    orig = getattr(getattr(ec, "EdgeChrome", None), "_apply_settings", None)
    if orig is None or getattr(orig, "_avw_nozoom", False):
        return

    def patched(self, settings):
        orig(self, settings)
        try: settings.IsZoomControlEnabled = False
        except Exception: pass

    patched._avw_nozoom = True
    ec.EdgeChrome._apply_settings = patched



# ---- window geometry: open maximized the first time, remember size and state afterwards, and centre
#      an unmaximized window inside the work area of the monitor it belongs to (not the primary one).
def _win_state_path():
    return os.path.join(vina_gui.DATA, "window.json")


def _load_win_state():
    try:
        return json.load(open(_win_state_path(), encoding="utf-8"))
    except Exception:
        return {}


def _save_win_state(win):
    try:
        st = {"maximized": bool(getattr(win, "maximized", False))}
        if not st["maximized"]:
            st["width"] = int(win.width); st["height"] = int(win.height)
            st["x"] = int(win.x); st["y"] = int(win.y)
        os.makedirs(vina_gui.DATA, exist_ok=True)
        json.dump(st, open(_win_state_path(), "w", encoding="utf-8"))
    except Exception as e:
        print("could not save the window state:", e, flush=True)


def _centre_on_monitor(w, h, sx=None, sy=None):
    """Centre point for a w x h window inside the work area of the monitor nearest (sx, sy).
    Windows only; anywhere else the window manager decides."""
    if os.name != "nt":
        return (None, None)
    try:
        import ctypes
        from ctypes import wintypes
        user32 = ctypes.windll.user32

        class RECT(ctypes.Structure):
            _fields_ = [("left", ctypes.c_long), ("top", ctypes.c_long),
                        ("right", ctypes.c_long), ("bottom", ctypes.c_long)]

        class MONITORINFO(ctypes.Structure):
            _fields_ = [("cbSize", ctypes.c_ulong), ("rcMonitor", RECT), ("rcWork", RECT),
                        ("dwFlags", ctypes.c_ulong)]

        pt = wintypes.POINT(int(sx if sx is not None else user32.GetSystemMetrics(0) // 2),
                            int(sy if sy is not None else user32.GetSystemMetrics(1) // 2))
        hm = user32.MonitorFromPoint(pt, 2)                 # MONITOR_DEFAULTTONEAREST
        mi = MONITORINFO(); mi.cbSize = ctypes.sizeof(MONITORINFO)
        if not user32.GetMonitorInfoW(hm, ctypes.byref(mi)):
            return (None, None)
        wa = mi.rcWork
        ww, wh = wa.right - wa.left, wa.bottom - wa.top
        w, h = min(int(w), ww), min(int(h), wh)
        return (wa.left + (ww - w) // 2, wa.top + (wh - h) // 2)
    except Exception as e:
        print("could not centre the window:", e, flush=True)
        return (None, None)


def _apply_window_state(win, st):
    try:
        if st.get("maximized", True):
            try: win.maximize()
            except Exception: pass
            return
        w = int(st.get("width") or 1360); h = int(st.get("height") or 860)
        x, y = _centre_on_monitor(w, h, st.get("x"), st.get("y"))
        try: win.resize(w, h)
        except Exception: pass
        if x is not None:
            try: win.move(x, y)
            except Exception: pass
    except Exception as e:
        print("could not restore the window state:", e, flush=True)


def _set_windows_window_icon(win, ico):
    """Windows shows the Python icon in the title bar unless the window is told otherwise.
    pywebview 5 does it through webview.start(icon=...); this covers the versions where that
    parameter is missing, and sets the small title-bar icon from the .ico as well."""
    if os.name != "nt" or not os.path.isfile(ico):
        return
    try:
        import ctypes
        user32 = ctypes.windll.user32
        try:
            hwnd = int(win.native.Handle.ToInt64())
        except Exception:
            hwnd = user32.FindWindowW(None, "%s %s" % (vina_gui.version.APP_NAME, vina_gui.version.VERSION))
        if not hwnd:
            return
        LR_LOADFROMFILE, IMAGE_ICON, WM_SETICON = 0x0010, 1, 0x0080
        for which, metric in ((1, 11), (0, 49)):      # ICON_BIG / SM_CXICON, ICON_SMALL / SM_CXSMICON
            size = user32.GetSystemMetrics(metric) or (32 if which else 16)
            h = user32.LoadImageW(None, ico, IMAGE_ICON, size, size, LR_LOADFROMFILE)
            if h:
                user32.SendMessageW(hwnd, WM_SETICON, which, h)
    except Exception as e:
        print("could not set the window icon:", e, flush=True)


def main():
    srv, port = vina_gui.make_server()
    url = f"http://localhost:{port}"
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    print(f"Abdulwahhab Vina Workflow running at {url}", flush=True)
    if "--no-open" in sys.argv:
        vina_gui.register_shutdown(lambda: os._exit(0))
        try:
            while True: time.sleep(3600)
        except KeyboardInterrupt: return
    if "--browser" not in sys.argv:
        try:
            import webview
            _no_page_zoom()
            try:
                # without this the window cancels every download silently, so the export buttons did nothing
                webview.settings["ALLOW_DOWNLOADS"] = True
            except Exception as e:
                print("could not switch downloads on:", e, flush=True)
            _st = _load_win_state()
            webview.create_window(f"{vina_gui.version.APP_NAME} {vina_gui.version.VERSION}", url, width=1360, height=860,
                                  min_size=(1000, 650), js_api=Api())
            def _close_for_update():
                # Clean window close for a signed update: WebView2 exits in
                # order and the PyInstaller bootloader can remove _MEI...
                # without the error dialogs a hard os._exit() caused.
                for _w in list(getattr(webview, "windows", None) or []):
                    _w.destroy()
            vina_gui.register_shutdown(_close_for_update)
            # Windows reads the window icon from the exe, but the title bar falls back to the
            # Python icon when that is missing, so set it here too. webview.start(icon=...) only
            # exists from pywebview 5 on, hence the signature check.
            _kw = {}
            try:
                import inspect as _inspect
                _ico = os.path.join(vina_gui.HERE, "assets", "avw.ico")
                if os.path.isfile(_ico) and "icon" in _inspect.signature(webview.start).parameters:
                    _kw["icon"] = _ico
            except Exception as e:
                print("could not set the window icon:", e, flush=True)
            def _after_start():
                try:
                    _w = webview.windows[0]
                    _set_windows_window_icon(_w, os.path.join(vina_gui.HERE, "assets", "avw.ico"))
                    _apply_window_state(_w, _st)
                    _w.events.closing += lambda: _save_win_state(_w)
                except Exception as e:
                    print("could not set up the window state:", e, flush=True)
            webview.start(_after_start, **_kw)     # returns when the window is closed
            return
        except Exception as e:
            print("Window could not open, using the browser instead:", e, flush=True)
    vina_gui.register_shutdown(lambda: os._exit(0))
    webbrowser.open(url)
    try:
        while True: time.sleep(3600)
    except KeyboardInterrupt: pass

if __name__ == "__main__":
    main()
