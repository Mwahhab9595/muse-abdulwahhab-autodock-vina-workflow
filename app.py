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
import threading, webbrowser, os, time, shutil, subprocess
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


def main():
    srv, port = vina_gui.make_server()
    url = f"http://localhost:{port}"
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    print(f"Abdulwahhab Vina Workflow running at {url}", flush=True)
    if "--no-open" in sys.argv:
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
            webview.create_window(f"{vina_gui.version.APP_NAME} {vina_gui.version.VERSION}", url, width=1360, height=860,
                                  min_size=(1000, 650), js_api=Api())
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
            webview.start(**_kw)     # returns when the window is closed
            return
        except Exception as e:
            print("Window could not open, using the browser instead:", e, flush=True)
    webbrowser.open(url)
    try:
        while True: time.sleep(3600)
    except KeyboardInterrupt: pass

if __name__ == "__main__":
    main()
