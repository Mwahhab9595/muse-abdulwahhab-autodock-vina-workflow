"""Safe in-app update for the packaged Windows EXE.

The update is never silent: the user presses Install update.  The new EXE is
downloaded beside the current one, size/digest/PE-header checked, then a small
PowerShell helper waits for this process to exit, backs up the old EXE,
replaces it, relaunches it, and restores the backup if replacement fails.
Settings and results live in the user's AbdulwahhabVinaWorkflow folder, not
beside the EXE, so they are not touched.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import urllib.error
import urllib.request

import version


class UpdateError(ValueError):
    pass


def _tuple(v):
    return tuple(int(x) if x.isdigit() else 0 for x in re.split(r"[.\-]", str(v).lstrip("vV"))[:3])


def _get_json(url, opener=None):
    req = urllib.request.Request(url, headers={
        "Accept": "application/vnd.github+json",
        "User-Agent": "AbdulwahhabVinaWorkflow/%s" % version.VERSION,
    })
    try:
        with (opener or urllib.request.urlopen)(req, timeout=20) as r:
            return json.loads(r.read().decode("utf-8"))
    except Exception:
        raise UpdateError("Could not check GitHub for updates. Check the internet connection and try again.")


def check(opener=None):
    data = _get_json("https://api.github.com/repos/%s/releases/latest" % version.REPO, opener)
    tag = str(data.get("tag_name") or "").lstrip("vV")
    assets = data.get("assets") or []
    exe = next((a for a in assets if str(a.get("name", "")).lower().endswith(".exe")), None)
    return {
        "current": version.VERSION,
        "latest": tag,
        "newer": bool(tag and _tuple(tag) > _tuple(version.VERSION)),
        "url": data.get("html_url") or "",
        "download": (exe or {}).get("browser_download_url") or "",
        "asset_name": (exe or {}).get("name") or "",
        "asset_size": int((exe or {}).get("size") or 0),
        "asset_digest": str((exe or {}).get("digest") or ""),
        "notes": str(data.get("body") or "")[:1500],
        "can_install": bool(getattr(sys, "frozen", False) and os.name == "nt" and exe),
    }


def download_and_verify(info, dest, opener=None):
    url = info.get("download") or ""
    if not url.startswith("https://github.com/"):
        raise UpdateError("The update download address is not a trusted GitHub release address.")
    req = urllib.request.Request(url, headers={"User-Agent": "AbdulwahhabVinaWorkflow/%s" % version.VERSION})
    digest = hashlib.sha256()
    total = 0
    try:
        with (opener or urllib.request.urlopen)(req, timeout=60) as r, open(dest, "wb") as f:
            while True:
                chunk = r.read(1024 * 1024)
                if not chunk:
                    break
                total += len(chunk)
                if total > 500 * 1024 * 1024:
                    raise UpdateError("The downloaded update is unexpectedly large, so it was discarded.")
                digest.update(chunk)
                f.write(chunk)
    except UpdateError:
        _remove(dest)
        raise
    except Exception:
        _remove(dest)
        raise UpdateError("The update download failed. Your current version was not changed.")
    expected_size = int(info.get("asset_size") or 0)
    if expected_size and total != expected_size:
        _remove(dest)
        raise UpdateError("The update download was incomplete, so it was discarded. Your current version was not changed.")
    expected_digest = str(info.get("asset_digest") or "").lower()
    if expected_digest.startswith("sha256:") and digest.hexdigest() != expected_digest[7:]:
        _remove(dest)
        raise UpdateError("The update checksum did not match GitHub, so it was discarded. Your current version was not changed.")
    with open(dest, "rb") as f:
        if f.read(2) != b"MZ":
            _remove(dest)
            raise UpdateError("The downloaded update is not a Windows program, so it was discarded.")
    return {"path": dest, "size": total, "sha256": digest.hexdigest()}


def _remove(path):
    try:
        os.remove(path)
    except OSError:
        pass


def helper_script(pid, current_exe, new_exe):
    """PowerShell helper: wait, back up, replace, relaunch, roll back on failure."""
    def q(p):
        return "'" + str(p).replace("'", "''") + "'"
    return (
        "$ErrorActionPreference='Stop'\n"
        "try { Wait-Process -Id %d -Timeout 120 } catch {}\n"
        "$current=%s; $new=%s; $backup=$current+'.old'\n"
        "try {\n"
        "  if (Test-Path $backup) { Remove-Item $backup -Force }\n"
        "  Move-Item $current $backup -Force\n"
        "  try { Move-Item $new $current -Force } catch { Move-Item $backup $current -Force; throw }\n"
        "  Start-Process $current\n"
        "  Start-Sleep -Seconds 5\n"
        "  if (Test-Path $backup) { Remove-Item $backup -Force }\n"
        "} catch {\n"
        "  if ((-not (Test-Path $current)) -and (Test-Path $backup)) { Move-Item $backup $current -Force }\n"
        "  if (Test-Path $current) { Start-Process $current }\n"
        "}\n" % (int(pid), q(current_exe), q(new_exe))
    )


def install(info=None, opener=None, runner=None, current_exe=None, pid=None):
    if not getattr(sys, "frozen", False) or os.name != "nt":
        raise UpdateError("Automatic replacement works in the packaged Windows EXE. In this copy, download the new release from GitHub instead.")
    info = info or check(opener=opener)
    if not info.get("newer"):
        return {"ok": True, "updated": False, "message": "You already have the latest version (%s)." % version.VERSION}
    current = os.path.abspath(current_exe or sys.executable)
    folder = os.path.dirname(current)
    new_exe = os.path.join(folder, ".AbdulwahhabVinaWorkflow-update.exe")
    script = os.path.join(folder, ".AbdulwahhabVinaWorkflow-update.ps1")
    download_and_verify(info, new_exe, opener=opener)
    with open(script, "w", encoding="utf-8") as f:
        f.write(helper_script(pid or os.getpid(), current, new_exe))
    cmd = ["powershell.exe", "-NoProfile", "-ExecutionPolicy", "Bypass", "-WindowStyle", "Hidden", "-File", script]
    try:
        (runner or subprocess.Popen)(cmd, cwd=folder, close_fds=True)
    except Exception:
        _remove(new_exe)
        _remove(script)
        raise UpdateError("The update helper could not start. Your current version was not changed.")
    return {"ok": True, "updated": True, "latest": info.get("latest"),
            "message": "Update downloaded and verified. The app will close, replace itself, and reopen."}
