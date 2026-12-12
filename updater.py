"""Manual, signed in-app update for the packaged Windows EXE.

Nothing is checked on open.  The user presses Check for updates, then
Install update now.  Before replacement the app downloads the release
update manifest, verifies its Ed25519 signature against the public key
embedded below, and checks the EXE size and SHA-256 from that signed
manifest.  A tampered EXE or manifest is refused.  This is update-channel
signing, not Windows Authenticode: it does not remove SmartScreen warnings.

The private signing key is never in this repository; release builds read it
from the AVW_UPDATE_SIGNING_KEY_B64 GitHub Actions secret.
"""
import base64
import hashlib
import json
import os
import re
import subprocess
import sys
import time
import socket
import urllib.error
import urllib.request

import version

MANIFEST_NAME = "AbdulwahhabVinaWorkflow-update.json"
EXE_NAME = "AbdulwahhabVinaWorkflow.exe"
# Ed25519 public key (raw 32 bytes, base64).  Public by design.
UPDATE_PUBLIC_KEY_B64 = "aptSx3IgotHrzrq/LqbusRhzGRwX2e2vwO4XenPP1vU="


class UpdateError(ValueError):
    pass


# --- Ed25519 (RFC 8032), pure Python, verify in app / sign in release CI ---
_P = 2 ** 255 - 19
_Q = 2 ** 252 + 27742317777372353535851937790883648493
_D = (-121665 * pow(121666, _P - 2, _P)) % _P
_I = pow(2, (_P - 1) // 4, _P)


def _sha512(data):
    return hashlib.sha512(data).digest()


def _decode_int(data):
    return int.from_bytes(data, "little")


def _decode_point(data):
    if len(data) != 32:
        raise ValueError("bad point length")
    y = _decode_int(data) & ((1 << 255) - 1)
    sign = (data[31] >> 7) & 1
    if y >= _P:
        raise ValueError("bad point")
    # x^2 = (y^2 - 1) / (d y^2 + 1)
    xx = (y * y - 1) * pow(_D * y * y + 1, _P - 2, _P) % _P
    x = pow(xx, (_P + 3) // 8, _P)
    if (x * x - xx) % _P != 0:
        x = x * _I % _P
    if (x * x - xx) % _P != 0:
        raise ValueError("point not on curve")
    if x % 2 != sign:
        x = _P - x
    return x, y


def _encode_point(point):
    x, y = point
    bits = y | ((x & 1) << 255)
    return bits.to_bytes(32, "little")


def _add(p1, p2):
    x1, y1 = p1
    x2, y2 = p2
    t = _D * x1 * x2 * y1 * y2 % _P
    x = (x1 * y2 + x2 * y1) * pow(1 + t, _P - 2, _P) % _P
    y = (y1 * y2 + x1 * x2) * pow(1 - t, _P - 2, _P) % _P
    return x, y


def _mul(point, scalar):
    result = (0, 1)
    addend = point
    while scalar:
        if scalar & 1:
            result = _add(result, addend)
        addend = _add(addend, addend)
        scalar >>= 1
    return result


def _base_point():
    # Standard Ed25519 base point, decoded from its compressed form.
    return _decode_point(bytes.fromhex(
        "5866666666666666666666666666666666666666666666666666666666666666"))


def ed25519_public_key(seed):
    if len(seed) != 32:
        raise ValueError("Ed25519 seed must be 32 bytes")
    h = _sha512(seed)
    a = int.from_bytes(h[:32], "little")
    a &= (1 << 254) - 8
    a |= 1 << 254
    return _encode_point(_mul(_base_point(), a))


def ed25519_sign(seed, message):
    if len(seed) != 32:
        raise ValueError("Ed25519 seed must be 32 bytes")
    h = _sha512(seed)
    a = int.from_bytes(h[:32], "little")
    a &= (1 << 254) - 8
    a |= 1 << 254
    public = _encode_point(_mul(_base_point(), a))
    r = int.from_bytes(_sha512(h[32:] + message), "little") % _Q
    r_point = _encode_point(_mul(_base_point(), r))
    k = int.from_bytes(_sha512(r_point + public + message), "little") % _Q
    s = (r + k * a) % _Q
    return r_point + s.to_bytes(32, "little")


def ed25519_verify(public_key, message, signature):
    try:
        if len(public_key) != 32 or len(signature) != 64:
            return False
        r_bytes, s_bytes = signature[:32], signature[32:]
        s = _decode_int(s_bytes)
        if s >= _Q:
            return False
        a_point = _decode_point(public_key)
        r_point = _decode_point(r_bytes)
        k = int.from_bytes(_sha512(r_bytes + public_key + message), "little") % _Q
        return _mul(_base_point(), s) == _add(r_point, _mul(a_point, k))
    except Exception:
        return False


def canonical_payload(payload):
    return json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")


def sign_manifest(payload, seed):
    return {"payload": payload,
            "signature": base64.b64encode(ed25519_sign(seed, canonical_payload(payload))).decode("ascii")}


def verify_manifest(manifest, public_key=None):
    try:
        payload = manifest["payload"]
        signature = base64.b64decode(str(manifest["signature"]), validate=True)
    except Exception:
        raise UpdateError("The update signature is missing or unreadable, so it was refused. Your current version was not changed.")
    key = public_key
    if key is None:
        try:
            key = base64.b64decode(UPDATE_PUBLIC_KEY_B64, validate=True)
        except Exception:
            key = b""
    if not ed25519_verify(key, canonical_payload(payload), signature):
        raise UpdateError("The update signature did not verify, so it was refused. Your current version was not changed.")
    return payload


def _tuple(v):
    return tuple(int(x) if x.isdigit() else 0 for x in re.split(r"[.\-]", str(v).lstrip("vV"))[:3])


class UpdateCheckError(UpdateError):
    """A failed check, carrying the reason so the page can say what actually happened."""

    def __init__(self, message, reason="unknown", detail=""):
        super().__init__(message)
        self.reason = reason
        self.detail = detail


def _reason_of(exc):
    """Turn a urllib/socket failure into a reason code and a sentence the user can act on."""
    if isinstance(exc, urllib.error.HTTPError):
        code = int(getattr(exc, "code", 0) or 0)
        if code in (403, 429):
            return "rate_limited", ("GitHub refused the request (HTTP %d, its limit of 60 checks an hour per "
                                    "address). Wait a few minutes and press Check for updates again." % code)
        if code == 404:
            return "no_release", "No published release was found for this program on GitHub."
        return "http", "GitHub answered with HTTP %d." % code
    if isinstance(exc, urllib.error.URLError):
        return "offline", ("This computer could not reach GitHub (%s). Check the internet connection and try "
                           "again." % (getattr(exc, "reason", "no reason given"),))
    if isinstance(exc, (TimeoutError, socket.timeout)):
        return "offline", "GitHub did not answer in time. Check the internet connection and try again."
    return "unknown", "GitHub's answer could not be read (%s)." % (exc,)


def _get_json(url, opener=None):
    req = urllib.request.Request(url, headers={
        "Accept": "application/vnd.github+json",
        "User-Agent": "AbdulwahhabVinaWorkflow/%s" % version.VERSION,
    })
    try:
        with (opener or urllib.request.urlopen)(req, timeout=20) as r:
            return json.loads(r.read().decode("utf-8"))
    except UpdateError:
        raise
    except Exception as e:
        reason, message = _reason_of(e)
        raise UpdateCheckError(message, reason=reason, detail=str(e))


def _info_from_release(data):
    tag = str(data.get("tag_name") or "").lstrip("vV")
    assets = data.get("assets") or []
    exe = next((a for a in assets if a.get("name") == EXE_NAME), None)
    manifest = next((a for a in assets if a.get("name") == MANIFEST_NAME), None)
    return {
        "current": version.VERSION,
        "latest": tag,
        "newer": bool(tag and _tuple(tag) > _tuple(version.VERSION)),
        "url": data.get("html_url") or "",
        "download": (exe or {}).get("browser_download_url") or "",
        "asset_name": (exe or {}).get("name") or "",
        "asset_size": int((exe or {}).get("size") or 0),
        "asset_digest": str((exe or {}).get("digest") or ""),
        "manifest_download": (manifest or {}).get("browser_download_url") or "",
        "signed": bool(manifest),
        "notes": str(data.get("body") or "")[:1500],
        "can_install": bool(getattr(sys, "frozen", False) and os.name == "nt" and exe and manifest),
        "checked_via": "GitHub API",
    }


def _latest_tag_from_page(opener=None):
    """Newest published tag, read from the release page instead of the API.

    github.com/<repo>/releases/latest redirects to <repo>/releases/tag/<tag>. No token, no
    rate limit, and a draft is never served, so this still works when api.github.com refuses
    the request or is blocked on the network."""
    url = "https://github.com/%s/releases/latest" % version.REPO
    req = urllib.request.Request(url, headers={"User-Agent": "AbdulwahhabVinaWorkflow/%s" % version.VERSION})
    try:
        with (opener or urllib.request.urlopen)(req, timeout=20) as r:
            final = ""
            get_url = getattr(r, "geturl", None)
            if get_url is not None:
                try: final = get_url() or ""
                except Exception: final = ""
            try: r.read(4096)
            except Exception: pass
    except UpdateError:
        raise
    except Exception as e:
        reason, message = _reason_of(e)
        raise UpdateCheckError(message, reason=reason, detail=str(e))
    match = re.search(r"/releases/tag/([^/?#]+)", final or "")
    if not match:
        raise UpdateCheckError("No published release was found for this program on GitHub.",
                               reason="no_release", detail=final or url)
    return match.group(1)


def _info_from_web(opener=None):
    """Same shape as _info_from_release, built from the release page and the signed manifest."""
    tag = _latest_tag_from_page(opener)
    latest = tag.lstrip("vV")
    base = "https://github.com/%s/releases/download/%s/" % (version.REPO, tag)
    info = {
        "current": version.VERSION,
        "latest": latest,
        "newer": bool(latest and _tuple(latest) > _tuple(version.VERSION)),
        "url": "https://github.com/%s/releases/tag/%s" % (version.REPO, tag),
        "download": base + EXE_NAME,
        "asset_name": EXE_NAME,
        "asset_size": 0,
        "asset_digest": "",
        "manifest_download": base + MANIFEST_NAME,
        "signed": True,
        "notes": "",
        "can_install": bool(getattr(sys, "frozen", False) and os.name == "nt"),
        "checked_via": "release page",
    }
    if info["newer"]:
        try:
            payload = fetch_signed_manifest(info, opener=opener)
        except UpdateError as e:
            info["signed"] = False
            info["can_install"] = False
            info["manifest_error"] = str(e)
        else:
            info["asset_size"] = int(payload.get("size") or 0)
            info["asset_digest"] = "sha256:" + str(payload.get("sha256") or "")
    return info


def check(opener=None):
    """Ask GitHub for the newest release.

    api.github.com is tried first. When it refuses (no route to it, rate limit, any other
    answer) the release page is read instead, so a refused check can never be mistaken for
    "you already have the latest version"."""
    try:
        return _info_from_release(_get_json("https://api.github.com/repos/%s/releases/latest" % version.REPO, opener))
    except UpdateCheckError as api_error:
        try:
            info = _info_from_web(opener)
        except UpdateCheckError as page_error:
            message = str(page_error)
            # The page's own answer is conclusive unless it failed for an uninformative reason;
            # then the API's reason is the useful half of the sentence.
            if page_error.reason in ("unknown", "http") and api_error.reason != page_error.reason:
                message = "%s (GitHub API: %s)" % (message, api_error)
            raise UpdateCheckError(message, reason=page_error.reason,
                                   detail="api: %s | page: %s" % (api_error, page_error))
        info["api_error"] = str(api_error)
        return info


def fetch_signed_manifest(info, opener=None, public_key=None):
    url = info.get("manifest_download") or ""
    if not url.startswith("https://github.com/"):
        raise UpdateError("This release has no signed update manifest, so in-app installation was refused. Your current version was not changed.")
    req = urllib.request.Request(url, headers={"User-Agent": "AbdulwahhabVinaWorkflow/%s" % version.VERSION})
    try:
        with (opener or urllib.request.urlopen)(req, timeout=30) as r:
            raw = r.read(1024 * 1024 + 1)
    except Exception:
        raise UpdateError("The signed update manifest could not be downloaded, so the update was refused. Your current version was not changed.")
    if len(raw) > 1024 * 1024:
        raise UpdateError("The signed update manifest is unexpectedly large, so it was refused. Your current version was not changed.")
    try:
        manifest = json.loads(raw.decode("utf-8"))
    except Exception:
        raise UpdateError("The signed update manifest is unreadable, so it was refused. Your current version was not changed.")
    payload = verify_manifest(manifest, public_key=public_key)
    expected = {
        "schema": 1,
        "repo": version.REPO,
        "version": str(info.get("latest") or ""),
        "asset_name": EXE_NAME,
    }
    for key, value in expected.items():
        if payload.get(key) != value:
            raise UpdateError("The signed update manifest does not match this release, so it was refused. Your current version was not changed.")
    if int(payload.get("size") or 0) <= 0 or not re.fullmatch(r"[0-9a-f]{64}", str(payload.get("sha256") or "")):
        raise UpdateError("The signed update manifest is incomplete, so it was refused. Your current version was not changed.")
    return payload


def _emit(progress, **state):
    if progress:
        try: progress(state)
        except Exception: pass


def download_and_verify(info, dest, opener=None, public_key=None, progress=None):
    # Signature first: no EXE bytes are trusted before the manifest verifies.
    _emit(progress, stage="verifying_signature", percent=0, downloaded=0,
          total=int(info.get("asset_size") or 0), speed=0, eta=None)
    payload = fetch_signed_manifest(info, opener=opener, public_key=public_key)
    url = info.get("download") or ""
    if not url.startswith("https://github.com/"):
        raise UpdateError("The update download address is not a trusted GitHub release address.")
    req = urllib.request.Request(url, headers={"User-Agent": "AbdulwahhabVinaWorkflow/%s" % version.VERSION})
    digest = hashlib.sha256()
    total = 0
    expected = int(payload["size"])
    started = time.monotonic()
    _emit(progress, stage="downloading", percent=0, downloaded=0, total=expected, speed=0, eta=None)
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
                elapsed = max(time.monotonic() - started, 0.001)
                speed = total / elapsed
                _emit(progress, stage="downloading",
                      percent=min(100, round(100 * total / expected)) if expected else 0,
                      downloaded=total, total=expected, speed=speed,
                      eta=((expected - total) / speed if speed > 0 and total < expected else 0))
    except UpdateError:
        _remove(dest)
        raise
    except Exception:
        _remove(dest)
        raise UpdateError("The update download failed. Your current version was not changed.")
    _emit(progress, stage="verifying_checksum", percent=100, downloaded=total, total=expected, speed=0, eta=0)
    if total != int(payload["size"]):
        _remove(dest)
        raise UpdateError("The update download was incomplete, so it was discarded. Your current version was not changed.")
    if digest.hexdigest() != payload["sha256"]:
        _remove(dest)
        raise UpdateError("The update checksum did not match the signed manifest, so it was discarded. Your current version was not changed.")
    with open(dest, "rb") as f:
        if f.read(2) != b"MZ":
            _remove(dest)
            raise UpdateError("The downloaded update is not a Windows program, so it was discarded.")
    return {"path": dest, "size": total, "sha256": digest.hexdigest(), "signed": True}


def _remove(path):
    try:
        os.remove(path)
    except OSError:
        pass


def helper_script(pid, current_exe, new_exe, parent_pid=None, script_path=None, timeout=180):
    """PowerShell helper: wait for the whole old app, then replace and relaunch.

    A PyInstaller one-file app is two processes with the same EXE path: the
    bootloader parent, which owns and finally deletes the ``_MEI...`` temp
    folder, and the Python child.  Waiting only for the child (the old code)
    let this helper rename/replace/relaunch while the parent was still
    cleaning up, which produced the ``pyi_rth_pkgres`` / "Failed to remove
    temporary directory" dialogs.  So wait until *no* process is running
    from the current (or backup) EXE path any more, and never touch the
    ``_MEI...`` folder ourselves: the bootloader removes it once the child
    and its WebView2/engine children have exited cleanly.
    """
    def q(p):
        return "'" + str(p).replace("'", "''") + "'"
    pids = sorted({int(p) for p in (pid, parent_pid) if p and int(p) > 0})
    return (
        "$ErrorActionPreference='Stop'\n"
        "$current=%s; $new=%s; $backup=$current+'.old'; $script=%s\n"
        "$oldPids=@(%s)\n"
        "function Get-OldAppProcesses {\n"
        "  @(Get-CimInstance Win32_Process -ErrorAction SilentlyContinue | Where-Object {\n"
        "    $path=$_.ExecutablePath\n"
        "    ($path -and (($path -ieq $current) -or ($path -ieq $backup))) -or\n"
        "    (($oldPids -contains [int]$_.ProcessId) -and (-not $path))\n"
        "  })\n"
        "}\n"
        "$deadline=(Get-Date).AddSeconds(%d)\n"
        "while ((Get-OldAppProcesses).Count -gt 0) {\n"
        "  if ((Get-Date) -ge $deadline) { exit 0 }\n"  # old app still running: change nothing
        "  Start-Sleep -Milliseconds 250\n"
        "}\n"
        "Start-Sleep -Milliseconds 500\n"  # let the bootloader finish removing _MEI...
        "$launched=$false\n"
        "try {\n"
        "  if (Test-Path $backup) { Remove-Item $backup -Force }\n"
        "  Move-Item $current $backup -Force\n"
        "  try { Move-Item $new $current -Force } catch { Move-Item $backup $current -Force; throw }\n"
        "  $proc=Start-Process $current -PassThru\n"
        "  $launched=$true\n"
        "  Start-Sleep -Seconds 3\n"
        "  try { $proc.Refresh() } catch {}\n"
        "  if ($proc.HasExited -and $proc.ExitCode -ne 0 -and (Test-Path $backup)) {\n"
        "    try { Remove-Item $current -Force } catch {}\n"
        "    Move-Item $backup $current -Force\n"
        "    Start-Process $current\n"
        "  } else {\n"
        "    Start-Sleep -Seconds 2\n"
        "    try { if (Test-Path $backup) { Remove-Item $backup -Force } } catch {}\n"
        "  }\n"
        "} catch {\n"
        "  if (-not $launched) {\n"
        "    if ((-not (Test-Path $current)) -and (Test-Path $backup)) { Move-Item $backup $current -Force }\n"
        "    if (Test-Path $current) { Start-Process $current }\n"
        "  }\n"
        "} finally {\n"
        "  try { if ($script -and (Test-Path $script)) { Remove-Item $script -Force } } catch {}\n"
        "}\n" % (q(current_exe), q(new_exe), q(script_path or ""),
                 ",".join(str(p) for p in pids), int(timeout))
    )


def install(info=None, opener=None, runner=None, current_exe=None, pid=None, progress=None):
    if not getattr(sys, "frozen", False) or os.name != "nt":
        raise UpdateError("Manual signed replacement works in the packaged Windows EXE. In this copy, download the new release from GitHub instead.")
    info = info or check(opener=opener)
    if not info.get("newer"):
        return {"ok": True, "updated": False, "message": "You already have the latest version (%s)." % version.VERSION}
    current = os.path.abspath(current_exe or sys.executable)
    folder = os.path.dirname(current)
    new_exe = os.path.join(folder, ".AbdulwahhabVinaWorkflow-update.exe")
    script = os.path.join(folder, ".AbdulwahhabVinaWorkflow-update.ps1")
    download_and_verify(info, new_exe, opener=opener, progress=progress)
    _emit(progress, stage="preparing_replacement", percent=100, downloaded=int(info.get("asset_size") or 0), total=int(info.get("asset_size") or 0), speed=0, eta=0)
    # utf-8-sig: Windows PowerShell 5.1 otherwise misreads non-ASCII paths.
    with open(script, "w", encoding="utf-8-sig") as f:
        f.write(helper_script(pid or os.getpid(), current, new_exe,
                              parent_pid=os.getppid(), script_path=script))
    cmd = ["powershell.exe", "-NoProfile", "-ExecutionPolicy", "Bypass", "-WindowStyle", "Hidden", "-File", script]
    flags = getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0) | getattr(subprocess, "CREATE_NO_WINDOW", 0)
    try:
        (runner or subprocess.Popen)(cmd, cwd=folder, close_fds=True, creationflags=flags)
    except Exception:
        _remove(new_exe)
        _remove(script)
        raise UpdateError("The update helper could not start. Your current version was not changed.")
    return {"ok": True, "updated": True, "latest": info.get("latest"),
            "message": "Signed update downloaded and verified. The app will close, replace itself, and reopen."}
