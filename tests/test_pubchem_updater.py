import hashlib
import io
import json
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pubchem
import updater
import vina_gui


class Resp(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()


def opener_for(payload):
    def open_url(req, timeout=15):
        return Resp(json.dumps(payload).encode())
    return open_url


def test_pubchem_search_maps_title_cid_and_smiles():
    payload = {"PropertyTable": {"Properties": [{
        "CID": 2244, "Title": "Aspirin", "SMILES": "CC(=O)OC1=CC=CC=C1C(=O)O",
        "ConnectivitySMILES": "CC(=O)OC1=CC=CC=C1C(=O)O",
        "MolecularFormula": "C9H8O4", "MolecularWeight": "180.16"}]}}
    out = pubchem.search_by_name(" aspirin ", opener=opener_for(payload))
    c = out["candidates"][0]
    assert c["cid"] == 2244 and c["name"] == "Aspirin"
    assert c["smiles"].startswith("CC(=O)O")
    assert c["source"] == "PubChem CID 2244"


def test_pubchem_not_found_message():
    with pytest.raises(pubchem.PubChemError, match="No PubChem compound"):
        pubchem.search_by_name("nope", opener=opener_for({"PropertyTable": {"Properties": []}}))


def test_settings_defaults_all_have_labels_or_are_hidden():
    html = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                             "gui", "index.html"), encoding="utf-8").read()
    hidden = {"display", "theme", "diagram", "radar"}
    for key in vina_gui.DEFAULTS:
        assert key in hidden or (key + ":") in html or (key + ":'") in html, key
    assert "const SKIP={display:1,theme:1,diagram:1,radar:1}" in html
    assert "SL[k]||" in html


def _signed_info(data, seed=b"s" * 32, version="9.9.9"):
    payload = {"schema": 1, "repo": updater.version.REPO, "version": version,
               "asset_name": updater.EXE_NAME, "size": len(data),
               "sha256": hashlib.sha256(data).hexdigest()}
    manifest = updater.sign_manifest(payload, seed)
    info = {"latest": version, "download": "https://github.com/example/" + updater.EXE_NAME,
            "manifest_download": "https://github.com/example/" + updater.MANIFEST_NAME,
            "asset_size": len(data), "asset_digest": "sha256:" + payload["sha256"]}
    return info, manifest, updater.ed25519_public_key(seed)


def _opener_for_update(manifest, data):
    def open_url(req, timeout=60):
        url = req.full_url if hasattr(req, "full_url") else str(req)
        return Resp(json.dumps(manifest).encode() if url.endswith(updater.MANIFEST_NAME) else data)
    return open_url


def test_ed25519_rfc8032_vector():
    seed = bytes.fromhex("9d61b19deffd5a60ba844af492ec2cc44449c5697b326919703bac031cae7f60")
    public = bytes.fromhex("d75a980182b10ab7d54bfed3c964073a0ee172f3daa62325af021a68f707511a")
    signature = bytes.fromhex(
        "e5564300c360ac729086e2cc806e828a84877f1eb8e5d974d873e06522490155"
        "5fb8821590a33bacc61e39701cf9b46bd25bf5f0595bbe24655141438e7a100b")
    assert updater.ed25519_public_key(seed) == public
    assert updater.ed25519_sign(seed, b"") == signature
    assert updater.ed25519_verify(public, b"", signature)
    assert not updater.ed25519_verify(public, b"tampered", signature)


def test_updater_download_verifies_signed_manifest_and_pe_header(tmp_path):
    data = b"MZ" + b"x" * 100
    info, manifest, public = _signed_info(data)
    dest = str(tmp_path / "new.exe")
    out = updater.download_and_verify(info, dest, opener=_opener_for_update(manifest, data), public_key=public)
    assert out["signed"] and out["size"] == len(data) and open(dest, "rb").read() == data


def test_updater_rejects_tampered_manifest_and_exe(tmp_path):
    data = b"MZ" + b"x" * 100
    info, manifest, public = _signed_info(data)
    manifest["payload"]["sha256"] = "0" * 64
    dest = str(tmp_path / "new.exe")
    with pytest.raises(updater.UpdateError, match="signature"):
        updater.download_and_verify(info, dest, opener=_opener_for_update(manifest, data), public_key=public)
    assert not os.path.exists(dest)
    info, manifest, public = _signed_info(data)
    tampered = b"MZ" + b"y" * 100
    with pytest.raises(updater.UpdateError, match="checksum"):
        updater.download_and_verify(info, dest, opener=_opener_for_update(manifest, tampered), public_key=public)
    assert not os.path.exists(dest)


def test_updater_refuses_unsigned_release(tmp_path):
    data = b"MZ" + b"x" * 10
    info = {"latest": "9.9.9", "download": "https://github.com/example/" + updater.EXE_NAME,
            "manifest_download": "", "asset_size": len(data)}
    with pytest.raises(updater.UpdateError, match="no signed update manifest"):
        updater.download_and_verify(info, str(tmp_path / "new.exe"),
                                    opener=lambda req, timeout=60: Resp(data))


def test_updates_are_manual_only_from_settings():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    html = open(os.path.join(root, "gui", "index.html"), encoding="utf-8").read()
    assert "auto_update_check" not in html
    assert "checkUpdates(false)" not in html
    assert "Updates are manual only" in html
    assert "$('upd').onclick" in html and "Install update now" in html
    assert "auto_update_check" not in vina_gui.DEFAULTS


def test_updater_helper_backs_up_replaces_relaunches_and_rolls_back():
    script = updater.helper_script(123, r"C:\Apps\AVW.exe", r"C:\Apps\.update.exe",
                                   parent_pid=122, script_path=r"C:\Apps\.update.ps1")
    assert "Move-Item $current $backup" in script
    assert "Move-Item $new $current" in script
    assert "Move-Item $backup $current" in script
    assert "Start-Process $current" in script


def test_updater_helper_waits_for_whole_onefile_app_before_replacing():
    # PyInstaller one-file = bootloader parent + Python child, same EXE path.
    # Replacing after only the child exits raced the parent's _MEI cleanup
    # and showed pyi_rth_pkgres / failed-to-remove-temp dialogs.
    script = updater.helper_script(123, r"C:\Apps\AVW.exe", r"C:\Apps\.update.exe",
                                   parent_pid=122, script_path=r"C:\Apps\.update.ps1")
    assert "$oldPids=@(122,123)" in script
    assert "Get-CimInstance Win32_Process" in script
    assert "$path -ieq $current" in script and "$path -ieq $backup" in script
    # The wait (with a give-up deadline that changes nothing) comes before
    # any rename/replace, and the helper never deletes _MEI itself.
    assert script.index("Get-OldAppProcesses") < script.index("Move-Item $current $backup")
    assert "if ((Get-Date) -ge $deadline) { exit 0 }" in script
    assert "_MEI" not in script and "Wait-Process" not in script
    # Backup cleanup is best-effort after a successful launch and must not
    # fall into the rollback path that relaunches a second copy.
    assert "try { if (Test-Path $backup) { Remove-Item $backup -Force } } catch {}" in script
    assert "if (-not $launched)" in script
    # A new version that dies immediately with an error rolls back.
    assert "$proc.HasExited -and $proc.ExitCode -ne 0" in script


def test_update_shutdown_is_clean_window_close_not_hard_exit():
    calls = []
    vina_gui.register_shutdown(lambda: calls.append("closed"))
    try:
        vina_gui._request_shutdown()
    finally:
        vina_gui.register_shutdown(None)
    assert calls == ["closed"]
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    gui = open(os.path.join(root, "vina_gui.py"), encoding="utf-8").read()
    app = open(os.path.join(root, "app.py"), encoding="utf-8").read()
    assert "threading.Timer(1.0, _request_shutdown)" in gui
    assert "Timer(1.0, lambda: os._exit(0))" not in gui
    assert "register_shutdown(_close_for_update)" in app and "_w.destroy()" in app


def test_updater_progress_reports_percent_size_speed_eta_and_stages(tmp_path):
    data = b"MZ" + b"x" * (2 * 1024 * 1024)
    info, manifest, public = _signed_info(data)
    events = []
    updater.download_and_verify(info, str(tmp_path / "new.exe"),
                                opener=_opener_for_update(manifest, data),
                                public_key=public, progress=events.append)
    stages = [e["stage"] for e in events]
    assert stages[0] == "verifying_signature"
    assert "downloading" in stages and stages[-1] == "verifying_checksum"
    downloads = [e for e in events if e["stage"] == "downloading"]
    assert downloads[0]["percent"] == 0 and downloads[-1]["percent"] == 100
    assert downloads[-1]["downloaded"] == downloads[-1]["total"] == len(data)
    assert downloads[-1]["speed"] > 0 and downloads[-1]["eta"] == 0
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    html = open(os.path.join(root, "gui", "index.html"), encoding="utf-8").read()
    for token in ('id="updprog"', 'id="updbar"', "/api/update-progress",
                  "fmtMB(p.downloaded)", "fmtMB(p.total)", "fmtMB(p.speed)",
                  "Verifying update signature", "Verifying downloaded file",
                  "Preparing replacement"):
        assert token in html
    assert vina_gui.update_progress()["stage"] in ("idle", "done", "error")
