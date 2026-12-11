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
    hidden = {"display", "theme", "diagram"}
    for key in vina_gui.DEFAULTS:
        assert key in hidden or (key + ":") in html or (key + ":'") in html, key
    assert "const SKIP={display:1,theme:1,diagram:1}" in html
    assert "SL[k]||" in html


def test_updater_download_verifies_digest_and_pe_header(tmp_path):
    data = b"MZ" + b"x" * 100
    info = {"download": "https://github.com/example/app.exe", "asset_size": len(data),
            "asset_digest": "sha256:" + hashlib.sha256(data).hexdigest()}
    dest = str(tmp_path / "new.exe")
    out = updater.download_and_verify(info, dest, opener=lambda req, timeout=60: Resp(data))
    assert out["size"] == len(data) and open(dest, "rb").read() == data


def test_updater_rejects_bad_digest_and_removes_file(tmp_path):
    data = b"MZ" + b"x" * 10
    info = {"download": "https://github.com/example/app.exe", "asset_size": len(data),
            "asset_digest": "sha256:" + "0" * 64}
    dest = str(tmp_path / "new.exe")
    with pytest.raises(updater.UpdateError, match="checksum"):
        updater.download_and_verify(info, dest, opener=lambda req, timeout=60: Resp(data))
    assert not os.path.exists(dest)


def test_updater_helper_backs_up_replaces_relaunches_and_rolls_back():
    script = updater.helper_script(123, r"C:\Apps\AVW.exe", r"C:\Apps\.update.exe")
    assert "Wait-Process -Id 123" in script
    assert "Move-Item $current $backup" in script
    assert "Move-Item $new $current" in script
    assert "Move-Item $backup $current" in script
    assert "Start-Process $current" in script
