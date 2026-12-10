"""Offline tests for the ADME module and the CSRF / vina_path hardening.

Run: python -m pytest tests/test_adme_security.py -q
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import adme


def test_aspirin_descriptors_and_rules():
    r = adme.analyse_one("aspirin", "CC(=O)Oc1ccccc1C(=O)O")
    assert "error" not in r
    assert 175 < r["mw"] < 185
    assert r["hbd"] == 1 and r["hba"] == 3
    assert r["rules"]["Lipinski"]["violations"] == 0
    assert r["radar_inside"] >= 4
    assert r["synthetic_accessibility"] is not None
    assert "Estimates only" in r["warning"]


def test_bad_smiles_is_reported_not_raised():
    r = adme.analyse_one("bad", "not-a-smiles")
    assert r["error"]


def test_toxicity_alerts_fire():
    r = adme.analyse_one("nitrobenzene", "O=[N+]([O-])c1ccccc1")
    names = [t["alert"] for t in r["toxicity_alerts"]]
    assert "Nitro group" in names
    r2 = adme.analyse_one("aniline", "Nc1ccccc1")
    assert any("amine" in t["alert"] for t in r2["toxicity_alerts"])


def test_csv_rows_shape():
    rows = adme.csv_rows(adme.analyse([{"name": "benzamidine", "smiles": "NC(=N)c1ccccc1"},
                                       {"name": "bad", "smiles": "???"}]))
    assert len(rows) == 2
    assert rows[0]["lipinski_violations"] == 0
    assert rows[1]["error"]
    for row in rows:
        assert set(row) <= set(adme.CSV_FIELDS)


def test_vina_path_restriction(tmp_path, monkeypatch):
    import vina_gui
    monkeypatch.setattr(vina_gui, "SETTINGS_FILE", str(tmp_path / "settings.json"))
    monkeypatch.setattr(vina_gui, "DATA", str(tmp_path))
    evil = tmp_path / "evil.exe"; evil.write_text("x")
    try:
        vina_gui.save_settings({"vina_path": str(evil)})
        raise AssertionError("arbitrary executable path was accepted")
    except ValueError:
        pass
    try:
        vina_gui.save_settings({"vina_path": "/tmp/vina; rm -rf /"})
        raise AssertionError("shell metacharacters were accepted")
    except ValueError:
        pass
    good = tmp_path / "vina"; good.write_text("x"); good.chmod(0o755)
    assert vina_gui.save_settings({"vina_path": str(good)})["vina_path"] == str(good)
    assert vina_gui.save_settings({"vina_path": ""})["vina_path"] == ""


def test_csrf_token_required(monkeypatch):
    import vina_gui

    class FakeHeaders(dict):
        def get(self, k, d=None):
            return super().get(k, d)

    h = vina_gui.H.__new__(vina_gui.H)
    h.headers = FakeHeaders({"Host": "127.0.0.1:8765"})
    assert h._csrf_ok() is False
    h.headers = FakeHeaders({"Host": "127.0.0.1:8765", "X-CSRF-Token": vina_gui.CSRF_TOKEN,
                             "Origin": "http://127.0.0.1:8765"})
    assert h._csrf_ok() is True
    h.headers = FakeHeaders({"Host": "127.0.0.1:8765", "X-CSRF-Token": vina_gui.CSRF_TOKEN,
                             "Origin": "https://evil.example"})
    assert h._csrf_ok() is False
