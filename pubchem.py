"""PubChem PUG REST lookup by compound name.

PubChem is a public NCBI/NLM service and needs no API key.  This module only
retrieves the compound title, CID and computed SMILES for a user-entered name;
it does not bulk-download or redistribute PubChem annotations.  Requests are
paced below PubChem's published limit of 5 requests/second.
"""
import json
import threading
import time
import urllib.error
import urllib.parse
import urllib.request

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
PROPERTIES = "Title,SMILES,ConnectivitySMILES,MolecularFormula,MolecularWeight,IUPACName"
MIN_INTERVAL = 0.25  # at most 4 requests/second, below PubChem's 5/second policy
_LOCK = threading.Lock()
_LAST_REQUEST = 0.0


class PubChemError(ValueError):
    pass


def _get_json(url, opener=None, timeout=15):
    global _LAST_REQUEST
    with _LOCK:
        wait = MIN_INTERVAL - (time.monotonic() - _LAST_REQUEST)
        if wait > 0:
            time.sleep(wait)
        _LAST_REQUEST = time.monotonic()
    req = urllib.request.Request(
        url,
        headers={
            "Accept": "application/json",
            "User-Agent": "AbdulwahhabVinaWorkflow/2.2 (PubChem name lookup)",
        },
    )
    open_url = opener or urllib.request.urlopen
    try:
        with open_url(req, timeout=timeout) as response:
            return json.loads(response.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        if e.code == 404:
            raise PubChemError("No PubChem compound was found with that name. Check the spelling or paste a SMILES instead.")
        if e.code in (429, 503):
            raise PubChemError("PubChem is busy or rate-limiting requests. Wait a few seconds and try again.")
        raise PubChemError("PubChem returned HTTP %s. Try again, or paste a SMILES instead." % e.code)
    except (urllib.error.URLError, TimeoutError, OSError):
        raise PubChemError("Could not reach PubChem. Check the internet connection, or paste a SMILES instead.")
    except (ValueError, UnicodeDecodeError):
        raise PubChemError("PubChem returned an unreadable response. Try again, or paste a SMILES instead.")


def search_by_name(query, opener=None):
    """Return up to 10 candidate dicts for a known compound name."""
    q = " ".join(str(query or "").split())
    if not q:
        raise PubChemError("Type a known compound name first, for example aspirin.")
    if len(q) > 200:
        raise PubChemError("That compound name is too long for a PubChem name search.")
    url = "%s/compound/name/%s/property/%s/JSON" % (
        BASE, urllib.parse.quote(q, safe=""), PROPERTIES)
    data = _get_json(url, opener=opener)
    rows = ((data.get("PropertyTable") or {}).get("Properties") or [])
    candidates = []
    for row in rows[:10]:
        smiles = row.get("SMILES") or row.get("IsomericSMILES") or row.get("CanonicalSMILES") or row.get("ConnectivitySMILES")
        if not row.get("CID") or not smiles:
            continue
        candidates.append({
            "cid": int(row["CID"]),
            "name": str(row.get("Title") or q),
            "smiles": str(smiles),
            "connectivity_smiles": str(row.get("ConnectivitySMILES") or ""),
            "formula": str(row.get("MolecularFormula") or ""),
            "molecular_weight": str(row.get("MolecularWeight") or ""),
            "iupac_name": str(row.get("IUPACName") or ""),
            "source": "PubChem CID %s" % row["CID"],
            "url": "https://pubchem.ncbi.nlm.nih.gov/compound/%s" % row["CID"],
        })
    if not candidates:
        raise PubChemError("No PubChem compound was found with that name. Check the spelling or paste a SMILES instead.")
    return {"query": q, "candidates": candidates, "source": "PubChem (NCBI/NLM)"}
