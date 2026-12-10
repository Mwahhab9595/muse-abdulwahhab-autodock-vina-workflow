#!/usr/bin/env python3
"""ADME & drug-likeness estimates (SwissADME-style), computed locally with RDKit.

Honesty note (also shown in the UI and in every export): everything here is a
rough, structure-based estimate for triage and teaching. It is NOT measured
ADME data and NOT a toxicity prediction that can be relied on. Lipinski-style
rules, the bioavailability radar, PAINS/Brenk alerts and the structural
toxicity alerts only flag things a chemist should look at.
"""
import math

WARNING = ("Estimates only: these ADME / drug-likeness / toxicity-alert values are rough "
           "structure-based calculations for triage and teaching. They are not measured "
           "data and must not be reported as experimental or validated predictions.")

# Structural toxicity alerts: (name, SMARTS, why it is flagged). Deliberately
# conservative, well-known reactive / toxicophore motifs.
TOX_ALERTS = [
    ("Nitro group", "[N+](=O)[O-]", "nitro groups can be reduced to reactive nitroso/hydroxylamine species (mutagenicity alert)"),
    ("Aromatic amine (aniline-like)", "[NH2]c1ccccc1", "primary aromatic amines are a classic mutagenicity / carcinogenicity alert"),
    ("Hydrazine / hydrazide", "[NH][NH]", "hydrazines are reactive and associated with hepatotoxicity"),
    ("Epoxide", "C1OC1", "epoxides are reactive electrophiles that can alkylate biomolecules"),
    ("Aldehyde", "[CH]=O", "aldehydes are reactive electrophiles"),
    ("Michael acceptor", "C=CC=O", "alpha,beta-unsaturated carbonyls can react covalently with thiols"),
    ("Azo group", "c/N=N/c", "azo compounds can be cleaved to aromatic amines"),
    ("Thiourea", "NC(=S)N", "thioureas are associated with thyroid and liver toxicity alerts"),
    ("Peroxide", "OO", "peroxides are unstable and oxidising"),
    ("Alkyl halide", "[CH2][Cl,Br,I]", "alkyl halides are reactive electrophiles (genotoxicity alert)"),
    ("Acyl halide / anhydride-like", "C(=O)[Cl,Br]", "acyl halides are highly reactive and hydrolyse rapidly"),
    ("Isocyanate", "N=C=O", "isocyanates are reactive and sensitising"),
    ("Nitrile (note only)", "C#N", "nitriles are common in drugs; flagged only so a reviewer notices them"),
]


def _catalog(name):
    from rdkit.Chem import FilterCatalog
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(getattr(FilterCatalog.FilterCatalogParams.FilterCatalogs, name))
    return FilterCatalog.FilterCatalog(params)


_CATALOGS = {}


def _alerts(mol, catalog_name):
    try:
        if catalog_name not in _CATALOGS:
            _CATALOGS[catalog_name] = _catalog(catalog_name)
        cat = _CATALOGS[catalog_name]
        out = []
        for entry in cat.GetMatches(mol):
            desc = entry.GetDescription()
            if desc not in out:
                out.append(desc)
        return out
    except Exception:
        return []


def _sa_score(mol):
    try:
        from rdkit.Contrib.SA_Score import sascorer
        return round(float(sascorer.calculateScore(mol)), 2)
    except Exception:
        return None


def _esol(mol, logp, mw, rot, aromatic_proportion):
    """Delaney ESOL estimate of logS (mol/L). Rough, as published."""
    return round(0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rot - 0.74 * aromatic_proportion, 2)


def analyse_one(name, smiles):
    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
    mol = Chem.MolFromSmiles(smiles or "")
    if mol is None or mol.GetNumAtoms() == 0:
        return {"name": name, "smiles": smiles, "error": "SMILES could not be read"}
    mw = round(float(Descriptors.MolWt(mol)), 2)
    logp = round(float(Crippen.MolLogP(mol)), 2)
    tpsa = round(float(rdMolDescriptors.CalcTPSA(mol)), 2)
    hbd = int(Lipinski.NumHDonors(mol)); hba = int(Lipinski.NumHAcceptors(mol))
    rot = int(Lipinski.NumRotatableBonds(mol))
    heavy = int(mol.GetNumHeavyAtoms())
    arom = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
    arom_prop = round(arom / heavy, 3) if heavy else 0.0
    rings = int(rdMolDescriptors.CalcNumRings(mol))
    frac_csp3 = round(float(Lipinski.FractionCSP3(mol)), 3)
    mr = round(float(Crippen.MolMR(mol)), 2)
    logs = _esol(mol, logp, mw, rot, arom_prop)

    def viol(checks):
        bad = [label for label, ok in checks if not ok]
        return {"violations": len(bad), "details": bad}

    rules = {
        "Lipinski": viol([("MW > 500", mw <= 500), ("LogP > 5", logp <= 5),
                          ("HBD > 5", hbd <= 5), ("HBA > 10", hba <= 10)]),
        "Veber": viol([("Rotatable bonds > 10", rot <= 10), ("TPSA > 140", tpsa <= 140)]),
        "Ghose": viol([("MW outside 160-480", 160 <= mw <= 480), ("LogP outside -0.4..5.6", -0.4 <= logp <= 5.6),
                       ("MR outside 40-130", 40 <= mr <= 130), ("Heavy atoms outside 20-70", 20 <= heavy <= 70)]),
        "Egan": viol([("LogP > 5.88", logp <= 5.88), ("TPSA > 131.6", tpsa <= 131.6)]),
        "Muegge": viol([("MW outside 200-600", 200 <= mw <= 600), ("LogP outside -2..5", -2 <= logp <= 5),
                        ("TPSA > 150", tpsa <= 150), ("Rings > 7", rings <= 7),
                        ("Rotatable bonds > 15", rot <= 15), ("HBA > 10", hba <= 10), ("HBD > 5", hbd <= 5)]),
    }
    # BOILED-Egg style rough classification (WLOGP / TPSA regions, simplified)
    gi = "High" if (tpsa <= 142 and -2.3 <= logp <= 6.8) else "Low"
    bbb = "Yes" if (tpsa <= 79 and 0.4 <= logp <= 6.0) else "No"
    # Bioavailability radar axes (SwissADME ranges), value + inside flag
    radar = {
        "LIPO (LogP)": {"value": logp, "min": -0.7, "max": 5.0, "inside": -0.7 <= logp <= 5.0},
        "SIZE (MW)": {"value": mw, "min": 150, "max": 500, "inside": 150 <= mw <= 500},
        "POLAR (TPSA)": {"value": tpsa, "min": 20, "max": 130, "inside": 20 <= tpsa <= 130},
        "INSOLU (logS)": {"value": logs, "min": -6, "max": 0, "inside": -6 <= logs <= 0},
        "INSATU (Fsp3)": {"value": frac_csp3, "min": 0.25, "max": 1.0, "inside": frac_csp3 >= 0.25},
        "FLEX (rot. bonds)": {"value": rot, "min": 0, "max": 9, "inside": rot <= 9},
    }
    tox = []
    for label, smarts, why in TOX_ALERTS:
        patt = Chem.MolFromSmarts(smarts)
        if patt is not None and mol.HasSubstructMatch(patt):
            tox.append({"alert": label, "why": why})
    return {
        "name": name, "smiles": smiles, "formula": rdMolDescriptors.CalcMolFormula(mol),
        "mw": mw, "logp": logp, "tpsa": tpsa, "hbd": hbd, "hba": hba,
        "rotatable_bonds": rot, "heavy_atoms": heavy, "rings": rings,
        "fraction_csp3": frac_csp3, "molar_refractivity": mr,
        "logS_esol": logs,
        "solubility_class": ("Highly soluble" if logs >= -2 else "Soluble" if logs >= -4 else
                             "Moderately soluble" if logs >= -6 else "Poorly soluble"),
        "gi_absorption_estimate": gi, "bbb_permeant_estimate": bbb,
        "synthetic_accessibility": _sa_score(mol),
        "rules": rules, "radar": radar,
        "radar_inside": sum(1 for v in radar.values() if v["inside"]),
        "pains_alerts": _alerts(mol, "PAINS"),
        "brenk_alerts": _alerts(mol, "BRENK"),
        "toxicity_alerts": tox,
        "warning": WARNING,
    }


def analyse(compounds):
    """compounds: [{'name':..., 'smiles':...}, ...] -> list of result dicts."""
    out = []
    for c in compounds or []:
        name = str((c or {}).get("name") or "").strip() or "compound"
        out.append(analyse_one(name, str((c or {}).get("smiles") or "").strip()))
    return out


CSV_FIELDS = ["name", "smiles", "formula", "mw", "logp", "tpsa", "hbd", "hba",
              "rotatable_bonds", "heavy_atoms", "rings", "fraction_csp3",
              "molar_refractivity", "logS_esol", "solubility_class",
              "gi_absorption_estimate", "bbb_permeant_estimate",
              "synthetic_accessibility", "lipinski_violations", "veber_violations",
              "ghose_violations", "egan_violations", "muegge_violations",
              "radar_inside_of_6", "pains_alerts", "brenk_alerts",
              "toxicity_alerts", "error", "warning"]


def csv_rows(results):
    rows = []
    for r in results:
        if r.get("error"):
            rows.append({"name": r["name"], "smiles": r["smiles"], "error": r["error"], "warning": WARNING})
            continue
        rows.append({
            "name": r["name"], "smiles": r["smiles"], "formula": r["formula"], "mw": r["mw"],
            "logp": r["logp"], "tpsa": r["tpsa"], "hbd": r["hbd"], "hba": r["hba"],
            "rotatable_bonds": r["rotatable_bonds"], "heavy_atoms": r["heavy_atoms"],
            "rings": r["rings"], "fraction_csp3": r["fraction_csp3"],
            "molar_refractivity": r["molar_refractivity"], "logS_esol": r["logS_esol"],
            "solubility_class": r["solubility_class"],
            "gi_absorption_estimate": r["gi_absorption_estimate"],
            "bbb_permeant_estimate": r["bbb_permeant_estimate"],
            "synthetic_accessibility": r["synthetic_accessibility"],
            "lipinski_violations": r["rules"]["Lipinski"]["violations"],
            "veber_violations": r["rules"]["Veber"]["violations"],
            "ghose_violations": r["rules"]["Ghose"]["violations"],
            "egan_violations": r["rules"]["Egan"]["violations"],
            "muegge_violations": r["rules"]["Muegge"]["violations"],
            "radar_inside_of_6": r["radar_inside"],
            "pains_alerts": " | ".join(r["pains_alerts"]),
            "brenk_alerts": " | ".join(r["brenk_alerts"]),
            "toxicity_alerts": " | ".join(t["alert"] for t in r["toxicity_alerts"]),
            "error": "", "warning": WARNING,
        })
    return rows
