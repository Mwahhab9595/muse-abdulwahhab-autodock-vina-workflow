#!/usr/bin/env python3
"""Multi-seed redocking benchmark.

Re-docks each target's co-crystal ligand with several Vina seeds and reports
top-pose RMSD statistics. This measures protocol reproducibility on known
complexes; it is not a virtual-screening enrichment benchmark.

Example:
  AVW_VINA=/path/to/vina python benchmark.py --seeds 1,2,3,4,5 --out benchmark_out
"""
import argparse, csv, json, os, statistics, sys, tempfile

TARGETS = [("3PTB", "BEN"), ("1ERE", "EST"), ("1AQ1", "STU")]


def summarise(rows):
    rmsds = [r["top_rmsd"] for r in rows]
    return {
        "n": len(rmsds),
        "mean_top_rmsd": round(statistics.mean(rmsds), 3),
        "median_top_rmsd": round(statistics.median(rmsds), 3),
        "min_top_rmsd": round(min(rmsds), 3),
        "max_top_rmsd": round(max(rmsds), 3),
        "success_rate_rmsd_le_2A": round(sum(r <= 2.0 for r in rmsds) / len(rmsds), 3),
    }


def run_target(pdb_id, ligand_id, seeds, exhaustiveness, ph=7.4):
    import dockflow as D
    from rdkit import Chem
    rows = []
    with tempfile.TemporaryDirectory(prefix="avw_bench_") as td:
        txt, pid = D.load_pdb(pdb_id, td)
        prot, hets = D.parse(txt)
        pick = D.pick_ligand(hets, ligand_id)
        if not pick:
            raise ValueError(f"{pdb_id}: ligand {ligand_id} not found")
        (res, ch, num), llines = pick
        tmpl = D.fetch_template(res)
        raw = Chem.MolFromPDBBlock("\n".join(llines) + "\nEND\n", removeHs=True, proximityBonding=True)
        xtal = None
        for variant in ("as-is", "neutralised"):
            try:
                t = Chem.Mol(tmpl)
                if variant == "neutralised":
                    for at in t.GetAtoms():
                        at.SetFormalCharge(0); at.SetNoImplicit(False); at.SetNumExplicitHs(0)
                    Chem.SanitizeMol(t)
                xtal = D.AllChem.AssignBondOrdersFromTemplate(t, raw); break
            except Exception:
                continue
        if xtal is None:
            raise ValueError(f"{pdb_id}: could not assign bond orders for {res}")
        _, rec_qt = D.prep_receptor(prot, td, ph)
        center, size, _ = D.box_from_points(D.xyz(llines), 5.0, 20.0)
        hx = D.heavy(xtal)
        for seed in seeds:
            start = D.mol_from_smiles(Chem.MolToSmiles(xtal), seed=seed)
            m, en = D.run_vina(rec_qt, D.to_pdbqt(start), center, size, exhaustiveness, 10, seed=seed)
            rmsds = [D.rmsd_sym(D.heavy(D.conf_mol(m, c)), hx) for c in range(m.GetNumConformers())]
            rows.append({"target": pid, "ligand": res, "seed": seed,
                         "top_rmsd": round(float(rmsds[0]), 3),
                         "best_rmsd_any_pose": round(float(min(rmsds)), 3),
                         "top_score": round(float(en[0]), 3)})
            print(rows[-1], flush=True)
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--targets", default=",".join(f"{p}:{l}" for p, l in TARGETS),
                    help="comma list PDB:LIGAND")
    ap.add_argument("--seeds", default="1,2,3,4,5")
    ap.add_argument("--exhaustiveness", type=int, default=8)
    ap.add_argument("--out", default="benchmark_out")
    a = ap.parse_args(argv)
    seeds = [int(x) for x in a.seeds.split(",") if x.strip()]
    os.makedirs(a.out, exist_ok=True)
    all_rows, summary = [], {}
    for spec in a.targets.split(","):
        pdb_id, ligand_id = spec.split(":")
        rows = run_target(pdb_id.strip(), ligand_id.strip(), seeds, a.exhaustiveness)
        all_rows.extend(rows); summary[pdb_id.strip()] = summarise(rows)
    overall = summarise(all_rows)
    with open(os.path.join(a.out, "benchmark.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0])); w.writeheader(); w.writerows(all_rows)
    result = {"targets": summary, "overall": overall, "seeds": seeds,
              "exhaustiveness": a.exhaustiveness,
              "note": "Multi-seed redocking reproducibility on known complexes; not an enrichment benchmark."}
    json.dump(result, open(os.path.join(a.out, "benchmark.json"), "w"), indent=2)
    lines = ["# Redocking benchmark", "", result["note"], "",
             "| Target | n | Mean top RMSD | Median | Min | Max | Success <=2A |",
             "|---|---:|---:|---:|---:|---:|---:|"]
    for t, s in summary.items():
        lines.append(f"| {t} | {s['n']} | {s['mean_top_rmsd']} | {s['median_top_rmsd']} | {s['min_top_rmsd']} | {s['max_top_rmsd']} | {s['success_rate_rmsd_le_2A']} |")
    lines.append(f"| **Overall** | {overall['n']} | {overall['mean_top_rmsd']} | {overall['median_top_rmsd']} | {overall['min_top_rmsd']} | {overall['max_top_rmsd']} | {overall['success_rate_rmsd_le_2A']} |")
    open(os.path.join(a.out, "BENCHMARK.md"), "w").write("\n".join(lines) + "\n")
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
