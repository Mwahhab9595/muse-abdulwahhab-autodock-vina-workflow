# Abdulwahhab Vina Workflow

Local AutoDock Vina docking workflow: protein and ligand preparation, redocking validation (stops if it fails),
multi-criteria pose review, 3D pose viewer, 2D interaction diagram, ADME & drug-likeness estimates
(SwissADME-style, clearly labelled as estimates), Excel/CSV, PDB and image export.

## Windows (students)
Download the release zip, extract it, double-click `AbdulwahhabVinaWorkflow.exe`. Nothing to install
(Vina is bundled). A standalone window opens; if it cannot, your browser opens instead.
Status: built by GitHub Actions; see the release notes for whether it has been tested on real Windows.

## From source (Linux / macOS / Windows)
    pip install -r requirements-build.txt
    python app.py               # window; add --browser to use the browser
    python app.py --selftest    # redock 3PTB/BEN and print PASS/FAIL
Set `AVW_VINA` to a Vina executable, or put it in `bin/` (`bin/vina_1.2.7_win.exe` on Windows, `bin/vina` elsewhere).

## Build
`.github/workflows/build-windows.yml` (manual run only) builds the folder version and a single-file exe on a Windows runner and
runs `--selftest` on both before publishing.

## Updates
Updates are manual only: Settings > Check for updates reads the latest release of the repository named in `version.py`; nothing is checked on open and nothing installs automatically. During installation the app shows download percentage, downloaded/total size, speed and estimated time remaining, then verification and replacement stages. In-app installation requires a valid Ed25519 signature on the release update manifest, verified against the public key embedded in the app, in addition to the EXE size and SHA-256 checks. This protects the update channel against a tampered EXE or manifest; it is not Windows Authenticode and does not by itself remove SmartScreen warnings.

## License
GPL-2.0 (see LICENSE) because Open Babel (GPL-2.0) is used. Third-party licenses: `ABOUT.md` and `licenses/`.
Docking scores are estimates; results need human review and experimental confirmation.


## Research use and reproducibility
- Input: PDB id, local `.pdb`, or local `.cif`/`.mmcif`; multi-model files use `--model N` (default 1).
- Preparation options (CLI and Settings): `--keep-waters`, `--keep-metals`, `--keep-cofactors HEM,NAD`,
  `--ligand-ph 7.4`, `--enumerate-tautomers`, `--enumerate-stereoisomers`. These are estimates and
  need human review; defaults keep the previous conservative behaviour.
- Ranking is by Vina score first; the composite score is an auxiliary, unbenchmarked aid.
- Failed compounds are listed in `ranked.csv`/`ranked.json`/`report.md`; `adme.csv` is exported by CLI and GUI.
- Benchmark: `python benchmark.py --seeds 1,2,3,4,5` (multi-seed redocking; see `BENCHMARK.md`).
- Dependencies are pinned in `requirements.lock.txt`; Vina 1.2.7 checksums are verified in the Windows build workflow.
- ADME/toxicity values are rough estimates for triage/teaching, not measured data.


PubChem name lookup uses the PubChem PUG REST service (NCBI/NLM) only when the user searches by compound name; fetched compounds are attributed in the interface as PubChem CID records.

The 2D ligand orientation is fixed between poses because it is a structure depiction; residues, interactions and distances follow the selected pose. Aromatic rings use alternating double bonds only.
