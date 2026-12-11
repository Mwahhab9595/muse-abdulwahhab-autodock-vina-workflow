# Redocking benchmark (v2.0.0)

Multi-seed redocking reproducibility on known complexes; not a virtual-screening
enrichment benchmark. Vina 1.2.7, exhaustiveness 8, seeds 1-5, top-pose RMSD
(symmetry-aware) to the crystal pose. Reproduce with:

    AVW_VINA=/path/to/vina python benchmark.py --seeds 1,2,3,4,5 --exhaustiveness 8

| Target | Ligand | n | Mean top RMSD (A) | Median | Min | Max | Success <=2A |
|---|---|---:|---:|---:|---:|---:|---:|
| 3PTB | BEN | 5 | 0.373 | 0.369 | 0.342 | 0.426 | 1.00 |
| 1ERE | EST | 5 | 0.576 | 0.542 | 0.528 | 0.725 | 1.00 |
| 1AQ1 | STU | 5 | 0.776 | 0.390 | 0.328 | 1.409 | 1.00 |
| **Overall** |  | **15** | **0.575** | **0.426** | **0.328** | **1.409** | **1.00** |

Per-seed top RMSDs (A):
- 3PTB/BEN: 0.426, 0.342, 0.370, 0.360, 0.369
- 1ERE/EST: 0.542, 0.536, 0.725, 0.528, 0.547
- 1AQ1/STU: 1.408, 1.409, 0.344, 0.390, 0.328

Known hard case (exploratory, not in the table): 1HSG/MK1 (HIV-1 protease,
large flexible ligand) gave top-pose RMSD 10.358 A at seed 1 / exhaustiveness 8
(best pose 2.692 A). The validation gate correctly stops such a protocol;
higher exhaustiveness and human review are needed for large flexible ligands.
