# Changelog

## 1.1.0
Changes from the notes of the first user test on Windows (1.0.0).

- The top bar stays fixed; only the page below it scrolls.
- New program icon in the top bar, in the window/taskbar (exe icon) and as the page icon.
- 3D pose view rebuilt: protein as a light cartoon with thin sticks for the pocket only, the ligand as thick sticks with larger heteroatoms, every detected interaction drawn as a coloured dashed line (hydrogen bond, hydrophobic, pi stacking, ionic) with residue labels and distances, and a colour legend under the viewer.
- "pocket surface" now draws a semi-transparent surface of the protein within 9 A of the pose, with the ligand visible inside it.
- 2D interaction diagram now shows the whole pocket: interacting residues with their bond types and distances, plus the other pocket residues (any atom within 5.5 A) as pale dashed circles.
- Table (CSV), Report and Best poses (PDB) buttons work. Table opens an in-app interactions table (compound, residue, bond type, distance, ligand atom, pose), sorted by compound, then bond type, then residue number, with a CSV download.
- Report opens the written report inside the app.
- Build: the Windows self-test now writes its result to a file and the build fails unless it reports PASS; a smoke test starts the built app and checks the GUI, /api/about and the icon.

## 1.0.0
First Windows build: AutoDock Vina 1.2.7 bundled, redocking validation, 3D viewer, 2D diagram, ranked table, report, ZIP export.
