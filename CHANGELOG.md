# Changelog

## 1.2.0
Fixes from the second test on Windows (1.1.0).

- Every save and download button now works inside the program window: the window used to cancel downloads
  silently, so ZIP, Table (CSV), Best poses (PDB), Report, Save 3D image, Save this pose and Save diagram
  did nothing. Downloads are switched on, and the file is saved where the save dialog points.
- New "Save results to folder" button: asks for a folder with the normal Windows folder picker, copies the
  whole result set into a new dated folder there, and reports the folder and how many files were saved,
  with an "Open folder" button. A failure is shown as a message instead of nothing happening.
- 3D view: the pocket surface is now opaque, and a new "cut front section" switch (on by default) cuts the
  near half of the surface away along the camera direction, so the ligand reads as sitting inside the
  cavity instead of on top of it.
- 2D interaction diagram: residues are no longer laid out on an evenly spaced circle. Each residue is
  placed at the angle its contact atom really has around the ligand in the pose, projected into the plane
  of the drawing, and only labels that would collide are nudged apart. The layout now looks irregular like
  Discovery Studio or LigPlot+, and a residue on the left stays on the left.
- Guide: new section "What the results table columns mean", with the exact definition of Rank, Compound,
  Vina, Composite, LE, Key-res., Polar and Clashes.
- About: the note saying the program was only built and tested on Linux is replaced with what the build
  actually checks.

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
