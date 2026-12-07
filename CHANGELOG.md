# Changelog

## 1.4.0
Mouse control for the 3D view, from his request after the 1.3.0 test.

- The mouse wheel over the pose view zooms in and out, and the page no longer scrolls under it.
- Ctrl+wheel over the pose view opens and closes the pocket surface cut, live: the cutting plane moves
  in and out as you scroll, nothing is docked again and the camera stays where it is. The page itself
  cannot zoom in the program window any more, so Ctrl+wheel cannot resize the whole window instead.
- New "Pocket distance" slider in the Display panel: how far around the ligand a residue may sit and
  still be drawn as thin sticks, 3.5 to 8 A. 0 = "contacts only", the look before 1.4.0, which is also
  the default.
- New "Cut depth" slider next to the surface opacity, kept in sync with Ctrl+wheel. The "cut front
  section" switch still turns the cut off completely.
- Both new values are saved with the rest of the settings, and "Reset to defaults" puts them back.

## 1.3.0
Customisation, from his request after the 1.2.0 test.

- New "Display" panel above the 3D pose view: protein style (cartoon / sticks / lines / hidden), protein
  colour (default / by residue type / by chain / one colour), ligand style (sticks / ball-and-stick /
  spheres / lines), ligand carbon colour, background (dark navy / white / light grey / one colour),
  residue labels on-off, distance labels on-off, and a surface opacity slider. "Reset to defaults" puts
  back exactly the look of 1.2.0, which is also what you get the first time.
- Every Display choice is saved in the program settings and comes back next time. Changing a Display
  option keeps the camera where it is; nothing is docked again.
- Light and dark appearance for the whole window (Settings > Appearance, dark by default). The light theme
  restyles the header, sidebar, cards, tables, notes, buttons, alerts, the Guide and the About text, so
  nothing is left dark-on-dark or grey-on-white.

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
