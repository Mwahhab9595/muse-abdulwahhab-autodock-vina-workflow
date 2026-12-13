# Changelog

## 2.5.9 (Muse edition)
- Show chain in 2D labels can hide the displayed chain without changing the underlying residue
  identity or the 3D view. The setting also applies to PNG and SVG exports.
- Step 3 is named **Validate & Set Box**. Tools now lists ADME & Likeness, Run History and Viewer in
  that order. Settings, Guide and About follow Tools.
- Run History reopens an existing local run in Results without docking again. A small note next
  to the Results heading shows the saved run's local date and time. Incomplete runs are left alone.
- Viewer opens a combined external PDB with both the receptor and docked ligand. It lists multiple
  complete `MODEL` blocks when available and keeps original coordinates. If the file lacks reliable
  ligand bond data, it keeps the 3D coordinates without making up a 2D diagram. It never calculates
  a docking score for imported poses.

## 2.5.8 (Muse edition)
- The 2D interaction diagram has two new display choices, both under the diagram panel and both
  leaving the drawing itself alone. The first decides whether the carbon-bound hydrogen that
  carries stereo is drawn, with its own wedge, or left out. The second draws the stereochemical
  wedge and hashed bonds as ordinary lines. Bond orders, double-bond geometry, heteroatom
  hydrogens, the residue circles, the distance labels and the measured values are unchanged
  whichever way the two are set, and both start on the current look.
- Hydrogen is now hidden by default in the 3D view: every 3D preset starts without it, and the
  "Ligand + protein H" switch in the Display panel still shows it whenever you want it, for the
  ligand and for the protein. Hiding it changes nothing else - the interaction lines, their
  endpoints and the distance labels stay exactly as they were, and the pocket surface comes out
  the same either way.
- Visible hydrogens are drawn as slim sticks with a rounded tip instead of a full-width tube with
  a flat end.

## 2.5.7 (Muse edition)
- The Display panel is regrouped so the everyday settings are the ones you see. Each of the two
  panels (3D view, 2D diagram) keeps its own four presets (Default, Publication, Presentation,
  Print) that set everything in that panel in one click and stay editable, one "What is shown"
  block instead of the old Show dropdown plus a separate row of switches, and its own Advanced
  section holding the rarely used settings. Nothing was removed and no setting was merged into
  another: both panels still have every control they had, and each keeps its own reset.
- The old Show dropdown is now a three-way switch inside "What is shown", next to the protein,
  ligand, interactions and hydrogen switches it belongs with.
- Check for updates moved from Settings to About, directly under the version line, and now says
  what happened in words: when it last checked and whether you are on the latest version or a
  newer one is available. Settings keeps Appearance and Docking.
- The 2D diagram no longer invents hydrogens on cage atoms. RDKit reads tetrahedral chirality off
  the 3D pose coordinates, and its drawing then adds an explicit H with a wedge on every
  ring-fusion atom that carries one; on a symmetric cage such as a 1-adamantyl group those atoms
  are equivalent and there is no stereocentre at all. The diagram now keeps stereo only where the
  docked SMILES declared it (@ or @@), so the invented H and its wedge are gone while a real
  stereocentre still keeps its wedge.

## 2.5.6 (Muse edition)
- Hydrogens now actually appear. The 3D viewer was discarding every hydrogen while it read the
  structure, so the hydrogens switch had nothing to show and looked broken; the structure is now read
  with its hydrogens kept, and the switch shows or hides them for the ligand and the protein.
- The surface opacity slider and a surface colour change now take effect at once. Both repainted
  through a call that silently did nothing, so the picture only caught up after some other action
  forced a full redraw.
- The surface on/off switch, the cut switch, the wheel mode and a new Show filter are saved with the
  rest of the display settings and come back after a restart.
- New Show filter: Everything, Ligand + the residues it touches, or Pocket only. It changes the view
  only: nothing is docked again and the saved pose is untouched.
- A display value the program cannot use is now reported in the Display panel, and the panel goes back
  to the value that is really stored instead of showing something that was never saved.
- One unusable value in the settings file no longer throws away every other display setting: that one
  value falls back to its default and the panel says which value it was.
- A save that carries only a few display values no longer resets the rest of them to their defaults.

## 2.5.5 (Muse edition)
- Check for updates no longer depends on api.github.com alone. When GitHub refuses the API
  request, whether that is the 60-an-hour limit on a shared address or the API being blocked on
  the network, the program now reads the newest release from the release page instead (that
  redirect needs no token and has no rate limit) and verifies the same signed update manifest,
  so the check still finds the new version.
- The failure message now says what actually happened: this computer could not reach GitHub,
  GitHub refused the request (rate limit), or no published release was found. The old single
  line blamed the internet for all three.

## 2.5.4 (Muse edition)
- New app icon: a 3D render of the protein pocket with the benzamidine ligand in it, taken from
  the same complex the program validates itself on (3PTB with BEN). The mark now appears in three
  places: the exe and the release files (multi-size .ico from 16 to 256, with a simplified drawing
  at the smallest sizes), the window title bar, and the header inside the program.
- The title-bar icon is now set explicitly on Windows instead of relying on the pywebview version,
  so the title bar can no longer fall back to the Python icon.

## 2.5.3 (Muse edition)
- ADME cards gain "Radar + data SVG/PNG" downloads: one image with the
  compound name, formula, radar-inside count, the bioavailability radar,
  every data row and rule/alert badge below it, in the current radar
  colours/text settings. The radar-only SVG/PNG buttons are unchanged.
- Settings no longer shows the nested radar settings as a text box
  ("[object Object]"); the general settings grid now only lists scalar
  settings, so nested display/diagram/radar settings stay in their panels.
- 3D ligand display gains a "By element (CPK: carbon grey)" colouring mode:
  carbon is grey and every other element uses its standard CPK/Jmol colour,
  with each half-bond coloured by its own atom. The chosen-colour whole-ligand
  mode and the "Carbon chosen; heteroatoms by element" mode are unchanged.
- A saved "ligand hydrogens" show/hide toggle in the Display panel; hiding
  removes hydrogen atoms and their bonds from the 3D ligand drawing only.

## 2.5.2 (Muse edition)
- Fixed the PyInstaller error dialogs after a manual update
  (`pyi_rth_pkgres` / "Failed to remove temporary directory" for the
  `_MEI...` folder). The app now closes its window cleanly instead of a
  hard `os._exit()`, so WebView2 exits in order, and the update helper
  waits until no process is running from the old EXE path any more -
  bootloader parent, Python child and engine children alike - before
  replacing and relaunching. It never deletes `_MEI...` itself, gives up
  without changing anything if the old app does not exit, treats backup
  cleanup as best-effort, and rolls back if the new version dies
  immediately with an error.

## 2.5.1 (Muse edition)
- The header now displays the same `assets/icon.png` used as the app icon
  instead of a separately drawn inline SVG, and the favicon points to that
  same image.

## 2.5.0 (Muse edition)
- Any chosen 3D ligand colour now applies to the whole ligand by default.
  Heteroatom element colours remain available only through the separate
  "Carbon chosen; heteroatoms by element" colouring option.
- 2D aromatic rings are drawn Kekule-style with alternating double bonds only;
  the dashed inner aromatic polygon is removed, including for PDB-derived
  all-single-bond poses where a flat aromatic ring can be inferred safely.
- The Results page explains that 2D ligand orientation is fixed between poses
  because it is a structure depiction, while residues, interactions and
  distances follow the selected pose.
- Manual update installation now shows 0-100% download progress with
  downloaded/total size, speed and estimated time remaining, followed by
  signature/checksum verification and replacement-preparation stages.

## 2.4.0 (Muse edition)
- 3D ligand visibility fixed at the root: turning the pocket surface or its
  cut off now removes the clipping slab entirely (it previously clipped the
  front half of the ligand), changing cut depth or using the cut wheel never
  switches the surface back on, and ligand framing is consistent with or
  without the surface.
- 2D customisation: residue-circle size slider widened to 50-220%, plus
  interaction-line thickness and distance-label colour, weight and size.
  Saved with settings and reflected in SVG/PNG export.
- Bioavailability radar customisation: fill/line/grid/optimal-zone/text/
  background colours, opacities, line thickness, text size and weight, image
  size and optional values, saved with settings, with per-compound SVG/PNG
  radar export.
- Pose buttons no longer lose their top border on hover inside the scrolling
  pose bar.
- Report and Interactions table default to the best pose and follow pose
  navigation while open, with the compound and pose in their titles and in
  the downloaded report.

## 2.3.0 (Muse edition)
- Updates are manual only: nothing is checked when the app opens. Use
  Settings > Check for updates, then Install update now after confirmation.
- Signed updates: each release carries an Ed25519-signed update manifest.
  The app verifies the signature against its embedded public key, then the
  EXE size and SHA-256 from that manifest, before replacement; a tampered
  EXE or manifest is refused and the current version is kept. The private
  signing key lives only in GitHub Actions secrets, never in the repository.
  This protects the update channel; it is not Windows Authenticode and does
  not by itself remove SmartScreen warnings.

## 2.2.0 (Muse edition)
- PubChem name lookup in Compounds: type a known compound name (for example
  aspirin) and press Enter or Search PubChem to fetch its title, CID and SMILES
  from PubChem (NCBI/NLM), choose among multiple matches when needed, and add
  it through the existing structure checks. Pasted SMILES/name,SMILES input is
  unchanged. Requests are paced below PubChem's 5 requests/second policy and
  need no API key.
- Automatic EXE update: optional automatic check of GitHub Releases on open,
  and Install update now downloads and verifies the new EXE (size, SHA-256
  digest when GitHub provides it, and Windows program header), closes the app,
  backs up and replaces the old EXE, relaunches, and restores the backup if
  replacement fails. Settings and results are kept. Nothing installs without
  the user's press, and updating is blocked while a docking run is active.
- Fixed an "undefined" box in Settings: internal diagram settings are hidden
  from the docking settings grid, every visible setting has a label and hint,
  and missing values fall back to defaults.

## 2.1.0 (Muse edition)
- New default 2D "Journal panel" style for one compound: clean proportional
  skeletal ligand with dashed inner aromatic rings and coloured heteroatoms,
  small residue circles coloured by interaction type (bright green H-bond,
  light green hydrophobic/pocket, pink pi, purple ionic) with the residue name
  and chain:number on two lines, coloured dashed interaction lines, and an
  Interactions legend below the figure. The classic circle style and every
  colour/text choice remain available in settings.
- The 2D panel is now exactly the same width and height as the 3D panel,
  side by side; on small screens the two stack at equal size without overlap.
- Weird ring systems draw correctly: the ligand depiction is chosen between
  CoordGen and RDKit (with adamantane/cubane cage templates) by a quality score
  for stretched bonds, crossings and atom clashes, so cages, bridged, spiro,
  macrocyclic, fused and large ligands keep near-equal bond lengths instead of
  flattening into ladders. A flat non-aromatic ring no longer gets the dashed
  aromatic polygon when real bond orders are known.

## 2.0.0
- mmCIF input, multi-model selection, keep waters/metals/cofactors options.
- Ligand pH protonation and optional tautomer/stereoisomer enumeration.
- Vina-score-primary ranking; composite auxiliary. Failed compounds reported; CLI adme.csv.
- Multi-seed redocking benchmark, CI, CITATION.cff, pinned build dependencies, Vina checksum verification.

## 1.9.7 (Muse edition)
- Circle-text controls for the 2D diagram: text size, bold on/off, name format
  (Asp189 / ASP189 / D189) and text colour (auto contrast or a picked colour).
  Saved with settings and reflected in SVG/PNG export; larger text is shrunk to
  fit its circle, so the strict no-circle-over-ligand rule still holds.

## 1.9.6 (Muse edition)
- Strict 2D layout rule: no residue circle may overlap the ligand drawing at all.
  Circles are placed at the nearest feasible position to their real projected pocket
  position subject to a hard clearance from the padded ligand drawing box, the canvas
  bounds and each other; the layout verifies the rule before drawing and the SVG
  publishes the ligand box. Automated tests prove zero overlap on 3PTB/BEN (including
  large font scale) and on a large ligand.

## 1.9.5 (Muse edition)
- 2D residue circles are a little smaller (40/35 px) with readable labels, and their
  colours are now vivid yet harmonious by residue type (hydrophobic amber, polar teal,
  positive blue, negative coral) in every preset, still fully customisable in settings.
- Circle colouring can switch between residue type and interaction type
  (H-bond / hydrophobic / pi / ionic, coloured by the closest interaction); the legend
  explains the active mode and the choice is reflected in SVG/PNG export.
- The ligand is drawn with correct proportions whatever its size: one uniform scale
  for both axes at a consistent median bond length, shrunk proportionally only when a
  large molecule must fit. Aspect ratio, bond-length ratios and angles are never
  distorted; stroke and heteroatom font are compensated for the scale.

## 1.9.4 (Muse edition)
- 2D interaction diagram residues are now placed by projecting their real pocket
  coordinates into the ligand plane, preserving direction and relative distance.
  They are no longer arranged on a regular ring; only small anchored shifts are used
  to stop the large residue circles overlapping each other or the ligand.
- 2D colours are fully customisable and saved with settings: elegant presets
  (Calm, Navy & gold, Sage, Slate & plum, Publication, Midnight teal), background,
  hydrophobic/polar/positive/negative/pocket circle colours, circle border and
  interaction-line colours. The chosen colours are used in SVG and PNG export.

## 1.9.3 (Muse edition)
- 2D interaction diagram sizes balanced: the ligand is drawn smaller and centred, and the
  amino-acid residues are now large circles (dashed for other pocket residues) with clearly
  readable labels and an interaction-colour dot, instead of small capsules. Calm palette,
  legend, distance pills and SVG/PNG export unchanged.

## 1.9.2 (Muse edition)
- Calm premium palette: deep navy, muted teal and soft gold in dark and light themes;
  no pink/violet party gradients. Elegant measured buttons, spaced navigation unchanged.
- 2D interaction diagram redesigned: ligand centred and consistently scaled, elegant
  residue capsules (dashed for other pocket residues), calm interaction colours,
  distance pills, clean dotted background, title rule and a legend panel.
  SVG/PNG export unchanged.

## 1.9.1 (Muse edition)
- Navigation tabs are now clearly spaced cards with distinct gradient icons, section labels
  (Workflow / Tools) and strong active/hover states; stronger visual identity in dark and light.
- Professional original 3D display: clearer ribbon, translucent pocket surface on by default
  (38% opacity), ligand and pocket sticks, coloured dashed interaction lines, residue labels
  and distance labels for every interaction type, plus show/hide toggles for protein, ligand
  and interactions in the Display panel (saved with settings). Pose navigation unchanged.
- 2D interaction diagram: residue labels are now dark and readable on their circles, and
  distance labels (in Angstrom) are shown for every interaction type. SVG/PNG export unchanged.
## 1.9.0 (Muse edition)
Phase 1 of the Muse fork (muse-abdulwahhab-autodock-vina-workflow). The original repository is untouched.

- Security: every POST now requires a per-process CSRF token embedded in the page, plus an
  Origin/Referer check for local hosts. A website open in the same browser can no longer drive
  the local server. The Vina program path setting only accepts an existing executable whose
  file name contains "vina", with no shell metacharacters.
- New ADME & drug-likeness section (SwissADME-style, computed locally with RDKit):
  bioavailability radar, Lipinski / Veber / Ghose / Egan / Muegge violations, MW, LogP, TPSA,
  HBD/HBA, rotatable bonds, ESOL solubility estimate, rough GI-absorption and BBB estimates,
  PAINS and Brenk alerts, synthetic accessibility, and structural toxicity alerts. Every
  screen and export states plainly that these are rough estimates for triage and teaching,
  not measured data. ADME results are exported as adme.csv with each run and in the ZIP.
- Premium visual identity: modern font stack, gradient pill buttons with hover lift, soft
  shadows, glassy cards, animated navigation, and ADME result cards with radar charts.
  Dark and light themes both kept; no workflow step changed.
- Tests: tests/test_adme_security.py (offline) covers descriptors, rules, toxicity alerts,
  CSV shape, vina_path restriction and CSRF/origin checks.

## 1.8.2
From his test of 1.8.1.

- Stopping a run is now two short buttons beside Start docking, under a small "Stop:" label: After current and Now.
- After current finishes the compound being docked, saves its result, and starts nothing new. While it waits the
  button shows the progress (for example "Stopping: 3 of 6"), and the run ends as Stopped with every finished
  compound included in the results.
- Now ends the run immediately, in the warning colour. The compound being docked is lost; the compounds that
  already finished stay in the results.
- Each button has a tooltip with the longer explanation.

## 1.8.1
From his test of 1.8.0.

- Changing a colour can no longer hang the program or lose a run. A colour change now only repaints the
  2D diagram: the 3D view is not rebuilt, the drawing is re-used so a colour change takes about a
  millisecond, and a redraw that fails keeps the previous picture on screen instead of clearing it.
- A finished run is reloaded from disk when the program starts, so closing or restarting the window no
  longer loses the results: the Results page shows the last run again.
- The 2D diagram keeps every circle clear of every label. Each label's text box is measured, and no
  circle may touch another circle or another label's text at any font size. A label that would collide
  moves outward along its own leader line, and the layout widens when it has to.
- The results table follows the selected pose: it shows that pose's row, its Vina score and its own
  polar-contact and clash counts, in step with the pose buttons, the 3D view and the 2D diagram. LE and
  key-residue recovery are computed for the best pose only, so they are left blank on the other poses.

## 1.8.0
From his test of 1.7.0.

- The pose buttons are one single row above both panels, across the full content width. The row scrolls
  sideways instead of wrapping, so a long run never pushes the page sideways.
- The 3D view and the 2D diagram now fill the window: equal width, equal height, tops level, and a wider
  content area.
- The mouse wheel over the 3D view cuts the pocket instead of zooming. It moves a cutting plane through
  the receptor and through the surface, and the current cut depth is shown in the corner of the view.
  The new "Wheel: Cut / Zoom" switch has Cut as its default, and Ctrl+wheel still zooms.
- The cut slider drives the same cutting plane and runs from 0 to 30 Angstrom; the pocket distance goes
  up to 15 Angstrom; the surface opacity slider runs from 0 to 100 percent.
- The Surface settings now sit in the Display panel: on/off, surface type, colour picker, colour by
  pocket residue and opacity, all live with no reload.
- The ligand is drawn on top of everything, in every protein style, with or without the surface and the
  cut.
- In the 2D diagram every circle has one radius taken from the font size only, all circles and labels
  stay inside the canvas, and long labels shrink to fit.
- The window opens maximized the first time. If it is resized or unmaximized, it comes back that way,
  centred inside the screen it belongs to, including on a second monitor.

## 1.7.0
From his test of 1.6.0.

- The interaction lines start on the ligand atom again. A line is only shortened where it would run over
  the drawn ligand body, so every line touches its atom and none of them crosses the picture.
- Stronger colours and thicker lines in the 2D diagram, with larger text, checked at the normal zoom
  instead of zoomed in.
- The ligand is no longer buried in the pocket surface: the surface is see-through by default and the
  front section is cut further back, so every ligand atom stays visible while the surface still shows
  the cavity.
- Ligand sticks are thicker (between the old thin cylinders and ball-and-stick), still cylinders only.
- The protein style that used to be called "Lines" is now "Wireframe (lines)", and Sticks is clearly
  thicker than it, so the two are easy to tell apart.
- The 3D view and the 2D diagram now sit side by side, aligned, with the heading "3D interaction
  diagram" over the 3D view and each one's settings in a compact row underneath it.
- In the 2D diagram the residue circles grow with the font size, and the circles can be coloured by
  interaction type as well as by residue type.
- The Report button opens the report and closes it again on a second click.

## 1.6.0
The 2D diagram, the sliders and the ligand drawing.

- The 2D interaction diagram no longer puts every residue on a perfect ring. Each residue sits at its own
  true projected distance from the ligand, so a residue 3.5 A away sits close in and one 8 A away sits
  further out, the way the pocket really is.
- Residues are placed in the direction of the ligand atoms they actually touch, and the leader line leaves
  the molecule at its edge instead of running back across the drawing. Lines that would cross each other
  are separated, and the residue number is written on the label (Asn506, not Asn:A).
- The display sliders now update the 3D view while you drag them, not only when you let go. Nothing is
  re-docked and the camera does not move.
- A new "Diagram look" panel under the 2D diagram: residue colours, background, font size, other pocket
  residues, distance labels and the four interaction colours, plus a reset button. It is saved with your
  settings, and the defaults look exactly as before.
- Ligand sticks are plain cylinders now, clearly different from ball-and-stick.

## 1.5.0
Ligands, pockets and residue picking, from his test of 1.4.0.

- The Validate page now lists every ligand it finds in the structure as one chip with its het code and
  how many copies there are, instead of making you type the code. Waters and ions stay out of the list
  until "show waters and ions in the list" is ticked. Clicking a chip draws just that ligand in the 3D
  view and builds the box from it.
- A ligand that appears many times far apart (a detergent, a lipid, an additive) is marked with "!" and
  gets a warning plus a row of copy buttons, so you choose which copy to work from. The box note then
  says which copy it came from, e.g. "Box from copy A 1008 (1 of 8 copies)".
- The box preview and the docking engine now work from the same copy of the ligand. Before this, the
  preview could build a box around one copy while Vina docked into another one.
- Pocket detection no longer freezes the page. The pocket list is worked out once per structure and
  reused, switching pockets is immediate, and the pocket you pick is drawn in the 3D view (the cavity
  as a cloud, plus its box) instead of vanishing. Rotating the camera no longer jumps back when a pocket
  is selected.
- "Click residues in 3D" now adds and removes residues properly, so a second click extends the
  selection instead of replacing it.
- New sequence strip under the 3D view, one row per chain: click a residue to add it or click it again to
  remove it, drag across a run of residues to take the whole range, and the selection lights up in the
  strip and in the 3D view as you go. The strip scrolls sideways with residue numbers every 10, and the
  selection becomes the box when the method is "Click residues in 3D".
- Peptides: when a het group is really a peptide chain, the page says so and offers "Use the whole
  peptide" to build the box around the whole chain. Redocking a peptide is not validated by this program,
  so such a run is labelled UNVALIDATED unless you give a reference SMILES.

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
