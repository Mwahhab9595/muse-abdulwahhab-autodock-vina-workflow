# Adding the display check to the Windows build

The build workflow is not changed by the candidate patch. To run the display check in the same
single build, add this step to `.github/workflows/build-windows.yml` after
"Smoke-test the local server and GUI (folder build)" and before the zip step.

```yaml
      - name: Display smoke test on the packaged app
        shell: pwsh
        run: |
          python -m pip install websocket-client
          python tools/windows_display_check.py --exe "dist\AbdulwahhabVinaWorkflow\AbdulwahhabVinaWorkflow.exe"
```

What it proves, and what it does not:

- It starts the packaged exe, so the files, bundled Vina, bundled example and the served page are
  the ones the build produced.
- It drives the app's own page in headless Chrome on the Windows runner and checks the display
  behaviour this release promises: hydrogen hidden by default in the defaults and in all four
  presets, the switch showing and hiding it, hydrogen absent and present in a real docked pose,
  a completed pocket surface that is the same surface in both states, the same distance labels,
  the two 2D switches across all four combinations with the drawing staying in place, and
  the 2D drag checked with both views on screen together at 1400x900 and 1280x800: the 3D
  viewer must not cover the 2D diagram, the pointer must land on the actual circle, the
  circle must move, the offset must be stored, Reset must put it back, and the 3D viewer
  must still rotate under the mouse in the same window. No view is hidden to make a check pass.
- It fails closed: no WebGL, no completed docking run, no surface, or any failed check exits
  non-zero and fails the build.
- It does not exercise the native window or the embedded browser host. It talks to the same UI
  over HTTP, so a fault that lives only in the desktop shell would not be caught. Nothing running
  here can replace a human look at the installed app.
- The script has not been run on Windows yet. Every check prints what it saw, so the first run
  will show immediately whether a selector or a wait needs adjusting.
