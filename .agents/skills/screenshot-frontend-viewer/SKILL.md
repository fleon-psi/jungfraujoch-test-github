---
name: screenshot-frontend-viewer
description: Look at the React frontend or the Qt jfjoch_viewer without a display or a running broker - headless Chromium screenshots of the vite dev server, Xvfb + xdotool driving of the viewer, and A/B pixel diffs against the pre-change binary. Use when a UI change must be verified visually, or when asked for a screenshot of the frontend or viewer.
---

# Screenshot the frontend or the viewer

## Frontend (no backend needed)

1. `cd frontend && npm start` serves `http://localhost:5173/frontend/` (base `/frontend/`, see
   `vite.config.ts`). The app renders every panel with default values and shows "Not connected".
2. No system browser: install once, in the scratch dir, `npm i playwright-core && npx
   playwright-core install chromium`, then drive `chromium.launch()`; navigate drawer pages with
   `page.getByText('<label>', {exact: true})`, screenshot with `fullPage: true` for tall settings
   pages. The fixed footer renders mid-page in full-page shots - a screenshot artefact, not a bug.
3. Correctness gates: `npm run build` (`tsc && vite build`) and `npx tsc --noEmit`; the dev server
   does not type-check.
4. Public assets go through `${import.meta.env.BASE_URL}name.png`, not `/name.png`.
5. Stop the server by its listening PID; check liveness with `curl -s -o /dev/null -w '%{http_code}'
   http://localhost:5173/frontend/` (`000` = down). Never `pkill -f vite`
   (`wait-for-background-jobs`).

## Viewer (`jfjoch_viewer`)

- Own build dir, viewer-only and without CUDA (`-DJFJOCH_VIEWER_ONLY=ON -DJFJOCH_USE_CUDA=OFF
  -DCMAKE_PREFIX_PATH=<qt6>` plus the `FETCHCONTENT_SOURCE_DIR_*` reuse from `prepare-worktree`);
  without `CMAKE_PREFIX_PATH` pointing at Qt the configure dies on `Qt6::BundledHarfbuzz`, and the
  system gcc dies on `char8_t` in nlohmann/json, so the modern toolset is needed even without CUDA.
- `Xvfb :99 -screen 0 1920x1200x24 -nolisten tcp &`, then `DISPLAY=:99 ./jfjoch_viewer --dbus
  false <master.h5>`; wait on `xdotool search --onlyvisible --name "^Jungfraujoch image viewer"`
  (the window called "JFJoch Viewer" is an unmapped helper and the splash), shoot with `import
  -window root shot.png` (ImageMagick). Set `XDG_CONFIG_HOME` to a scratch directory first: the
  viewer writes its layout and display settings to `~/.config/PSI/jfjoch_viewer.conf`, the user's own.
- Driving: `xdotool mousemove --window $W X Y; xdotool click 1` for clicks, plain `xdotool click 4/5`
  for the wheel (Qt wants real XI2 scroll events). Without a window manager (bare Xvfb) keyboard
  shortcuts such as Ctrl+O do not reach the window: open menus by clicking them, and give a dialog
  the keyboard with `xdotool windowfocus <dialog id>` before `xdotool type` (a path typed into the
  file dialog's name field, several files each in double quotes, then `key Return`). With a window
  manager present, never click by absolute screen coordinates - read them off a window-relative shot.
- The image is fitted to the panel once per image size; start the viewer without a file, resize the
  window (`xdotool windowsize`), pick View > Image layout, and only then open the file.
- **A/B pixel diff** is the high-value check: build the pre-change binary by checking out the old
  `viewer/image_viewer/` into the same tree (only the viewer rebuilds), copy it aside, restore, then
  `compare -metric AE` the cropped image panel. Run the **same-binary control first**: the image
  strip thumbnails differ ~40 % between two runs of one binary (timing-dependent selection), the
  diffraction panel itself is deterministic (AE = 0) - for the same history: after a file of another
  image size was shown, two pixel rows of the panel draw differently, so take both shots after the
  same sequence of files.
- Run git from the repo root; a `cd` into the build dir makes `git checkout HEAD -- viewer/...`
  fail silently. Kill the viewer by recorded PID.
