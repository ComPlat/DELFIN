# AGENTS.md — gardenhand-site

The marketing site: plain HTML, a little vanilla JS, no build step.

## Working on it
- Open `index.html` directly; there is no server to run.
- `python -m http.server` in the repo root if you prefer a local URL.
- Screenshots for review: `scripts/shots.py` (Playwright, chromium only).

## Rules
- No frameworks, no bundlers, no CDN dependencies; everything is vendored
  in `assets/` so the site works offline for demos.
- CSS custom properties in `assets/theme.css` are the only place a colour
  or spacing value appears.
- Contact forms post to the endpoint in `form.yml`; the handler lives in
  the crm repo, not here — do not add server code to this repository.

## Accessibility
- Every page must pass `scripts/a11y.py` (axe-core) with zero violations;
  run it before opening a PR.
- Images need alt text; decorative images get an empty alt attribute.
