# Contributing to the handbook site

Static docs built with Sphinx. Content is reStructuredText under `source/`.

## Getting started
```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
make html   # output under build/html
```

## Style
- One sentence per line in `.rst` files; it keeps diffs reviewable.
- Code samples must run against the latest release; the CI builds them with
  `make doctest`.
- Images go in `source/_static/`, keep them under 200 KB.

## Pull requests
- Branch from `main`, name the branch `docs/<topic>`.
- Add a changelog entry in `source/changelog.rst` for user-visible changes.
- Spellcheck runs in CI (`make spelling`); add real words to
  `source/spelling_wordlist.txt`, do not disable the check.
