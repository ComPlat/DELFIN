"""The dashboard's agent-activity tab is decided by the ONE shared credential reader.

`create_dashboard` used to read the agent key through the store module directly,
in its own `try`/`except` with its own environment fallback -- one of the forty
copies of a credential read the census counted. The branch rewires that call site
to `delfin.agent.credential_read.read_credential`.

The claim is not "the tab still works": it is that the call site goes THROUGH the
shared reader. So the test replaces that reader and shows the dashboard takes its
answer. If the call site still read the store itself, replacing the shared reader
would change nothing and the tab's own default would stay off.

What this test asserts and why that field: the call site's answer lands in the
spec's `default_visible`, and `apply_first_tabs` later overwrites that from the
saved preference while recording the pre-preference value in `legacy_visible`.
`legacy_visible` is therefore the field that carries what THIS call site decided
-- measured on the branch: with no key, `default_visible` is False and
`legacy_visible` is True.

RED on `origin/main` for the reason it states: the module both cases replace
(`delfin.agent.credential_read`) is not on the base -- it was added by this
branch -- so both cases fail there with ModuleNotFoundError at the import inside
`_dashboard_reading`, which is the state the branch removed. The second case is
the direction control (a reader that answers "absent" leaves the default off); it
is red on the base for the same import, and green here because the call site
follows the reader's answer.
"""

from __future__ import annotations

import os

import pytest


def _spec(specs, tab_id):
    """The tab spec named *tab_id* from a built dashboard."""
    for spec in specs:
        if spec.get("id") == tab_id:
            return spec
    raise AssertionError(f"no tab {tab_id!r} in {[s.get('id') for s in specs]}")


@pytest.fixture()
def no_agent_cli(monkeypatch):
    """No `claude` on PATH, so only the credential can decide the tab."""
    monkeypatch.setattr("shutil.which", lambda name: None)


def _build_reading(value, monkeypatch):
    """Build a real dashboard whose shared reader answers *value*.

    The import is inside the function on purpose: on `origin/main` the module
    does not exist, and that is the failure this file reports there.

    `create_dashboard` renders the page it builds and sets two `DELFIN_*`
    variables for it; both belong to that call, so the environment and the
    display hook are restored before returning (the same handling another
    dashboard test uses).
    """
    import delfin.agent.credential_read as credential_read

    from delfin.dashboard import create_dashboard

    seen: list[str] = []

    def fake(name, **kwargs):
        seen.append(name)
        return value

    monkeypatch.setattr(credential_read, "read_credential", fake)

    import IPython.display as ipy_display
    real_display = ipy_display.display
    ipy_display.display = lambda *a, **k: None
    before = dict(os.environ)
    try:
        ctx = create_dashboard(backend="local")
    finally:
        ipy_display.display = real_display
        for key in [k for k in os.environ if k not in before]:
            del os.environ[key]
        os.environ.update({k: v for k, v in before.items()
                           if os.environ.get(k) != v})
    return ctx, seen


def test_the_dashboard_takes_the_agent_key_from_the_shared_reader(no_agent_cli, monkeypatch):
    monkeypatch.delenv("ANTHROPIC_API_KEY", raising=False)

    ctx, seen = _build_reading("key-from-the-store", monkeypatch)

    assert "ANTHROPIC_API_KEY" in seen, (
        "the dashboard never asked the shared reader for the agent key; it read "
        f"the store itself instead (asked for: {seen})")
    assert _spec(ctx.tab_specs, "agent_activity")["legacy_visible"] is True, (
        "the tab's own default is off although the shared reader answered with a key")


def test_the_dashboard_leaves_the_tab_default_off_when_the_reader_answers_absent(
        no_agent_cli, monkeypatch):
    """The direction control: the same call site, a reader that answers "absent".

    Green here because the call site follows the reader's answer; it is red on
    the base only because the module it replaces does not exist there.
    """
    monkeypatch.delenv("ANTHROPIC_API_KEY", raising=False)

    ctx, seen = _build_reading("", monkeypatch)

    assert "ANTHROPIC_API_KEY" in seen, (
        f"the dashboard never asked the shared reader (asked for: {seen})")
    assert _spec(ctx.tab_specs, "agent_activity")["legacy_visible"] is False, (
        "the tab's own default is on although the shared reader answered that "
        "no key is set")
