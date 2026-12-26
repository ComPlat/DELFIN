"""Record what the Settings tab stores and shows, for one fixed host profile.

WHY. The Settings tab is being rebuilt in small steps. A step that only moves
a control must not change what any handler writes to the settings file, and
a step that fixes a handler must change exactly the rows it says it fixes.
Reading the source cannot prove that; driving the tab can. This module builds
the tab against a throw-away HOME, presses every button that writes the
settings file, and records the result as plain data. The test compares that
record with a committed fixture; ``python -m tests.support.settings_golden
--write`` re-records it (a person runs that, and the diff of the fixture is
the review).

WHAT IS RECORDED, per seed (a settings file a person could have):

* ``controls``: every control the tab builds -- its type, label (description),
  tooltip, placeholder, the labels of a fixed option list, whether it is
  disabled, its own ``display``, and whether an ancestor hides it.
* ``load``: the value each named control shows right after the tab is built
  from the seed (file -> widget).
* ``dirty``: whether changing that control alone enables Save Settings.
* ``saves``: for each button that writes the settings file, pressed once with
  every control left as loaded ("untouched") and once after every control was
  set to a sentinel value ("sentinel"), the keys the press changed or removed
  (widget -> file).

HOW A CONTROL IS NAMED. By the local variable that holds it inside
``create_tab`` (``local_oversubscribe_toggle``, ``role_model_dropdowns[critic_agent]``),
captured from the function's frame when it returns. A name is stable across a
re-layout; a position in the widget tree is not. A control no local names
(one built inside a section module) is named by its section title, type,
label and ordinal.

THE HOST PROFILE is fixed so the record is the same on every machine: HOME in
a temporary directory, PATH holding one empty directory (no ``claude``, no
``sbatch``, no ORCA), every ``DELFIN_*`` variable removed, the detected
local resources pinned to 8 cores / 32000 MB, and tool discovery confined to
the temporary directory (no interpreter ``bin``, no ``/opt``, no modules; see
``_no_host_tools``). Paths under the temporary
directory are written as ``$TMP``.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

FIXTURE = (Path(__file__).resolve().parents[1] / "fixtures" / "settings_tab"
           / "golden.json")

#: Two settings files a person could have: none at all, and one configured by
#: hand for a KIT account with a few keys no control shows.
SEEDS = {
    "empty": None,
    "configured": {
        "transfer": {"host": "archive.example.org", "user": "chem",
                     "remote_path": "/data/archive", "port": 2222},
        "paths": {"calculations_dir": "$TMP/seed/calc",
                  "archive_dir": "$TMP/seed/archive",
                  "office_dir": "$TMP/seed/office"},
        "runtime": {"backend": "local", "orca_base": "$TMP/seed/orca",
                    "qm_tools_root": "$TMP/seed/qm_tools",
                    "local": {"max_cores": 12, "max_ram_mb": 48000,
                              "allow_oversubscribe": True,
                              "oversubscribe_factor": 1.5,
                              "allow_live_load_bypass": True,
                              "live_cpu_target_factor": 0.8,
                              "live_min_free_ram_mb": 20000},
                    "slurm": {"profile": "seed-site",
                              "partitions": "cpu-a,cpu-b"},
                    "mlp": {"gres": "gpu:1", "time_limit": "02:00:00"},
                    "tool_binaries": {"xtb": "$TMP/seed/bin/xtb"}},
        "scheduling": {"slurm_mem_headroom": 0.85},
        "features": {"remote_archive_enabled": True},
        "ui": {"viewer": {"quality": "medium", "atom_scale": 0.4},
               "tabs": {"order": [], "hidden": []}},
        "agent": {"provider": "kit", "model": "kit.glm-5.3",
                  "backend": "api",
                  "role_models": {"critic_agent": "opus"},
                  "job_monitor": {"enabled": True, "interval_s": 1200,
                                  "provider": "kit", "model": "kit.glm-5.3",
                                  "backend": "cli"},
                  "auto_memory": {"enabled": False, "model": "",
                                  "max_facts": 7, "threshold": 0.4},
                  "eval_loop": {"enabled": False, "window": 300},
                  "classifier": {"enabled": True, "scope": "all",
                                 "user_rules": ["never allow: rm -rf /"]},
                  "max_tool_rounds": 60, "max_action_rounds": 30,
                  "memory_key": "repo",
                  "hand_set_key": "kept"},
    },
}

#: Widget classes a person operates. Buttons are recorded for their label and
#: visibility; the others also hold a value.
_CONTROL_TYPES = ("Button", "ToggleButton", "Checkbox", "Text", "Password",
                  "Textarea", "Combobox", "Dropdown", "BoundedIntText",
                  "BoundedFloatText", "IntText", "FloatText", "FloatSlider",
                  "IntSlider", "RadioButtons", "Select", "SelectMultiple")

#: Controls whose options come from the host (detected installations) or that
#: hold no setting: never set, never recorded as values.
_NOT_SETTINGS = {"show_sensitive_btn", "detected_orca_dropdown",
                 "key_name", "key_value", "repair_pick"}

#: Sentinels a handler accepts; everything else gets a generic one by type.
_SENTINEL_TEXT = {
    "host_hidden": "sentinel.example.org", "host_visible": "sentinel.example.org",
    "user_hidden": "sentineluser", "user_visible": "sentineluser",
    "path_hidden": "/remote/sentinel", "path_visible": "/remote/sentinel",
    "jobmon_webhook_input": "https://hooks.example.invalid/sentinel",
    "slurm_profile_input": "sentinel-profile",
    "jobmon_model_input": "sentinel-jobmon-model",
    "automem_model_input": "sentinel-automem-model",
    "classifier_model_input": "sentinel-classifier-model",
    "classifier_rules_input": "never allow: sentinel\nalways allow: sentinel-ok",
}

#: Buttons that write the settings file and need nothing outside the tab.
SAVE_BUTTONS = ("save_btn", "jobmon_save_btn", "agentopt_save_btn",
                "agent_save_btn")

#: Buttons that write the settings file after an external step, which the
#: recorder replaces by a stand-in (module attribute -> stand-in factory).
#: They are pressed in "untouched" mode and in "sentinel" mode like the saves.
EXTERNAL_WRITERS = ("setup_bwunicluster_btn", "prepare_qm_tools_btn")


def _stand_ins(tmp: Path) -> dict:
    """Module attributes of tab_settings replaced while recording."""
    import subprocess

    def prepare(**kw):
        # The shape runtime_setup.prepare_bwunicluster_user_setup returns.
        return {
            "paths": {"calculations_dir": str(kw["calc_dir"]),
                      "archive_dir": str(kw["archive_dir"])},
            "runtime": {"backend": "slurm", "orca_base": "",
                        "qm_tools_root": str(tmp / "cluster" / "qm_tools"),
                        "local": {"orca_base": "", "max_cores": 8,
                                  "max_ram_mb": 32000},
                        "slurm": {"orca_base": "",
                                  "submit_templates_dir": str(tmp / "cluster" / "templates"),
                                  "profile": "cluster-profile"}},
            "submit_templates_dir": str(tmp / "cluster" / "templates"),
            "qm_tools_root": str(tmp / "cluster" / "qm_tools"),
            "orca_base": "", "env_file": str(tmp / "cluster" / "env.sh"),
            "shell_files": [],
        }

    return {
        "detect_local_runtime_limits": lambda *a, **k: (8, 32000),
        "prepare_bwunicluster_user_setup": prepare,
        "stage_packaged_qm_tools": lambda *a, **k: tmp / "staged" / "qm_tools",
        "run_qm_tools_installer": lambda *a, **k: (
            tmp / "installed" / "qm_tools",
            subprocess.CompletedProcess([], 0, stdout="", stderr="")),
    }


def _walk(widget, path=(), seen=None):
    """Every widget in the tree with the accordion/tab titles above it."""
    seen = set() if seen is None else seen
    if id(widget) in seen:
        return
    seen.add(id(widget))
    yield widget, path
    children = getattr(widget, "children", ()) or ()
    titles = list(getattr(widget, "titles", ()) or ())
    for i, child in enumerate(children):
        step = titles[i] if i < len(titles) and titles[i] else None
        yield from _walk(child, path + ((step,) if step else ()), seen)


def _kind(widget) -> str:
    return type(widget).__name__


def _is_control(widget) -> bool:
    return _kind(widget) in _CONTROL_TYPES


def _names(frame_locals: dict) -> dict:
    """id(widget) -> the name of the local that holds it (see module doc)."""
    import ipywidgets as widgets

    named: dict = {}

    def take(name, value):
        if isinstance(value, widgets.Widget) and _is_control(value):
            named.setdefault(id(value), (name, value))

    plain = sorted(k for k in frame_locals if not k.startswith("_"))
    under = sorted(k for k in frame_locals if k.startswith("_"))
    for key in plain:
        take(key, frame_locals[key])
    for key in plain + under:
        value = frame_locals[key]
        if isinstance(value, dict):
            for sub in sorted(value, key=str):
                take(f"{key}[{sub}]", value[sub])
    for key in under:
        take(key, frame_locals[key])
    return named


class Built:
    """One built tab: the root, its named controls and the settings path."""

    def __init__(self, tab, named: dict, settings_path: Path, tmp: Path):
        self.tab, self.named, self.settings_path, self.tmp = tab, named, settings_path, tmp

    def control(self, name):
        for _wid, (n, widget) in self.named.items():
            if n == name:
                return widget
        raise KeyError(name)

    def names(self):
        return sorted(n for n, _w in self.named.values())


def _host(tmp: Path, monkeypatch) -> None:
    home, empty_bin = tmp / "home", tmp / "empty-bin"
    home.mkdir(parents=True, exist_ok=True)
    empty_bin.mkdir(parents=True, exist_ok=True)
    for key in list(os.environ):
        if key.startswith("DELFIN_"):
            monkeypatch.delenv(key, raising=False)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("PATH", str(empty_bin))
    for name in ("calc", "archive", "office", "ws"):
        (tmp / name).mkdir(exist_ok=True)
    # The defaults hold this machine's cores and memory, read at import.
    from delfin import user_settings
    local = user_settings.DEFAULT_SETTINGS["runtime"]["local"]
    monkeypatch.setitem(local, "max_cores", 8)
    monkeypatch.setitem(local, "max_ram_mb", 32000)
    _no_host_tools(tmp, empty_bin, monkeypatch)


def _no_host_tools(tmp: Path, empty_bin: Path, monkeypatch) -> None:
    """Tool and ORCA discovery sees only what lies under *tmp*.

    PATH and HOME are already the profile's, but the resolver also looks
    in places neither reaches: the interpreter's own ``bin`` (an xtb in the
    environment the suite runs in added an ``xTB (xtb) [External]`` option),
    fixed system directories and environment modules (``/opt/orca``,
    ``/opt/bwhpc/...``), the ORCA scan of ``/opt`` and of the checkout's
    neighbour ``software`` directory, and the packaged tool directories
    inside the checkout, which an install fills. Each is replaced here by
    the same place inside the profile, or by nothing, so the record holds
    no installation of the machine that recorded it.
    """
    from delfin import qm_runtime, runtime_setup
    from delfin.dashboard import tab_settings

    root = str(tmp)

    def inside(path) -> bool:
        return str(path) == root or str(path).startswith(root + os.sep)

    monkeypatch.setattr(qm_runtime, "active_env_bin_dir", lambda: empty_bin)
    for module in (qm_runtime, runtime_setup):
        monkeypatch.setattr(module, "discover_system_tool_candidates",
                            lambda *a, **k: [])
    for name in ("iter_qm_tools_bin_dirs", "iter_csp_tools_bin_dirs"):
        real = getattr(qm_runtime, name)
        monkeypatch.setattr(qm_runtime, name, lambda _r=real: tuple(
            d for d in _r() if inside(d)))
    real_orca = tab_settings.discover_orca_installations

    def orca(*, seed_candidates=None, search_roots=None):
        return real_orca(seed_candidates=seed_candidates,
                         search_roots=[r for r in search_roots or ()
                                       if inside(r)])

    monkeypatch.setattr(tab_settings, "discover_orca_installations", orca)
    qm_runtime.clear_resolver_cache()


def _seed_file(tmp: Path, seed) -> Path:
    path = tmp / "home" / ".delfin_settings.json"
    if path.exists():
        path.unlink()
    if seed is not None:
        text = json.dumps(seed).replace("$TMP", str(tmp))
        path.write_text(text, encoding="utf-8")
    return path


def build(tmp: Path, monkeypatch, seed) -> Built:
    """The tab on the fixed host profile, built from *seed*."""
    import ipywidgets  # noqa: F401  (fails here, not inside the tab)

    from delfin.dashboard import tab_settings
    from delfin.dashboard.context import DashboardContext

    _host(tmp, monkeypatch)
    for attr, stand_in in _stand_ins(tmp).items():
        monkeypatch.setattr(tab_settings, attr, stand_in)
    settings_path = _seed_file(tmp, seed)
    ctx = DashboardContext(calc_dir=tmp / "calc", archive_dir=tmp / "archive",
                           office_dir=tmp / "office", agent_dir=tmp / "ws")
    ctx.run_js = lambda *a, **k: None
    ctx.agent_workspace = str(tmp / "ws")

    captured: dict = {}
    code = tab_settings.create_tab.__code__

    def profile(frame, event, _arg):
        if event == "return" and frame.f_code is code:
            captured.update(frame.f_locals)

    previous = sys.getprofile()
    sys.setprofile(profile)
    try:
        tab, _refs = tab_settings.create_tab(ctx)
    finally:
        sys.setprofile(previous)
    return Built(tab, _names(captured), settings_path, tmp)


# ── normalisation ─────────────────────────────────────────────────────────

def _norm(value, tmp: Path):
    if isinstance(value, str):
        return value.replace(str(tmp), "$TMP")
    if isinstance(value, (list, tuple)):
        return [_norm(v, tmp) for v in value]
    if isinstance(value, dict):
        return {str(k): _norm(v, tmp) for k, v in value.items()}
    return value


def _flatten(payload, prefix="") -> dict:
    out = {}
    if isinstance(payload, dict) and not payload and prefix:
        return out          # an empty section is no value: its keys say it
    if isinstance(payload, dict) and payload:
        for key, value in payload.items():
            out.update(_flatten(value, f"{prefix}.{key}" if prefix else str(key)))
    else:
        out[prefix] = payload
    return out


#: Keys whose value is a wall-clock time: recorded as present, not by value.
_VOLATILE = ("updated_at",)


def _stable(flat: dict) -> dict:
    return {k: ("<time>" if k.rsplit(".", 1)[-1] in _VOLATILE else v)
            for k, v in flat.items()}


# ── recording ─────────────────────────────────────────────────────────────

def _control_row(widget, path, tmp):
    layout = getattr(widget, "layout", None)
    row = {"type": _kind(widget),
           "label": _norm(getattr(widget, "description", "") or "", tmp),
           "tooltip": _norm(getattr(widget, "tooltip", "") or "", tmp),
           "placeholder": _norm(getattr(widget, "placeholder", "") or "", tmp),
           "disabled": bool(getattr(widget, "disabled", False)),
           "display": getattr(layout, "display", None) or "",
           "section": " > ".join(path)}
    options = getattr(widget, "_options_labels", None)
    if options is not None and _kind(widget) != "Combobox":
        row["options"] = [_norm(o, tmp) for o in options]
    return row


def _controls(built: Built) -> dict:
    rows, ordinals = {}, {}
    hidden_ids: set = set()

    def mark(widget, hidden):
        layout = getattr(widget, "layout", None)
        hide = hidden or (getattr(layout, "display", None) == "none")
        if hide:
            hidden_ids.add(id(widget))
        for child in getattr(widget, "children", ()) or ():
            mark(child, hide)

    mark(built.tab, False)
    for widget, path in _walk(built.tab):
        if not _is_control(widget):
            continue
        entry = built.named.get(id(widget))
        if entry is not None:
            name = entry[0]
        else:
            base = f"{' > '.join(path)}|{_kind(widget)}|{getattr(widget, 'description', '')}"
            ordinals[base] = ordinals.get(base, 0) + 1
            name = f"~{base}#{ordinals[base]}"
        row = _control_row(widget, path, built.tmp)
        row["shown"] = id(widget) not in hidden_ids
        rows.setdefault(name, row)
    for wid, (name, widget) in built.named.items():
        if name not in rows:
            row = _control_row(widget, (), built.tmp)
            row["shown"] = False
            row["in_tree"] = False
            rows[name] = row
    return dict(sorted(rows.items()))


def _value_controls(built: Built) -> list:
    out = []
    for name in built.names():
        widget = built.control(name)
        if _kind(widget) in ("Button", "ToggleButton") or name in _NOT_SETTINGS:
            continue
        if name.startswith("tool_detected_dropdowns["):
            continue
        if _kind(widget) == "Textarea" and widget.disabled:
            continue    # a log
        out.append(name)
    return out


def _value(widget, tmp):
    return _norm(widget.value, tmp)


def _sentinel(name, widget, tmp):
    """A value the control accepts that differs from the one it shows."""
    kind, current = _kind(widget), widget.value
    if name in _SENTINEL_TEXT:
        return _SENTINEL_TEXT[name]
    if kind == "Checkbox":
        return not current
    if kind in ("Dropdown", "RadioButtons", "Select"):
        values = [v for _l, v in getattr(widget, "_options_full", None) or []] \
            or list(getattr(widget, "_options_values", ()) or ())
        others = [v for v in values if v != current]
        return others[-1] if others else current
    if kind in ("BoundedIntText", "IntText", "IntSlider"):
        step = int(getattr(widget, "step", 1) or 1)
        high = getattr(widget, "max", None)
        return current + step if high is None or current + step <= high else current - step
    if kind in ("BoundedFloatText", "FloatText", "FloatSlider"):
        step = float(getattr(widget, "step", 0.1) or 0.1)
        high = getattr(widget, "max", None)
        value = current + step if high is None or current + step <= high else current - step
        return round(value, 4)
    if kind == "Combobox":
        return f"sentinel-{name}"
    if kind in ("Text", "Password", "Textarea"):
        return str(tmp / "sentinel" / name.replace("[", "_").replace("]", ""))
    raise TypeError(f"no sentinel for {name} ({kind})")


def set_sentinels(built: Built) -> dict:
    """Set every value control to its sentinel; return name -> value set."""
    set_to = {}
    for name in _value_controls(built):
        widget = built.control(name)
        raised = _assign(widget, _sentinel(name, widget, built.tmp))
        set_to[name] = _value(widget, built.tmp)
        if raised:
            set_to[name] = {"value": set_to[name], "observer_raised": raised}
    return set_to


def _assign(widget, value):
    """Set the value as a person typing would; return the error an observer
    raised, if one did. The value is set before observers run, so a raising
    observer leaves the new value in place -- and is itself worth pinning."""
    try:
        widget.value = value
    except Exception as exc:                        # noqa: BLE001
        return type(exc).__name__
    return None


def _dirty(built: Built) -> dict:
    save = built.control("save_btn")
    out = {}
    for name in _value_controls(built):
        widget = built.control(name)
        before = widget.value
        save.disabled = True
        raised = _assign(widget, _sentinel(name, widget, built.tmp))
        out[name] = (not save.disabled if not raised
                     else {"enabled": not save.disabled, "observer_raised": raised})
        _assign(widget, before)
    save.disabled = True
    return out


def _read(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def _press(built: Built, button: str) -> dict:
    from delfin.user_settings import load_settings

    import threading

    before = _stable(_flatten(_norm(load_settings(), built.tmp)))
    running = set(threading.enumerate())
    built.control(button).click()
    # A long action runs on a thread of its own; its write is what counts.
    for thread in set(threading.enumerate()) - running:
        thread.join(timeout=120)
    after = _stable(_flatten(_norm(_read(built.settings_path), built.tmp)))
    changed = {k: v for k, v in sorted(after.items())
               if k not in before or before[k] != v}
    removed = sorted(k for k in before if k not in after)
    out = {"changed": changed}
    if removed:
        out["removed"] = removed
    return out


def record(tmp_factory) -> dict:
    """The whole golden: ``tmp_factory()`` gives a fresh directory per build.

    Leaves the process as it found it: the patches are undone and the
    environment is restored (a save exports the tool paths it applied).
    """
    import pytest

    environ = dict(os.environ)
    monkeypatch = pytest.MonkeyPatch()
    try:
        return _record(tmp_factory, monkeypatch)
    finally:
        monkeypatch.undo()
        os.environ.clear()
        os.environ.update(environ)


def _record(tmp_factory, monkeypatch) -> dict:
    golden: dict = {}
    for seed_name, seed in SEEDS.items():
        built = build(tmp_factory(), monkeypatch, seed)
        entry = {
            "controls": _controls(built),
            "load": {n: _value(built.control(n), built.tmp)
                     for n in _value_controls(built)},
            "save_enabled_after_load": not built.control("save_btn").disabled,
        }
        entry["dirty"] = _dirty(built)
        saves = {}
        for button in SAVE_BUTTONS + EXTERNAL_WRITERS:
            for mode in ("untouched", "sentinel"):
                one = build(tmp_factory(), monkeypatch, seed)
                if mode == "sentinel":
                    sentinels = set_sentinels(one)
                    if entry.setdefault("sentinels", sentinels) != sentinels:
                        raise AssertionError("the sentinels differ between builds")
                saves[f"{button}/{mode}"] = _press(one, button)
        entry["saves"] = saves
        golden[seed_name] = entry
    return golden


def dumps(golden: dict) -> str:
    return json.dumps(golden, indent=1, sort_keys=True, ensure_ascii=False) + "\n"


def _main(argv) -> int:
    """``--write``: re-record the fixture (a person reviews the diff)."""
    import tempfile

    if "--write" not in argv:
        print(__doc__)
        return 2
    work = Path(tempfile.mkdtemp(prefix="settings-golden-"))
    counter = iter(range(10_000))
    golden = record(lambda: work / f"b{next(counter)}")
    FIXTURE.parent.mkdir(parents=True, exist_ok=True)
    FIXTURE.write_text(dumps(golden), encoding="utf-8")
    print(f"wrote {FIXTURE}")
    return 0


if __name__ == "__main__":
    raise SystemExit(_main(sys.argv[1:]))
