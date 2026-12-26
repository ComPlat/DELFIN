"""The lab's safety values say what they are: a declared bound, a stop's reach.

* A manifest that declares ``stale_after_s: 0`` or ``deadman_s: 0`` was
  parsed to 5 s / 30 s (``_num(...) or default``), so the kernel and the
  watchdogs ran with bounds the manifest does not state. A declared value
  that is not a positive, finite number of seconds is now a manifest
  problem; an absent one is still the default.
* The ``lab_estop`` tool answered ``ok: true, stopped: []`` with the
  reassuring note when the manifest could not be read and the stop reached
  no device. It now gives the operator tab's answer: a refusal that says
  the stop REACHED NO DEVICE. The e-stop flag is still written, so writes
  stay refused (fail closed).

Simulators only.
"""

from __future__ import annotations

import pytest
import yaml

from _lab_support import call, lab_fixture  # noqa: F401


def _demo_with(**dev_keys):
    from delfin.lab import manifest
    doc = yaml.safe_load(manifest.demo_text())
    dev = doc["modules"][0]["devices"][0]
    dev.update(dev_keys)
    return manifest, doc, dev["id"]


@pytest.mark.parametrize("key", ["stale_after_s", "deadman_s"])
@pytest.mark.parametrize("value", [0, -1, float("nan"), float("inf")])
def test_a_declared_bound_that_is_not_positive_is_a_problem(key, value):
    manifest, doc, _ = _demo_with(**{key: value})
    with pytest.raises(manifest.ManifestError) as exc:
        manifest.parse_document(doc)
    assert any(key in p and "positive" in p for p in exc.value.problems), \
        exc.value.problems


def test_a_declared_bound_is_kept_and_an_absent_one_is_the_default():
    """Control: a positive value is what the device runs with; no key at
    all is still 5 s / 30 s."""
    manifest, doc, did = _demo_with(stale_after_s=0.5, deadman_s=12)
    dev = manifest.parse_document(doc).devices[did]
    assert (dev.stale_after_s, dev.deadman_s) == (0.5, 12.0)
    manifest, doc, did = _demo_with()
    for d in doc["modules"][0]["devices"]:
        d.pop("stale_after_s", None)
        d.pop("deadman_s", None)
    dev = manifest.parse_document(doc).devices[did]
    assert (dev.stale_after_s, dev.deadman_s) == (5.0, 30.0)


def _break_the_manifest():
    from delfin.lab import store
    path = store.manifest_path()
    path.write_text(path.read_text(encoding="utf-8").replace(
        "lab_manifest: 1", "lab_manifest: 99"), encoding="utf-8")


def test_an_estop_that_reached_no_device_is_not_reported_ok(lab):
    _break_the_manifest()
    out = call(lab, "lab_estop", {"reason": "spill"})
    assert out["stopped"] == []
    assert out["ok"] is False and out["code"] == "estop_no_device", out
    assert "lab_manifest" in out["error"], out
    assert "REACHED NO DEVICE" in out["message"]
    # the flag is written all the same: the stop fails closed
    from delfin.lab import store
    assert store.snapshot()["estop"]["global"]["reason"] == "spill"


def test_an_estop_that_reached_its_devices_is_ok(lab):
    """Control: with a readable manifest the stop reaches every device."""
    out = call(lab, "lab_estop", {"reason": "spill"})
    assert out["ok"] is True and out["stopped"], out
    assert "writes are refused" in out["note"]
    out = call(lab, "lab_estop", {"module": "synthesis"})
    assert out["ok"] is True and out["scope"] == "synthesis", out
