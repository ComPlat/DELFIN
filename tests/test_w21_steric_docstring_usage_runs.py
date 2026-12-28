"""The Usage block of w21_descriptors_steric runs as written.

It imported a module-level name ``steric_screening`` the module never
defines, and called ``run`` without the keyword-only ``config``.
"""
from __future__ import annotations

import re

import pytest

from delfin.workflows.contrib import w21_descriptors_steric as W21


def test_every_name_the_usage_imports_exists():
    doc = W21.__doc__ or ""
    imports = re.findall(r"from (\S+) import (\w+)", doc)
    assert imports
    for module, name in imports:
        mod = __import__(module, fromlist=[name])
        assert hasattr(mod, name), f"{module}.{name}"


def test_the_usage_call_reaches_the_workflow(tmp_path):
    from delfin.workflows.registry import get

    steric_screening = get("steric_screening")
    assert steric_screening is not None
    with pytest.raises(FileNotFoundError):
        steric_screening.run(config={}, geometry=str(tmp_path / "complex.xyz"),
                             metal_index=0, cores=1)
