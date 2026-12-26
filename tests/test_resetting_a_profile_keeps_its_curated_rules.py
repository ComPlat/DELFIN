"""reset_profile clears learned state only, never the curated repo rules.

`reset_profile` passed the bare `_default_profile()` to
`save_provider_profile`, whose diff-against-shared step computed an empty
delta and replaced the provider's whole repo block with `{}` -- deleting
the curated communication / tool_usage / thinking_budget_mult rules that
the shared layer does not hold. A reset is supposed to undo learning, not
to lose the curated baseline.
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

SHIPPED = (Path(__file__).resolve().parents[1]
           / "delfin" / "agent" / "learned_profiles.json")


@pytest.fixture
def profile_copy(tmp_path):
    repo = tmp_path / "learned_profiles.json"
    shutil.copyfile(SHIPPED, repo)
    local = tmp_path / "learned_profiles.local.json"
    return repo, local


def test_reset_keeps_the_curated_repo_block(profile_copy):
    from delfin.agent.provider_profile import reset_profile

    repo, local = profile_copy
    before = json.loads(repo.read_text(encoding="utf-8"))["openai"]
    assert before, "shipped openai block must carry curated rules"
    assert before.get("thinking_budget_mult") == 1.1

    reset_profile("openai", repo, local)

    after = json.loads(repo.read_text(encoding="utf-8"))["openai"]
    assert after == before, "reset_profile deleted curated repo rules"


def test_reset_leaves_the_shipped_file_byte_for_byte(profile_copy):
    from delfin.agent.provider_profile import reset_profile

    repo, local = profile_copy
    original = repo.read_bytes()
    reset_profile("openai", repo, local)
    assert repo.read_bytes() == original


def test_reset_clears_the_learned_local_state(profile_copy):
    from delfin.agent.provider_profile import (
        load_provider_profile,
        reset_profile,
    )

    repo, local = profile_copy
    local.write_text(
        json.dumps({"openai": {
            "success_rate": {"solo": 0.3},
            "common_failures": ["learned failure"],
            "total_cycles": 9,
        }, "claude": {"total_cycles": 4}}),
        encoding="utf-8",
    )

    reset_profile("openai", repo, local)

    state = json.loads(local.read_text(encoding="utf-8"))
    assert "openai" not in state
    assert state.get("claude") == {"total_cycles": 4}

    profile = load_provider_profile("openai", repo, local)
    assert profile.get("total_cycles", 0) == 0
    assert "learned failure" not in profile.get("common_failures", [])
    # the curated rules are still there after the reset
    assert profile.get("thinking_budget_mult") == 1.1
    assert profile.get("communication", {}).get("rules")


def test_reset_without_learned_state_writes_nothing(profile_copy):
    from delfin.agent.provider_profile import reset_profile

    repo, local = profile_copy
    reset_profile("openai", repo, local)
    assert not local.exists()


def test_reset_through_a_provider_alias_clears_the_canonical_state(profile_copy):
    """`codex` is the alias of `openai`; a reset must clear the canonical
    block's learned state, not write a stray `codex` entry."""
    from delfin.agent.provider_profile import reset_profile

    repo, local = profile_copy
    local.write_text(
        json.dumps({"openai": {"total_cycles": 5}}), encoding="utf-8")

    reset_profile("codex", repo, local)

    state = json.loads(local.read_text(encoding="utf-8"))
    assert "openai" not in state
    assert "codex" not in state


def test_the_ordinary_save_path_still_writes_curated_rules(tmp_path):
    """Control, green on both: a curated rule saved normally still lands in
    the repo block -- the reset fix did not break the save path."""
    from delfin.agent.provider_profile import save_provider_profile

    repo = tmp_path / "learned_profiles.json"
    repo.write_text('{"shared": {}}', encoding="utf-8")
    local = tmp_path / "learned_profiles.local.json"
    save_provider_profile(
        "openai",
        {"thinking_budget_mult": 1.2,
         "communication": {"rules": ["terse answers"]}},
        repo,
        local,
    )
    block = json.loads(repo.read_text(encoding="utf-8"))["openai"]
    assert block["thinking_budget_mult"] == 1.2
    assert block["communication"]["rules"] == ["terse answers"]
