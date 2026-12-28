"""A learned provider failure reaches the system prompt.

`format_profile_context` read the 'Provider failures' line from the repo
overlay (`data.get(provider)`) instead of the merged profile, but
`update_from_outcome` stores learned failures in the LOCAL overlay only
(`_LOCAL_ONLY_KEYS`). So a learned failure was invisible while the denied
pattern and cycle count from the same write were shown.
"""
from __future__ import annotations

import pytest


@pytest.fixture
def profile_tree(tmp_path):
    repo = tmp_path / "learned_profiles.json"
    repo.write_text(
        '{"shared": {"common_failures": ["shared baseline failure"],'
        ' "tool_usage": {"rules": ["shared rule"]}},'
        ' "openai": {"total_cycles": 3}}',
        encoding="utf-8",
    )
    from delfin.agent import provider_profile as pp

    return repo, pp._resolve_local_state_path(repo, None)


def test_a_learned_failure_reaches_the_prompt(profile_tree):
    from delfin.agent.outcome_tracker import CycleOutcome
    from delfin.agent.provider_profile import (
        format_profile_context,
        update_from_outcome,
    )

    repo, local = profile_tree
    update_from_outcome(
        "openai",
        CycleOutcome(
            provider="openai",
            mode="solo",
            verdict="FAIL",
            error_type="scf_divergence_on_metals",
        ),
        path=repo,
        local_state_path=local,
    )

    assert "scf_divergence_on_metals" in local.read_text(encoding="utf-8")
    assert "scf_divergence_on_metals" not in repo.read_text(encoding="utf-8")

    context = format_profile_context("openai", repo)
    assert "scf_divergence_on_metals" in context
    assert "Provider failures:" in context


def test_shared_failures_are_not_repeated_as_provider_failures(profile_tree):
    from delfin.agent.provider_profile import format_profile_context

    repo, _local = profile_tree
    context = format_profile_context("openai", repo)
    assert "Shared failures: shared baseline failure" in context
    assert "Provider failures:" not in context


def test_a_repo_level_provider_failure_is_still_shown(tmp_path):
    from delfin.agent.provider_profile import format_profile_context

    repo = tmp_path / "learned_profiles.json"
    repo.write_text(
        '{"shared": {"common_failures": ["shared baseline failure"]},'
        ' "openai": {"common_failures": ["repo-provider failure"]}}',
        encoding="utf-8",
    )
    context = format_profile_context("openai", repo)
    assert "Provider failures: repo-provider failure" in context


def test_local_overlay_direct_write_reaches_the_prompt(tmp_path):
    """The reproduction from the finding, without the update path."""
    from delfin.agent.provider_profile import format_profile_context

    repo = tmp_path / "learned_profiles.json"
    repo.write_text('{"shared": {}, "openai": {}}', encoding="utf-8")
    (tmp_path / "learned_profiles.local.json").write_text(
        '{"openai": {"common_failures": ["learned scf divergence on metals"],'
        ' "total_cycles": 7}}',
        encoding="utf-8",
    )
    context = format_profile_context("openai", repo)
    assert "Provider: openai (7 cycles)" in context
    assert "Provider failures: learned scf divergence on metals" in context
