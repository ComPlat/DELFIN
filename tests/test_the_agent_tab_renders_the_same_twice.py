"""Two renders of the same tree compare equal, the agent tab included.

The agent tab draws a random chat id per page and lists saved sessions from
HOME; without a seeded id source and a fresh HOME per side, a commit compared
with itself read as a changed page.
"""

from __future__ import annotations

from delfin.agent import quality
from tests.support.render_equality import _repo, renders_identical


def test_a_commit_renders_the_agent_tab_like_itself(tmp_path):
    same_commit = quality.export_rev(_repo(), "HEAD", tmp_path / "head")
    same, why = renders_identical(ref="HEAD", tree=same_commit,
                                  module="delfin.dashboard.tab_agent",
                                  factory="create_tab")
    assert same, why
