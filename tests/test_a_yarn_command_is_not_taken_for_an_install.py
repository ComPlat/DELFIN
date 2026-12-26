"""A yarn command that is not an install is not admitted as one.

``caged_test_runners._yarn`` stripped a leading ``install``/``add`` and read
every remaining word as a package spec. ``dlx``, ``create``, ``run``,
``exec`` and ``link`` are package-shaped, so ``yarn dlx create-video`` (fetch
a package from the registry and run it) was admitted as an install into the
project and, through ``is_project_install``, did not count as leaving the
workspace (measured on origin/main 892d55cc1). The npm spellings of the same
acts (``npm exec``, ``npm run build``) were refused.
"""
from __future__ import annotations

import tempfile

import pytest

from delfin.agent import api_client as A
from delfin.agent import caged_test_runners as ctr


@pytest.fixture
def project(tmp_path):
    (tmp_path / "package.json").write_text("{}")
    return tmp_path


@pytest.fixture
def perms():
    return A.KitToolPermissions(workspace=tempfile.mkdtemp(),
                                mode="bypassPermissions")


def _admitted(cmd, ws):
    return bool(ctr.admitted_runners(cmd, str(ws), str(ws)))


def _stays(perms, cmd):
    return not A._leaves_workspace(perms, {"tool": "bash", "command": cmd},
                                   True)


NOT_AN_INSTALL = [
    "yarn dlx create-video", "yarn create vite", "yarn link foo",
    "yarn run build", "yarn exec rm", "yarn build", "yarn node x.js",
    "yarn --silent dlx create-video",
]

#: An install that names a path, a URL or a flag outside the list: refused
#: before and after (control; it pins the spec check on `yarn add`).
ELSEWHERE = ["yarn add ../other", "yarn add https://example.org/x.tgz",
             "yarn add -g x", "yarn install --modules-folder /tmp/x"]

#: Installs into the project: admitted before and after (control).
AN_INSTALL = [
    "yarn", "yarn install", "yarn install --frozen-lockfile",
    "yarn --frozen-lockfile", "yarn add three", "yarn add -D vite@5",
]


@pytest.mark.parametrize("cmd", NOT_AN_INSTALL)
def test_a_yarn_command_is_not_admitted_as_an_install(project, cmd):
    assert not _admitted(cmd, project), cmd
    assert not ctr.is_project_install(cmd), cmd


@pytest.mark.parametrize("cmd", NOT_AN_INSTALL)
def test_a_yarn_command_is_not_exempt_from_the_workspace_rule(perms, cmd):
    assert not _stays(perms, cmd), cmd


@pytest.mark.parametrize("cmd", AN_INSTALL)
def test_a_yarn_install_into_the_project_is_still_admitted(project, perms, cmd):
    assert _admitted(cmd, project), cmd
    assert ctr.is_project_install(cmd), cmd
    assert _stays(perms, cmd), cmd


@pytest.mark.parametrize("cmd", ELSEWHERE)
def test_a_yarn_install_elsewhere_is_not_admitted(project, cmd):
    assert not _admitted(cmd, project), cmd
    assert not ctr.is_project_install(cmd), cmd
