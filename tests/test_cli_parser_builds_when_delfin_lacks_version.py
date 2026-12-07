"""The CLI parser builds even without package metadata.

The real-run probes on 2026-12-04 showed both sides (origin/main and the
branch) dying in build_parser with ``ImportError: cannot import name
'__version__' from 'delfin'``: the import treats package metadata as
load-bearing, so a ``delfin`` resolved without ``__version__`` (a bare
namespace install) kills the parser before any subcommand -- the entry
point answers nothing. The fix guards the import and falls back to
"unknown"; this test deletes the attribute and demands the parser build.
"""

import delfin

from delfin.agent import cli


def test_cli_parser_builds_when_delfin_lacks_version():
    saved = getattr(delfin, "__version__", None)
    assert saved is not None  # the control: the real package carries it
    try:
        del delfin.__version__
        parser = cli.build_parser()
        assert parser is not None
    finally:
        delfin.__version__ = saved


def test_cli_parser_builds_when_package_metadata_is_present():
    # Control case, passes on base and branch: with the attribute in
    # place the parser builds and --version reports it.
    assert getattr(delfin, "__version__", None)
    parser = cli.build_parser()
    assert parser is not None
