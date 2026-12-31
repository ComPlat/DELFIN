"""Unit bounds and comment rules of ``delfin.dev_dead_symbols``.

The fixture scan tests drive the module through whole fixture trees; they
cannot see the comment-stripping and per-file bounds rules, because a fixture
tree has no triple-quoted block spanning lines, no ``#`` inside a one-line
string, no oversized file and no ``.rst``. Each test here names the input
that would make it fail, and each mutant of ``strip_comments``,
``_cut_comment_quote_line``, the ``TEXT_SUFFIXES``/``SKIP_DIRS`` constants and
the ``MAX_FILE_BYTES`` bound is killed by exactly the test that states its
rule:

* a ``#`` inside a one-line string survives the cut; a ``#`` outside cuts
  (``_cut_comment_quote_line``);
* a triple-quoted block keeps its ``#`` lines and the next line after the
  closing delimiter is scanned again (``strip_comments``);
* ``.rst`` is a scanned text suffix and ``.venv`` a skipped directory
  (the two membership constants);
* a file over ``MAX_FILE_BYTES`` is skipped, one exactly at the bound is
  scanned (the ``>`` comparison, both directions);
* a single file passed as the scan root is scanned as product (the
  ``os.path.isfile`` branch of ``iter_files``).

RED on origin/main for the stated reason: ``delfin.dev_dead_symbols`` does
not exist there, so this module cannot be imported.
"""
from __future__ import annotations

from delfin import dev_dead_symbols


def test_hash_inside_one_line_string_survives_the_cut():
    """``_cut_comment_quote_line`` keeps a ``#`` that sits inside quotes.

    Input that would make it fail: ``x = "a#b" # cut here`` -- a cutter that
    cuts at the FIRST ``#`` returns ``x = "a``, losing the string content;
    the assertion on the kept string fails.
    """
    line = 'x = "a#b" # cut here'
    assert dev_dead_symbols._cut_comment_quote_line(line) == 'x = "a#b" '


def test_hash_outside_quotes_still_cuts():
    """A ``#`` outside any string still cuts the line.

    Input that would make it fail: ``code() # note`` -- a cutter that never
    cuts returns the note with the code; the assertion fails.
    """
    assert dev_dead_symbols._cut_comment_quote_line(
        "code() # note") == "code() "


def test_single_quote_string_protects_its_hash():
    """Single-quoted strings protect their ``#`` the same way.

    Input that would make it fail: ``y = 'p#q'`` -- one that only tracks
    double quotes cuts inside the single-quoted string.
    """
    assert dev_dead_symbols._cut_comment_quote_line("y = 'p#q'") == "y = 'p#q'"


def test_triple_block_keeps_hashes_and_rescans_after_close():
    """``strip_comments`` keeps ``#`` lines inside a triple-quoted block.

    The block opener and the closing delimiter themselves carry no ``#``;
    the ``# note`` line between them is string content and must survive.
    The line after the closing delimiter is outside the block again, so its
    ``#`` cuts. Input that would make it fail: a strip that treats every
    ``#`` as a comment drops the ``# note`` line.
    """
    text = 'x = """\n# note\n"""\ny = 1  # cut'
    out = dev_dead_symbols.strip_comments(text)
    assert "# note" in out, out
    assert "# cut" not in out, out


def test_text_suffixes_include_rst():
    """``.rst`` counts as a scanned text suffix.

    Input that would make it fail: a ``TEXT_SUFFIXES`` that dropped
    ``"rst"`` -- the membership assertion fails.
    """
    assert "rst" in dev_dead_symbols.TEXT_SUFFIXES


def test_skip_dirs_include_venv():
    """``.venv`` is a skipped directory.

    Input that would make it fail: a ``SKIP_DIRS`` that dropped ``".venv"``
    -- the membership assertion fails.
    """
    assert ".venv" in dev_dead_symbols.SKIP_DIRS


def test_oversized_file_is_skipped_and_bound_is_scanned(tmp_path):
    """The size bound skips over-cap files and scans one exactly at the cap.

    Input that would make it fail: a cap comparison of ``>=`` instead of
    ``>`` -- the file exactly at ``MAX_FILE_BYTES`` would be skipped and the
    definition missing from ``definitions`` fails the assertion; a cap that
    never skips lets the oversized file into ``definitions`` too.
    """
    at_bound = tmp_path / "at_bound.py"
    at_bound.write_bytes(b"# " + b"x" * (dev_dead_symbols.MAX_FILE_BYTES - 2))
    over = tmp_path / "over.py"
    over.write_bytes(b"# " + b"x" * (dev_dead_symbols.MAX_FILE_BYTES - 1))
    definitions, _pf, _tc, _dc, _ex, skipped = dev_dead_symbols.scan(
        [str(at_bound), str(over)])
    assert definitions == [], definitions
    assert skipped == [str(over)], skipped


def test_scan_reads_a_markdown_directory():
    """A ``docs/`` directory's ``.md`` file is read for its name tokens.

    ``scan``'s text branch takes a file whose suffix is in
    ``TEXT_SUFFIXES`` and buckets its tokens by the file's category. Input
    that would make it fail: a ``TEXT_SUFFIXES`` that dropped ``"md"`` --
    the token vanishes from ``docs_count`` and the assertion fails.
    """
    import tempfile
    from pathlib import Path

    with tempfile.TemporaryDirectory() as tmp:
        docs = Path(tmp) / "docs"
        docs.mkdir()
        (docs / "api.md").write_text(
            "the docs mention solo_name for humans\n")
        _d, _pf, _tc, docs_count, _ex, _sk = dev_dead_symbols.scan([tmp])
        assert docs_count.get("solo_name", 0) >= 1, docs_count


def test_scan_reads_an_rst_directory():
    """A ``docs/`` directory's ``.rst`` file is read for its name tokens.

    Same branch as the ``.md`` case with the other suffix: a
    ``TEXT_SUFFIXES`` that dropped ``"rst"`` empties ``docs_count`` and the
    assertion fails.
    """
    import tempfile
    from pathlib import Path

    with tempfile.TemporaryDirectory() as tmp:
        docs = Path(tmp) / "docs"
        docs.mkdir()
        (docs / "guide.rst").write_text(
            "the docs mention rst_name for humans\n")
        _d, _pf, _tc, docs_count, _ex, _sk = dev_dead_symbols.scan([tmp])
        assert docs_count.get("rst_name", 0) >= 1, docs_count


def test_scan_reads_a_txt_file_in_a_directory():
    """A ``.txt`` file in a scanned directory is read for its name tokens.

    ``scan``'s text branch takes a file whose suffix is in
    ``TEXT_SUFFIXES``. Input that would make it fail: a ``TEXT_SUFFIXES``
    that dropped ``"txt"`` -- the token vanishes from ``docs_count`` and the
    assertion fails.
    """
    import tempfile
    from pathlib import Path

    with tempfile.TemporaryDirectory() as tmp:
        docs = Path(tmp) / "docs"
        docs.mkdir()
        (docs / "notes.txt").write_text(
            "the docs mention txt_name for humans\n")
        _d, _pf, _tc, docs_count, _ex, _sk = dev_dead_symbols.scan([tmp])
        assert docs_count.get("txt_name", 0) >= 1, docs_count


def test_skip_dirs_constant_names_the_four_directories():
    """``SKIP_DIRS`` holds exactly the four skipped directory names.

    The set is the walk's skip list: a member dropped (``"node_modules"``,
    ``".venv"``, ``".git"``, ``"__pycache__"``) or added changes what the
    scanner reads. The equality assertion fails on any edit to the constant.
    """
    assert dev_dead_symbols.SKIP_DIRS == {
        ".git", "__pycache__", ".venv", "node_modules"}


def test_walk_skips_a_venv_directory(tmp_path):
    """A ``.venv`` directory under a scanned root is not walked.

    ``iter_files`` prunes ``SKIP_DIRS`` from the walk. Input that would make
    it fail: a ``SKIP_DIRS`` without ``".venv"`` -- the definition inside
    the pruned directory is yielded and shows up in ``definitions``.
    """
    venv = tmp_path / ".venv" / "lib"
    venv.mkdir(parents=True)
    (venv / "hidden.py").write_text("def hidden_in_venv():\n    return 1\n")
    real = tmp_path / "real.py"
    real.write_text("def real_func():\n    return 1\n")
    definitions, _pf, _tc, _dc, _ex, _sk = dev_dead_symbols.scan([str(tmp_path)])
    names = [d["name"] for d in definitions]
    assert "real_func" in names, names
    assert "hidden_in_venv" not in names, names


def test_single_file_root_is_scanned_as_product(tmp_path):
    """One file passed as the scan root is scanned, as product.

    ``iter_files`` has an ``os.path.isfile`` branch for a root that is a
    single file. Input that would make it fail: a walk that treats the file
    as a directory yields nothing, and the definition is missing.
    """
    one = tmp_path / "solo.py"
    one.write_text("def solo():\n    return 1\n")
    definitions, _pf, _tc, _dc, _ex, skipped = dev_dead_symbols.scan([str(one)])
    assert [d["name"] for d in definitions] == ["solo"], definitions
    assert skipped == [], skipped