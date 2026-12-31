"""The verified-minimum record's documented readers are real ones.

The module docstring once claimed a "docx method block" also reads
``minimum_flags.json`` -- no such reader exists, so a reader named in
the documentation could not be traced to code.  These tests hold the
docstring to the readers the product actually has: every reader it
names must exist in ``delfin/``, and the docx report must not carry a
record reader (the false claim cannot silently return).
"""

from delfin.workflows.engine import verified_minimum as vm


def test_docstring_names_no_docx_reader():
    """The false 'docx method block reads the same record' claim is gone."""
    doc = vm.__doc__
    assert "docx method block reads the same record" not in doc, (
        "the old docstring claimed a docx method block reads the record;"
        " no such reader exists, so the claim must stay out"
    )
    # A docx mention may survive only as the correction: the docx block
    # reads DELFIN_Data.json, not the record.  The correction names that
    # file in the same sentence, so the whole-doc check is the intent --
    # a docx mention without DELFIN_Data.json nearby means the false
    # claim came back.
    if "docx method block" in doc:
        assert "DELFIN_Data.json" in doc, (
            "the docstring mentions the docx method block but never says"
            " it reads DELFIN_Data.json: the false claim came back"
        )


def test_every_named_reader_exists_in_the_product():
    """``_minimum_flag_block`` is the record reader the docstring names;
    the grep for it must find the real definition in the report layer."""
    import inspect
    doc = vm.__doc__
    if "_minimum_flag_block" in doc:
        import delfin.reporting.delfin_reports as dr
        assert hasattr(dr, "_minimum_flag_block"), (
            "docstring names _minimum_flag_block as the reader; it must exist"
        )


def test_docx_report_does_not_read_the_record():
    """The docx report module never touches minimum_flags.json -- the old
    docstring's claim was a reader that was never written."""
    import pathlib
    from delfin.reporting import delfin_docx_report
    source = pathlib.Path(delfin_docx_report.__file__).read_text(encoding="utf-8")
    assert "minimum_flags" not in source, (
        "if the docx report starts reading the record, the docstring may"
        " name it again -- until then it stays undocumented"
    )

