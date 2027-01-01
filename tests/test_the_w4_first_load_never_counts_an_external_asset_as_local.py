"""W4: an external asset with a ?query must not also count as a local file.

``webtext.first_load`` feeds the ``deterministic`` verb's
``W4_static_first_load`` (scripts/docs_measure/__main__.py). Its docstring
promises "bytes of the page and the local files its tags load, and the
number of loads from another origin". The local set strips the ``?query``
off every URL but subtracts only the exact-string external set, so an
external URL with a cache-busting query can never be subtracted: the CDN
asset is counted as external AND local, inflating ``local_files``.
"""
from __future__ import annotations

from pathlib import Path

from scripts.docs_measure import webtext


def _site(tmp_path: Path, css_href: str, extra_local: str | None = None,
          proto_rel: str | None = None) -> Path:
    web = tmp_path / "website"
    web.mkdir()
    extra = (f'<link rel="stylesheet" href="{extra_local}">' if extra_local else "")
    extra += (f'<script src="{proto_rel}"></script>' if proto_rel else "")
    (web / "index.html").write_text(
        '<html><head><link rel="stylesheet" href="' + css_href + '">' + extra
        + '</head><body><script src="app.js?v=2"></script></body></html>',
        encoding="utf-8")
    (web / "app.js").write_text("console.log(1);\n", encoding="utf-8")
    if extra_local:
        (web / extra_local.split("#", 1)[0].split("?", 1)[0]).write_text(
            "body{margin:0}\n", encoding="utf-8")
    return tmp_path


def test_a_query_string_asset_is_not_double_counted(tmp_path):
    # Red: ?v=2 asset counted as BOTH external and local (local_files 3).
    # A local asset behind a #fragment is loaded and counted once too, and
    # a protocol-relative //CDN url is the same external class as https://.
    root = _site(tmp_path, "https://cdn.example/x.css?v=2", "theme.css#print",
                 "//cdn.example/p.js")
    res = webtext.first_load(root)
    assert res["external_loads"] == 2
    assert res["external"] == ["//cdn.example/p.js", "https://cdn.example/x.css?v=2"]
    assert res["local_files"] == 3, res      # page + app.js + theme.css
    assert res["bytes"] == sum(
        len(p.read_bytes()) for p in ((root / "website/index.html"),
                                      (root / "website/app.js"),
                                      (root / "website/theme.css")))


def test_an_external_asset_without_a_query_was_never_local(tmp_path):
    # Green control: the same page with a query-free CDN link counts right
    # before and after the fix.
    res = webtext.first_load(_site(tmp_path, "https://cdn.example/x.css"))
    assert res["local_files"] == 2 and res["external_loads"] == 1
