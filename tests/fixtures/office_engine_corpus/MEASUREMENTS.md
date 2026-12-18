# Office engine measurements (date 2026-12-18, engines:
#   {"pdfcraft": {"repo": "storytold/pdfcraft", "tag": "v0.23.2", "commit": "1955e5635f37405e001a086eb00f06762d3296a7", "licence": "Apache-2.0", "asset": "pdfcraft-cli-0.23.2-linux-x86_64.tar.gz", "sha256": "39a39bffa0509b3579639c6588024a7bc3b5e749d7701a41ec41ddcc95b7e4d1", "binary": "pdfcraft-cli", "role": "PDF page rasterisation (MCP render_preview over stdio)"}, "gridcraft": {"repo": "storytold/gridcraft", "tag": "v0.20.0", "commit": "fc9fd456b70041e7beced6d295085b83349c3ea3", "licence": "Apache-2.0", "asset": "gridcraft-0.20.0-linux-x86_64.tar.gz", "sha256": "c990bb81168d50382ac5194b09cb93db4c
)

Host: no LibreOffice -> reference = pymupdf text/pages (allowed by the package). Corpus: 36 synthetic files.

PDF | files=11+1 hostile | page-count equal 11/11 | page-1 word-multiset equal 11/11 | png via product path 11/11 | median wall 75 ms (render page1 @100dpi) | median peak RSS 15360 kiB
XLSX | files=11+1 hostile | formula cells compared 752 | equal 752, differ 0 |  | median wall gridcraft 59 ms vs formulas-package 132 ms | median peak RSS 6144 kiB
DOCX | files=11+1 hostile | docx->pdf converted 11/11 | no in-house docx->pdf renderer to compare pixels against (no LibreOffice on host) |  | wall times ['0:00.06', '0:00.07', '0:00.08', '0:00.07', '0:00.08', '0:00.08', '0:00.09', '0:00.08', '0:00.08', '0:00.08', '0:00.09'] | median peak RSS 18432 kiB
size | binary bytes | {"gridcraft": 24109632, "pdfcraft": 106355672, "wordcraft": 115953328} |  |  |  | 

hostile PDF: ACCEPTED rc=0 <- NOT refused
hostile XLSX: rc=1 peak=3072kiB (refused cleanly)
hostile DOCX: rc=1 peak=3072kiB (refused cleanly)
