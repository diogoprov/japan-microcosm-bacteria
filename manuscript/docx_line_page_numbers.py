"""Add continuous line numbers and centred page numbers to a .docx file.

Pandoc does not write line numbering, so the rendered draft is patched in
place: a footer with a PAGE field is added, and the final section
properties get a footer reference and continuous line numbering.
Usage: python3 manuscript/docx_line_page_numbers.py output/manuscript/phase1_draft.docx
"""

import re
import shutil
import sys
import tempfile
import zipfile

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"

FOOTER = (
    '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
    f'<w:ftr xmlns:w="{W}" xmlns:r="{R}"><w:p><w:pPr><w:jc w:val="center"/></w:pPr>'
    '<w:r><w:fldChar w:fldCharType="begin"/></w:r>'
    '<w:r><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>'
    '<w:r><w:fldChar w:fldCharType="separate"/></w:r><w:r><w:t>1</w:t></w:r>'
    '<w:r><w:fldChar w:fldCharType="end"/></w:r></w:p></w:ftr>'
)
FOOTER_REL = ('<Relationship Id="rIdFooterPageNum" '
              'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer" '
              'Target="footer_pagenum.xml"/>')
FOOTER_CT = ('<Override PartName="/word/footer_pagenum.xml" '
             'ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"/>')
SECT_ADD = ('<w:footerReference w:type="default" r:id="rIdFooterPageNum"/>',
            '<w:lnNumType w:countBy="1" w:restart="continuous"/>')


def patch(path):
    with zipfile.ZipFile(path) as z:
        files = {n: z.read(n) for n in z.namelist()}
    doc = files["word/document.xml"].decode("utf-8")
    if "rIdFooterPageNum" in doc:
        return
    if f'xmlns:r="{R}"' not in doc:
        doc = doc.replace("<w:document ", f'<w:document xmlns:r="{R}" ', 1)
    # The last sectPr holds the document-level section properties. The footer
    # reference must come first in sectPr; lnNumType goes after pgMar/pgSz
    # in schema order, so it is placed just before the closing tag, ahead of
    # the elements that must follow it (cols, docGrid) when present.
    i = doc.rfind("<w:sectPr")
    j = doc.find(">", i) + 1
    sect_end = doc.find("</w:sectPr>", j)
    body = doc[j:sect_end]
    m = re.search(r"<w:(pgNumType|cols|formProt|vAlign|noEndnote|titlePg|textDirection|bidi|rtlGutter|docGrid)\b", body)
    k = m.start() if m else len(body)
    body = SECT_ADD[0] + body[:k] + SECT_ADD[1] + body[k:]
    doc = doc[:j] + body + doc[sect_end:]
    files["word/document.xml"] = doc.encode("utf-8")
    rels = files["word/_rels/document.xml.rels"].decode("utf-8")
    files["word/_rels/document.xml.rels"] = rels.replace("</Relationships>", FOOTER_REL + "</Relationships>").encode("utf-8")
    ct = files["[Content_Types].xml"].decode("utf-8")
    files["[Content_Types].xml"] = ct.replace("</Types>", FOOTER_CT + "</Types>").encode("utf-8")
    files["word/footer_pagenum.xml"] = FOOTER.encode("utf-8")
    tmp = tempfile.NamedTemporaryFile(delete=False, suffix=".docx").name
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
        for n, b in files.items():
            z.writestr(n, b)
    shutil.move(tmp, path)


if __name__ == "__main__":
    patch(sys.argv[1])
