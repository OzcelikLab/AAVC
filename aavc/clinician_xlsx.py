"""Plain, typed clinician XLSX using SpreadsheetML and the standard library.

Spool one worksheet in private scratch to measure widths and declare its
dimensions. Inline text needs no shared-string index or formula inference.
"""

from __future__ import annotations

import math
import re
from contextlib import contextmanager
from shutil import copyfileobj
from tempfile import SpooledTemporaryFile
from xml.sax.saxutils import escape
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

_MAX_ROWS = 1_048_576  # Includes the repeated header.
_NUMBERS = {
    "ACMG_score",
    "funcvep_score",
    "pangolin",
    "grpmax",
    "nhomalt",
    "protein_loss_pct",
    "carrier_count",
    "sample_count",
    "freq",
    "alt_index",
    "alt_copies",
    "ploidy",
    "DP",
    "GQ",
    "QUAL",
}
_MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
_REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
_PKG = "http://schemas.openxmlformats.org/package/2006/relationships"
_TYPES = "http://schemas.openxmlformats.org/package/2006/content-types"
_MIME = "application/vnd.openxmlformats-officedocument.spreadsheetml"
# Built-in number formats only: General, Text (@) and 0.00%.
_STYLES = f"""<styleSheet xmlns="{_MAIN}">
<fonts count="1"><font><sz val="11"/><name val="Calibri"/></font></fonts>
<fills count="2"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill></fills>
<borders count="1"><border/></borders>
<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>
<cellXfs count="3">
<xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
<xf numFmtId="49" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"/>
<xf numFmtId="10" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"/>
</cellXfs>
<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>
</styleSheet>"""
_LITERAL_ESCAPE = re.compile(r"_(?=x[0-9a-fA-F]{4}_)")
_INVALID = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f\ufffe\uffff]")


def _part(name):
    # Fixed ZIP timestamps and no workbook author or path metadata.
    part = ZipInfo(name)
    part.compress_type = ZIP_DEFLATED
    return part


def _metadata(archive, count):
    """Add workbook relationships once the last sheet number is known."""
    types = [
        f'<Types xmlns="{_TYPES}">',
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>',
        '<Default Extension="xml" ContentType="application/xml"/>',
        f'<Override PartName="/xl/workbook.xml" ContentType="{_MIME}.sheet.main+xml"/>',
        f'<Override PartName="/xl/styles.xml" ContentType="{_MIME}.styles+xml"/>',
    ]
    sheets = [f'<workbook xmlns="{_MAIN}" xmlns:r="{_REL}"><sheets>']
    rels = [
        f'<Relationships xmlns="{_PKG}">',
        f'<Relationship Id="styles" Type="{_REL}/styles" Target="styles.xml"/>',
    ]
    for i in range(1, count + 1):
        path = f"worksheets/sheet{i}.xml"
        types.append(f'<Override PartName="/xl/{path}" ContentType="{_MIME}.worksheet+xml"/>')
        sheets.append(f'<sheet name="Sheet{i}" sheetId="{i}" r:id="rId{i}"/>')
        rels.append(f'<Relationship Id="rId{i}" Type="{_REL}/worksheet" Target="{path}"/>')
    archive.writestr(_part("[Content_Types].xml"), "".join(types) + "</Types>")
    archive.writestr(
        _part("_rels/.rels"),
        f'<Relationships xmlns="{_PKG}"><Relationship Id="rId1" Type="{_REL}/officeDocument" '
        'Target="xl/workbook.xml"/></Relationships>',
    )
    archive.writestr(_part("xl/workbook.xml"), "".join(sheets) + "</sheets></workbook>")
    archive.writestr(_part("xl/_rels/workbook.xml.rels"), "".join(rels) + "</Relationships>")
    archive.writestr(_part("xl/styles.xml"), _STYLES)


def _column(index):
    letters = ""
    while index:
        index, digit = divmod(index - 1, 26)
        letters = chr(65 + digit) + letters
    return letters


def _cell(ref, field, text):
    percent = field == "ACMG_probability" and text.endswith("%")
    if field in _NUMBERS or percent:
        try:
            number = float(text[:-1]) / 100 if percent else float(text)
        except ValueError:
            pass  # Keep VCF placeholders and other non-numeric labels literally.
        else:
            if math.isfinite(number):
                style = ' s="2"' if percent else ""
                return f'<c r="{ref}"{style}><v>{number}</v></c>'
    # Never silently truncate a long allele or identify a sample in an error.
    if len(text) > 32767 or text.count("\n") > 253 or _INVALID.search(text):
        raise ValueError(
            f"Cannot represent {field} at {ref} in XLSX. Use --clinician-format tsv."
        )
    text = escape(_LITERAL_ESCAPE.sub("_x005F_", text)).replace("\r", "&#13;")
    space = ' xml:space="preserve"' if text != text.strip() else ""
    return f'<c r="{ref}" t="inlineStr" s="1"><is><t{space}>{text}</t></is></c>'


class _Writer:
    def __init__(self, archive, body, columns):
        self.archive = archive
        self.body = body
        self.columns = columns
        self.letters = [_column(i + 1) for i in range(len(columns))]
        self.sheets = 0
        self._start_sheet()

    def _start_sheet(self):
        self.body.seek(0)
        self.body.truncate()
        self.widths = [max(9, len(name) + 2) for name in self.columns]
        self.row = 0
        self.writerow(self.columns)

    def writerow(self, values):
        if self.row == _MAX_ROWS:
            self.finish_sheet()
            self._start_sheet()
        self.row += 1
        cells = [f'<row r="{self.row}">']
        for i, (field, value) in enumerate(zip(self.columns, values, strict=True)):
            if value == "" or value is None:
                continue
            text = str(value)
            if len(text) + 2 > self.widths[i]:
                self.widths[i] = min(44, len(text) + 2)
            cells.append(_cell(f"{self.letters[i]}{self.row}", field, text))
        cells.append("</row>")
        self.body.write("".join(cells).encode("utf-8"))

    def finish_sheet(self):
        self.sheets += 1
        widths = "".join(
            f'<col min="{i}" max="{i}" width="{width}" customWidth="1"/>'
            for i, width in enumerate(self.widths, 1)
        )
        prefix = (
            f'<worksheet xmlns="{_MAIN}"><dimension ref="A1:{self.letters[-1]}{self.row}"/>'
            f"<cols>{widths}</cols><sheetData>"
        ).encode()
        suffix = b"</sheetData></worksheet>"
        part = _part(f"xl/worksheets/sheet{self.sheets}.xml")
        part.file_size = len(prefix) + self.body.tell() + len(suffix)
        self.body.seek(0)
        with self.archive.open(part, "w") as stream:
            stream.write(prefix)
            copyfileobj(self.body, stream, length=1024 * 1024)
            stream.write(suffix)


@contextmanager
def workbook(stage, columns, scratch):
    with (
        ZipFile(stage, "w") as archive,
        SpooledTemporaryFile(max_size=4 * 1024**2, dir=scratch) as body,
    ):
        writer = _Writer(archive, body, columns)
        yield writer
        writer.finish_sheet()
        _metadata(archive, writer.sheets)
