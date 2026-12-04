#!/usr/bin/env python3
"""Read an Excel workbook's sheets as tables: tab-separated text, or one CSV per sheet.

A wrapper of openpyxl (MIT) for .xlsx/.xlsm and xlrd (BSD-3-Clause) for the older .xls, pinned
by the execution block in sharables/xlsx/tables.json; the upstream code is installed by the
runner, never copied here.

    xlsx_tables.py <file.xlsx|.xlsm|.xls> [--sheet NAME]... [--csv <dir>]

Each sheet is printed as the values a person sees in Excel (a formula's saved result, not the
formula), trimmed to its used rows and columns. What a plain export hides is said out loud on
the sheet's heading line: a hidden sheet, hidden rows or columns, merged ranges, and formulas
whose result was never saved (a workbook written by a script and never opened in Excel), which
read as empty.
"""
import argparse
import csv
import datetime
import os
import re
import sys


def text(v):
    if v is None:
        return ""
    if isinstance(v, bool):
        return "TRUE" if v else "FALSE"
    if isinstance(v, datetime.datetime):
        return v.date().isoformat() if v.time() == datetime.time(0) else v.isoformat(sep=" ")
    if isinstance(v, (datetime.date, datetime.time)):
        return v.isoformat()
    if isinstance(v, float):
        return str(int(v)) if v.is_integer() and abs(v) < 1e15 else repr(v)
    return " ".join(str(v).split())  # tabs and line breaks inside a cell become spaces


def trim(rows):
    while rows and not any(rows[-1]):
        rows.pop()
    width = max((max((i + 1 for i, c in enumerate(r) if c), default=0) for r in rows), default=0)
    return [r[:width] + [""] * (width - len(r)) for r in rows]


def spans(nums):
    """[3, 4, 5, 9] -> '3-5, 9'"""
    out, nums = [], sorted(nums)
    for n in nums:
        if out and n == out[-1][1] + 1:
            out[-1][1] = n
        else:
            out.append([n, n])
    return ", ".join(f"{a}" if a == b else f"{a}-{b}" for a, b in out)


def read_xlsx(path):
    import openpyxl
    shown = openpyxl.load_workbook(path, data_only=True)
    written = openpyxl.load_workbook(path, data_only=False)
    for ws in shown.worksheets:
        wf = written[ws.title]
        rows = [[text(c) for c in r] for r in ws.iter_rows(values_only=True)]
        notes = []
        if ws.sheet_state != "visible":
            notes.append(f"{ws.sheet_state} sheet")
        hid_r = [i for i, d in ws.row_dimensions.items() if d.hidden and i <= len(rows)]
        if hid_r:
            notes.append(f"hidden rows {spans(hid_r)}")
        hid_c = [k for k, d in ws.column_dimensions.items() if d.hidden]
        if hid_c:
            notes.append(f"hidden columns {', '.join(sorted(hid_c, key=lambda k: (len(k), k)))}")
        if ws.merged_cells.ranges:
            merged = [str(r) for r in sorted(ws.merged_cells.ranges,
                                             key=lambda r: (r.min_row, r.min_col))]
            more = f" and {len(merged) - 6} more" if len(merged) > 6 else ""
            notes.append(f"{len(merged)} merged range(s): " + ", ".join(merged[:6]) + more)
        unsaved = sum(1 for r in wf.iter_rows() for c in r
                      if c.data_type == "f" and ws[c.coordinate].value is None)
        if unsaved:
            notes.append(f"{unsaved} formula cell(s) with no saved result, read as empty")
        yield ws.title, trim(rows), notes


def read_xls(path):
    import xlrd
    book = xlrd.open_workbook(path)
    for sh in book.sheets():
        rows = []
        for i in range(sh.nrows):
            row = []
            for j in range(sh.ncols):
                c = sh.cell(i, j)
                if c.ctype == xlrd.XL_CELL_DATE:
                    when = xlrd.xldate_as_datetime(c.value, book.datemode)
                    row.append(text(when.time() if c.value < 1 else when))  # < 1: a time of day
                elif c.ctype == xlrd.XL_CELL_BOOLEAN:
                    row.append(text(bool(c.value)))
                elif c.ctype == xlrd.XL_CELL_ERROR:
                    row.append(xlrd.error_text_from_code.get(c.value, "#ERR"))
                else:
                    row.append(text(c.value if c.value != "" else None))
            rows.append(row)
        notes = []
        if sh.visibility:
            notes.append({1: "hidden", 2: "veryHidden"}.get(sh.visibility, "hidden") + " sheet")
        if sh.merged_cells:
            notes.append(f"{len(sh.merged_cells)} merged range(s)")
        notes.append("hidden rows and columns not checked in .xls")
        yield sh.name, trim(rows), notes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("workbook")
    ap.add_argument("--sheet", action="append", default=[], help="only this sheet (repeatable)")
    ap.add_argument("--csv", metavar="DIR", help="write one <sheet>.csv per sheet here instead")
    a = ap.parse_args()

    ext = os.path.splitext(a.workbook)[1].lower()
    reader = {".xlsx": read_xlsx, ".xlsm": read_xlsx, ".xls": read_xls}.get(ext)
    if reader is None:
        sys.exit(f"xlsx_tables: {a.workbook}: not .xlsx, .xlsm or .xls")
    try:
        sheets = list(reader(a.workbook))
    except Exception as e:  # a corrupt or foreign file is named, not a traceback
        sys.exit(f"xlsx_tables: COULD NOT READ {a.workbook}: {type(e).__name__}: {e}")
    names = [s[0] for s in sheets]
    missing = [s for s in a.sheet if s not in names]
    if missing:
        sys.exit(f"xlsx_tables: no sheet {missing[0]!r}; the sheets are: {', '.join(names)}")
    if a.sheet:
        sheets = [s for s in sheets if s[0] in a.sheet]
    if a.csv:
        os.makedirs(a.csv, exist_ok=True)
    for k, (name, rows, notes) in enumerate(sheets):
        size = f"{len(rows)} x {len(rows[0]) if rows else 0}"
        head = f"## sheet {name} ({size}" + "".join(f"; {n}" for n in notes) + ")"
        if a.csv:
            path = os.path.join(a.csv, re.sub(r"[^\w.-]+", "_", name).strip("_") + ".csv")
            with open(path, "w", newline="", encoding="utf-8") as f:
                csv.writer(f).writerows(rows)
            print(f"{path}\t{head[3:]}")
        else:
            if k:
                print()  # a blank line between sheets, none after the last
            print(head)
            for r in rows:
                print("\t".join(r))


if __name__ == "__main__":
    main()
