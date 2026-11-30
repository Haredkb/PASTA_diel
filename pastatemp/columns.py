"""
Column descriptions of the output tables (units and how each value is calculated),
and the README text file that is saved with every export.

The descriptions live in column_dictionary.csv (a copy ships with the R package,
inst/extdata/column_dictionary.csv): columns table, column, units, description.
Rows with an empty table are general notes; rows with an empty column describe
the file itself.
"""

import csv
import textwrap
from pathlib import Path

DICTIONARY_FILE = Path(__file__).with_name("column_dictionary.csv")
README_NAME = "README_columns.txt"


def column_dictionary():
    """The column descriptions as a DataFrame: table, column, units, description
    (general notes and file descriptions included, see the module docstring)."""
    import pandas as pd
    return pd.read_csv(DICTIONARY_FILE, dtype=str, keep_default_na=False)


def _rows():
    with open(DICTIONARY_FILE, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def _wrap(text, indent, width=92):
    """Wrap; a '- ' bullet indents the following lines by two spaces."""
    rest = "  " if indent == "- " else indent
    return textwrap.fill(text, width=width, initial_indent=indent, subsequent_indent=rest)


def columns_readme(tables, prefix="PASTA"):
    """
    README text for a set of output tables ({table: DataFrame}, e.g. result.tables()):
    for each file, what it holds, then each of its columns with units and how it is
    calculated. Only the files and columns present are listed.
    """
    from . import __version__
    rows = _rows()
    notes = [r["description"] for r in rows if not r["table"]]
    about = {r["table"]: r["description"] for r in rows if r["table"] and not r["column"]}
    cols = {(r["table"], r["column"]): r for r in rows if r["table"] and r["column"]}

    out = ["PASTA output: column descriptions",
           "=" * 33,
           "",
           "Files {}_<table>.csv, written by pastatemp {}.".format(prefix, __version__),
           "Each column is listed as: name [units], then how it is calculated.",
           "",
           "General notes",
           "-------------"]
    out += [_wrap(n, "- ") for n in notes]
    for name, df in tables.items():
        if df is None:
            continue
        fn = "{}_{}.csv".format(prefix, name)
        out += ["", "", fn, "-" * len(fn)]
        if name in about:
            out += [_wrap(about[name], ""), ""]
        for c in df.columns:
            r = cols.get((name, str(c)))
            if r is None:
                out += ["{}".format(c), _wrap("(no description)", "    ")]
            else:
                out += ["{} [{}]".format(c, r["units"]), _wrap(r["description"], "    ")]
    out += ["", "", "References", "----------",
            _wrap("Johnson, Z.C., et al. (2020). Journal of Hydrology 587, 124929. "
                  "https://doi.org/10.1016/j.jhydrol.2020.124929 (maximum yearly gap).", "- "),
            _wrap("Kelleher, C., et al. (2012). Hydrological Processes 26, 771-785 "
                  "(thermal sensitivity).", "- "),
            ""]
    return "\n".join(out)


def readme_file_name(prefix="PASTA"):
    """'<prefix>_README_columns.txt'."""
    return "{}_{}".format(prefix, README_NAME)
