"""Reading a GenBank file somebody's bench software actually wrote.

Biopython parses the GenBank spec. ApE, the plasmid editor most of this group's maps are drawn
in, writes a LOCUS line whose columns do not line up with it, and Biopython does not merely
lose the topology -- for a large share of files it REFUSES THE RECORD outright with
"LOCUS line does not contain valid entry (linear, circular, ...)".

Measured 2026-12-17 over every world this installation mounts: of 1,614 .seq/.gb/.gbk/.ape
files, Biopython reads 642 and this module reads 828 -- 186 newly readable, no regressions.
They are ordinary plasmid maps -- `Pimar/experiments/TKB1/tetR repair cassette.seq`, the pCBA
ligase probes -- and every capability built on SeqIO could not open one of them.

(The commit that introduced this file said 1,463 files and 164 newly readable. That count was
taken over a hand-typed list of world directories, one of which -- UCB-iGEM-Deletion -- was
spelled with underscores and so matched nothing at all, silently. The corrected figures above
come from the mounts file itself. The conclusion did not change; the number did.)

`read_genbank` normalises the LOCUS line to the spec's columns before parsing, and returns the
topology it read. Nothing else about the record is touched.

A separate ApE defect is NOT handled here and is left to fail loudly: 85 of those files carry a
location written `complement(1893..1898}` -- a closing brace for a parenthesis -- which is a
corrupt location, not a formatting dialect, and silently repairing it would be guessing at what
somebody's map says.
"""
import io
import os
import re
import warnings

from Bio import SeqIO

DATE = re.compile(r"^\d{1,2}-[A-Za-z]{3}-\d{4}$")
MOL = re.compile(r"^(?:ss-|ds-|ms-)?(?:NA|DNA|RNA|mRNA|rRNA|tRNA|uRNA|snRNA|cDNA|PROTEIN|AA)$", re.I)


def canonical_locus(line):
    """Rebuild a LOCUS line in the spec's columns from whatever tokens it carries.
    Returns None when the line cannot be understood, so the caller leaves it alone."""
    toks = line.split()
    if not toks or toks[0] != "LOCUS" or len(toks) < 3:
        return None
    rest = toks[1:]
    length = topology = mol = date = division = None
    name = rest[0]
    rest = rest[1:]
    keep = []
    for i, t in enumerate(rest):
        low = t.lower()
        if low in ("bp", "aa") and i and length is None:
            continue
        if length is None and t.isdigit():
            length = t
            continue
        if low in ("linear", "circular"):
            topology = low
            continue
        if mol is None and MOL.match(t):
            mol = t
            continue
        if date is None and DATE.match(t):
            date = t
            continue
        keep.append(t)
    if length is None or not name:
        return None
    if mol is None:
        mol = "DNA"
    if topology is None:
        topology = "linear"
    for t in keep:
        if len(t) == 3 and t.isalpha() and t.isupper():
            division = t
            break
    division = division or "UNK"
    date = date or "01-JAN-1980"
    return ("LOCUS       %s %s bp    %s %s %s %s"
            % (name.ljust(16), length.rjust(11), mol.ljust(6).upper(),
               topology.ljust(8), division, date))


def parse_genbank(path):
    """Return every GenBank record in the file, with the LOCUS line repaired if it needs it.

    A file may hold several molecules -- a folder of parts saved as one file, a multi-record
    export -- so this is the entry point for a capability that reads a SET. `read_genbank`
    below is the one-molecule case built on top of it. The repair lives here ONLY, so a map
    that opens for one capability opens for all of them.
    """
    with open(path, "r", errors="replace") as fh:
        text = fh.read()
    first = text.lstrip().split("\n", 1)[0] if text.strip() else ""

    def parse(payload):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return list(SeqIO.parse(io.StringIO(payload), "genbank"))

    exc = None
    try:
        recs = parse(text)
    except ValueError as err:
        # Biopython RAISES on an ApE LOCUS line rather than returning nothing, so a repair
        # wired behind "if not records" alone never runs on these files. Both paths lead here.
        recs, exc = [], err
    if recs:
        return recs
    fixed = canonical_locus(first) if first.startswith("LOCUS") else None
    if fixed is None:
        if exc is not None:
            raise ValueError("%s: %s" % (os.path.basename(path), exc))
        return []
    lead = text[:len(text) - len(text.lstrip())]
    body = text.lstrip().split("\n", 1)
    try:
        return parse(lead + fixed + ("\n" + body[1] if len(body) > 1 else ""))
    except ValueError as exc2:
        raise ValueError("%s: %s" % (os.path.basename(path), exc2))


def topology_of(path, rec):
    """Circular or not, reading the LOCUS line first: ApE puts the word in a column of its own,
    and Biopython drops it when it cannot parse the line it sits on."""
    with open(path, "r", errors="replace") as fh:
        first = fh.readline()
    if first.startswith("LOCUS"):
        low = first.lower()
        if " circular" in low or " linear" in low:
            return " circular" in low
    return rec.annotations.get("topology", "").lower() == "circular"


def read_genbank(path):
    """Return (record, circular). Raises ValueError with the file named when it cannot be read."""
    recs = parse_genbank(path)
    if len(recs) != 1:
        raise ValueError("%s holds %d GenBank records; expected one molecule"
                         % (os.path.basename(path), len(recs)))
    return recs[0], topology_of(path, recs[0])
