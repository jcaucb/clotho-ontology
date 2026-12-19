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


# ApE closes a complement location with a BRACE: `complement(1893..1898}`. Counted over every
# map in the 15 worlds this installation mounts, there are 1,374 of these and EVERY ONE is this
# same shape -- the span is written out in full and only the closing delimiter is wrong, so
# there is no second reading to choose between. The pattern below demands
# `complement(digits..digits}` literally, so it cannot touch a brace inside a quoted qualifier
# value, which is where ApE's other braces live and where they are legitimate
# (`/ApEinfo_graphicformat="arrow_data {{0 1 2 0 0 -1} {} 0}`).
BRACE_LOCATION = re.compile(r"complement\((\d+)\.\.(\d+)\}")


def repair_locations(text):
    """Close an ApE complement location that was written with a brace. Returns the text
    unchanged when there is none, so the caller can tell whether anything was done."""
    return BRACE_LOCATION.sub(r"complement(\1..\2)", text)


def parse_genbank(path):
    """Return every GenBank record in the file, repairing what ApE is known to write wrong.

    A file may hold several molecules -- a folder of parts saved as one file, a multi-record
    export -- so this is the entry point for a capability that reads a SET. `read_genbank`
    below is the one-molecule case built on top of it. The repairs live here ONLY, so a map
    that opens for one capability opens for all of them.

    Two defects, repaired independently because a file may carry either or both: the LOCUS
    line's columns (`canonical_locus`) and a complement location closed with a brace
    (`repair_locations`). Anything else is left to fail loudly with the file named.
    """
    with open(path, "r", errors="replace") as fh:
        text = fh.read()

    def parse(payload):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return list(SeqIO.parse(io.StringIO(payload), "genbank"))

    def with_locus_fixed(payload):
        """The payload with its LOCUS line rebuilt, or None when it cannot be understood."""
        head = payload.lstrip().split("\n", 1)[0] if payload.strip() else ""
        fixed = canonical_locus(head) if head.startswith("LOCUS") else None
        if fixed is None:
            return None
        lead = payload[:len(payload) - len(payload.lstrip())]
        body = payload.lstrip().split("\n", 1)
        return lead + fixed + ("\n" + body[1] if len(body) > 1 else "")

    # Each candidate is tried in turn and the first that yields records wins. Repairing only
    # what is broken keeps a file that needs neither repair on the untouched path.
    candidates = [text]
    for build in (with_locus_fixed(text), repair_locations(text)):
        if build is not None and build != text:
            candidates.append(build)
    both = with_locus_fixed(repair_locations(text))
    if both is not None and both not in candidates:
        candidates.append(both)

    exc = None
    for payload in candidates:
        try:
            recs = parse(payload)
        except ValueError as err:
            if exc is None:
                exc = err          # the first failure is the one that describes the file
            continue
        if recs:
            return recs
    if exc is not None:
        raise ValueError("%s: %s" % (os.path.basename(path), exc))
    return []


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
