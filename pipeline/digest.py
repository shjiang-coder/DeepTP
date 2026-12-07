"""In-silico proteolysis with the five enzyme specificities used in the manuscript.

Cleavage rules follow the BIOPEP-UWM definitions recorded in
`virtual_digestion_workflow.md` (supplied with the original digestion run):

    enzyme          EC           cut after            exclusion
    Trypsin         3.4.21.4     K, R                 not before P
    Chymotrypsin    3.4.21.1     F, Y, W, L, M, H, D, E   not before P
    Pepsin          3.4.23.1     F, L, W, Y, E, Q     none
    LysC            3.4.21.50    K                    none
    GluC            3.4.21.19    E                    none

Fragments are kept when MIN_LEN <= len <= MAX_LEN (5-100 aa), matching the
manuscript filter. Reference fragment counts are stored here so that a run on
the original proteome can be verified automatically.
"""
from __future__ import annotations

import re
from dataclasses import dataclass

MIN_LEN = 5
MAX_LEN = 100

ENZYMES = {
    "Trypsin": dict(ec="3.4.21.4", sites="KR", no_cut_before="P"),
    "Chymotrypsin": dict(ec="3.4.21.1", sites="FYWLMDHE", no_cut_before="P"),
    "Pepsin": dict(ec="3.4.23.1", sites="FLWYEQ", no_cut_before=""),
    "LysC": dict(ec="3.4.21.50", sites="K", no_cut_before=""),
    "GluC": dict(ec="3.4.21.19", sites="E", no_cut_before=""),
}

# Fragment counts reported in Table S4 (reference values for verification).
REFERENCE_COUNTS = {
    "Trypsin": 250192,
    "Chymotrypsin": 215792,
    "Pepsin": 247108,
    "LysC": 193813,
    "GluC": 188945,
}
REFERENCE_TOTAL_RESIDUES = {
    "Trypsin": 3359645,
    "Chymotrypsin": 1626962,
    "Pepsin": 1936116,
    "LysC": 3514787,
    "GluC": 3568045,
}
# Sum of the five enzymes = the TOTAL row of Table S4 (1,095,850 fragments).
REFERENCE_SUM_OF_ENZYMES = 1095850
REFERENCE_TOTAL_RESIDUES_ALL = 14005555
# The workflow document records 910,735 as the merged fragment pool and 172,838
# after CD-HIT -c 0.9 -n 5. Note that 910,735 is NOT the sum of Table S4
# (1,095,850) and cannot be recomputed from the five per-enzyme counts; the
# manuscript must state which definition is used (see REPRODUCTION.md, "known
# inconsistencies").
REFERENCE_MERGED_AS_DOCUMENTED = 910735
REFERENCE_DEREDUNDANT = 172838

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")


@dataclass
class Fragment:
    protein_id: str
    sequence: str
    start: int          # 1-based position of the first residue in the parent
    enzyme: str


def clean_sequence(sequence: str) -> str:
    """Upper-case and drop non-standard residues (keeps alignment with index)."""
    return "".join(ch if ch in VALID_AA else "X" for ch in sequence.strip().upper())


def cleavage_positions(sequence: str, enzyme: str) -> list[int]:
    """Return 0-based indices *after which* the chain is cut."""
    rule = ENZYMES[enzyme]
    sites, block = rule["sites"], rule["no_cut_before"]
    cuts = []
    for i, residue in enumerate(sequence[:-1]):        # last residue never cut
        if residue not in sites:
            continue
        if block and sequence[i + 1] in block:
            continue
        cuts.append(i)
    return cuts


def digest(sequence: str, enzyme: str,
           min_len: int = MIN_LEN, max_len: int = MAX_LEN) -> list[str]:
    sequence = clean_sequence(sequence)
    if not sequence:
        return []
    cuts = cleavage_positions(sequence, enzyme)
    pieces, last = [], 0
    for cut in cuts:
        pieces.append(sequence[last:cut + 1])
        last = cut + 1
    if last < len(sequence):
        pieces.append(sequence[last:])
    return [p for p in pieces if min_len <= len(p) <= max_len and "X" not in p]


def digest_fasta(path_or_handle, enzyme: str, min_len: int = MIN_LEN,
                 max_len: int = MAX_LEN) -> list[Fragment]:
    """Digest every record of a FASTA file; returns fragments with provenance."""
    fragments = []
    for header, seq in iter_fasta(path_or_handle):
        protein_id = header.split()[0]
        cleaned = clean_sequence(seq)
        cuts = cleavage_positions(cleaned, enzyme)
        bounds, last = [], 0
        for cut in cuts:
            bounds.append((last, cut))
            last = cut + 1
        if last < len(cleaned):
            bounds.append((last, len(cleaned) - 1))
        for start, end in bounds:
            piece = cleaned[start:end + 1]
            if "X" in piece or not (min_len <= len(piece) <= max_len):
                continue
            fragments.append(Fragment(protein_id, piece, start + 1, enzyme))
    return fragments


def iter_fasta(path_or_handle):
    """Minimal FASTA parser (path or open handle)."""
    close = False
    if isinstance(path_or_handle, str):
        handle = open(path_or_handle, encoding="utf-8", errors="ignore")
        close = True
    else:
        handle = path_or_handle
    header, chunks = None, []
    for line in handle:
        line = line.rstrip("\n\r")
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(chunks)
            header, chunks = line[1:].strip(), []
        elif line:
            chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)
    if close:
        handle.close()


def write_fasta(fragments, path):
    with open(path, "w", encoding="utf-8") as fh:
        for frag in fragments:
            fh.write(">%s|%d|%s\n%s\n" % (frag.protein_id, frag.start,
                                          frag.enzyme, frag.sequence))
    return path


def summary(fragments) -> dict:
    lengths = [len(f.sequence) for f in fragments]
    if not lengths:
        return dict(fragment_count=0, mean_length=0, median_length=0,
                    min_length=0, max_length=0, total_residues=0)
    lengths.sort()
    n = len(lengths)
    median = lengths[n // 2] if n % 2 else (lengths[n // 2 - 1] + lengths[n // 2]) / 2
    return dict(fragment_count=n,
                mean_length=round(sum(lengths) / n, 2),
                median_length=median,
                min_length=lengths[0],
                max_length=lengths[-1],
                total_residues=sum(lengths))


def verify_against_reference(stats: dict, enzyme: str) -> dict:
    """Compare a run with the manuscript's Table S4 values."""
    ref_n = REFERENCE_COUNTS[enzyme]
    ref_res = REFERENCE_TOTAL_RESIDUES[enzyme]
    return dict(
        enzyme=enzyme,
        observed=stats["fragment_count"],
        expected=ref_n,
        match=stats["fragment_count"] == ref_n,
        residues_observed=stats["total_residues"],
        residues_expected=ref_res,
        residues_match=stats["total_residues"] == ref_res,
    )


def boundary_conformance(fasta_path: str, enzyme: str) -> dict:
    """Diagnostic: what fraction of released fragments end at a cleavage site?

    Fragments that terminate at the C-terminus of their parent protein do not
    end at a site, so this fraction is expected to be high but not 1.0
    (measured on the released files: Trypsin 96.3%, Chymotrypsin 98.8%,
    Pepsin 98.7%, LysC 93.9%, GluC 92.6%).
    """
    rule = ENZYMES[enzyme]
    total = ok = 0
    for _header, seq in iter_fasta(fasta_path):
        seq = clean_sequence(seq)
        if not seq:
            continue
        total += 1
        if seq[-1] in rule["sites"]:
            ok += 1
    return dict(enzyme=enzyme, fragments=total, ends_at_site=ok,
                fraction=round(ok / total, 4) if total else 0.0)
