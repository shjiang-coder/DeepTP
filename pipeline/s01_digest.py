"""Stage 01 - virtual proteolysis of the scorpion proteome with five enzymes.

Usage
-----
python -m pipeline.s01_digest --proteome data/raw/proteome.faa --out results/digestion

The five fragment FASTA files and a summary CSV are written to the output
directory. When the input is the original 19,355-protein Olivierus martensii
proteome, the summary is compared with the manuscript's Table S4 counts and a
verification block is printed.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

from . import digest
from .common import log


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--proteome", required=True)
    ap.add_argument("--out", default="results/digestion")
    ap.add_argument("--verify", action="store_true",
                    help="compare counts with the manuscript reference values")
    args = ap.parse_args(argv)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    rows, verification = [], []
    combined = []
    for enzyme in digest.ENZYMES:
        fragments = digest.digest_fasta(args.proteome, enzyme)
        combined.extend(fragments)
        fasta = out / ("%s_fragments.fasta" % enzyme)
        digest.write_fasta(fragments, fasta)
        stats = digest.summary(fragments)
        stats["enzyme"] = enzyme
        stats["ec"] = digest.ENZYMES[enzyme]["ec"]
        rows.append(stats)
        log("s01", "digested", enzyme=enzyme, count=stats["fragment_count"])
        if args.verify:
            verification.append(digest.verify_against_reference(stats, enzyme))

    total = sum(r["fragment_count"] for r in rows)
    digest.write_fasta(combined, out / "all_fragments.fasta")
    rows.append(dict(enzyme="TOTAL", ec="", fragment_count=total, mean_length="",
                     median_length="", min_length="", max_length="",
                     total_residues=sum(r["total_residues"] for r in rows)))

    with open(out / "enzyme_comparison.csv", "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=["enzyme", "ec", "fragment_count",
                                                "mean_length", "median_length",
                                                "min_length", "max_length",
                                                "total_residues"])
        writer.writeheader()
        writer.writerows(rows)

    log("s01", "finished", total_fragments=total,
        reference_total=digest.REFERENCE_SUM_OF_ENZYMES,
        matches=total == digest.REFERENCE_SUM_OF_ENZYMES)

    if verification:
        print("\nVerification against Table S4")
        for v in verification:
            print("  %-14s %8d / %8d fragments %s | residues %s"
                  % (v["enzyme"], v["observed"], v["expected"],
                     "OK" if v["match"] else "MISMATCH",
                     "OK" if v["residues_match"] else "MISMATCH"))
        ok = all(v["match"] and v["residues_match"] for v in verification)
        print("  all five enzymes reproduced:", ok)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
