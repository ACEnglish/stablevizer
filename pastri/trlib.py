#!/usr/bin/env python3
"""
Harmonized tandem-repeat annotation across all reads in a locus MSA, then
per-read copy number + germline/somatic classification.

Strategy (why it's built this way)
----------------------------------
Running a TR detector independently on every read gives inconsistent motif
calls/boundaries, and low-VAF expansion reads are exactly the ones that get
mis-annotated. So instead:

  1. Build a majority-rule consensus from the MSA (columns that are mostly gap,
     i.e. the low-VAF insertions, are dropped -> consensus ~ germline).
  2. Detect TRs ONCE on that consensus 
     -> one harmonized set of regions + motifs per locus.
  3. Map each consensus TR back to MSA columns, so every read gets the
     residues falling in those columns (including insertion columns) as its
     "TR segment". Same boundaries, same motif, for every read.
  4. For each read/segment: copy number of the harmonized motif (edlib infix
     alignment against motif^N; falls back to length/period), purity, length.
  5. Call germline alleles (high-support length clusters, up to ploidy) and flag
     reads outside them as somatic expansion/contraction, with delta in units.

Usage
-----
  pastri anno_msa msas/ -o tr_calls.tsv 

Deps: pandas; edlib (pip install edlib); TRF binary on PATH for trf;
"""
import subprocess
import tempfile
from collections import Counter
from pathlib import Path


# ----------------------------------------------------------------------------
# IO / MSA helpers
# ----------------------------------------------------------------------------

def msa_consensus(seqs, gap="-", with_full=False):
    """Majority consensus. Columns where gaps are >50% are dropped.
    Returns (consensus_str, col_of_cons) where col_of_cons[i] = MSA column of consensus base i."""
    n = len(seqs)
    cons, cols = [], []
    full = []
    for c in range(len(seqs[0])):
        counts = Counter(s[c] for s in seqs)
        if with_full:
            full.append(counts.most_common(1)[0][0])
        if counts.get(gap, 0) > n / 2:
            continue
        counts.pop(gap, None)
        cons.append(counts.most_common(1)[0][0])
        cols.append(c)
    if with_full:
        return "".join(cons), cols, "".join(full)
    return "".join(cons), cols


def ungapped_prefix_counts(aligned, gap="-"):
    """cum[c] = number of non-gap residues in columns < c (length ncol+1)."""
    cum = [0]
    for ch in aligned:
        cum.append(cum[-1] + (ch != gap))
    return cum


# ----------------------------------------------------------------------------
# Motif utilities
# ----------------------------------------------------------------------------
def primitive_root(motif):
    """ACAC -> AC"""
    n = len(motif)
    for p in range(1, n + 1):
        if n % p == 0 and motif[:p] * (n // p) == motif:
            return motif[:p]
    return motif


def canonical_motif(motif):
    """Name a motif by lexicographically smallest rotation (strand-specific; reads are
    assumed to be in the same orientation). Reverse-complement is reported separately."""
    motif = primitive_root(motif)
    rots = [motif[i:] + motif[:i] for i in range(len(motif))]
    return min(rots)


# ----------------------------------------------------------------------------
# TR detection on the consensus (one harmonized annotation per locus)
# Default params are: (2, 7, 7, 80, 10, 50, 500)
# Adotto params are: (3, 7, 7, 80, 5, 5, 500)
# ----------------------------------------------------------------------------
def detect_trs_trf(seq, name, trf="trf", params=(3, 7, 7, 80, 10, 10, 20)):
    """Tandem Repeats Finder. Returns list of dicts (0-based half-open on `seq`)."""
    with tempfile.TemporaryDirectory() as d:
        fa = Path(d) / "cons.fa"
        fa.write_text(f">{name}\n{seq}\n")
        # TRF returns a non-zero exit status by design; don't check
        subprocess.run([trf, fa.name, *map(str, params), "-d", "-h"], cwd=d,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
        dat = Path(d) / (fa.name + "." + ".".join(map(str, params)) + ".dat")
        hits = []
        if dat.exists():
            for line in dat.read_text().splitlines():
                p = line.split()
                # start end period copies consize matches indels score A C G T entropy motif repeat ...
                if len(p) >= 15 and p[0].isdigit() and p[1].isdigit():
                    hits.append(dict(start=int(p[0]) - 1, end=int(p[1]), period=int(p[2]),
                                     score=int(p[7]), motif=p[13], source="TRF"))
        return hits


def harmonize_regions(hits, max_overlap=0.5):
    """Keep best-scoring non-overlapping TR calls; collapse each to primitive motif."""
    kept = []
    for h in sorted(hits, key=lambda h: -h["score"]):
        ok = True
        for k in kept:
            ov = min(h["end"], k["end"]) - max(h["start"], k["start"])
            if ov > max_overlap * min(h["end"] - h["start"], k["end"] - k["start"]):
                ok = False
                break
        if ok:
            h = dict(h)
            h["motif"] = canonical_motif(h["motif"])
            h["period"] = len(h["motif"])
            kept.append(h)
    return sorted(kept, key=lambda h: h["start"])


# ----------------------------------------------------------------------------
# Per-read copy number
# ----------------------------------------------------------------------------
def count_copies(seg, motif):
    """Return (copy_number, edit_distance|None). Infix-aligns the read segment to motif^N."""
    p = len(motif)
    if not seg:
        return 0.0, 0
    try:
        import edlib
    except ImportError:
        return len(seg) / p, None
    target = motif * (len(seg) // p + 3)
    r = edlib.align(seg, target, mode="HW", task="locations")
    s, e = r["locations"][0]
    return (e - s + 1) / p, r["editDistance"]


# ----------------------------------------------------------------------------
# Locus driver
# ----------------------------------------------------------------------------
def annotate_locus(names, seqs, locus, trf="trf"):
    cons, col_of_cons = msa_consensus(seqs)
    if not cons:
        return []

    regions = harmonize_regions(detect_trs_trf(cons, locus + "_consensus", trf="trf"))
    if not regions:
        return []
        
    cums = [ungapped_prefix_counts(s) for s in seqs]
    ungapped = ["".join(ch for ch in s if ch != "-") for s in seqs]
    rows = []

    for ri, reg in enumerate(regions):
            c0, c1 = col_of_cons[reg["start"]], col_of_cons[reg["end"] - 1]  # inclusive MSA columns
            per_read = []
            for name, u, cum in zip(names, ungapped, cums):
                seg = u[cum[c0]:cum[c1 + 1]]  # includes insertion columns inside the TR span
                cn, ed = count_copies(seg, reg["motif"])
                purity = (1 - ed / len(seg)) if (ed is not None and seg) else float("nan")
                per_read.append((name, seg, cn, purity))

            germ_len = reg['end'] - reg['start']
            period = reg['period']
            
            for name, seg, cn, purity in per_read:
                delta_bp = len(seg) - germ_len
                delta_units = delta_bp / period
                
                rows.append(dict(
                    locus=locus, region=ri,
                    cons_start=reg["start"], cons_end=reg["end"],
                    motif=reg["motif"],
                    period=period,
                    read=name, 
                    tr_len_bp=len(seg), 
                    copy_number=round(cn, 2), 
                    purity=round(purity, 3),
                    germline_alleles_bp=germ_len,
                    delta_units=round(delta_units, 2)
                ))

    return rows
