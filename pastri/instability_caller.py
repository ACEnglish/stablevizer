import os
import re
import sys
import argparse
from itertools import chain
from functools import partial
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import pyabpoa
import numpy as np
import pandas as pd
from tqdm import tqdm

from pastri.smahtid import SMaHTid
from pastri.scan import bounded_map
from pastri.trlib import annotate_locus

_KEY = re.compile(r'(.+?:\d+-\d+)_')

READS_COLS = ['chrom', 'start', 'end', 'protocol', 'haplotype', 'read', 'region',
              'tr_len_bp',
              'germline_alleles_bp',
              'is_somatic',
              'period',
              'copy_number',
              'delta_units',
              'purity',
              'motif',
              'cons_start',
              'cons_end',
              ]

CALLS_COLS = ['chrom', 'start', 'end', 'protocol', 'haplotype', 'region',
              'motif',
              'type',
              'instability',
              'soma_bp_reads',
              'coverage',
              'vaf',
              'PEI',
              'germ_purity',
              'soma_purity',
              'germ_med_bp',
              'soma_med_bp',
              'germ_mean',
              'germ_median',
              'germ_min',
              'germ_max',
              'soma_mean',
              'soma_median',
              'soma_min',
              'soma_max'
              ]

#######################
# Parallel IO Helpers #
#######################


def _index(fa, subset=None):
    """region -> [lo, hi] byte span covering all its records (interleaving allowed)."""
    idx, prev_end = {}, 0
    with open(fa + '.fai') as f:
        for line in f:
            name, ln, off, lb, lw = line.rstrip('\n').split('\t')[:5]
            ln, off, lb, lw = int(ln), int(off), int(lb), int(lw)
            end = off + ln + ((ln - 1) // lb) * (lw - lb) if ln else off
            key = _KEY.match(name).group(1)
            if subset and key not in subset:
                continue
            if key in idx:
                # .fai is in file order, so hi only grows
                idx[key][1] = end
            else:
                # record start = previous record's end
                idx[key] = [prev_end, end]
            prev_end = end
    return idx


def _read(fh, key, lo, hi, chunk):
    """Stream [lo, hi) in chunks, keeping only records of `key`. Assumes LF newlines."""
    pre, out = (key + '_').encode(), []

    def take(rec):
        if rec.startswith(pre):
            h, _, s = rec.partition(b'\n')
            out.append((h.decode().strip(), ''.join(s.decode().split())))
    fh.seek(lo)
    tail, pos = (b'\n' if lo == 0 else b''), lo
    while pos < hi:
        buf = fh.read(min(chunk, hi - pos))
        if not buf:
            break
        pos += len(buf)
        parts = (tail + buf).split(b'\n>')
        tail = parts.pop()                   # last piece may be an incomplete record
        for p in parts:
            take(p)
    take(tail)
    return out


def grouped_reads(fastas, chunk=1 << 24, subset=None):
    """Yield [[fasta1_entries], [fasta2_entries], ...] per chrom:start-end.
    Entries are (header, sequence) tuples; a file lacking the region gives []."""
    idxs = [_index(f, subset) for f in fastas]
    first = {}
    for fi, ix in enumerate(idxs):
        for k, (lo, _) in ix.items():
            first.setdefault(k, (fi, lo))
    keys = sorted(first, key=first.get)      # first file is read ~sequentially
    fhs = [open(f, 'rb', buffering=0) for f in fastas]
    try:
        # one in-flight read per file hides NFS latency
        with ThreadPoolExecutor(len(fastas)) as ex:
            for k in keys:
                yield list(ex.map(
                    lambda a: _read(a[0], k, *a[1][k],
                                    chunk) if k in a[1] else [],
                    zip(fhs, idxs)))
    finally:
        for fh in fhs:
            fh.close()

#####################
# Primary Functions #
#####################
def make_msa(reads):
    """
    Returns tuple of all the names and all their sequences
    """
    all_seqs = sorted(reads, reverse=True, key=lambda x: len(x[1]))
    all_names, all_seqs = map(list, zip(*all_seqs))
    aligner = pyabpoa.msa_aligner()
    """
    aligner = pyabpoa.msa_aligner(
        aln_mode='g',      # -m 0: Global alignment (requires unique flanking bases)
        match=2,           # -M 2: Match score
        mismatch=4,        # -X 4: Mismatch penalty
        gap_open1=4,       # -O 4,24: First gap open penalty (small indels)
        gap_ext1=2,        # -E 2,1: First gap extension penalty
        gap_open2=24,      # -O 4,24: Second gap open penalty (large motif indels)
        gap_ext2=1,        # -E 2,1: Second gap extension penalty
        extra_b=-1,        # -b -1: Disable adaptive banding (or use e.g. extra_b=500, extra_f=0.1 for >10kb)
    )
    """
    aln_result = aligner.msa(all_seqs, False, True)
    return all_names, aln_result.msa_seq

def build_proto_hap(samples, sequences, dust=False):
    """
    Group reads by protocol haplotype into a dictionary that can be msa+trf'd
    """
    region = None
    lookup = defaultdict(list)
    for samp, entries in zip(samples, sequences):
        for s_name, s_seq in entries:
            # >{chrom}:{start}-{end}_{hap}_{rname}
            region, hap, read_name = s_name.split('_', maxsplit=2)
            if hap == '0' or not s_seq:
                continue
            if dust:
                s_seq = re.sub(rf"([ACGTN])\1{{{dust},}}", "", s_seq, flags=re.IGNORECASE)
            lookup[samp.protocol + '_' + hap].append((read_name, s_seq))

    return region, lookup


def instability_type(df, value_col="delta_units", somatic_col="is_somatic",
                     pad=0.0, side_frac=0.2, min_obs=5, fallback_range=(-2.0, 2.0)):
    """
    Annotate ONE site from its per-observation rows.

    pad            : extra margin (in delta_units) added around the germline range
    side_frac      : fraction of somatic obs that must fall outside the germline
                     range on a side for that side to count as a real tail
    min_obs        : somatic obs needed for a strong call (otherwise "Weak*")
    fallback_range : (lo, hi) used if the site has no germline observations
    """
    vals = df[value_col].to_numpy(dtype=float)
    soma = df[somatic_col].to_numpy(dtype=bool)
    germ, som = vals[~soma], vals[soma]

    lo, hi = (germ.min(), germ.max()) if len(germ) > 2 else fallback_range
    lo, hi = lo - pad, hi + pad

    n_soma = len(som)
    n_left = int((som < lo).sum())
    n_right = int((som > hi).sum())
    f_left = n_left / n_soma if n_soma else 0.0
    f_right = n_right / n_soma if n_soma else 0.0

    has_left = f_left >= side_frac
    has_right = f_right >= side_frac
    enough = n_soma >= min_obs

    if n_left + n_right == 0:
        return "Stable"

    match (bool(has_left), bool(has_right)):
        case (False, False):
            return "WeakStable"
        case (False, True):
            return "Expansion" if enough else "WeakExp"
        case (True, False):
            return "Contraction" if enough else "WeakCon"
        case (True, True):
            return "Balanced" if enough else "WeakUnstable"


def instability_caller(samples, sequences, min_delta=10, dust=0):
    """
    Tandem repeat instability caller
    samples is a list of SMaHTids, sequences are list of (qdpi_read_name, sequence) tuples
    min_delta minimum bp difference of a read from consensus sequence to for is_somatic
    """
    reads = []
    region, lookup = build_proto_hap(samples, sequences, dust)
    # Check the distribution of lengths to ensure that a read isn't just
    # mis-haplotyped. Do this by calculating the 90/10 boundaries

    for proto_hap, seqs in lookup.items():
        if not seqs:
            continue
        names, msa = make_msa(seqs)
        reads += annotate_locus(names, msa, proto_hap)

    reads = pd.DataFrame(reads)
    if reads.empty:
        return None, None
    # if reads['motif'].isna().all() ??

    reads['is_somatic'] = (reads['tr_len_bp'] -
                           reads['germline_alleles_bp']).abs() >= min_delta

    reads[['chrom', 'start', 'end']] = re.split(':|-', region)
    reads[['protocol', 'haplotype']] = reads['locus'].str.split('_', expand=True)
    reads.drop(columns=['locus'], inplace=True)

    # Make Calls
    weighted = reads.assign(
        _w=(reads["purity"] * reads["delta_units"].abs()),

        germ_unit=lambda df: df["delta_units"].where(~df["is_somatic"]),
        soma_unit=lambda df: df["delta_units"].where(df["is_somatic"]),

        germ_bp=lambda df: df["tr_len_bp"].where(~df["is_somatic"]),
        soma_bp=lambda df: df["tr_len_bp"].where(df["is_somatic"]),

        germ_purity=lambda df: df["purity"].where(~df["is_somatic"]),
        soma_purity=lambda df: df["purity"].where(df["is_somatic"]),
    )

    group_cols = ["chrom", "start", "end", "protocol", "haplotype", "region", "motif"]
    stats = ["mean", "median", "min", "max"]
    group = weighted.groupby(group_cols)

    calls = (group
        .agg(
            instability=("_w", "mean"),
            soma_bp_reads=("is_somatic", "sum"),
            # size includes nan, count wouldn't
            coverage=("is_somatic", "size"),
            germ_bp_med=("tr_len_bp", "median"),
            soma_bp_medn=("soma_bp", "median"),
            germ_purity=("germ_purity", "mean"),
            soma_purity=("soma_purity", "mean"),
            germ_med_bp=("germ_bp", "median"),
            soma_med_bp=("soma_bp", "median"),
            **{f"germ_{s}": ("germ_unit", s) for s in stats},
            **{f"soma_{s}": ("soma_unit", s) for s in stats},
        )
        .round({
            "instability": 4,
            "germ_bp_median": 1,
            "soma_bp_median": 1,
            "germ_purity": 4,
            "soma_purity": 4,
            "germ_med_bp": 1,
            "soma_med_bp": 1,
            **{f"germ_{s}": 1 for s in stats},
            **{f"soma_{s}": 1 for s in stats},
        })
    )

    # Instability Type
    calls["type"] = group.apply(instability_type, include_groups=False)
    
    # Phase Error Index
    cross_cols = [c for c in group_cols if c != "haplotype"]
    med = (
        weighted
        .assign(kind=np.where(weighted["is_somatic"], "som", "bg"))
        .groupby(group_cols + ["kind"])["tr_len_bp"].median()
        .unstack("kind")
        .reindex(columns=["som", "bg"])
    )

    by_key   = med.groupby(level=cross_cols)
    n_hap    = by_key["bg"].transform("size")    # haplotypes present in the locus
    n_bg     = by_key["bg"].transform("count")   # haplotypes with germline reads
    bg_other = by_key["bg"].transform("sum") - med["bg"]  # valid only when exactly 2 haplotypes

    d_same  = (med["som"] - med["bg"]).abs()
    d_other = (med["som"] - bg_other).abs()
    denom   = d_same + d_other

    err = (((d_same - d_other) / denom).where(denom > 0, 0.0)
    err = err.where((n_hap == 2) & (n_bg == 2) & med["som"].notna())
    # Normalize 100 would be fully error explainable
    err = ((err + 1) / 2) * 100
    calls["PEI"] = err.reindex(calls.index).astype(int)

    # VAF
    calls['vaf'] = (calls['soma_bp_reads'] / calls['coverage']).round(4)

    return reads, calls


#############
# UI / Main #
#############
def parse_args(args):
    """
    Parse CLI arguments
    TODO: There are more params that could be set-able.. find them and put them here

    Found them. Pretty much all the instability_type parameters
                     pad=0.0, side_frac=0.2, min_obs=5, fallback_range=(-2.0, 2.0)):
    """
    parser = argparse.ArgumentParser(prog="call", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("fastas", type=str, nargs='+',
                        help="Input Fasta Files")
    parser.add_argument("-o", "--output", type=str, default="output",
                        help="Output prefix for .reads.tsv and .calls.tsv (%(default)s)")
    parser.add_argument("-t", "--threads", type=int, default=1,
                        help="Number of threads (%(default)s)")
    parser.add_argument("-r", "--regions", type=str, default=None,
                        help="Subset of regions to analyze (bed)")
    parser.add_argument("--min-delta", type=int, default=10,
                        help="Minimum basepair change to mark read as somatic (%(default)s)")
    parser.add_argument("--dust", type=int, default=0,
                        help="Hard mask homopolymer stretchs of at least N (0=off)")
    args = parser.parse_args(args)
    return args


def call_main(args):
    """
    Tool main entry point
    """
    args = parse_args(args)

    # Ensure all fasta files are indexed
    pass_check = True
    for i in args.fastas:
        if not os.path.exists(f"{i}.fai"):
            print("Missing index on {i}", file=sys.stderr)
            pass_check = False
    if not pass_check:
        print("Run `samtools faidx <fasta_files>`", file=sys.stderr)
        sys.exit(1)

    print("starting", file=sys.stderr)
    samples = [SMaHTid.from_re(os.path.basename(_)) for _ in args.fastas]

    reads_out = open(f'{args.output}.reads.tsv', 'w')
    # Comment header to allow bedtools use
    reads_out.write('#' + '\t'.join(READS_COLS) + '\n')
    calls_out = open(f'{args.output}.calls.tsv', 'w')
    # Comment header to allow bedtools use
    calls_out.write('#' + '\t'.join(CALLS_COLS) + '\n')

    m_caller = partial(instability_caller,
                       min_delta=args.min_delta,
                       dust=args.dust)
    if args.regions:
        m_reg = []
        with open(args.regions, 'r') as fh:
            for i in fh:
                m_reg.append("%s:%s-%s" % tuple(i.strip().split('\t')))
        args.regions = m_reg

    with ProcessPoolExecutor(max_workers=args.threads) as executor:
        tasks = (
            (samples, sequences) for sequences in grouped_reads(args.fastas, subset=args.regions)
        )

        results = bounded_map(executor, m_caller, tasks,
                              max_pending=args.threads * 4)
        for reads, calls in tqdm(results):
            if reads is not None:
                reads.reindex(columns=READS_COLS).to_csv(
                    reads_out, sep='\t', index=False, header=False, na_rep='.')
            if calls is not None:
                calls.reset_index().reindex(columns=CALLS_COLS).to_csv(
                    calls_out, sep='\t', index=False, header=False, na_rep='.')

    reads_out.close()
    calls_out.close()
    print("finished", file=sys.stderr)


if __name__ == '__main__':
    call_main(sys.argv[1:])
