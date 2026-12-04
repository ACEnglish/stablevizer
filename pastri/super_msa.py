import os
import re
import sys
import argparse
from itertools import chain
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np
import pandas as pd
from tqdm import tqdm

from pastri.smahtid import SMaHTid
from pastri.motif_caller import make_msa
from pastri.annotate_tr_seqs import annotate_locus
from pastri.experimental_caller import instability_metrics
from pastri.scan import bounded_map

_KEY = re.compile(r'(.+?:\d+-\d+)_')
MIN_LENGTH_CHANGE = 10
INSTABILITY_THRESHOLD = 0.02
THREADS = 8

def parse_args(args):
    parser = argparse.ArgumentParser(prog="caller", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("fastas", type=str, nargs='+',
                        help="Input Fasta Files")
    parser.add_argument("-o", "--output", type=str, default="output",
                        help="Output prefix for .reads.tsv and .calls.tsv (%(default)s)")
    parser.add_argument("-t", "--threads", type=int, default=1,
                        help="Number of threads (%(default)s)")
    args = parser.parse_args(args)
    return args

def _index(fa):
    """region -> [lo, hi] byte span covering all its records (interleaving allowed)."""
    idx, prev_end = {}, 0
    with open(fa + '.fai') as f:
        for line in f:
            name, ln, off, lb, lw = line.rstrip('\n').split('\t')[:5]
            ln, off, lb, lw = int(ln), int(off), int(lb), int(lw)
            end = off + ln + ((ln - 1) // lb) * (lw - lb) if ln else off
            key = _KEY.match(name).group(1)
            if key in idx:
                idx[key][1] = end            # .fai is in file order, so hi only grows
            else:
                idx[key] = [prev_end, end]   # record start = previous record's end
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

def grouped_reads(fastas, chunk=1 << 24):
    """Yield [[fasta1_entries], [fasta2_entries], ...] per chrom:start-end.
    Entries are (header, sequence) tuples; a file lacking the region gives []."""
    idxs = [_index(f) for f in fastas]
    first = {}
    for fi, ix in enumerate(idxs):
        for k, (lo, _) in ix.items():
            first.setdefault(k, (fi, lo))
    keys = sorted(first, key=first.get)      # first file is read ~sequentially
    fhs = [open(f, 'rb', buffering=0) for f in fastas]
    try:
        with ThreadPoolExecutor(len(fastas)) as ex:  # one in-flight read per file hides NFS latency
            for k in keys:
                yield list(ex.map(
                    lambda a: _read(a[0], k, *a[1][k], chunk) if k in a[1] else [],
                    zip(fhs, idxs)))
    finally:
        for fh in fhs:
            fh.close()

def build_proto_hap(samples, sequences):
    """
    """
    lookup = defaultdict(list)
    region = None
    for samp, entries in zip(samples, sequences):
        for s_name, s_seq in entries:
            # >{chrom}:{start}-{end}_{hap}_{rname}
            region, hap, read_name = s_name.split('_', maxsplit=2)
            if hap == '0' or not s_seq:
                continue
            lookup[samp.protocol + '_' + hap].append((read_name, s_seq))
    return region, lookup

def run_sequence_tr_caller(samples, sequences):
    # Groupby protocol hap, and seqs are tuples of (name, fasta)
    # TR annotations on sequences. Multiple regions per-read is possible
    motif_annotations = []
    region, lookup = build_proto_hap(samples, sequences)
    for proto_hap, seqs in lookup.items():
        # Shouldn't happend, but just in case there's no reads
        if not seqs:
            continue
        names, msa = make_msa(seqs)
        motif_annotations += annotate_locus(names, msa, proto_hap, min_allele_frac=0.01)
    motif_annotations = pd.DataFrame(motif_annotations)
    # Sometimes, no sequences become annotated
    # I feel like this should be tracked for debugging
    if motif_annotations.empty:
        return None, None
    motif_annotations.drop(columns=['status'], inplace=True)
    motif_annotations['is_somatic'] = (motif_annotations['tr_len_bp'] - motif_annotations['germline_alleles_bp']).abs() >= MIN_LENGTH_CHANGE

    instability_table = instability_metrics(motif_annotations, key_on='is_somatic')
    results = instability_caller(motif_annotations, instability_table)
    chrom, start, end = re.split(':|-', region)
    if results is not None:
        results.insert(0, 'chrom', chrom)
        results.insert(1, 'start', start)
        results.insert(2, 'end', end)

    motif_annotations.insert(0, 'chrom', chrom)
    motif_annotations.insert(1, 'start', start)
    motif_annotations.insert(2, 'end', end)
    ph = motif_annotations['locus'].str.split('_', expand=True)
    motif_annotations.insert(3, 'protocol', ph[0])
    motif_annotations.insert(4, 'haplotype', ph[1])
    return motif_annotations, results

def instability_caller(motifs, unstable):
    if motifs.empty or unstable.empty:
        return None

    motifs.set_index(['locus', 'region'], inplace=True)
    keep_unstable = unstable[unstable['instability'] >= INSTABILITY_THRESHOLD].set_index(['locus', 'region'])
    sub_motifs = motifs.loc[keep_unstable.index]

    def summarize(state, values):
        # Quick length summary
        def subdo(arr):
            if arr.empty:
                return [np.nan] * 4
            return [arr.mean().round(1), arr.median().round(1), arr.max().round(1), arr.min().round(1)]
        return subdo(values[state]) + subdo(values[~state]) + [(~state).sum()]
    
    if sub_motifs.empty:
        motifs.reset_index(inplace=True)
        return None

    rows = []
    for (l,r), sub in sub_motifs.groupby(['locus', 'region']):
        m_pur = sub.groupby(['is_somatic'])['purity'].mean().reindex([True, False]).round(4)
        rows.append([l, r]
                    + [",".join(sub['motif'].unique()), len(sub), m_pur.loc[False], m_pur.loc[True]]
                    + summarize(~sub['is_somatic'], sub['delta_units'])
                   )
    motif_result = pd.DataFrame(rows, columns=['locus', 'region', 'motif', 'coverage', 'germ_purity', 'soma_purity',
                                         'germ_mean', 'germ_median', 'germ_max', 'germ_min',
                                         'soma_mean', 'soma_median', 'soma_max', 'soma_min',
                                        'soma_reads',]).set_index(['locus', 'region'])
    motif_result['instability'] = keep_unstable['instability'].round(4)
    motif_result.reset_index(inplace=True)
    motif_result[['protocol', 'hap']] = motif_result['locus'].str.split('_', expand=True)
    motif_result['vaf'] = (motif_result['soma_reads'] / motif_result['coverage']).round(4)

    # I could just do this at the end, but whatever
    reorder_cols = ['locus', 'protocol', 'hap', 'region', 'soma_reads', 
                    'coverage', 'vaf', 'instability', 'germ_purity', 'soma_purity']
    for col_name in reorder_cols[::-1]:
        col = motif_result.pop(col_name)
        motif_result.insert(0, col_name, col)

    motif_result = motif_result.drop(columns=['locus'])
    motifs.reset_index(inplace=True)
    return motif_result


def call_main(args):
    args = parse_args(args)
    samples = [SMaHTid.from_re(os.path.basename(_)) for _ in args.fastas]

    r_header = True
    reads_out = open(f'{args.output}.reads.tsv', 'w')
    c_header = True
    calls_out = open(f'{args.output}.calls.tsv', 'w')

    with ProcessPoolExecutor(max_workers=args.threads) as executor:
        tasks = (
            (samples, sequences) for sequences in grouped_reads(args.fastas)
        )

        results = bounded_map(executor, run_sequence_tr_caller, tasks, max_pending=args.threads * 4)
        for reads, calls in tqdm(results):
            if reads is not None:
                reads.to_csv(reads_out, sep='\t', index=False, header=r_header)
                r_header = False
            if calls is not None:
                calls.to_csv(calls_out, sep='\t', index=False, header=c_header)
                c_header = False

    reads_out.close()
    calls_out.close()

if __name__ == '__main__':
    call_main(sys.argv[1:])
    
