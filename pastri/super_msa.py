import os
import re
import sys
import argparse
from itertools import chain
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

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
    """Map region -> (byte_start, byte_end) from the .fai. Memory is O(regions), not O(reads)."""
    idx, cur, start, prev_end = {}, None, 0, 0
    with open(fa + '.fai') as f:
        for line in f:
            name, ln, off, lb, lw = line.rstrip('\n').split('\t')[:5]
            ln, off, lb, lw = int(ln), int(off), int(lb), int(lw)
            end = off + ln + ((ln - 1) // lb) * (lw - lb) if ln else off
            key = _KEY.match(name).group(1)
            if key != cur:
                if cur is not None:
                    idx[cur] = (start, prev_end)
                cur, start = key, prev_end
            prev_end = end
    if cur is not None:
        idx[cur] = (start, prev_end)
    return idx

def _read(fh, span):
    fh.seek(span[0])
    data = fh.read(span[1] - span[0]).decode().strip().lstrip('>')
    out = []
    for rec in data.split('\n>'):
        h, _, s = rec.partition('\n')
        out.append((h.strip(), ''.join(s.split())))
    return out

def grouped_reads(fastas):
    """Yield [[fasta1_entries], [fasta2_entries], ...] per chrom:start-end.
    Entries are (header, sequence) tuples; a file lacking the region gives []."""
    idxs = [_index(f) for f in fastas]
    fhs = [open(f, 'rb') for f in fastas]
    try:
        for key in dict.fromkeys(chain.from_iterable(idxs)):  # union of regions, first-seen order
            yield [_read(fh, ix[key]) if key in ix else [] for fh, ix in zip(fhs, idxs)]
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
            lookup[samp.protocol + '_' + hap].append((read_name, s_seq))
    return region, lookup

def run_sequence_tr_caller(samples, sequences):
    # Groupby protocol hap, and seqs are tuples of (name, fasta)
    # TR annotations on sequences. Multiple regions per-read is possible
    motif_annotations = []
    region, lookup = build_proto_hap(samples, sequences)
    n_msa = 0
    for proto_hap, seqs in lookup.items():
        names, msa = make_msa(seqs)
        n_msa += 1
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
    if results is not None:
        results.insert(0, 'locus', region)

    motif_annotations['proto_hap'] = motif_annotations['locus']
    motif_annotations['locus'] = region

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


if __name__ == '__main__':
    args = parse_args(sys.argv[1:])
    samples = [SMaHTid.from_re(os.path.basename(_)) for _ in args.fastas]

    r_header = True
    reads_out = open(f'{args.output}.reads.tsv', 'w')
    c_header = True
    calls_out = open(f'{args.output}.calls.tsv', 'w')

    with ProcessPoolExecutor(max_workers=args.threads) as executor:
        tasks = (
            (samples, sequences) for sequences in grouped_reads(fastas)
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
