import os
import re
import sys
import argparse
from itertools import chain
from functools import partial
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np
import pandas as pd
from tqdm import tqdm

from pastri.smahtid import SMaHTid
from pastri.motif_caller import make_msa
from pastri.annotate_tr_seqs import annotate_locus
from pastri.scan import bounded_map

_KEY = re.compile(r'(.+?:\d+-\d+)_')

READS_COLS = ['chrom', 'start', 'end',
              'protocol',
              'haplotype',
              'read',
              'region', 
              'tr_len_bp',
              'germline_alleles_bp',
              'is_somatic',
              'period',
              'copy_number',
              'delta_units',
              'purity',  
              'motif',
              'motif_rc',
              'cons_start',
              'cons_end',
]

CALLS_COLS =  ['chrom', 'start', 'end', 'protocol', 'haplotype', 'region', 'motif',
               'instability', 'soma_bp_reads', 'soma_unit_reads', 'coverage', 'vaf',
               'germ_purity', 'soma_purity', 'germ_mid_bp', 'soma_mid_bp',
               'germ_mean', 'germ_median', 'germ_min', 'germ_max',
               'soma_mean', 'soma_median', 'soma_min', 'soma_max']


def parse_args(args):
    parser = argparse.ArgumentParser(prog="caller", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("fastas", type=str, nargs='+',
                        help="Input Fasta Files")
    parser.add_argument("-o", "--output", type=str, default="output",
                        help="Output prefix for .reads.tsv and .calls.tsv (%(default)s)")
    parser.add_argument("-t", "--threads", type=int, default=1,
                        help="Number of threads (%(default)s)")
    parser.add_argument("--min-delta", type=int, default=10,
                        help="Minimum basepair change to mark read as somatic (%(default)s)")
    parser.add_argument("--min-inst", type=float, default=0.00,
                        help="Minimum instability score to make unstable call (%(default)s)")
    parser.add_argument("--min-purity", type=float, default=0.70,
                        help="Minimum motif purity to consider read a TR (%(default)s)")
    # Experimental - was slow and made more problems than it fixed
    # It's possible to find phasing errors in the calls downstream
    #parser.add_argument("--hap-flip", action='store_true', 
    #                    help="Allow haplotype assignments to flip (%(default)s)")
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

def build_proto_hap(samples, sequences, flip=False):
    """
    """
    region = None
    lookup = defaultdict(list)
    for samp, entries in zip(samples, sequences):
        for s_name, s_seq in entries:
            # >{chrom}:{start}-{end}_{hap}_{rname}
            region, hap, read_name = s_name.split('_', maxsplit=2)
            if hap == '0' or not s_seq:
                continue
            lookup[samp.protocol + '_' + hap].append((read_name, s_seq))
            #all_lengths.append([samp.donor, samp.protocol, int(hap), read_name, len(s_seq), s_seq])

    # Haplotype Correction:
    """
    #all_lengths = pd.DataFrame(all_lengths, columns=['donor', 'protocol', 'hap', 'read_name', 'length', 'seq'])
    #if flip:
        #all_lengths, _ = perform_clustering(all_lengths,
                                            min_bandwidth=10,
                                            germ_vaf=0.80,
                                            germ_q=0.01,
                                            logging=False)

    #for _, row in all_lengths.iterrows():
        #lookup[row['protocol'] + '_' + str(row['hap'])].append((row['read_name'], row['seq']))
    """

    return region, lookup

def run_sequence_tr_caller(samples, sequences, min_delta=10, inst_thresh=0.02):
    # Groupby protocol hap, and seqs are tuples of (name, fasta)
    # TR annotations on sequences. Multiple regions per-read is possible
    motif_annotations = []
    region, lookup = build_proto_hap(samples, sequences)
    ## Check the distribution of lengths to ensure that a read isn't just
    ## mis-haplotyped. Do this by calculating the 90/10 boundaries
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
    motif_annotations['is_somatic'] = (
        (motif_annotations['tr_len_bp'] - motif_annotations['germline_alleles_bp']).abs()
        >= min_delta
    )
    chrom, start, end = re.split(':|-', region)
    motif_annotations.insert(0, 'chrom', chrom)
    motif_annotations.insert(1, 'start', start)
    motif_annotations.insert(2, 'end', end)
    ph = motif_annotations['locus'].str.split('_', expand=True)
    motif_annotations.insert(3, 'protocol', ph[0])
    motif_annotations.insert(4, 'haplotype', ph[1])
    motif_annotations.drop(columns=['locus'], inplace=True)

    results = instability_caller(motif_annotations)

    return motif_annotations, results

def instability_caller(motifs):
    if motifs.empty:
        return None

    def summarize(state, values):
        # Quick length summary
        def subdo(arr):
            if arr.empty:
                return [np.nan] * 4
            return [arr.mean().round(1), arr.median().round(1), arr.min().round(1), arr.max().round(1)]
        return subdo(values[state]) + subdo(values[~state])
    
    rows = []
    cols = ['chrom', 'start', 'end', 'protocol', 'haplotype', 'region', 'motif']
    for loc, sub in motifs.groupby(cols):
        m_pur = sub.groupby(['is_somatic'])['purity'].mean().reindex([True, False]).round(4)
        inst_score = ((sub['purity'] * sub['delta_units'].abs()).sum() / len(sub)).round(4)

        rows.append([*loc,
                    inst_score,
                    sub['is_somatic'].sum(),
                    (sub['delta_units'].abs() >= 1).sum(),
                    len(sub),
                    m_pur.loc[False],
                    m_pur.loc[True],
                    sub[~sub['is_somatic']]['tr_len_bp'].median(),
                    sub[sub['is_somatic']]['tr_len_bp'].median(),
                    *summarize(~sub['is_somatic'], sub['delta_units'])
        ])

    motif_result = pd.DataFrame(rows, columns=cols + ['instability', 'soma_bp_reads', 'soma_unit_reads', 'coverage',
                                                      'germ_purity', 'soma_purity', 'germ_mid_bp', 'soma_mid_bp',
                                                      'germ_mean', 'germ_median', 'germ_min', 'germ_max',
                                                      'soma_mean', 'soma_median', 'soma_min', 'soma_max'])
    motif_result['vaf'] = (motif_result['soma_unit_reads'] / motif_result['coverage']).round(4)
    
    return motif_result


def call_main(args):
    args = parse_args(args)
    samples = [SMaHTid.from_re(os.path.basename(_)) for _ in args.fastas]

    reads_out = open(f'{args.output}.reads.tsv', 'w')
    reads_out.write('#' + '\t'.join(READS_COLS) + '\n') # Comment header to allow bedtools use
    calls_out = open(f'{args.output}.calls.tsv', 'w')
    calls_out.write('#' + '\t'.join(CALLS_COLS) + '\n') # Comment header to allow bedtools use
    
    m_caller = partial(run_sequence_tr_caller,
                        min_delta=args.min_delta,
                        inst_thresh=args.min_inst)
    with ProcessPoolExecutor(max_workers=args.threads) as executor:
        tasks = (
            (samples, sequences) for sequences in grouped_reads(args.fastas)
        )

        results = bounded_map(executor, m_caller, tasks, max_pending=args.threads * 4)
        for reads, calls in tqdm(results):
            if reads is not None:
                reads.reindex(columns=READS_COLS).to_csv(reads_out, sep='\t', index=False, header=False, na_rep='.')
            if calls is not None:
                calls.reindex(columns=CALLS_COLS).to_csv(calls_out, sep='\t', index=False, header=False, na_rep='.')

    reads_out.close()
    calls_out.close()

if __name__ == '__main__':
    call_main(sys.argv[1:])
    
