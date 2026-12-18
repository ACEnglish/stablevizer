"""
Build kmer vectors from reference regions
"""
import argparse

import pysam
import numpy as np
from tqdm import tqdm

## LLM rewrite of kanpig code
# Lookup table: maps ASCII byte value -> 2-bit code (A=0, G=1, C=2, T=3, default=0)

_NUC_LUT = np.zeros(256, dtype=np.uint8)
for code, base in enumerate("AGCT"):
    _NUC_LUT[ord(base)] = _NUC_LUT[ord(base.lower())] = code

COMPLEMENT = str.maketrans("ATCG", "TAGC")

def parse_bed_regions(fn):
    """
    Simple bed parser
    """
    ret = []
    with open(fn, 'r') as fh:
        for line in fh:
            chrom, start, end = line.strip().split('\t')[:3]
            start = int(start)
            end = int(end)
            ret.append((chrom, start, end))
    return ret


def seq_to_kvec(seq, k_size=4, norm=True, with_rc=True):
    """Forward-strand k-mer counts as a dense vector of length 4**k_size."""
    codes = _NUC_LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
    n = codes.size - k_size + 1
    if n <= 0:
        return np.zeros(4 ** k_size, dtype=np.int64)

    values = codes[:n].astype(np.uint16 if k_size <= 8 else np.int64)
    for j in range(1, k_size):  # loops over k, not over the sequence
        values <<= 2
        values |= codes[j:j + n]

    ret = np.bincount(values, minlength=4 ** k_size)

    if with_rc:
        ret += seq_to_kvec(rev_comp(seq), k_size, False, False)

    if norm:
        ret = ret.astype(np.float16) / (n * (int(with_rc) + 1))

    return ret

def rev_comp(seq):
    return seq.translate(COMPLEMENT)[::-1]

def build_kvec(args):
    """
    Main
    """
    parser = argparse.ArgumentParser(prog="kvec", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-b", "--bed-fn", required=True,
                        help="Bed file of TR regions")
    parser.add_argument("-r", "--ref-fn", required=True,
                        help="Reference fasta file")
    parser.add_argument("-o", "--out-fn", required=True,
                        help="Output kmervectors.npz")
    parser.add_argument("-k", "--kmer", type=int, default=4,
                        help="Kmer size (%(default)s)")
    parser.add_argument("-c", "--count", action="store_true",
                        help="Report kmer count instead of frequency")
    parser.add_argument("-f", "--forward-only", action="store_false",
                        help="Only calculate on forward sequence")
    args = parser.parse_args(args)

    regions = parse_bed_regions(args.bed_fn)
    ref = pysam.FastaFile(args.ref_fn)

    kmers = np.vstack([
        seq_to_kvec(ref.fetch(*reg),
                    args.kmer,
                    not args.count,
                    args.forward_only)
        for reg in tqdm(regions)
    ])

    np.savez(args.out_fn,
             kmers=kmers,
             bed_fn=args.bed_fn,
             ref_fn=args.ref_fn,
             k=args.kmer,
             count=args.count)
