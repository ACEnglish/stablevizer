"""
Utility for making MSA from a locus' reads.fasta with helpers to subset by donor/tissue_abv/haplotype
Outputs to f'{args.output_prefix}_{donor}_{tissue_abv}_{haplotype}.msa'

Expects reads to be from qdpi with structure
{SMaHTid}_{region}_{hap}_{read_name}

Allow `--cross-tissue` and/or `--cross-haplotype`

And allow `--consensus` mode to write output.consensus.fa

And encourage alv for visualizing (I might want to hook over that so that the less -SR or whatever is possible
"""
import os
import re
import sys
import argparse

import pysam
import pyabpoa
import pydustmasker
import pandas as pd
from tqdm import tqdm
from pastri import SMaHTid
from pastri.trlib import msa_consensus

def parse_args(args):
    """
    Argument parser
    """
    parser = argparse.ArgumentParser(prog="msa", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("fastas", nargs="+",
                        help="Fasta files of reads")
    parser.add_argument("-r", "--region", required=True,
                        help="chrom:start-end region to analyze")
    parser.add_argument("--save-fasta", action="store_true",
                        help="Save a plain fasta file of subset reads")
    parser.add_argument("-o", "--output", required=True,
                        help="Output prefix")

    filtsg = parser.add_argument_group("Sample Subsetting Arguments")
    filtsg.add_argument("-d", "--donor", default=None, type=str,
                        help="Subset to donor(s). comma-separated")
    filtsg.add_argument("-p", "--protocol", default=None, type=str,
                        help="Subset to protocol(s). comma-separated")
    filtsg.add_argument("-t", "--tissue", default=None, type=str,
                        help="Subset to tissue_abv(s). comma-separated")
    filtsg.add_argument("-H", "--haplotype", default=None, type=str,
                        help="Subset to haplotype(s). comma-separated")
    filtsg.add_argument("-P", "--platform", default=None, type=str,
                        help="Subset to platform_name(s). comma-separated")
    filtsg.add_argument("--allow-unphased", action="store_true",
                        help="Allow unphased reads to be MSA'd")

    consog = parser.add_argument_group("Fasta Consolidation Arguments")
    consog.add_argument("-C", "--cross-tissue", action="store_true",
                        help="Don't separate by tissue")
    consog.add_argument("-c", "--cross-haplotype", action="store_true",
                        help="Don't separate by haplotype")
    experg = parser.add_argument_group("Experimental")
    experg.add_argument("--dust", type=int, default=0,
                        help="Hard mask homopolymer stretchs of at least N (0=off)")
    experg.add_argument("--cons", action="store_true",
                        help="Write consensus sequence as first entry in msa")
    # Write consensus

    args = parser.parse_args(args)
    
    # Split comma-separated fields
    args.donor = args.donor if not args.donor else args.donor.split(',')
    args.protocol = args.protocol if not args.protocol else args.protocol.split(',')
    args.tissue = args.tissue if not args.tissue else args.tissue.split(',')
    args.haplotype = args.haplotype if not args.haplotype else args.haplotype.split(',')
    args.platform = args.platform if not args.platform else args.platform.split(',')

    return args

def hard_dust(seq, amt=1):
    """
    Remove low-complexity sequence
    """
    return re.sub(rf"([ACGTN])\1{{{amt},}}", "", seq, flags=re.IGNORECASE)

def subset_exclude(mid, hap, args):
    """
    For each of the subsetting flags, exclude if it is not None and value is in the list
    """
    if args.donor and not mid.donor in args.donor:
        return True
    if args.protocol and not mid.protocol in args.protocol:
        return True
    if args.tissue and not mid.tissue_abv in args.tissue:
        return True
    if args.haplotype and not hap in args.haplotype:
        return True
    if args.platform and not mid.platform_name in args.platform:
        return True
    return False

def msa_main(args):
    args = parse_args(args)
    
    table = []
    for fa in args.fastas:
        if not os.path.exists(fa + '.fai'):
            print("Missing fasta index", file=sys.stderr)
            sys.exit(1)

        fasta = pysam.FastaFile(fa)
        fasta_idx = pd.read_csv(fa + '.fai', sep='\t', usecols=[0], names=['name'])
        fasta_idx = fasta_idx[fasta_idx['name'].str.startswith(args.region + '_')]
        sample = SMaHTid.from_re(fa)

        for i in fasta_idx['name']:
            region, hap, rname = i.split('_', maxsplit=2)
            if subset_exclude(sample, hap, args):
                continue
            if hap == '0' and not args.allow_unphased:
                continue
            seq = fasta.fetch(i)
            if args.dust:
                seq = hard_dust(seq, args.dust)
            table.append([sample, region, int(hap), rname, i, seq])

    table = pd.DataFrame(table, columns=['sample', 'region', 'hap', 'rname', 'entry', 'seq'])
    table['donor'] = table['sample'].apply(lambda x: x.donor)
    table['protocol'] = table['sample'].apply(lambda x: x.protocol)

    # Setup the groupby
    m_group = ['donor']
    if not args.cross_tissue:
        m_group.append('protocol')
    if not args.cross_haplotype:
        m_group.append('hap')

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

    for values, sub in tqdm(table.groupby(m_group)):
        values = list(values)
        if args.cross_tissue:
            values.insert(1, 'all')
        if args.cross_haplotype:
            values.insert(2, 'all')

        all_seqs = list(sub[['entry', 'seq']].itertuples(index=False, name=None))

        all_seqs = sorted(all_seqs, reverse=True, key=lambda x: len(x[1]))
        all_names, all_seqs = map(list, zip(*all_seqs))

        aln_result = aligner.msa(all_seqs, False, True)
        
        if args.save_fasta:
            fa_out = open(f'{args.output}_{values[0]}_{values[1]}_{values[2]}.fasta', 'w')

        with open(f'{args.output}_{values[0]}_{values[1]}_{values[2]}.msa', 'w') as fout:
            # Write cross_haplotype sorted by haplotype
            if args.cross_haplotype:
                m_iter = sorted(zip(all_names, aln_result.msa_seq), key=lambda x: x[0].split('_')[1])
            else:
                # Otherwise, keep the length based sorting
                m_iter = zip(all_names, aln_result.msa_seq)

            if args.cons:
                m_iter = list(m_iter)
                _, _, cons = msa_consensus([_[1] for _ in m_iter], with_full=True)
                print(f'>consensus\n{cons}', file=fout)

            for name, msa in m_iter:
                print(f'>{name}\n{msa}', file=fout)
                if args.save_fasta:
                    print(f">{name}\n{msa.replace('-','')}", file=fa_out)
        if args.save_fasta:
            fa_out.close()



