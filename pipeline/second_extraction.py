"""
"""
import os
import sys
import glob
import pandas as pd
from pastri.smahtid import SMaHTid

per_sample_extractors = glob.glob("/users/u233287/fritz/english/SMaHT_TR/catalog_v2/reads_balanced/*.bed.gz")
per_donor_checks = glob.glob("/users/u233287/fritz/english/SMaHT_TR/catalog_v2/scan_results/*tissues.tsv")
all_bam_paths_fn = "/users/u233287/fritz/english/SMaHT_TR/catalog_v2/all_bam_file_paths.txt"

TISS=0
EXT=1
BAM=2
# Minimum out_range in ≥1 donor-tissue to detail the locus
THRESHOLD = 3

def make_job(loci, bam, m_id):
    job = f"reads_sequences/jobs/{str(m_id)}.sh"
    bed_fn = f"reads_sequences/meta/{str(m_id)}.bed"
    #loci.to_csv(bed_fn, sep='\t', header=False)
    with open(job, 'w') as fout:
        print('#!/bin/bash', file=fout)
        print(f'/users/u233287/scratch/code/qdpi/target/release/qdpi --bam {bam} \\', file=fout)
        print(f'    --bed {bed_fn} --seqs reads_sequences/{str(m_id)}.fa --threads 4 \\', file=fout)
        print(f'    | bedtools sort | bgzip > reads_sequences/{str(m_id)}.bed.gz', file=fout)
        print(f'samtools faidx reads_sequences/{str(m_id)}.fa', file=fout)

# donor: [[(tiss)], [(id, ext)], [(id, bam)]]
lookup = {}
for i in per_sample_extractors:
    meta = SMaHTid.from_re(i)
    if meta.donor not in lookup:
        lookup[meta.donor] = [None, [], []]
    lookup[meta.donor][EXT].append((meta, i))

for i in per_donor_checks:
    meta_donor = os.path.basename(i).split('.')[0]
    assert meta_donor in lookup, f"Missing {meta_donor} TISS"
    lookup[meta_donor][TISS] = i

for i in open(all_bam_paths_fn, 'r').read().strip().split('\n'):
    meta = SMaHTid.from_re(i)
    assert meta.donor in lookup, f"Missing {meta.donor} BAM"
    lookup[meta.donor][BAM].append((meta, i))
 
for donor, (tiss, ext, bam) in lookup.items():
    #data = pd.read_csv(tiss, sep='\t', usecols=['chrom', 'start', 'end', 'out_range'])
    #data = data[data['out_range'] >= THRESHOLD].sort_values(by=['chrom', 'start', 'end']).drop(columns=['out_range']).drop_duplicates()
    #data.set_index(['chrom', 'start', 'end'], inplace=True)
    ext = pd.DataFrame(ext, columns=['id', 'ext'])
    bam = pd.DataFrame(bam, columns=['id', 'bam'])
    others = pd.merge(ext, bam, how='left', on=['id'])
    others['donor'] = others['id'].apply(lambda x: x.donor)
    others['protocol'] = others['id'].apply(lambda x: x.protocol)
    for _, row in others.iterrows():
        #m_bed = pd.read_csv(row['ext'], names=['chrom', 'start', 'end'], usecols=[0, 1, 2], sep='\t')
        #m_bed.set_index(['chrom', 'start', 'end'], inplace=True)
        #loci = m_bed[m_bed.index.isin(data.index)]
        make_job(None, row['bam'], row['id'])
