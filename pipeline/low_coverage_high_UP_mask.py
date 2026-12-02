"""
all_reads.txt
"""
import os
import numpy as np
from tqdm import tqdm
from tqdm.contrib.concurrent import process_map
import gzip
import pysam
import glob
from pastri.smahtid import SMaHTid
from collections import defaultdict
from pastri.qdpi_io import stream_qdpi

MINIMUM_AVERAGE_COVERAGE = 30
MINIMUM_COV_PER_HAP = 10
MAX_UNPHASED = 0.5

lookup = defaultdict(list)
with open("no_segdupard_reads_mincovdrop.txt", 'r') as fh:
    for line in fh:
        mid = SMaHTid.from_re(os.path.basename(line))
        lookup[mid.donor + '.' + mid.tissue_abv].append(line.strip())

def do_work(item):
    donor_tissue, files = item
    drop = []
    for locus, h0, h1, h2 in stream_qdpi(files, with_unphased=True):
        all_h0 = len(np.hstack(h0))
        all_h1 = len(np.hstack(h1))
        all_h2 = len(np.hstack(h2))
        if (all_h1 < MINIMUM_COV_PER_HAP) or (all_h2 < MINIMUM_COV_PER_HAP) or (all_h0 / (all_h1 + all_h2 + all_h0) > MAX_UNPHASED):
            drop.append('-'.join(locus))

    drop = set(drop)

    for fn in files:
        # bgzip output
        outname = os.path.join("reads_masked", os.path.basename(fn))
        with gzip.open(fn) as fh, pysam.BGZFile(outname, "wb") as fout:
            for line in fh:
                data = line.decode().strip().split('\t')
                if '-'.join(data[:3]) in drop:
                    data[3] = '0'
                    data[4] = '.'
                    data[5] = '.'
                    data[6] = '.'
                fout.write("\t".join(data).encode())
                fout.write(b"\n")
    return {donor_tissue: len(drop)}
            
summary = {}
for result in process_map(do_work, lookup.items(), max_workers=16):
    summary.update(result)

import json
with open('dt_cov_check.json', 'w') as fout:
    json.dump(summary, fout, indent=4)
