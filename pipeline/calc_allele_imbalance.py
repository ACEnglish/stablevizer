"""
all_reads.txt
from bb_imbalance import analyze
Same thing as before, but you collect a df of ['locus', 'hap1', 'hap2', 'sample']
# - did I do this cross donor? No, I didn't. It's cross donor-tissue
"""
import os
import numpy as np
from tqdm import tqdm
from tqdm.contrib.concurrent import process_map
import gzip
import pysam
import glob
import pandas as pd

from pastri.smahtid import SMaHTid
from collections import defaultdict
from pastri.qdpi_io import stream_qdpi
from bb_imbalance import analyze

lookup = defaultdict(list)
for line in glob.glob("reads_filter2/*.bed.gz"):
    mid = SMaHTid.from_re(os.path.basename(line))
    lookup[mid.donor + '.' + mid.tissue_abv].append(line.strip())

def do_work(item):
    donor_tissue, files = item
    rows = []
    for locus, h1, h2 in stream_qdpi(files):
        rows.append(['-'.join(locus), len(np.hstack(h1)), len(np.hstack(h2))])
    df = pd.DataFrame(rows, columns=['locus', 'hap1', 'hap2'])
    df['sample'] = donor_tissue
    result, fit = analyze(df)
    drop = set(result[result['imbalanced']]['locus'].values)

    for fn in files:
        # bgzip output
        outname = os.path.join("reads_balanced", os.path.basename(fn))
        with gzip.open(fn) as fh, pysam.BGZFile(outname, "wb") as fout:
            for line in fh:
                data = line.decode().strip().split('\t')
                if '-'.join(data[:3]) in drop:
                    continue
                fout.write("\t".join(data).encode())
                fout.write(b"\n")

    return result, fit
            
parts_r = []
parts_f = []
for result, fit in process_map(do_work, lookup.items(), max_workers=16):
    parts_r.append(result)
    parts_f.append(fit)

output = pd.concat(parts_r)
output.to_csv("imbalance_result.csv", index=False)

output = pd.concat(parts_f)
output.to_csv("imbalance_fit.csv", index=False)
