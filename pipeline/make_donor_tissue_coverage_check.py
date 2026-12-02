"""
all_reads.txt
"""
import os
import numpy as np
from tqdm import tqdm
from tqdm.contrib.concurrent import process_map

from pastri.smahtid import SMaHTid
from collections import defaultdict
from pastri.qdpi_io import stream_qdpi

MINIMUM_AVERAGE_COVERAGE = 30

lookup = defaultdict(list)
with open("no_segdupard_reads.txt", 'r') as fh:
    for line in fh:
        mid = SMaHTid.from_re(os.path.basename(line))
        lookup[mid.donor + '.' + mid.tissue_abv].append(line.strip())

def do_work(item):
    donor_tissue, files = item
    m_cov = []
    for _, h1, h2 in stream_qdpi(files):
        m_cov.append(len(np.hstack(h1)) + len(np.hstack(h2)))
    mean_cov = np.mean(m_cov)
    # Should return both and let filtering happen later
    df = {donor_tissue: mean_cov}
    if mean_cov >= MINIMUM_AVERAGE_COVERAGE:
        return files, df
    return None, df

summary = {}
for result, df in process_map(do_work, lookup.items(), max_workers=16):
    if result:
        print('\n'.join(result))
    summary.update(df)

import json
with open('cov_check.json', 'w') as fout:
    json.dump(summary, fout, indent=4)
