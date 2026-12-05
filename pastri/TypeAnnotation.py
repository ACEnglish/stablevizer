import pandas as pd
import seaborn as sb
import matplotlib.pyplot as plt
import numpy as np
from pandas.api.types import CategoricalDtype




data = pd.read_csv('SMHT017.calls.bed.gz', sep='\t', na_values='.')

conds = [
    (data['soma_bp_reads'] == 0) & (data['instability'] < 1.0),
    (data['soma_bp_reads'] < 3) & (data['instability'] < 1.0),
    (data['soma_bp_reads'] < 3),
    (data[['soma_min', 'soma_max']] >= 1).all(axis=1),
    (data[['soma_min', 'soma_max']] <= -1).all(axis=1),
    (data['soma_median'] > 0),
    (data['soma_median'] < 0),
]
choices = ["Stable", "WeakStable", "WeakUnstable", "Exp", "Con", "WeakExp", "WeakCon"]
data['type'] = np.select(conds, choices, default="Unk")

cat_type = CategoricalDtype(categories=choices + ['Unk'], ordered=True)

data['type'] = data['type'].astype(cat_type)


single_region = data.groupby(['#chrom', 'start', 'end'])['region'].nunique()
single_region = single_region[single_region == 1]

prot_cnt = data.groupby(['#chrom', 'start', 'end'])['protocol'].nunique()
prot_cnt = prot_cnt[prot_cnt == data['protocol'].nunique()]

data.set_index(['#chrom', 'start', 'end'], inplace=True)

sub = data[data.index.isin(single_region.index) & data.index.isin(prot_cnt.index)]

summary = sub.groupby(['protocol', 'type']).size().unstack()
summary.loc['Tot'] = summary.sum(axis=0)

summary
