import numpy as np
import pandas as pd
from pandas.api.types import CategoricalDtype

import numpy as np
import pandas as pd
from pandas.api.types import CategoricalDtype

import numpy as np
import pandas as pd
from pandas.api.types import CategoricalDtype

import numpy as np
import pandas as pd
from pandas.api.types import CategoricalDtype

def inst_type(data, inst_thresh=2.0, cn_thresh=2.0, read_thresh=3):
    """
    inst_thresh : instability threshold
    cn_thresh   : a tail counts as "real" once it passes +/- this value
    read_thresh : soma_bp_reads threshold
    """
    low_inst  = data['instability']   < inst_thresh
    low_reads = data['soma_bp_reads'] < read_thresh
    solid     = ~low_inst & ~low_reads            # enough evidence for a strong call

    has_neg = data['soma_min'] <= -cn_thresh      # real negative tail
    has_pos = data['soma_max'] >=  cn_thresh      # real positive tail
    up_only   = has_pos & ~has_neg                # min may dip a little below 0
    down_only = has_neg & ~has_pos

    conds = [
        (data['soma_bp_reads'] == 0) & low_inst,  # Stable
        low_reads & low_inst,                     # WeakStable
        up_only   & solid,                        # Expansion
        down_only & solid,                        # Contraction
        up_only,                                  # WeakExp   (shape is right, evidence is thin)
        down_only,                                # WeakCon
        low_inst,                                 # WeakUnstable (mixed shape, low instability)
    ]
    choices = ["Stable", "WeakStable", "Expansion", "Contraction",
               "WeakExp", "WeakCon", "WeakUnstable"]

    result = np.select(conds, choices, default="Balanced")   # mixed shape, high instability
    cat_type = CategoricalDtype(categories=choices + ["Balanced"], ordered=True)
    return pd.array(result, dtype=cat_type)

def old_inst_type(data, inst_thresh=2.0, cn_thresh=2, read_thresh=3):
    """
    instability threshold
    copynumber threshold
    soma_bp_read threshold
    """
    conds = [
        (data['soma_bp_reads'] == 0) & (data['instability'] < inst_thresh),
        (data['soma_bp_reads'] < read_thresh) | (data['instability'] < inst_thresh),
        (data['soma_bp_reads'] < read_thresh),
        (data[['soma_min', 'soma_max']] >=  cn_thresh).all(axis=1),
        (data[['soma_min', 'soma_max']] <= -cn_thresh).all(axis=1),
        (data['soma_median'] >=  cn_thresh),
        (data['soma_median'] <= -cn_thresh),
    ]
    choices = ["Stable", "WeakStable", "WeakUnstable", "Expansion", "Contraction", "WeakExp", "WeakCon"]
    result = np.select(conds, choices, default="Balanced")

    cat_type = CategoricalDtype(categories=choices + ['Balanced'], ordered=True)

    return pd.array(result, dtype=cat_type)


"""
data = pd.read_csv('SMHT017.calls.bed.gz', sep='\t', na_values='.')
single_region = data.groupby(['#chrom', 'start', 'end'])['region'].nunique()
single_region = single_region[single_region == 1]

prot_cnt = data.groupby(['#chrom', 'start', 'end'])['protocol'].nunique()
prot_cnt = prot_cnt[prot_cnt == data['protocol'].nunique()]

data.set_index(['#chrom', 'start', 'end'], inplace=True)

sub = data[data.index.isin(single_region.index) & data.index.isin(prot_cnt.index)]

summary = sub.groupby(['protocol', 'type']).size().unstack()
summary.loc['Tot'] = summary.sum(axis=0)

summary
"""
