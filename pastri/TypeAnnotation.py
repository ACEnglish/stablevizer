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
    raise DeprecationWarning("instability_Caller.site_type")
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
