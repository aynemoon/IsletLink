"""Small, testable statistical summaries."""
from itertools import permutations
import numpy as np
from scipy.stats import rankdata

def rank_rho(a,b):
    if len(a)!=len(b) or len(a)<2:
        raise ValueError("Rank vectors require at least two aligned entries")
    if len(set(a))==1 or len(set(b))==1:
        return np.nan
    return float(np.corrcoef(rankdata(a),rankdata(b))[0,1])

def exact_rank_test(a,b):
    if len(a)>8:
        raise ValueError("Exact enumeration is limited to 8 groups")
    observed=rank_rho(a,b)
    null=[rank_rho(a,p) for p in permutations(b)]
    return float(np.mean(np.abs(null)>=abs(observed)-1e-10))
