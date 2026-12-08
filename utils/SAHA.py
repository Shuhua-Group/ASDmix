import numpy as np
from utils import selection

def infer_HASA(Num_dict, m):
    edges = ['AB', 'AC', 'AD', 'BC', 'BD', 'CD']
    
    proportions = [m[0] * m[1], m[0] * m[2], m[0] * m[3], m[1] * m[2], m[1] * m[3], m[2] * m[3]]
    edge_info = []

    for i in range(6):
        if proportions[i] <= 0:
            return selection.INSUFFICIENT_HAPLOTYPES, edge_info

        adj_val = Num_dict[i] / proportions[i]
        if not np.isfinite(adj_val):
            return selection.INSUFFICIENT_HAPLOTYPES, edge_info

        edge = edges[i]
        ancestors = set(edge)
        edge_info.append((adj_val, edge, ancestors))

    edge_info_sorted = sorted(edge_info, key=lambda item: item[0], reverse=True)

    if np.isclose(
        edge_info_sorted[2][0], edge_info_sorted[3][0],
        rtol=selection.TIE_RTOL, atol=selection.TIE_ATOL
    ):
        return selection.INDISTINGUISHABLE_TOPOLOGIES, edge_info_sorted

    top3_edges = edge_info_sorted[:3]

    total_ancestors = set()
    for adj_val, edge, anc in top3_edges:
        total_ancestors.update(anc)

    if len(total_ancestors) == 4:
        inferred_model = "HA model"
    else:
        inferred_model = "SA model"
    
    return inferred_model, edge_info_sorted
