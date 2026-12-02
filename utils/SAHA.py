import numpy as np
from scipy import stats

def infer_HASA(Num_dict, m):
    edges = ['AB', 'AC', 'AD', 'BC', 'BD', 'CD']
    
    proportions = [m[0] * m[1], m[0] * m[2], m[0] * m[3], m[1] * m[2], m[1] * m[3], m[2] * m[3]]
    adj_num = []
    
    for i in range(6):
        if proportions[i] > 0:
            adj_num.append(Num_dict[i]/proportions[i])
        
    edge_info = []
    for i in range(6):
        adj_val = adj_num[i]
        edge = edges[i]
        ancestors = set(edge) 
        edge_info.append( ( adj_val, edge, ancestors ) )

    edge_info_sorted = sorted(edge_info,reverse=True)
    top3_edges = edge_info_sorted[:3] 

    total_ancestors = set()
    for neg_adj, edge, anc in top3_edges:
        total_ancestors.update(anc) 

    if len(total_ancestors) == 4:
        inferred_model = "HA model"
    else:
        inferred_model = "SA model"
    
    return inferred_model, edge_info_sorted
