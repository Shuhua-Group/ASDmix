import numpy as np
from utils import selection

def d3to4(m, hapNum_dict, NHap, anc_type_dict):
	a1, a2, a3, a4 = m[0], m[1], m[2], m[3]
	results_d = {}
	results_p = {} 
	
	ABC_C, ABC_B, ABC_A = [], [], []  # (AB)C, (AC)B, (BC)A
	ABD_D, ABD_B, ABD_A = [], [], []  # (AB)D, (AD)B, (BD)A
	ACD_D, ACD_C, ACD_A = [], [], []  # (AC)D, (AD)C, (CD)A
	BCD_B, BCD_C, BCD_D = [], [], []  # (BC)B, (BD)C, (CD)D
	
	for i in range(NHap):
		ab, ac, ad, bc, bd, cd = hapNum_dict[i][0], hapNum_dict[i][1], hapNum_dict[i][2], \
								hapNum_dict[i][3], hapNum_dict[i][4], hapNum_dict[i][5]
		
		if ac + bc != 0 and ab + bc != 0 and ac + ab != 0:
			ABC_C.append(((a2/a1)*ac - bc)/(ac + bc))  # (AB)C
			ABC_B.append(((a3/a1)*ab - bc)/(ab + bc))  # (AC)B
			ABC_A.append(((a3/a2)*ab - ac)/(ac + ab))  # (BC)A
		else:
			ABC_C.append(np.nan)
			ABC_B.append(np.nan)
			ABC_A.append(np.nan)
		
		if ad + bd != 0 and ab + bd != 0 and ad + ab != 0:
			ABD_D.append(((a2/a1)*ad - bd)/(ad + bd))  # (AB)D
			ABD_B.append(((a4/a1)*ab - bd)/(ab + bd))  # (AD)B
			ABD_A.append(((a2/a4)*ad - ab)/(ad + ab))  # (BD)A
		else:
			ABD_D.append(np.nan)
			ABD_B.append(np.nan)
			ABD_A.append(np.nan)
		
		if ad + cd != 0 and ac + cd != 0 and ad + ac != 0:
			ACD_D.append(((a3/a1)*ad - cd)/(ad + cd))  # (AC)D
			ACD_C.append(((a4/a1)*ac - cd)/(ac + cd))  # (AD)C
			ACD_A.append(((a3/a4)*ad - ac)/(ad + ac))  # (CD)A
		else:
			ACD_D.append(np.nan)
			ACD_C.append(np.nan)
			ACD_A.append(np.nan)
		
		if bc + bd != 0 and bc + cd != 0 and bd + cd != 0:
			BCD_B.append(((a4/a3)*bc - bd)/(bc + bd))  # (BC)B
			BCD_C.append(((a4/a2)*bc - cd)/(bc + cd))  # (BD)C
			BCD_D.append(((a3/a2)*bd - cd)/(bd + cd))  # (CD)D
		else:
			BCD_B.append(np.nan)
			BCD_C.append(np.nan)
			BCD_D.append(np.nan)
	
	def select_model(d_stats, group1, group2, group3):
		t_values = [selection.one_sample_t_or_nan(d_stat) for d_stat in d_stats]

		best_idx, unresolved_message = selection.select_unique_min_abs(t_values)
		if best_idx is None:
			return unresolved_message, t_values

		if best_idx == 0:
			best_model = f"({group1},{group2}){group3}"
		elif best_idx == 1:
			best_model = f"({group1},{group3}){group2}"
		else:
			best_model = f"({group2},{group3}){group1}"

		return best_model, t_values
	
	results_d[(anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['C'])], p_abc = select_model([ABC_C, ABC_B, ABC_A], anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['C'])
	results_d[(anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['D'])], p_abd = select_model([ABD_D, ABD_B, ABD_A], anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['D'])
	results_d[(anc_type_dict['A'], anc_type_dict['C'], anc_type_dict['D'])], p_acd = select_model([ACD_D, ACD_C, ACD_A], anc_type_dict['A'], anc_type_dict['C'], anc_type_dict['D'])
	results_d[(anc_type_dict['B'], anc_type_dict['C'], anc_type_dict['D'])], p_bcd = select_model([BCD_D, BCD_C, BCD_B], anc_type_dict['B'], anc_type_dict['C'], anc_type_dict['D'])

	results_p[(anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['C'])] = { '('+ anc_type_dict['A'] + ',' + anc_type_dict['B'] + ')' + anc_type_dict['C']: p_abc[0], '(' + anc_type_dict['A'] + ',' + anc_type_dict['C'] + ')' + anc_type_dict['B']: p_abc[1], '(' + anc_type_dict['B'] + ',' + anc_type_dict['C'] + ')' + anc_type_dict['A'] : p_abc[2]}
	results_p[(anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['D'])] = { '('+ anc_type_dict['A'] + ',' + anc_type_dict['B'] + ')' + anc_type_dict['D']: p_abd[0], '(' + anc_type_dict['A'] + ',' + anc_type_dict['D'] + ')' + anc_type_dict['B']: p_abd[1], '(' + anc_type_dict['B'] + ',' + anc_type_dict['D'] + ')' + anc_type_dict['A'] : p_abd[2]}
	results_p[(anc_type_dict['A'], anc_type_dict['C'], anc_type_dict['D'])] = { '('+ anc_type_dict['A'] + ',' + anc_type_dict['C'] + ')' + anc_type_dict['D']: p_acd[0], '(' + anc_type_dict['A'] + ',' + anc_type_dict['D'] + ')' + anc_type_dict['C']: p_acd[1], '(' + anc_type_dict['C'] + ',' + anc_type_dict['D'] + ')' + anc_type_dict['A'] : p_acd[2]}
	results_p[(anc_type_dict['B'], anc_type_dict['C'], anc_type_dict['D'])] = { '('+ anc_type_dict['B'] + ',' + anc_type_dict['C'] + ')' + anc_type_dict['D']: p_bcd[0], '(' + anc_type_dict['B'] + ',' + anc_type_dict['D'] + ')' + anc_type_dict['C']: p_bcd[1], '(' + anc_type_dict['C'] + ',' + anc_type_dict['D'] + ')' + anc_type_dict['B'] : p_bcd[2]}
	
	return results_d, results_p

def infer_four_group_model(best_3Anc_models,anc_type_dict):
	abc_model = best_3Anc_models.get((anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['C']))
	abd_model = best_3Anc_models.get((anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['D']))
	acd_model = best_3Anc_models.get((anc_type_dict['A'], anc_type_dict['C'], anc_type_dict['D']))
	bcd_model = best_3Anc_models.get((anc_type_dict['B'], anc_type_dict['C'], anc_type_dict['D']))
	
	local_models = [abc_model, abd_model, acd_model, bcd_model]
	unresolved_models = [m for m in local_models if selection.is_unresolved(m)]
	if unresolved_models:
		if selection.INSUFFICIENT_HAPLOTYPES in unresolved_models:
			return selection.INSUFFICIENT_HAPLOTYPES
		return selection.INDISTINGUISHABLE_TOPOLOGIES

	def find_common_last_group():
		groups = [anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['C'], anc_type_dict['D']]
		for group in groups:
			if group == anc_type_dict['A']:
				combos =   [(anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['C']),
							(anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['D']), 
							(anc_type_dict['A'], anc_type_dict['C'], anc_type_dict['D'])]
			elif group == anc_type_dict['B']:
				combos =   [(anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['C']), 
							(anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['D']), 
							(anc_type_dict['B'], anc_type_dict['C'], anc_type_dict['D'])]
			#	[('A', 'B', 'C'), ('A', 'B', 'D'), ('B', 'C', 'D')]
			elif group == anc_type_dict['C']:
				combos =   [(anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['C']), 
							(anc_type_dict['A'], anc_type_dict['C'], anc_type_dict['D']), 
							(anc_type_dict['B'], anc_type_dict['C'], anc_type_dict['D'])]
			#	[('A', 'B', 'C'), ('A', 'C', 'D'), ('B', 'C', 'D')]
			elif group == anc_type_dict['D']:
				combos =   [(anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['D']), 
							(anc_type_dict['A'], anc_type_dict['C'], anc_type_dict['D']), 
							(anc_type_dict['B'], anc_type_dict['C'], anc_type_dict['D'])]
			#	[('A', 'B', 'D'), ('A', 'C', 'D'), ('B', 'C', 'D')]

			if all(best_3Anc_models.get(combo, '').endswith(group) for combo in combos):
				return group
		return None
	
	common_last_group = find_common_last_group()
	if common_last_group:
		groups_without_common = list(set([anc_type_dict['A'], anc_type_dict['B'], anc_type_dict['C'], anc_type_dict['D']]) - {common_last_group})
		other_combo = tuple(sorted(groups_without_common))
		other_model = best_3Anc_models.get(other_combo)

		if other_model:
			return f"SA model: {other_model}){common_last_group}"
		
	ha1_condition1 = '(' + anc_type_dict['A'] + ',' + anc_type_dict['B'] + ')' + anc_type_dict['C']
	ha1_condition2 = '(' + anc_type_dict['A'] + ',' + anc_type_dict['B'] + ')' + anc_type_dict['D']
	ha1_condition3 = '(' + anc_type_dict['C'] + ',' + anc_type_dict['D'] + ')' + anc_type_dict['A']
	ha1_condition4 = '(' + anc_type_dict['C'] + ',' + anc_type_dict['D'] + ')' + anc_type_dict['B']
	ha1 = (abc_model == ha1_condition1 and abd_model == ha1_condition2 and acd_model == ha1_condition3 and bcd_model == ha1_condition4)
	
	ha2_condition1 = '(' + anc_type_dict['A'] + ',' + anc_type_dict['C'] + ')' + anc_type_dict['B']
	ha2_condition2 = '(' + anc_type_dict['A'] + ',' + anc_type_dict['C'] + ')' + anc_type_dict['D']
	ha2_condition3 = '(' + anc_type_dict['B'] + ',' + anc_type_dict['D'] + ')' + anc_type_dict['A']
	ha2_condition4 = '(' + anc_type_dict['B'] + ',' + anc_type_dict['D'] + ')' + anc_type_dict['C']
	ha2 = (abc_model == ha2_condition1 and acd_model == ha2_condition2 and abd_model == ha2_condition3 and bcd_model == ha2_condition4)
	
	ha3_condition1 = '(' + anc_type_dict['A'] + ',' + anc_type_dict['D'] + ')' + anc_type_dict['B']
	ha3_condition2 = '(' + anc_type_dict['A'] + ',' + anc_type_dict['D'] + ')' + anc_type_dict['C']
	ha3_condition3 = '(' + anc_type_dict['B'] + ',' + anc_type_dict['C'] + ')' + anc_type_dict['A']
	ha3_condition4 = '(' + anc_type_dict['B'] + ',' + anc_type_dict['C'] + ')' + anc_type_dict['D']
	ha3 = (abd_model == ha3_condition1 and acd_model == ha3_condition2 and abc_model == ha3_condition3 and bcd_model == ha3_condition4)

	if ha1:
		return f"HA model: ({anc_type_dict['A']},{anc_type_dict['B']})({anc_type_dict['C']},{anc_type_dict['D']})"
	elif ha2:
		return f"HA model: ({anc_type_dict['A']},{anc_type_dict['C']})({anc_type_dict['B']},{anc_type_dict['D']})"
	elif ha3:
		return f"HA model: ({anc_type_dict['A']},{anc_type_dict['D']})({anc_type_dict['B']},{anc_type_dict['C']})"

	return selection.INCONSISTENT_TOPOLOGIES

def infer_model(m, hapNum_dict, NHap, anc_type_dict):
    results_d, results_p = d3to4(m, hapNum_dict, NHap, anc_type_dict)
    model = infer_four_group_model(results_d, anc_type_dict)
    return model, results_d, results_p

def out(m, hapNum_dict, NHap, anc_type_dict,fout):
    infer_model_str, results_d, results_p = infer_model(m, hapNum_dict, NHap, anc_type_dict)

    fout.write(f"{'4Anc infer: ASD3'}\n")
    if selection.is_unresolved(infer_model_str):
        fout.write(f"{infer_model_str}\n")
        return infer_model_str, results_d, results_p

    fout.write(f"Best model:\t{infer_model_str}\n")
    fout.write('--------------------------------------------\n')
    fout.write("3pop model t-values:\n")
    for group, p_dict in results_p.items():
        group_title = f"Group ({','.join(group)})"
        fout.write(f"{group_title}:\n")
        for model, p_val in p_dict.items():
            if np.isnan(p_val):
                p_str = "NaN (insufficient data)"
            else:
                p_str = f"{p_val}"
            fout.write(f"  {model}: tval = {p_str}\n")
        fout.write("\n")
    return infer_model_str, results_d, results_p
