import numpy as np
from scipy import stats

def d3(a1,a2,a3,hapNum_dict,NHap):
	ABC_C, ABC_B, ABC_A = [], [], []
	for i in range(NHap):
		ab, ac, bc = hapNum_dict[i][0],hapNum_dict[i][1],hapNum_dict[i][2]
		if ac + bc != 0 and ab + bc != 0 and ac + ab != 0:
			ABC_C.append(((a2/a1)*ac - bc)/(ac + bc))  # (AB)C
			ABC_B.append(((a3/a1)*ab - bc)/(ab + bc))  # (AC)B
			ABC_A.append(((a3/a2)*ab - ac)/(ac + ab))  # (BC)A
		else:
			ABC_C.append(np.nan)
			ABC_B.append(np.nan)
			ABC_A.append(np.nan)

	d_stats = [ABC_C, ABC_B, ABC_A]
	t_values = []
	for d_stat in d_stats:
		valid_data = np.array(d_stat, dtype=float)[~np.isnan(d_stat)]
		t = stats.ttest_1samp(valid_data, popmean=0)[0] if len(valid_data) >= 2 else 0
		t_values.append(t)

	return t_values

def infer_model(m, hapNum_dict, anc_type_dict):
	# [bootstrap] 仅推断模型，不写文件，供 bootstrap 重采样调用
	NHap = len(hapNum_dict)
	a1, a2, a3 = m
	t_values = d3(a1, a2, a3, hapNum_dict, NHap)

	pop1 = anc_type_dict['A']
	pop2 = anc_type_dict['B']
	pop3 = anc_type_dict['C']

	best_idx = np.argmin(np.abs(t_values))
	if best_idx == 0:
		model = f"({pop1},{pop2}){pop3}"
	elif best_idx == 1:
		model = f"({pop1},{pop3}){pop2}"
	else:
		model = f"({pop2},{pop3}){pop1}"

	return model, t_values

def out(m, hapNum_dict, anc_type_dict,fout):
	# [bootstrap] 改为调用 infer_model
	model, t_values = infer_model(m, hapNum_dict, anc_type_dict)

	pop1 = anc_type_dict['A']
	pop2 = anc_type_dict['B']
	pop3 = anc_type_dict['C']

	fout.write(f"{'3Anc infer'}\n")
	fout.write(f"{'Best model:'}\t{model}\n")
	fout.write('--------------------------------\n')
	fout.write(f"({pop1},{pop2}){pop3}\t{'stat:'}\t{t_values[0]}\n")
	fout.write(f"({pop1},{pop3}){pop2}\t{'stat:'}\t{t_values[1]}\n")
	fout.write(f"({pop2},{pop3}){pop1}\t{'stat:'}\t{t_values[2]}\n")

	return model, t_values
