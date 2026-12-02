import numpy as np
from scipy import stats

def d4(m,hapNum_dict,NHap):
	a1,a2,a3,a4 = m
	d_AB_CD,d_AC_BD,d_AD_BC = list(),list(),list()
	for i in range(NHap):
		ab, ac, ad, bc, bd, cd = hapNum_dict[i][0],hapNum_dict[i][1],hapNum_dict[i][2],hapNum_dict[i][3],hapNum_dict[i][4],hapNum_dict[i][5]
		d_AB_CD.append(((a2*a4/(a1*a3))*ac-bd+(a2*a3/(a1*a4))*ad-bc)/(ac+ad+bc+bd))
		d_AC_BD.append(((a3*a4/(a1*a2))*ab-cd+(a2*a3/(a1*a4))*ad-bc)/(ab+ad+bc+cd))
		d_AD_BC.append(((a2*a4/(a1*a3))*ac-bd+(a4*a3/(a1*a2))*ab-cd)/(ac+ab+cd+bd))

		d_stats = [d_AB_CD, d_AC_BD, d_AD_BC]
		t_values = []
		for d_stat in d_stats:
			valid_data = np.array(d_stat, dtype=float)[~np.isnan(d_stat)]
			t = stats.ttest_1samp(valid_data, popmean=0)[0] if len(valid_data) >= 2 else 0
			t_values.append(t)

	return t_values

def infer_model(m, NHap, hapNum_dict, anc_type_dict):
	# [bootstrap] 仅推断模型，不写文件，供 bootstrap 重采样调用
	t_values = d4(m, hapNum_dict, NHap)

	pop1 = anc_type_dict['A']
	pop2 = anc_type_dict['B']
	pop3 = anc_type_dict['C']
	pop4 = anc_type_dict['D']

	best_idx = np.argmin(np.abs(t_values))
	if best_idx == 0:
		model = f"({pop1},{pop2})({pop3},{pop4})"
	elif best_idx == 1:
		model = f"({pop1},{pop3})({pop2},{pop4})"
	else:
		model = f"({pop1},{pop4})({pop2},{pop3})"

	return model, t_values

def out(m, NHap, hapNum_dict, anc_type_dict, fout):
	# [bootstrap] 改为调用 infer_model
	model, t_values = infer_model(m, NHap, hapNum_dict, anc_type_dict)

	pop1 = anc_type_dict['A']
	pop2 = anc_type_dict['B']
	pop3 = anc_type_dict['C']
	pop4 = anc_type_dict['D']

	fout.write(f"{'4Anc infer: ASD4'}\n")
	fout.write(f"{'Best model:'}\t{model}\n")
	fout.write('--------------------------------\n')
	fout.write(f"({pop1},{pop2})({pop3},{pop4})\t{'tval:'}\t{t_values[0]}\n")
	fout.write(f"({pop1},{pop3})({pop2},{pop4})\t{'tval:'}\t{t_values[1]}\n")
	fout.write(f"({pop1},{pop4})({pop2},{pop3})\t{'tval:'}\t{t_values[2]}\n")

	return model, t_values