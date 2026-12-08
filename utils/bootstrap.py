import numpy as np

from utils import core, asd3, asd3to4, asd4, SAHA, selection


def build_hapNum_dict(Hap_Index, all_hapNum_dict):
	return {i: all_hapNum_dict[Hap_Index[i]] for i in range(len(Hap_Index))}


def infer_topology(n_anc, mode, Hap_Index, all_hapNum_dict, all_m_dict, anc_type_dict):
	NHap = len(Hap_Index)
	hapNum_dict = build_hapNum_dict(Hap_Index, all_hapNum_dict)

	if n_anc == 3:
		m = core.getSumM_3Anc(all_m_dict, Hap_Index)
		model, _ = asd3.infer_model(m, hapNum_dict, anc_type_dict)
		return model

	m = core.getSumM_4Anc(all_m_dict, Hap_Index)
	Num_dict = core.getSumNum(all_hapNum_dict, Hap_Index)

	if mode == "asd3":
		model, _, _ = asd3to4.infer_model(m, hapNum_dict, NHap, anc_type_dict)
		return model

	infer_HASA, _ = SAHA.infer_HASA(Num_dict, m)
	if selection.is_unresolved(infer_HASA):
		return infer_HASA

	if infer_HASA == "HA model":
		model, _ = asd4.infer_model(m, NHap, hapNum_dict, anc_type_dict)
	else:
		model, _, _ = asd3to4.infer_model(m, hapNum_dict, NHap, anc_type_dict)
	return model


def bootstrapping(nbootstrap, Hap_Index_all, Nhap, n_anc, mode,
				  all_hapNum_dict, all_m_dict, anc_type_dict, best_model):
	support_count = 0
	model_count = {}

	for _ in range(nbootstrap):
		Hap_Index_boots = list(np.random.choice(Hap_Index_all, size=Nhap, replace=True))
		boots_model = infer_topology(
			n_anc, mode, Hap_Index_boots,
			all_hapNum_dict, all_m_dict, anc_type_dict
		)
		model_count[boots_model] = model_count.get(boots_model, 0) + 1
		if boots_model == best_model:
			support_count += 1

	return support_count, model_count


def write_bootstrap_results(fout, best_model, support_count, nbootstrap, model_count):
	fout.write('--------------------------------------------\n')
	fout.write('Bootstrapping details\n')
	fout.write(
		f'Bootstrapping support ratio for Best Model:'
		f'{support_count / nbootstrap * 100}% ({support_count}/{nbootstrap})\n'
	)
	fout.write('--------------------------------------------\n')
	fout.write('Bootstrapping support ratios:\n')
	for model, count in sorted(model_count.items(), key=lambda x: -x[1]):
		fout.write(f"{model}:\t{count / nbootstrap * 100:.2f}%\t({count}/{nbootstrap})\n")
