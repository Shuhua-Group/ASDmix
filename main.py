import argparse
import pandas as pd
import numpy as np
import math
from scipy import stats

from utils import core, asd3, asd3to4, asd4, SAHA, bootstrap, selection

parser = argparse.ArgumentParser()
parser.add_argument("--input", type=str, required=True, \
										help="Input file name")
parser.add_argument("--mode", type=str, required=False, default="asd3", \
										choices=["asd3","asd4"])
parser.add_argument("--output", type=str, required=False, default="output", \
										help="Prefix of output file")
parser.add_argument("--bootstrap", type=int, required=False, default=0, \
										help="Number of bootstrapping")
parser.add_argument("--lower", type=float, required=False, default=0, \
										help="Lower bound to discard short tracts (cM) when computing m")

args = parser.parse_args()
Nboots = args.bootstrap
cutoff = args.lower
fout = open(args.output+".txt", 'w')

fseg=pd.read_table(args.input, sep='\t',names=['Start', 'End', 'Anc', 'Hap', 'Chrom'])
fseg=fseg.astype({'Start':'float', 'End':'float'})
fseg=fseg.dropna(axis=0,how='any')
Hap_all = list(fseg.groupby('Hap'))
Nhap = len(Hap_all)
Hap_Index_all = list(range(0, Nhap))

anc_type=list(sorted(set(fseg['Anc'])))
Labellist = ['A', 'B', 'C', 'D']
anc_type_dict = dict(zip(Labellist, anc_type))

best_model = None  

if len(anc_type) == 3:
	all_hapNum_dict=core.get_HapNum_3Anc(Nhap,Hap_all,anc_type_dict)
	all_m_dict, all_SN_dict, chrL = core.get_hapmSN_3Anc(Nhap, Hap_all, anc_type_dict, cutoff)
	m = core.getSumM_3Anc(all_m_dict,Hap_Index_all)
	best_model, t_values = asd3.out(m,all_hapNum_dict,anc_type_dict,fout)

elif len(anc_type) == 4:
	all_hapNum_dict=core.get_HapNum_4Anc(Nhap,Hap_all,anc_type_dict)
	all_m_dict, all_SN_dict, chrL = core.get_hapmSN_4Anc(Nhap, Hap_all, anc_type_dict, cutoff)
	m = core.getSumM_4Anc(all_m_dict,Hap_Index_all)
	Num_dict = core.getSumNum(all_hapNum_dict,Hap_Index_all)
	if args.mode == "asd3":
		best_model, results_d, results_p = asd3to4.out(m,all_hapNum_dict,Nhap,anc_type_dict,fout)
	
	elif args.mode == "asd4":
		infer_HASA, edge_info = SAHA.infer_HASA(Num_dict,m)
		##### Propagate an unresolved HA/SA diagnostic instead of treating it as SA.
		if selection.is_unresolved(infer_HASA):
			best_model = infer_HASA
			fout.write(f"{'4Anc infer: HA/SA diagnostic'}\n")
			##### Print only the concise error message for unresolved inference.
			fout.write(f"{best_model}\n")
		elif infer_HASA == "HA model":
			best_model, t_values = asd4.out(m,Nhap,all_hapNum_dict,anc_type_dict,fout)	
		else:
			best_model, results_d, results_p = asd3to4.out(m,all_hapNum_dict,Nhap,anc_type_dict,fout)

##### Bootstrap support is not defined when the original model is unresolved.
if Nboots > 0 and best_model is not None and not selection.is_unresolved(best_model):
	mode = args.mode if len(anc_type) == 4 else "asd3"
	support_count, model_count = bootstrap.bootstrapping(
		Nboots, Hap_Index_all, Nhap, len(anc_type), mode,
		all_hapNum_dict, all_m_dict, anc_type_dict, best_model
	)
	bootstrap.write_bootstrap_results(
		fout, best_model, support_count, Nboots, model_count
	)

fout.close()
