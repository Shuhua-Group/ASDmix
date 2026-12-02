import numpy as np

def get_HapNum_3Anc(Nhap, Hap_all, anc_type_dict):
	hapNum_dict = {}
	for i in range(Nhap):
		haps = Hap_all[i][1]
		n_AB = n_AC = n_BC = 0
		for index in range(0, len(haps)-1):
			if haps.iloc[index,4] == haps.iloc[index+1, 4]:
				if haps.iloc[index,2]==anc_type_dict['A']:
					if haps.iloc[index+1,2]==anc_type_dict['B']:
						n_AB+=1
					elif haps.iloc[index+1,2]==anc_type_dict['C']:
						n_AC+=1
				if haps.iloc[index+1,2]==anc_type_dict['A']:
					if haps.iloc[index,2]==anc_type_dict['B']:
						n_AB+=1
					elif haps.iloc[index,2]==anc_type_dict['C']:
						n_AC+=1
				if haps.iloc[index,2]==anc_type_dict['C']:
					if haps.iloc[index+1,2]==anc_type_dict['B']:
						n_BC+=1
				if haps.iloc[index+1,2]==anc_type_dict['C']:
					if haps.iloc[index,2]==anc_type_dict['B']:
						n_BC+=1
				
		hapNum = [n_AB/2, n_AC/2, n_BC/2]
		hapNum_dict[i] = hapNum	
	
	return hapNum_dict

def get_hapmSN_3Anc(Nhap, Hap_all, anc_type_dict, cutoff=0):
	m_dict = {}
	SN_dict = {}
	for i in range(Nhap):
		haps = Hap_all[i][1]
		ASum, BSum, CSum = 0, 0, 0
		ANum, BNum, CNum = 0, 0, 0

		a1 = haps[haps['Anc'] == anc_type_dict['A']]
		a2 = (a1['End'] - a1['Start']).tolist()
		for k in range(len(a2)):
			if a2[k] > cutoff:
				ASum += a2[k] - cutoff
				ANum += 1

		b1 = haps[haps['Anc'] == anc_type_dict['B']]
		b2 = (b1['End'] - b1['Start']).tolist()
		for k in range(len(b2)):
			if b2[k] > cutoff:
				BSum += b2[k] - cutoff
				BNum += 1

		c1 = haps[haps['Anc'] == anc_type_dict['C']]
		c2 = (c1['End'] - c1['Start']).tolist()
		for k in range(len(c2)):
			if c2[k] > cutoff:
				CSum += c2[k] - cutoff
				CNum += 1

		sA = ASum + cutoff * ANum
		sB = BSum + cutoff * BNum
		sC = CSum + cutoff * CNum
		L = sA + sB + sC
		mA, mB, mC = sA / L, sB / L, sC / L

		m_dict[i] = [mA, mB, mC]
		SN_dict[i] = [[ASum, ANum], [BSum, BNum], [CSum, CNum]]

	return m_dict, SN_dict, L

def getSumM_3Anc(all_m_dict,Hap_Index):
	m = [0,0,0]
	for i in Hap_Index:
		for j in range(3):
			m[j] += all_m_dict[i][j]
	sumM = sum(m)
	for i in range(3):
		m[i] /= sumM	
	return m

def get_HapNum_4Anc(Nhap, Hap_all, anc_type_dict):
	hapNum_dict = {}
	for i in range(Nhap):
		haps = Hap_all[i][1]
		n_AB = n_AC = n_AD = n_BC = n_BD = n_CD = 0
		for index in range(0, len(haps)-1):
			if haps.iloc[index,4] == haps.iloc[index+1, 4]:
				if haps.iloc[index,2]==anc_type_dict['A']:
					if haps.iloc[index+1,2]==anc_type_dict['B']:
						n_AB+=1
					elif haps.iloc[index+1,2]==anc_type_dict['C']:
						n_AC+=1
					elif haps.iloc[index+1,2]==anc_type_dict['D']:
						n_AD+=1
				if haps.iloc[index+1,2]==anc_type_dict['A']:
					if haps.iloc[index,2]==anc_type_dict['B']:
						n_AB+=1
					elif haps.iloc[index,2]==anc_type_dict['C']:
						n_AC+=1
					elif haps.iloc[index,2]==anc_type_dict['D']:
						n_AD+=1
				if haps.iloc[index,2]==anc_type_dict['C']:
					if haps.iloc[index+1,2]==anc_type_dict['B']:
						n_BC+=1
					elif haps.iloc[index+1,2]==anc_type_dict['D']:
						n_CD+=1
				if haps.iloc[index+1,2]==anc_type_dict['C']:
					if haps.iloc[index,2]==anc_type_dict['B']:
						n_BC+=1
					elif haps.iloc[index,2]==anc_type_dict['D']:
						n_CD+=1
				if haps.iloc[index,2]==anc_type_dict['B']:
					if haps.iloc[index+1,2]==anc_type_dict['D']:
						n_BD+=1
				if haps.iloc[index,2]==anc_type_dict['D']:
					if haps.iloc[index+1,2]==anc_type_dict['B']:
						n_BD+=1
		hapNum = [n_AB/2, n_AC/2, n_AD/2, n_BC/2, n_BD/2, n_CD/2]
		hapNum_dict[i] = hapNum	
	
	return hapNum_dict

def get_hapmSN_4Anc(Nhap, Hap_all, anc_type_dict, cutoff=0):
	m_dict = {}
	SN_dict = {}
	for i in range(Nhap):
		haps = Hap_all[i][1]
		ASum, BSum, CSum, DSum = 0, 0, 0, 0
		ANum, BNum, CNum, DNum = 0, 0, 0, 0

		a1 = haps[haps['Anc'] == anc_type_dict['A']]
		a2 = (a1['End'] - a1['Start']).tolist()
		for k in range(len(a2)):
			if a2[k] > cutoff:
				ASum += a2[k] - cutoff
				ANum += 1

		b1 = haps[haps['Anc'] == anc_type_dict['B']]
		b2 = (b1['End'] - b1['Start']).tolist()
		for k in range(len(b2)):
			if b2[k] > cutoff:
				BSum += b2[k] - cutoff
				BNum += 1

		c1 = haps[haps['Anc'] == anc_type_dict['C']]
		c2 = (c1['End'] - c1['Start']).tolist()
		for k in range(len(c2)):
			if c2[k] > cutoff:
				CSum += c2[k] - cutoff
				CNum += 1

		d1 = haps[haps['Anc'] == anc_type_dict['D']]
		d2 = (d1['End'] - d1['Start']).tolist()
		for k in range(len(d2)):
			if d2[k] > cutoff:
				DSum += d2[k] - cutoff
				DNum += 1

		sA = ASum + cutoff * ANum
		sB = BSum + cutoff * BNum
		sC = CSum + cutoff * CNum
		sD = DSum + cutoff * DNum
		L = sA + sB + sC + sD
		mA, mB, mC, mD = sA / L, sB / L, sC / L, sD / L

		m_dict[i] = [mA, mB, mC, mD]
		SN_dict[i] = [[ASum, ANum], [BSum, BNum], [CSum, CNum], [DSum, DNum]]

	return m_dict, SN_dict, L

def getSumM_4Anc(all_m_dict,Hap_Index):
	m = [0,0,0,0]
	for i in Hap_Index:
		for j in range(4):
			m[j] += all_m_dict[i][j]
	sumM = sum(m)
	for i in range(4):
		m[i] /= sumM	
	return m

def getSumNum(all_hapNum_dict,Hap_Index):
	Num = [0,0,0,0,0,0]
	for i in Hap_Index:
		for j in range(6):
			Num[j] += all_hapNum_dict[i][j]
	return Num
