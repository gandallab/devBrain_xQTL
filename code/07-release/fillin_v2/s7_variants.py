
# v2 02-annotation/variants_<g>.tsv.gz: v1 rows (release 1.2, unchanged) + fill-in rows; origin column
import sys, numpy as np, pandas as pd
g=sys.argv[1]; W='/scr1/users/gandalm/wen_fillin'; REL='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'
OUT=f'{REL}/_staging_v2/02-annotation'; import os; os.makedirs(OUT,exist_ok=True)
UKB='/mnt/isilon/gandal_lab/shared/biobank/UKBB/derived/app104375_ld_ref_eur20k_hg38/ukb_imp_eur_unrelated_ldref_hg38.pvar'
ukb=pd.read_csv(UKB,sep='\t',comment='#',header=None,names=['chr','pos','id','ref','alt'],dtype={'chr':str},usecols=[0,1,3,4])
ukb['chr']=ukb.chr.str.replace('chr',''); ukbkeys=set(ukb.chr+':'+ukb.pos.astype(str)+':'+np.minimum(ukb.ref,ukb.alt)+':'+np.maximum(ukb.ref,ukb.alt)); del ukb
AF={'mixed':'AF654','eur':'AF_eur','amr':'AF_amr','afr':'AF_afr'}[g]
v1=pd.read_csv(f'{REL}/02-annotation/variants_{g}.tsv.gz',sep='\t',dtype=str,keep_default_na=False)
v1['origin']='v1'
fr=[]
for c in range(1,23):
    s=pd.read_csv(f'{W}/genotypes/qc/chr{c}/fillin_sites_{g}.tsv',sep='\t',dtype=str)
    rs={}
    for l in open(f'{W}/v2build/pos2rs/chr{c}.tsv'):
        k,v=l.rstrip('\n').split('\t'); rs[k]=v
    snp=str(c)+':'+s.pos38+':'+s.ref+':'+s.alt
    key=str(c)+':'+s.pos38+':'+np.minimum(s.ref,s.alt)+':'+np.maximum(s.ref,s.alt)
    fr.append(pd.DataFrame({'sid':s.id38,'snp':snp,'rsid':[rs.get(f'{c}:{p}','') for p in s.pos38],'chr':str(c),'pos_hg19':s.pos37,'pos_hg38':s.pos38,
        'ref_hg19':s.ref,'alt_hg19':s.alt,'effect_allele':s.alt,'other_allele':s.ref,'is_indel':'False','indel_alleles_inverted':'False','strand_flip_hg19_to_hg38':'False','match':'same',
        'alt_af_genotype_panel':s.alt_af_group.astype(float).round(5).astype(str),'in_ukb_ld':key.isin(ukbkeys).map({True:'True',False:'False'}),'coloc_usable':'True','origin':'fillin'}))
f=pd.concat(fr)
V=pd.concat([v1,f[v1.columns]])
V['_c']=V.chr.astype(int); V['_p']=V.pos_hg19.astype(int)
V=V.sort_values(['_c','_p'],kind='stable').drop(columns=['_c','_p'])
assert not V.sid.duplicated().any()
V.to_csv(f'{OUT}/variants_{g}.tsv.gz',sep='\t',index=False,compression={'method':'gzip','compresslevel':4})
st=dict(group=g,v1_variants=len(v1),fillin_variants=len(f),v2_variants=len(V),fillin_in_ukb_ld=int((f.in_ukb_ld=='True').sum()),fillin_with_rsid=int((f.rsid!='').sum()),
        dup_snp=int(V.snp.replace('',np.nan).dropna().duplicated().sum()))
pd.DataFrame([st]).to_csv(f'{W}/v2build/variants_{g}.check.tsv',sep='\t',index=False); print(st)
