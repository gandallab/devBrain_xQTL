
import pandas as pd, numpy as np
W='/scr1/users/gandalm/wen_fillin'
gc=pd.read_csv(f'{W}/recipe/gwas_leads_coverage_v1.tsv',sep='\t',dtype={'chrom':str})
for g in ('mixed','eur','amr','afr'):
    hit=set()
    for c in sorted(gc.chrom.unique(),key=int):
        s=pd.read_csv(f'{W}/genotypes/qc/chr{c}/fillin_sites_{g}.tsv',sep='\t',dtype=str)
        hit|=set(c+':'+s.pos37+':'+np.minimum(s.ref,s.alt)+':'+np.maximum(s.ref,s.alt))
    k=gc.chrom+':'+gc.pos.astype(str)+':'+np.minimum(gc.A1,gc.A2)+':'+np.maximum(gc.A1,gc.A2)
    gc[f'fillin_{g}']=k.isin(hit)
for g in ('mixed','eur'):
    gc[f'present_v2_{g}']=gc[f'present_{g}'].fillna(False).astype(bool)|gc[f'fillin_{g}']
gc.to_csv(f'{W}/v2build/gwas_leads_coverage_v2.tsv',sep='\t',index=False)
summ=[]
for t,d in list(gc.groupby('trait'))+[('all',gc)]:
    absent_v2=~d.present_v2_mixed
    summ.append(dict(trait=t,leads=len(d),present_v1_mixed=int(d.present_mixed.fillna(False).astype(bool).sum()),present_v2_mixed=int(d.present_v2_mixed.sum()),
        present_v1_eur=int(d.present_eur.fillna(False).astype(bool).sum()),present_v2_eur=int(d.present_v2_eur.sum()),
        absent_v2_mixed=int(absent_v2.sum()),absent_v2_with_v1_proxy_r2ge0p8=int((absent_v2&(d.n_proxies_r2ge0p8_present.fillna(0)>0)).sum()),
        absent_v2_altmajor_eur=int((absent_v2&d.altmajor_eur.fillna(False).astype(bool)).sum())))
pd.DataFrame(summ).to_csv(f'{W}/v2build/gwas_leads_coverage_v2_summary.tsv',sep='\t',index=False); print(pd.DataFrame(summ).to_string())
print(gc[~gc.present_v2_mixed][['chrom','pos','A1','A2','SNP','trait','eur_alt_af','in_1000G_EUR','altmajor_eur']].head(20).to_string())
