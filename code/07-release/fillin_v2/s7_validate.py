
import sys, subprocess, numpy as np, pandas as pd
from scipy.stats import norm
q,p,D=sys.argv[1],sys.argv[2],int(sys.argv[3]); W='/scr1/users/gandalm/wen_fillin'; B=f'{W}/v2build/{q}_{p}'; E='/scr1/users/gandalm/envs/pncqc/bin'
REL='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'; V2=f'{REL}/_staging_v2/01-coloc-ready/{q}_{p}.GRCh38.tsv.gz'
v=pd.read_csv(f'{B}/val_chr.tsv',sep='\t',header=None,names=['chr','v1_rows_in_v2','fillin_rows','pos_with_both','bad_origin','v1_rows_original','md5_v2_v1rows','md5_v1_input','v1_dups_removed'])
cnt=pd.read_csv(f'{B}/counts.tsv',sep='\t',header=None,names=['q','p','chr','v1w','fw','dups']).set_index('chr')
v['v1_dups_removed']=v.chr.map(cnt.dups)
led=pd.read_csv(f'{W}/nominal/run_ledger_rows.tsv',sep='\t'); led=led[(led.qtl==q)&(led.panel==p)].set_index('chr').pairs
v['fillin_expected']=v.chr.map(led)
fs=pd.read_csv(f'{B}/fill_sample.tsv',sep='\t',header=None,dtype=str)
fs.columns=['chrom','pos','snp','effect_allele','other_allele','feature_id','gene_symbol','ensg','modality','beta','se','z','p_value','maf','n','dataset','variant_id','rsid','pos_hg19','tss_dist','coloc_usable','origin']
al=fs.snp.str.split(':',expand=True)
reg='\n'.join(f'chr{c}:{x}-{x}' for c,x in zip(fs.chrom,fs.pos))+'\n'; open(f'{B}/regions.txt','w').write(reg)
fa=subprocess.run(f'{E}/samtools faidx -r {B}/regions.txt /mnt/isilon/gandal_lab/shared/ref/UCSC/hg38.fa',shell=True,capture_output=True,text=True,check=True).stdout.split('\n')
bases=[l.upper() for l in fa if l and not l.startswith('>')]
b=pd.to_numeric(fs.beta); pv=pd.to_numeric(fs.p_value); z=pd.to_numeric(fs.z,errors='coerce'); se=pd.to_numeric(fs.se,errors='coerce')
zexp=np.sign(b)*norm.isf(pv/2)
res=dict(qtl=q,panel=p,
 v2_rows=int(v.v1_rows_in_v2.sum()+v.fillin_rows.sum()), v1_rows_in_v2=int(v.v1_rows_in_v2.sum()), fillin_rows=int(v.fillin_rows.sum()),
 v1_rows_original=int(v.v1_rows_original.sum()), v1_exact_duplicates_removed=int(v.v1_dups_removed.sum()),
 v1_count_ok=bool(((v.v1_rows_in_v2+v.v1_dups_removed)==v.v1_rows_original).all()),
 v1_md5_ok_chr=int((v.md5_v2_v1rows==v.md5_v1_input).sum()),
 fillin_count_ok=bool((v.fillin_rows==v.fillin_expected).all()), positions_with_both_origins=int(v.pos_with_both.sum()), bad_origin=int(v.bad_origin.sum()),
 sample_rows=len(fs), sample_effect_is_alt=float((fs.effect_allele==al[3]).mean()), sample_other_is_ref=float((fs.other_allele==al[2]).mean()),
 sample_ref_eq_hg38=float(np.mean([a==b_ for a,b_ in zip(al[2],bases)])) if len(bases)==len(fs) else np.nan,
 sample_z_max_rel_err=float(np.nanmax(np.abs(z-zexp)/np.maximum(np.abs(zexp),1e-6))),
 sample_se_max_rel_err=float(np.nanmax(np.abs(se-np.abs(b/zexp))/np.abs(b/zexp))),
 sample_maf_max=float(pd.to_numeric(fs.maf).max()), sample_coloc_usable_true=float((fs.coloc_usable=='TRUE').mean()),
 sample_rsid_present=float((fs.rsid.fillna('')!='').mean()))
res['all_checks_pass']=bool(res['v1_count_ok'] and res['v1_md5_ok_chr']==22 and res['fillin_count_ok'] and res['positions_with_both_origins']==0 and res['bad_origin']==0
   and res['sample_effect_is_alt']==1 and res['sample_ref_eq_hg38']==1 and res['sample_z_max_rel_err']<1e-3 and res['sample_maf_max']<=0.5)
pd.DataFrame([res]).to_csv(f'{B}/table_validation_v2.tsv',sep='\t',index=False); v.to_csv(f'{B}/table_validation_v2_by_chr.tsv',sep='\t',index=False)
print(pd.DataFrame([res]).T.to_string())
