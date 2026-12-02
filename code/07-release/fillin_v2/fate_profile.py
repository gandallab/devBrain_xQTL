
import pandas as pd, sys
f=pd.read_csv('/scr1/users/gandalm/wen_xqtl_audit/genotypes/s3/chr22.fate.tsv.gz',sep='\t',dtype=str)
print(f.shape)
for c in ['strand','snv','palin','hg19_ref_mismatch','st_mixed','st_eur','st_amr','st_afr']:
    print(c, f[c].value_counts(dropna=False).head(12).to_dict())
print('pos37==0', (f.pos37=='0').sum(), 'R2 min', pd.to_numeric(f.R2).min())
print(f[f.pos37!='0'].head(3).T.to_string())
print(pd.crosstab(f.st_mixed, f.hg19_ref_mismatch))
