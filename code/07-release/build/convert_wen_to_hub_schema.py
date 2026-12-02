#!/usr/bin/env python3
"""convert_wen_to_hub_schema.py (v2, pyarrow) - Wen et al. 2024 fetal-brain nominal QTL table -> coloc-ready,
GRCh38-sorted, tabix-indexed TSV.

Output columns (union of the hub colocalization-runner trait contract and the hub fetal-brain-qtl schema):
  chrom pos snp effect_allele other_allele feature_id gene_symbol ensg modality beta se z p_value maf n dataset
  variant_id rsid pos_hg19 tss_dist coloc_usable
chrom/pos = GRCh38. snp = chrom:pos:REF:ALT (GRCh38 reference orientation).
effect_allele = the allele whose dosage the slope counts (the hg19 QTL VCF ALT), written on the GRCh38 + strand.
beta and p_value are the original FastQTL strings; z = sign(beta) * Phi^-1(1 - max(p, 1e-300)/2); se = |beta / z|
(a normal-equivalent SE, not the regression SE: with 100 residual df, as in the smallest panels, it is larger by 5%, 12%, 27%
and 68% at P = 1e-5, 1e-10, 1e-20 and 1e-40; with 600 df by < 4% up to P = 1e-20).
maf = minor-allele frequency in this panel's own QTL samples (not EAF).
coloc_usable = FALSE for indels whose REF/ALT strings were inverted by the 2022 liftover, for rows with no
finite SE, and for tables without a signed effect (sex-specific sQTL).
Usage: convert_wen_to_hub_schema.py <qtl_type> <panel> [max_rows_for_test]
"""
import sys, os, gzip, subprocess, time, numpy as np, pandas as pd
import pyarrow as pa, pyarrow.csv as pc, pyarrow.compute as pcmp
from scipy.stats import norm
q,pan=sys.argv[1],sys.argv[2]; MAXR=int(sys.argv[3]) if len(sys.argv)>3 else None
REL='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'; VW='/scr1/users/gandalm/wen_release/variants'
W=f'/scr1/users/gandalm/wen_release/coloc_ready/{q}_{pan}'+('_test' if MAXR else ''); os.makedirs(W,exist_ok=True)
ENV='/scr1/users/gandalm/envs/pncqc/bin'; BGZ=f'{ENV}/bgzip'; TBX=f'{ENV}/tabix'
P=pd.read_csv(f'{REL}/02-annotation/panels.tsv',sep='\t'); r=P[(P.qtl_type==q)&(P.panel==pan)].iloc[0]
g=r.genotype_panel; N=int(r.N); h=int(r.n_hcp); coloc_ok=bool(r.coloc_ready)
src={'eqtl':{'tri1':'eqtl/tri1/nominal/T1-all.chunks.txt.gz','tri2':'eqtl/tri2/nominal/T2-all.chunks.txt.gz'}}.get(q,{}).get(pan,
     f'{q}/{pan}/nominal/{pan}_nominal_{q}_{h}HCP_all_assoc.txt.gz')
src=f'{REL}/00-original/{src}'
t0=time.time(); log=dict(qtl=q,panel=pan,source=src.replace(REL+'/',''),N=N)
S=pa.string()
V=pc.read_csv(f'{VW}/variants_{g}.tsv.gz',parse_options=pc.ParseOptions(delimiter='\t'),
    convert_options=pc.ConvertOptions(include_columns=['sid','snp','rsid','chr','pos_hg19','pos_hg38','effect_allele','other_allele','match','coloc_usable'],
    column_types={'sid':S,'snp':S,'rsid':S,'chr':S,'pos_hg19':S,'pos_hg38':S,'effect_allele':S,'other_allele':S,'match':S,'coloc_usable':pa.bool_()}))
V=V.filter(pcmp.is_in(V['match'],pa.array(['same','swapped','lifted_chain']))).drop(['match'])
fr=pc.read_csv(f'{VW}/freq_{q}_{pan}.afreq',parse_options=pc.ParseOptions(delimiter='\t'),convert_options=pc.ConvertOptions(include_columns=['ID','ALT_FREQS']))
af=fr['ALT_FREQS'].to_numpy(); fr=pa.table({'snp':fr['ID'],'maf':pa.array(np.round(np.minimum(af,1-af),5))})
V=V.join(fr,keys='snp',join_type='left outer')
ft={'eqtl':'genes','isoqtl':'isoforms','sqtl':'introns'}[q]
F=pd.read_csv(f'{REL}/02-annotation/features_{ft}.tsv.gz',sep='\t',dtype=str,usecols=lambda c: c in ('feature_id','gene_name','gene_id'))
F['ensg']=F.feature_id if q=='eqtl' else F.gene_id
F=pa.Table.from_pandas(F[['feature_id','gene_name','ensg']].drop_duplicates('feature_id').rename(columns={'feature_id':'pid'}),preserve_index=False)
F=F.cast(pa.schema([('pid',S),('gene_name',S),('ensg',S)]))
print('loaded',V.num_rows,'variants',F.num_rows,'features',round(time.time()-t0),'s',flush=True)
noslope = (q=='sqtl' and pan in ('female','male'))
if src.endswith('chunks.txt.gz'):
    ro=pc.ReadOptions(column_names=['pid','sid','dist','npval','slope'],block_size=1<<27); po=pc.ParseOptions(delimiter=' ')
elif noslope:
    ro=pc.ReadOptions(column_names=['pid','sid','npval'],skip_rows=1,block_size=1<<27); po=pc.ParseOptions(delimiter='\t')
else:
    ro=pc.ReadOptions(column_names=['pid','sid','dist','npval','slope','fdr'],skip_rows=1,block_size=1<<27); po=pc.ParseOptions(delimiter='\t')
cols_in=['pid','sid','npval'] if noslope else ['pid','sid','dist','npval','slope']
reader=pc.open_csv(pa.input_stream(src,compression='gzip'),read_options=ro,parse_options=po,
    convert_options=pc.ConvertOptions(include_columns=cols_in,column_types={c:S for c in cols_in}))
cols=['chrom','pos','snp','effect_allele','other_allele','feature_id','gene_symbol','ensg','modality','beta','se','z','p_value','maf','n','dataset','variant_id','rsid','pos_hg19','tss_dist','coloc_usable']
wo=pc.WriteOptions(include_header=False,delimiter='\t',quoting_style='none')
fh={}; nin=nout=0; nojoin=0; nofeat=0; pzero=0; fmin={}
CH=[str(i) for i in range(1,23)]
for batch in reader:
    t=pa.Table.from_batches([batch]); nin+=t.num_rows
    j=t.join(V,keys='sid',join_type='inner'); nojoin+=t.num_rows-j.num_rows
    j=j.join(F,keys='pid',join_type='left outer'); n=j.num_rows
    p=pcmp.cast(j['npval'],pa.float64()).to_numpy(zero_copy_only=False)
    if not noslope:
        b=pcmp.cast(j['slope'],pa.float64()).to_numpy(zero_copy_only=False)
        # P below 1e-300 (FastQTL prints 0 on float underflow) would give z = inf and se = 0: clamp so the row keeps a finite,
        # conservative normal-equivalent SE; counted in build_log rows_p_zero (0 in every release table as of 2026-11-30)
        with np.errstate(divide='ignore',invalid='ignore'):
            z=np.sign(b)*norm.isf(np.clip(p,1e-300,None)/2); se=np.abs(b/z)
        fin=np.isfinite(se)&(se>0); pzero+=int((p<=0).sum())
        se_s=pa.array(np.where(fin,np.char.mod('%.6g',np.where(fin,se,0)),'NA'))
        z_s=pa.array(np.where(np.isfinite(z),np.char.mod('%.5g',np.where(np.isfinite(z),z,0)),'NA'))
        beta=j['slope']; tss=j['dist']
        usable=j['coloc_usable'].to_numpy(zero_copy_only=False)&fin
    else:
        na=pa.array(np.full(n,'NA')); se_s=z_s=beta=tss=na; usable=np.zeros(n,bool)
    if not coloc_ok: usable=np.zeros(n,bool)
    def const(v): return pa.array(np.full(n,v))
    gs=pcmp.fill_null(j['gene_name'],'NA'); en=pcmp.fill_null(j['ensg'],'NA'); nofeat+=int(pcmp.sum(pcmp.is_null(j['ensg'])).as_py() or 0)
    mafs=pcmp.fill_null(pcmp.cast(j['maf'],S),'NA')
    out=pa.table([j['chr'],j['pos_hg38'],j['snp'],j['effect_allele'],j['other_allele'],j['pid'],gs,en,const(q),beta,se_s,z_s,j['npval'],mafs,const(str(N)),
                  const(f'Wen2024_fetalbrain_{q}_{pan}'),j['sid'],pcmp.fill_null(j['rsid'],''),j['pos_hg19'],tss,pa.array(np.where(usable,'TRUE','FALSE'))],names=cols)
    # per-feature minimum p
    pid_codes=pcmp.dictionary_encode(j['pid']).combine_chunks(); codes=pid_codes.indices.to_numpy(); dic=pid_codes.dictionary.to_pylist()
    order=np.lexsort((p,codes)); first=np.ones(len(order),bool); first[1:]=codes[order][1:]!=codes[order][:-1]
    sel=order[first]; chs=out['chrom'].to_numpy(zero_copy_only=False); pss=out['pos'].to_numpy(zero_copy_only=False)
    for k_,pp,cc,ps in zip(codes[sel],p[sel],chs[sel],pss[sel]):
        pid=dic[k_]; o=fmin.get(pid)
        if o is None or pp<o[0]: fmin[pid]=(pp,cc,ps)
    chrom=out['chrom']
    for c_ in pcmp.unique(chrom).to_pylist():
        sub=out.filter(pcmp.equal(chrom,c_))
        if c_ not in fh: fh[c_]=gzip.open(f'{W}/part_chr{c_}.tsv.gz','wb',compresslevel=1)
        buf=pa.BufferOutputStream(); pc.write_csv(sub,buf,write_options=wo); fh[c_].write(buf.getvalue().to_pybytes())
    nout+=n
    if nin//20_000_000 != (nin-t.num_rows)//20_000_000 or MAXR: print('rows',nin,'out',nout,round(time.time()-t0),'s',flush=True)
    if MAXR and nin>=MAXR: break
for f in fh.values(): f.close()
OUTD=f'{REL}/01-coloc-ready' if not MAXR else W; os.makedirs(OUTD,exist_ok=True); fn=f'{OUTD}/{q}_{pan}.GRCh38.tsv.gz'
with open(f'{W}/header.tsv','w') as f: f.write('\t'.join(cols)+'\n')
subprocess.run(f'{BGZ} -c {W}/header.tsv > {W}/out.bgz',shell=True,check=True)
for c_ in CH:
    pth=f'{W}/part_chr{c_}.tsv.gz'
    if not os.path.exists(pth): continue
    subprocess.run(f"zcat {pth} | LC_ALL=C sort -t$'\\t' -k2,2n -S 4G -T {W} | {BGZ} -c >> {W}/out.bgz && rm {pth}",shell=True,check=True,executable='/bin/bash')
    print('sorted chr',c_,round(time.time()-t0),'s',flush=True)
subprocess.run(f'mv {W}/out.bgz {fn} && {TBX} -f -s 1 -b 2 -e 2 -S 1 {fn}',shell=True,check=True)
fm=pd.DataFrame([(k,)+v for k,v in fmin.items()],columns=['feature_id','min_p','chrom','pos_hg38_of_min_p'])
fm.to_csv(f'{OUTD}/feature_min_p.{q}_{pan}.tsv.gz',sep='\t',index=False)
log.update(rows_in=nin,rows_out=nout,rows_dropped_variant_not_on_GRCh38=nojoin,rows_feature_unannotated=nofeat,rows_p_zero=pzero,features=len(fm),
           coloc_usable_table=coloc_ok,bytes=os.path.getsize(fn),seconds=round(time.time()-t0))
pd.Series(log).to_csv(f'{W}/build_log.tsv',sep='\t',header=False); open(f'{W}/DONE','w').write('ok'); print(log,flush=True)
