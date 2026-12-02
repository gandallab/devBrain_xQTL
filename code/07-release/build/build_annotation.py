#!/usr/bin/env python3
# Build Wen 2024 feature annotation tables (genes, isoforms, introns) with hg19 + hg38 coordinates.
import gzip, re, bisect, glob, os, pandas as pd
G='/mnt/isilon/gandal_lab/shared/ref/GENCODE/human/release'
REL='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'
LV='/mnt/isilon/gandal_lab/globus/hoffman2_cindywen/isoform_twas/sqtl_new/leafviz_annot'
CHAIN='/mnt/isilon/gandal_lab/globus/hoffman2_shared/refGenomes/hg19/GRCh37_to_GRCh38.chain.gz'
OUT='/scr1/users/gandalm/wen_release/annot'; os.makedirs(OUT,exist_ok=True)
att=re.compile(r'(\S+) "([^"]*)"')
def gtf(path):
    g,t=[],[]
    with gzip.open(path,'rt') as f:
        for l in f:
            if l[0]=='#': continue
            x=l.rstrip('\n').split('\t')
            if x[2] not in ('gene','transcript'): continue
            a=dict(att.findall(x[8])); c=x[0].replace('chr','')
            tss=int(x[3]) if x[6]=='+' else int(x[4])
            rec=dict(chr=c,start=int(x[3]),end=int(x[4]),strand=x[6],tss=tss,gene_id=a['gene_id'],gene_name=a.get('gene_name'),gene_type=a.get('gene_type'))
            if x[2]=='gene': g.append(rec)
            else: rec.update(transcript_id=a['transcript_id'],transcript_name=a.get('transcript_name'),transcript_type=a.get('transcript_type')); t.append(rec)
    return pd.DataFrame(g),pd.DataFrame(t)
g37,t37=gtf(f'{G}/33lift37/gencode.v33lift37.annotation.gtf.gz'); g38,t38=gtf(f'{G}/33/gencode.v33.annotation.gtf.gz')
base=lambda s: s.str.replace(r'\..*$','',regex=True)
for d in (g37,t37,g38,t38): d['gene_base']=base(d.gene_id)
for d in (t37,t38): d['tx_base']=base(d.transcript_id)
g38=g38[~g38.gene_id.str.endswith('_PAR_Y')]; t38=t38[~t38.transcript_id.str.endswith('_PAR_Y')]
g37=g37[~g37.gene_id.str.endswith('_PAR_Y')].drop_duplicates('gene_base'); t37=t37[~t37.transcript_id.str.endswith('_PAR_Y')]
# features actually tested: union of pids in every permutation table of the release
pids={'eqtl':set(),'isoqtl':set(),'sqtl':set()}
for f in glob.glob(f'{REL}/00-original/*/*/perm/*_perm_*_all_assoc.txt.gz'):
    q=f.split('/00-original/')[1].split('/')[0]
    with gzip.open(f,'rt') as fh:
        h=fh.readline().split('\t'); i=0 if h[0] in('pid','phenotype_id') else 0
        for l in fh: pids[q].add(l.split('\t',1)[0])
print({k:len(v) for k,v in pids.items()},flush=True)
# genes
gm=g37.merge(g38[['gene_base','chr','start','end','strand','tss','gene_name']].rename(columns=lambda c: c if c=='gene_base' else c+'_hg38'),on='gene_base',how='left')
genes=gm.rename(columns={'chr':'chr_hg19','start':'start_hg19','end':'end_hg19','strand':'strand','tss':'tss_hg19','gene_id':'gene_id_v33lift37'})
genes.insert(0,'feature_id',genes.gene_base); genes['tested_in_eqtl']=genes.feature_id.isin(pids['eqtl'])
genes=genes[['feature_id','gene_id_v33lift37','gene_name','gene_type','chr_hg19','start_hg19','end_hg19','strand','tss_hg19','chr_hg38','start_hg38','end_hg38','tss_hg38','tested_in_eqtl']]
genes.to_csv(f'{OUT}/features_genes.tsv.gz',sep='\t',index=False)
miss_e=pids['eqtl']-set(genes.feature_id); print('eqtl pids not in GENCODE v33lift37:',len(miss_e),list(miss_e)[:5],flush=True)
# isoforms
tm=t37.merge(t38[['tx_base','chr','start','end','tss']].rename(columns=lambda c: c if c=='tx_base' else c+'_hg38'),on='tx_base',how='left')
iso=tm.rename(columns={'transcript_id':'feature_id','chr':'chr_hg19','start':'start_hg19','end':'end_hg19','tss':'tss_hg19'})
iso['gene_id']=iso.gene_base; iso['tested_in_isoqtl']=iso.feature_id.isin(pids['isoqtl'])
iso=iso[['feature_id','transcript_name','transcript_type','gene_id','gene_name','gene_type','chr_hg19','start_hg19','end_hg19','strand','tss_hg19','chr_hg38','start_hg38','end_hg38','tss_hg38','tested_in_isoqtl']]
iso.to_csv(f'{OUT}/features_isoforms.tsv.gz',sep='\t',index=False)
miss_i=pids['isoqtl']-set(iso.feature_id); print('isoqtl pids not in GENCODE v33lift37:',len(miss_i),list(miss_i)[:5],flush=True)
# chain liftover (points)
blocks={}
with gzip.open(CHAIN,'rt') as f:
    cur=None
    for l in f:
        x=l.split()
        if not x: continue
        if x[0]=='chain':
            tn,ts=x[2],int(x[5]); qn,qstr,qs,qsize=x[7],x[9],int(x[10]),int(x[8]); cur=[tn,ts,qn,qstr,qs,qsize]; continue
        size=int(x[0]); tn,ts,qn,qstr,qs,qsize=cur
        blocks.setdefault(tn,[]).append((ts,ts+size,qn,qstr,qs,qsize))
        if len(x)==3: cur[1]=ts+size+int(x[1]); cur[4]=qs+size+int(x[2])
for k in blocks: blocks[k].sort()
starts={k:[b[0] for b in v] for k,v in blocks.items()}
def lift(c,p):  # 1-based
    v=blocks.get(c); 
    if v is None: return (None,None)
    i=bisect.bisect_right(starts[c],p-1)-1
    if i<0: return (None,None)
    ts,te,qn,qstr,qs,qsize=v[i]
    if not (ts<=p-1<te): return (None,None)
    q=qs+(p-1-ts)
    return (qn,q+1) if qstr=='+' else (qn,qsize-q)
# introns
it=pd.read_csv(f'{LV}/all.introns.tested.tsv',sep='\t',header=None,names=['feature_id','gene_id'])
sp=it.feature_id.str.split(':',expand=True); it['chr_hg19']=sp[0]; it['start_hg19']=sp[1].astype(int); it['end_hg19']=sp[2].astype(int); it['cluster']=sp[0]+':'+sp[3]
L1=[lift(c,p) for c,p in zip(it.chr_hg19,it.start_hg19)]; L2=[lift(c,p) for c,p in zip(it.chr_hg19,it.end_hg19)]
it['chr_hg38']=[a[0] if a[0]==b[0] else None for a,b in zip(L1,L2)]
# minus-strand chain blocks map start/end in reverse order: keep start <= end (release 2.1)
it['start_hg38']=[min(a[1],b[1]) if a[1] is not None and b[1] is not None else a[1] for a,b in zip(L1,L2)]
it['end_hg38']=[max(a[1],b[1]) if a[1] is not None and b[1] is not None else b[1] for a,b in zip(L1,L2)]
it['lift_ok']=it.chr_hg38.notna()&(it.start_hg38.notna())&(it.end_hg38.notna())&((it.end_hg38-it.start_hg38-(it.end_hg19-it.start_hg19)).abs()<1000)
cl=pd.read_csv(f'{LV}/leafcutter_clusters_to_genes.txt',sep='\t'); cl['cluster']=cl.clu.str.replace('^chr','',regex=True)
it=it.merge(cl[['cluster','genes','names']].rename(columns={'genes':'cluster_gene_ids_v33lift37','names':'cluster_gene_names'}),on='cluster',how='left')
it=it.merge(genes[['feature_id','gene_name','gene_type']].rename(columns={'feature_id':'gene_id'}),on='gene_id',how='left')
# introns tested in any sQTL panel but absent from all.introns.tested
extra=pids['sqtl']-set(it.feature_id); print('sqtl pids not in all.introns.tested:',len(extra),list(extra)[:5],flush=True)
it['tested_in_sqtl']=it.feature_id.isin(pids['sqtl'])
it[['feature_id','cluster','gene_id','gene_name','gene_type','cluster_gene_ids_v33lift37','cluster_gene_names','chr_hg19','start_hg19','end_hg19','chr_hg38','start_hg38','end_hg38','lift_ok','tested_in_sqtl']].to_csv(f'{OUT}/features_introns.tsv.gz',sep='\t',index=False)
print('introns',len(it),'lift_ok',int(it.lift_ok.sum()),'with gene',int(it.gene_id.notna().sum()),flush=True)
open(f'{OUT}/DONE','w').write('ok')
