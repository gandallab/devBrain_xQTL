
# chr22 checks, streaming: (a) control genotypes identical to v1 QTL VCF; (b) fill-in ALT AF >= 0.5; (c) counts
import subprocess, numpy as np, pandas as pd
W='/scr1/users/gandalm/wen_fillin'; E='/scr1/users/gandalm/envs/pncqc/bin'
G='/mnt/isilon/gandal_lab/globus/hoffman2_cindywen/isoform_twas/genotype/all_data/isec_R2_greater_than_3/ancestry'
V1={'mixed':G+'/filtered.hg19.sorted.vcf.gz','eur':G+'/eur/filtered.hg19.sorted.vcf.gz','amr':G+'/amr/filtered.hg19.sorted.vcf.gz','afr':G+'/afr/filtered.hg19.sorted.vcf.gz'}
DM={'0/0':0,'0|0':0,'0/1':1,'1/0':1,'0|1':1,'1|0':1,'1/1':2,'1|1':2,'./.':-9,'.':-9}
def samples(v): return subprocess.run([E+'/bcftools','query','-l',v],capture_output=True,text=True,check=True).stdout.split()
def stream(v,S,extra=[]):
    p=subprocess.Popen([E+'/bcftools','query']+extra+['-s',','.join(S),'-f','%POS\t%REF\t%ALT[\t%GT]\n',v],stdout=subprocess.PIPE,text=True,bufsize=1<<20)
    for l in p.stdout:
        x=l.rstrip('\n').split('\t'); yield int(x[0]),x[1],x[2],np.fromiter((DM[t] for t in x[3:]),dtype=np.int8)
rows=[]
for g in V1:
    cv=f'{W}/genotypes/vcf/{g}/chr22.control.vcf.gz'; S=samples(cv)
    pos=f'{W}/genotypes/vcf/{g}/chr22.control.pos'
    subprocess.run(f"{E}/bcftools query -f '22\\t%POS\\n' {cv} > {pos}",shell=True,check=True)
    a=stream(cv,S); b=stream(V1[g],S,['-R',pos])
    n=same=diff=miss=0; nb=None
    bcur=next(b,None)
    for pa,ra,aa,ga in a:
        n+=1
        while bcur is not None and bcur[0]<pa:
            bcur=next(b,None)
        # collect all v1 records at this position
        cand=[]
        while bcur is not None and bcur[0]==pa:
            cand.append(bcur); bcur=next(b,None)
        hit=[c for c in cand if (c[1],c[2])==(ra,aa)]
        if not hit: miss+=1
        elif (hit[0][3]==ga).all(): same+=1
        else: diff+=1
        # push back nothing: positions are unique in the control set
    fv=f'{W}/genotypes/vcf/{g}/chr22.fillin.vcf.gz'
    afs=np.array([gg[gg>=0].mean()/2 for _,_,_,gg in stream(fv,samples(fv))])
    rows.append(dict(group=g,n_samples=len(S),control_sites=n,control_found_in_v1=n-miss,control_gt_identical=same,control_gt_differ=diff,
        fillin_sites=len(afs),fillin_min_alt_af=float(afs.min()),fillin_n_alt_af_lt_0p5=int((afs<0.5).sum())))
    print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv(f'{W}/genotypes/vcf/chr22_checks.tsv',sep='\t',index=False)
