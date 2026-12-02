
import sys, gzip, subprocess, zlib, numpy as np, pandas as pd
q,p,g,O=sys.argv[1:5]
W='/scr1/users/gandalm/wen_fillin'; R='/mnt/isilon/gandal_lab/shared/dev-brain-bulk/wen-science-2024'; E='/scr1/users/gandalm/envs/pncqc/bin'
Q=f'{W}/genotypes/qc/chr22'
keep=lambda pid: zlib.crc32(pid.encode())%50==0
ctl=pd.read_csv(f'{Q}/control_sites_{g}.tsv',sep='\t',dtype=str); s2p37=dict(zip(ctl.id38,ctl.pos37.astype(int))); s2p38=dict(zip(ctl.id38,ctl.pos38))
new=[]
with gzip.open(f'{O}/chr22.win2e6.nominal.txt.gz','rt') as f:
    for l in f:
        x=l.split()
        if x[1] not in s2p37 or not keep(x[0]): continue
        _,st,en,_=x[0].split(':',3)
        new.append((x[0],s2p38[x[1]],s2p37[x[1]],int(st),int(en),x[3]))
N=pd.DataFrame(new,columns=['pid','pos','p37','st','en','p'])
t=f'{R}/01-coloc-ready/{q}_{p}.GRCh38.tsv.gz'
hdr=subprocess.run(f"zcat {t} | head -1",shell=True,capture_output=True,text=True).stdout.rstrip('\n').split('\t')
ix=[hdr.index(k) for k in ('feature_id','pos','p_value')]
ctlpos=set(ctl.pos38); v=set(); vp={}
pr=subprocess.Popen([E+'/tabix',t,'22'],stdout=subprocess.PIPE,text=True,bufsize=1<<20)
for l in pr.stdout:
    x=l.rstrip('\n').split('\t'); fid,pos,pv=x[ix[0]],x[ix[1]],x[ix[2]]
    if pos in ctlpos and keep(fid): v.add((fid,pos)); vp[(fid,pos)]=pv
N['in_v1']=[(a,b) in v for a,b in zip(N.pid,N.pos)]
print('v1 pairs',len(v),'new pairs (2e6 window)',len(N),'new in v1',N.in_v1.sum(),'v1 not in new',len(v-set(zip(N.pid,N.pos))))
d1=N.p37-N.st; d2=N.p37-N.en
for name,rule in [('start+-1e6',(d1.abs()<=1e6)),('[st-1e6,en+1e6]',(d1>=-1e6)&(d2<=1e6)),('[st-1e6+1,en+1e6]',(d1>-1e6)&(d2<=1e6)),('[st-1e6,en+1e6-1]',(d1>=-1e6)&(d2<1e6)),
                  ('[st+1-1e6,en+1e6] 1based',(N.p37>=N.st+1-1e6)&(N.p37<=N.en+1e6)),('[st-1e6, en+1e6+1]',(d1>=-1e6)&(d2<=1e6+1))]:
    tp=int((rule&N.in_v1).sum()); fp=int((rule&~N.in_v1).sum()); fn=int((~rule&N.in_v1).sum())
    print(f'{name:28s} rule_true={int(rule.sum())} match_v1={tp} extra={fp} missing={fn}')

for name,rule in [('[-1e6,1e6]',(d1>=-1e6)&(d1<=1e6)),('(-1e6,1e6]',(d1>-1e6)&(d1<=1e6)),('[-1e6,1e6)',(d1>=-1e6)&(d1<1e6)),('(-1e6,1e6)',(d1>-1e6)&(d1<1e6)),
                  ('[-1e6-1,1e6-1]',(d1>=-1e6-1)&(d1<=1e6-1)),('[-1e6+1,1e6+1]',(d1>=-1e6+1)&(d1<=1e6+1))]:
    tp=int((rule&N.in_v1).sum()); fp=int((rule&~N.in_v1).sum()); fn=int((~rule&N.in_v1).sum())
    print(f'{name:18s} match={tp} extra={fp} missing={fn}')
r0=(d1.abs()<=1e6)
print('mismatch rows:'); print(N[(r0!=N.in_v1)].assign(d1=d1,d2=d2).to_string())

J=N[N.in_v1]; same=np.mean([vp[(a,b)]==c for a,b,c in zip(J.pid,J.pos,J.p)])
print('p string equal on joined',same)
