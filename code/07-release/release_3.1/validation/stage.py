"""Read-only source and receipt checks shared by the Release 3.1 audits."""
from pathlib import Path
import csv, grp, hashlib, os, stat

P = Path(os.environ["WEN_ROOT"])
R = P / 'release-3.0-GRCh38'
D = P / 'release-3.1-GRCh38'
C = Path(os.environ["WEN_CANDIDATE"])
S = {f'sqtl_{x}' for x in 'mixed eur amr afr tri1 tri2 female male'.split()}
PIN = {
    R/'MD5SUMS.txt': '69adba3930b2b39f40a8fd3a6f5ea39e09d955b8729e15eba8673fd2223a4568',
    R/'FILES.tsv': 'e658ec36a6a06e38a16f1f04b10decc2ca5e1f69f61b68d66fd1f11189f19c60',
    R/'README.md': 'ee4cfec68daff9f7a58355ab43e79f03eec26a2dffdb259c64ff9b1623405360',
    R/'02-annotation/panels.tsv': '0f647b7fcf31c6f52af6ab7298739795d6ee496d9f5c577b9d20c3ac017f75c3',
    C/'SHA256SUMS': 'e034fb097a8d2749ad9a130b6adf155669400def2e5fd2241890714f30baf112',
    C/'CHECKS_COMPLETE': 'c35f1ee6801332c55a60f1f8f7e586c82e034f51fa667f74a37799b1a5245985',
    C/'mixed-precision-validation/SHA256SUMS': 'c545f4852e820b6bbf492a0c23b0b7ecfe99a2f73e4880ad54896891cccb42fe',
    C/'checks/summary.tsv': '75ce1e09efeb3d6539c92505fb10530e08badd13b8df8c0d80743d69b368add4',
}

def need(ok, msg):
    if not ok:
        raise RuntimeError(str(msg))

def sha(f):
    with f.open('rb') as h:
        return hashlib.file_digest(h,'sha256').hexdigest()

def check_pins(pins=PIN):
    for f, val in pins.items():
        need(f.resolve() == f and sha(f)==val, f'Pinned file changed: {f}')

def perms(p, directory=False):
    st=p.lstat()
    need((stat.S_ISDIR(st.st_mode) if directory else stat.S_ISREG(st.st_mode) and st.st_nlink==1)
         and st.st_gid==grp.getgrnam('gandal_lab').gr_gid and not st.st_mode & 7
         and (st.st_mode & (0o050 if directory else 0o040))==(0o050 if directory else 0o040),
         f'Access or type: {p} mode {oct(st.st_mode)} group {st.st_gid}')
    if directory:
        need(st.st_mode & stat.S_ISGID, f'Missing setgid on {p}')

def checksums(path):
    pairs=[x.split(None,1) for x in path.read_text().splitlines()]
    d={p:h for h,p in pairs}
    need(len(pairs)==len(d) and all(p==str(Path(p)) and not p.startswith('/') and '..' not in Path(p).parts for p in d), path)
    return d

def plan():
    check_pins()
    m=checksums(R/'MD5SUMS.txt')
    c=checksums(C/'SHA256SUMS')
    with (R/'FILES.tsv').open() as f:
        files=list(csv.DictReader(f,delimiter='\t'))
    need(len(files)==len(m)==746 and {r['path']:r['md5'] for r in files}==m and len(c)==194,'Source inventories')
    rep=set()
    cut=set()
    for p in S:
        rep.update(f'00_restricted/panel_inputs/{p}/{f}' for f in ('covariates.tsv','samples.txt'))
        rep.update(f'01-coloc-ready/{f}' for f in (p+'.GRCh38.tsv.gz',p+'.GRCh38.tsv.gz.tbi','feature_min_p.'+p+'.tsv.gz'))
        rep.update(f'04-qtl-results/{p}/{p}.{f}.tsv.gz' for f in
                   ('feature.cis_perm','group.cis_perm','cis_independent_qtl','susie_cs'))
        cut.update(f'thresholds/{p}.{mode}.cutoffs.tsv.gz' for mode in ('feature','group'))
        x=Path(f'00_restricted/panel_inputs/{p}/samples.txt')
        need((R/x).read_bytes()==(C/x).read_bytes(),f'Sample mismatch {p}')
    data={p for p in m if p.split('/')[0] in ('00_restricted','01-coloc-ready','02-annotation','03-twas-weights','04-qtl-results')}
    data.remove('02-annotation/panels.tsv')
    need(len(data)==516 and {p for p in data if 'sqtl_' in p}==rep and (rep|cut)<=c.keys(),'Splicing coverage')
    need({p for p in c if p.startswith(('01-coloc-ready/','04-qtl-results/','thresholds/'))}==(rep|cut)-{p for p in rep if p.startswith('00_restricted/')},'Candidate outputs')
    out={}
    for rel in sorted(data|cut):
        cand=rel in (rep | cut)
        base=C if cand else R
        f=base/rel
        need(f.is_file() and f.resolve()==f,rel)
        size=f.stat().st_size
        if not cand:
            need(size==int(next(r['bytes'] for r in files if r['path']==rel)),rel)
        out[rel]=dict(origin='candidate' if cand else '3.0', size=size, ref=(c if cand else m)[rel])
    return out

def stage_root():
    t=Path(Path('stage.path').read_text().strip())
    need(t.parent==P and t.name.startswith('.stage-3.1-') and t.resolve()==t and t.is_dir(),t)
    perms(t,True)
    return t

def fingerprint(f):
    st=f.stat()
    return [st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns,st.st_ctime_ns]

def hashes(path):
    h=hashlib.sha256()
    m=hashlib.md5()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(4<<20),b''):
            h.update(block)
            m.update(block)
    return dict(sha256=h.hexdigest(),md5=m.hexdigest())
