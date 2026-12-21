"""Read-only follow-up for the installed release. Emits aggregate evidence only."""
import csv
import hashlib
import json
import os
from pathlib import Path

P=Path(os.environ["WEN_ROOT"])
D=P/'release-3.1-GRCh38'
R=P/'release-3.0-GRCh38'
C=Path(os.environ["WEN_CANDIDATE"])
INDEX_SHA256='5752f52e841f3ad5f5ad8547f8e6f4c794aa6f9bb8ab6c693ef52d570bcfc659'

def require(test,tag):
    if not test:
        raise RuntimeError(tag)

def values(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def hashes(path):
    lines=[x.split(None,1) for x in path.read_text().splitlines()]
    out={name:h for h,name in lines}
    require(len(lines)==len(out),path)
    return out

def check_inventory(root):
    index=root/'MANIFEST/index.sha256'
    require(sha(index)==INDEX_SHA256,'Release 3.1 inventory index changed')
    indexes=hashes(index)
    require(set(indexes)=={'SHA256SUMS','MD5SUMS.txt','FILES.tsv'} and all(sha(root/p)==h for p,h in indexes.items()),'Index digests')
    return indexes

def check_metadata(root,dest,data):
    # Read the small reports and supporting records before using their contents.
    # The separate full checksum command also reads the 532 scientific data files.
    metadata=dest.keys()-data
    require(len(metadata)==81,'Release metadata coverage')
    for rel in sorted(metadata):
        require(sha(root/rel)==dest[rel],f'Changed metadata: {rel}')
    return len(metadata)

def verify():
    require(D.resolve()==D and D.is_dir(),'Location')
    indexes=check_inventory(D)
    require(sha(R/'MD5SUMS.txt')=='69adba3930b2b39f40a8fd3a6f5ea39e09d955b8729e15eba8673fd2223a4568' and
            sha(C/'SHA256SUMS')=='e034fb097a8d2749ad9a130b6adf155669400def2e5fd2241890714f30baf112','Sources')
    r3=hashes(R/'MD5SUMS.txt')
    c=hashes(C/'SHA256SUMS')
    md=hashes(D/'MD5SUMS.txt')
    dest=hashes(D/'SHA256SUMS')
    files=values(D/'FILES.tsv')
    require(len(md)==len(dest)==len(files) and {f['path']:f['md5'] for f in files}==md and md.keys()==dest.keys(),'Payload manifest')
    expected=set(indexes)|set(dest)|{'MANIFEST/index.sha256'}
    actual=set()
    dirs=0
    for fp in [D,*D.rglob('*')]:
        require(not fp.is_symlink() and fp.group()=='gandal_lab' and fp.stat().st_mode&0o047==0o040,'Access or symlink')
        if fp.is_dir():
            dirs+=1
        else:
            require(fp.is_file() and fp.stat().st_nlink==1,'Data must be independent')
            actual.add(str(fp.relative_to(D)))
    require(expected==actual,'Unexpected inventory')
    require(all((D/f['path']).stat().st_size==int(f['bytes']) and f['description'] for f in files),'File size or description')
    splicing={k for k in r3 if k[:2] in ['00','01','04'] and 'sqtl_' in k}
    cut={f'thresholds/sqtl_{n}.{t}.cutoffs.tsv.gz' for n in 'mixed eur amr afr tri1 tri2 female male'.split() for t in ['feature','group']}
    historical={k for k in r3 if k[:2] in ['00','01','02','03','04'] and k not in splicing and k!='02-annotation/panels.tsv'}
    require(len(splicing)==72 and len(historical)==444 and len(cut)==16,'Source partition')
    metadata_count=check_metadata(D,dest,historical|splicing|cut)
    require(all(md[k]==r3[k] for k in historical),'Inconsistent historical copies')
    require(all(dest[k]==c[k] for k in splicing|cut),'Inconsistent corrected copies')
    require(all(md[k]!=r3[k] for k in splicing if not k.endswith('/samples.txt')),'Stale splicing file')
    require(all(md[k]==r3[k] for k in splicing if k.endswith('/samples.txt')),'Donor lists')
    p3=values(R/'02-annotation/panels.tsv')
    p31=values(D/'02-annotation/panels.tsv')
    require(len(p31)==len(p3)==22 and [a['panel'] for a in p3]==[a['panel'] for a in p31],'Panel list')
    require([a for a in p3 if a['qtl']!='sqtl']==[a for a in p31 if a['qtl']!='sqtl'],'Unchanged panel rows')
    require(sha(D/'02-annotation/panels.tsv')=='ddb649609968f4c9ddf7249f9566f452b0f9b01c20f599aca4a7f0a0d6fd7e41','Metadata')
    checks=values(D/'docs/validation/installed_checks.tsv')
    require(len(checks)==22 and all(int(x['tabix_leads'])==22 for x in checks),'Queries')
    for k in ['README.md','CHANGELOG.md']:
        require('release-3.1-GRCh38/README.md' in (P/k).read_text()[:900],'Parent documentation')
    for fp,h in [('README','b2f85c776d8bfbc8e96da42307f7a0e85a695431c264f08169197053744f7c85'),('CHANGELOG','9180d8401c6aad4f80dea6b257fc5dc5dbf4c8445217c6c5f2b1ccf93034b6fb')]:
        require(sha(D/f'MANIFEST/parent_{fp}.before_3.1.md')==h,'Parent backup')
    return dict(directory=str(D),panels=len(p31),corrected_panels=sum(a['qtl']=='sqtl' for a in p31),
                inherited_files=len(historical),splicing_files=len(splicing|cut),converted_cutoffs=len(cut),directories=dirs,
                indexed_files=len(md),files=len(actual),indexed_bytes=sum(int(i['bytes']) for i in files),
                row_total_from_num_var=sum(int(x['row_total_from_num_var']) for x in checks),query_count=sum(int(x['tabix_leads']) for x in checks),
                metadata_files_hashed=metadata_count,verified_index_sha256=INDEX_SHA256,postinstall_checks='PASS')

if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
