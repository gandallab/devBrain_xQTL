"""Require every panel's serialized inputs to reproduce the corrected pilot before genome-wide mapping."""
import sys, os, gzip, hashlib, json
from pathlib import Path
from io import BytesIO
import numpy as np
import pandas as pd
from build import read,check

root,release,pilot=[Path(os.environ[k]) for k in ("A","R","D")]
sys.path.insert(0,str(root/"scripts"))
sys.path.insert(0,str(pilot/"code/archive"))
from tq_common import read_cov,read_samples
from scan import dosage_matrix,scan
import torch, tensorqtl
from tensorqtl import post
from importlib.metadata import version

panels=["sqtl_"+s for s in "mixed eur amr afr tri1 tri2 female male".split()]
def verify(p,group):
    folder=root/"inputs"/p
    samples=read_samples(folder/"samples.txt")
    cov=read_cov(folder/"covariates.tsv")
    # Stream only chr22 rows. The production BED itself is read, not reconstructed here.
    with gzip.open(folder/"pheno.bed.gz","rb") as handle:
        header=handle.readline()
        text=b"".join(line for line in handle if line.startswith(b"chr22\t"))
    bed=read(BytesIO(header+text),index_col=3)
    ref=read(pilot/f"primary/introns/{p}.tsv.gz",index_col=0)
    check(bed.index.is_unique and set(bed.index)==set(ref.index) and
          list(bed.columns[3:])==list(cov.index)==samples,"BED order")
    bed=bed.loc[ref.index]
    names,pos,ids,raw=dosage_matrix(release/"00_restricted/genotypes"/group/"chr22")
    idx=ids.get_indexer(samples)
    leads=names.get_indexer(ref.variant_id)
    check((idx>=0).all() and (leads>=0).all(),"missing keys")
    at=bed.end.to_numpy(int)
    # The archived pilot has the historical allele key. Distances are recorded
    # in the hash-verified release permutation table, not the pilot summary.
    pm=read(release/"04-qtl-results"/p/(p+".feature.cis_perm.tsv.gz"),
            usecols=["phenotype_id","variant_id","start_distance"],index_col="phenotype_id")
    check(pm.index.is_unique and pm.index[pm.variant_id.str.startswith("chr22:")].sort_values().equals(
          ref.index.sort_values()),"release introns")
    pm=pm.loc[ref.index]
    check(pm.variant_id.equals(ref.variant_id) and (np.diff(at)>=0).all()
          and np.array_equal(pos[leads]-at,pm.start_distance.to_numpy(int)),"coordinates")
    out,_,_=scan(np.ascontiguousarray(raw[:,idx]),bed[samples].to_numpy(float),
                 cov.to_numpy(float).T,pos,at,leads,names)
    out.index=ref.index
    db=float(abs(out.beta-ref.corrected_beta).max())
    dp=float(abs(np.log10(out.min_p/ref.corrected_min_p)).max())
    check((out.tests==ref.corrected_tests).all() and (out.lead==ref.corrected_lead).all()
          and db<1e-7 and dp<1e-6 and
          ((out.min_p<ref.pval_nominal_threshold)==(ref.corrected_min_p<ref.pval_nominal_threshold)).all(),
          "chr22 corrected pilot replay")
    print("pilot matches",p,len(ref),int(out.tests.sum()),db,dp)
    return dict(panel=p,introns=len(ref),pairs=int(out.tests.sum()),max_beta_error=db,max_logp_error=dp)

check(tensorqtl.__version__=="1.0.10","tensorQTL version")
versions={k:version(k) for k in ("numpy","pandas","scipy","torch","pyarrow","tensorqtl","pgenlib","rpy2")}
(Path("checks")/"versions.json").write_text(json.dumps(versions,indent=2)+"\n")
man=pd.concat([read(root/f"inputs/{p}/manifest_row.tsv") for p in panels],ignore_index=True)
ref=read(release/"02-annotation/panels.tsv",index_col="panel").loc[panels]
check(list(man.panel)==panels and list(man.genotype_set)==list(ref.genotype_set)
      and np.array_equal(man.n_r3,ref.N) and np.array_equal(man.n_hcp,ref.n_hcp)
      and np.array_equal(man.features_r3,ref.features_in_bed),"panel manifest")
check(hashlib.sha256((pilot/"code/archive/scan.py").read_bytes()).hexdigest()==
      "83606930f2d6eab1f8503b349a87a425ae2fdb34785aac64f50409c62b3739ae","pilot code")
rows=[verify(p,g) for p,g in zip(panels,man.genotype_set)]
check(sum(r["introns"] for r in rows)==52376 and sum(r["pairs"] for r in rows)==338477250,"pilot totals")
pd.DataFrame(rows).to_csv("checks/chr22.tsv",sep="\t",index=False)
man.to_csv("inputs/manifest_r3.tsv",sep="\t",index=False)
print("All eight panels verified")
