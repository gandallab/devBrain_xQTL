"""Match the installed GRCh38 annotations to the actual dosage files in order."""
from pathlib import Path
import os
import pgenlib
import numpy as np
import pandas as pd
from build import check,read

release = Path(os.environ["R"])
sets = ["mixed","eur","amr","afr"]
gs = sets[int(os.environ["SLURM_ARRAY_TASK_ID"])-1]
d = Path("variants")/gs/"lookup"
d.mkdir(parents=True)
columns = ["variant_id","rsid","pos_hg19","chr","pos_hg38","ref","alt","effect_allele","other_allele"]
lookup = read(release/f"02-annotation/variants_{gs}.tsv.gz",usecols=columns,dtype=str,iterator=True)
samples = None
count = 0
for c in range(1,23):
    base=release/"00_restricted/genotypes"/gs/f"chr{c}"
    sv=pd.Index(read(base.with_suffix(".psam"),dtype=str)["#IID"])
    if samples is None:
        samples=sv
    check(sv.equals(samples) and sv.is_unique,"genotype sample order")
    var=base.with_suffix(".pvar")
    skip=0
    with var.open() as f:
        for line in f:
            if not line.startswith("##"):
                break
            skip+=1
    v=read(var,dtype=str,skiprows=skip)
    a=lookup.get_chunk(len(v)).reset_index(drop=True)
    ids=v["#CHROM"]+":"+v.POS+":"+v.REF+":"+v.ALT
    check((v["#CHROM"]==f"chr{c}").all() and v.ID.is_unique and v.ID.equals(ids)
          and v.POS.astype(int).is_monotonic_increasing and not v.ALT.str.contains(",").any(),"genotype keys")
    check(a.variant_id.equals(ids) and a.pos_hg38.equals(v.POS) and a.chr.eq(str(c)).all()
          and a.ref.equals(v.REF) and a.alt.equals(v.ALT) and a.effect_allele.equals(v.ALT)
          and a.other_allele.equals(v.REF),"annotation or effect allele")
    with pgenlib.PgenReader(bytes(base.with_suffix(".pgen"))) as pgen:
        check(pgen.get_variant_ct()==len(v) and pgen.get_raw_sample_ct()==len(sv),"dosage dimensions")
        probe=np.empty(len(sv),dtype=np.float32)
        for j in [0,len(v)//2,len(v)-1]:
            pgen.read_dosages(j,probe)
            check(np.isfinite(probe).all() and (probe>=0).all() and (probe<=2).all(),"invalid dosage")
    a[["variant_id","rsid","pos_hg19"]].to_parquet(d/f"chr{c}.parquet",index=False)
    count+=len(v)
    print(gs,c,"variants aligned",len(v))
try:
    check(lookup.get_chunk(1).empty, "unmatched annotation rows")
except StopIteration:
    pass
print(gs,"complete",count)
