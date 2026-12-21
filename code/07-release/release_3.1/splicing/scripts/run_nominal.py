"""tensorQTL cis nominal for one Release 3.0 panel, one chromosome at a time (resumable via done markers).
usage: run_nominal.py <panel> <outdir> [chroms, default 1-22]"""
import sys, os, time, json, numpy as np, pandas as pd, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tq_common import read_cov, read_samples, read_bed_sorted
from tensorqtl import pgen, cis
S = os.environ['A']; M = os.environ['R']+'/00_restricted'
panel, out = sys.argv[1], sys.argv[2]
chroms = sys.argv[3].split(',') if len(sys.argv) > 3 else [str(i) for i in range(1, 23)]
man = pd.read_csv(f'{S}/inputs/manifest_r3.tsv', sep='\t').set_index('panel')
gs = man.loc[panel, 'genotype_set']
inp = f'{S}/inputs/{panel}'
os.makedirs(out, exist_ok=True)
samples = read_samples(f'{inp}/samples.txt')
cov = read_cov(f'{inp}/covariates.tsv').loc[samples]
ph_all, pos_all = read_bed_sorted(f'{inp}/pheno.bed.gz')
print(f'{panel}: n={len(samples)} cov={cov.shape[1]} features={ph_all.shape[0]} gpu={torch.cuda.get_device_name(0) if torch.cuda.is_available() else "none"}', flush=True)
for C in chroms:
    done = f'{out}/chr{C}.done'
    if os.path.exists(done): continue
    t0 = time.time()
    k = pos_all['chr'] == f'chr{C}'
    if k.sum() == 0:
        json.dump(dict(chr=C, features=0, pairs=0), open(done, 'w')); continue
    ph, pos = ph_all.loc[k.values, samples], pos_all[k.values]
    pgr = pgen.PgenReader(f'{M}/genotypes/{gs}/chr{C}', select_samples=samples)
    gdf = pgr.load_dosages(); vdf = pgr.variant_df
    if not isinstance(gdf, pd.DataFrame):
        gdf = pd.DataFrame(gdf, index=vdf.index, columns=pgr.sample_ids)
    gdf = gdf[samples]
    assert np.isfinite(gdf.values).all() and (gdf.values.min() >= 0 and gdf.values.max() <= 2) and not np.allclose(gdf.values, gdf.values.round())
    CH = int(os.environ.get('TQ_CHUNK', '1500'))
    npairs = nnan = 0
    for k0 in range(0, ph.shape[0], CH):
        pre = f'{panel}.part{k0 // CH:03d}'
        pq = f'{out}/{pre}.cis_qtl_pairs.chr{C}.parquet'
        if not os.path.exists(pq + '.ok'):
            cis.map_nominal(gdf, vdf, ph.iloc[k0:k0 + CH], pos.iloc[k0:k0 + CH], pre, covariates_df=cov,
                            maf_threshold=0.01, window=1000000, output_dir=out, write_top=False, verbose=False)
            open(pq + '.ok', 'w').close()
        d = pd.read_parquet(pq, columns=['slope'])
        npairs += len(d); nnan += int(d['slope'].isna().sum())
    rec = dict(chr=C, features=int(ph.shape[0]), variants=int(gdf.shape[0]), pairs=npairs,
               nan_slope=nnan, seconds=round(time.time() - t0, 1))
    json.dump(rec, open(done, 'w')); print(rec, flush=True)
    del gdf; torch.cuda.empty_cache()
