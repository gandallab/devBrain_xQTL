"""Conditional (tensorQTL map_independent) for significant features of one panel.
Uses the genome-wide per-feature permutation table so the FDR-derived threshold is global; per-chromosome checkpoints.
Subsets only create checkpoints.
usage: run_finemap.py <panel> [chroms]"""
import sys, os, time, numpy as np, pandas as pd, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tq_common import AUTOSOMES, select_chromosomes, read_cov, read_samples, read_bed_sorted
from tensorqtl import pgen, cis, susie
S = os.environ['A']; M = os.environ['R']+'/00_restricted'
panel = sys.argv[1]
chroms = select_chromosomes(sys.argv[2] if len(sys.argv) > 2 else 'all')
man = pd.read_csv(f'{S}/inputs/manifest_r3.tsv', sep='\t').set_index('panel'); gs = man.loc[panel, 'genotype_set']
inp = f'{S}/inputs/{panel}'; out = os.environ.get('FM_OUT', f'{S}/finemap/{panel}'); os.makedirs(out, exist_ok=True)
perm_file = os.environ.get('PERM_FILE', f'{S}/perm/{panel}/{panel}.feature.cis_perm.tsv.gz')
samples = read_samples(f'{inp}/samples.txt')
cov = read_cov(f'{inp}/covariates.tsv').loc[samples]
ph_all, pos_all = read_bed_sorted(f'{inp}/pheno.bed.gz'); ph_all = ph_all[samples]
cis_df = pd.read_csv(perm_file, sep='\t', index_col=0)
sig = cis_df.index[cis_df['qval'] < 0.05]
print(f'{panel}: {len(sig)} significant features of {len(cis_df)}', flush=True)
for C in chroms:
    fi, fs = f'{out}/independent.chr{C}.parquet', f'{out}/susie.chr{C}.parquet'
    if os.path.exists(fi): continue
    t0 = time.time()
    k = (pos_all['chr'] == f'chr{C}').values & ph_all.index.isin(sig)
    if k.sum() == 0:
        pd.DataFrame().to_parquet(fi); continue
    ph, pos = ph_all.loc[k], pos_all[k]
    pgr = pgen.PgenReader(f'{M}/genotypes/{gs}/chr{C}', select_samples=samples)
    gdf = pgr.load_dosages(); vdf = pgr.variant_df
    if not isinstance(gdf, pd.DataFrame): gdf = pd.DataFrame(gdf, index=vdf.index, columns=pgr.sample_ids)
    gdf = gdf[samples]
    if not os.path.exists(fi):
        ind = cis.map_independent(gdf, vdf, cis_df, ph, pos, covariates_df=cov, maf_threshold=0.01, fdr=0.05,
                                  nperm=10000, window=1000000, seed=123, verbose=False)
        ind.to_parquet(fi)
    print(f'chr{C}: {int(k.sum())} features {time.time() - t0:.0f}s', flush=True)
    del gdf; torch.cuda.empty_cache()
if chroms != AUTOSOMES:
    print("Chromosome checkpoints only. Run all autosomes to produce panel conditional signals.")
    sys.exit(0)
ind = pd.concat([pd.read_parquet(f'{out}/independent.chr{C}.parquet') for C in chroms])
ind.to_csv(f'{out}/{panel}.cis_independent_qtl.tsv.gz', sep='\t', index=False, float_format='%.6g')
print("conditional signals",len(ind),flush=True)
