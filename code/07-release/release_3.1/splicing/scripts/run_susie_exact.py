"""SuSiE re-run for one Release 3.0 panel with EXACT credible-set purity.
tensorQTL 1.0.10 susie.get_purity() computes purity on an unseeded random 100-SNP subsample when a CS has >100 SNPs,
so CS retention near min |r| 0.5 is not reproducible. Here get_purity is replaced by an all-SNP version, and the purity
of every retained CS is written out (min/mean/median |r|, cs_min_r2 = min r^2, cs_size).
Same model as run_finemap.py: L=10, coverage 0.95, min_abs_corr 0.5, MAF 0.01, max_iter 200, +-1 Mb, q<=0.05 features.
Subsets only create checkpoints.
usage: run_susie_exact.py <panel> [chroms]  (FM_OUT overrides the output dir)"""
import sys, os, time, numpy as np, pandas as pd, torch
S = os.environ['A']; M = os.environ['R']+'/00_restricted'
sys.path.insert(0, f'{S}/scripts')
from tq_common import AUTOSOMES, select_chromosomes, read_cov, read_samples, read_bed_sorted
from tensorqtl import pgen
import tensorqtl.susie as ts

def get_purity_exact(pos, X, Xcorr, squared=False, n=None):
    if len(pos) == 1:
        return np.ones(3)
    if Xcorr is None:
        value = ts.corrcoef(X[:, pos].T).abs()
    else:
        value = Xcorr[pos][:, pos].abs()
    if squared:
        value = value ** 2
    return float(value.min()), float(value.mean()), float(value.median())
ts.get_purity = get_purity_exact

REC = []   # one record per susie() call, in call order
_orig = ts.susie
def susie_rec(*a, **k):
    res = _orig(*a, **k)
    st = res['sets']
    REC.append(dict(has_cs=st.get('cs') is not None, converged=bool(res['converged']),
                    purity=st.get('purity'), cs=st.get('cs')))
    return res
ts.susie = susie_rec

panel = sys.argv[1]
man = pd.read_csv(f'{S}/inputs/manifest_r3.tsv', sep='\t').set_index('panel'); gs = man.loc[panel, 'genotype_set']
inp = f'{S}/inputs/{panel}'; out = os.environ.get('FM_OUT', f'{S}/finemap_exact/{panel}'); os.makedirs(out, exist_ok=True)
samples = read_samples(f'{inp}/samples.txt')
cov = read_cov(f'{inp}/covariates.tsv').loc[samples]
ph_all, pos_all = read_bed_sorted(f'{inp}/pheno.bed.gz'); ph_all = ph_all[samples]
cis_df = pd.read_csv(f'{S}/perm/{panel}/{panel}.feature.cis_perm.tsv.gz', sep='\t', index_col=0)
sig = cis_df.index[cis_df['qval'] < 0.05]
print(f'{panel}: {len(sig)} significant features', flush=True)
chroms = select_chromosomes(sys.argv[2] if len(sys.argv) > 2 else 'all')
for C in chroms:
    fs, fl = f'{out}/susie.chr{C}.parquet', f'{out}/calls.chr{C}.tsv'
    if os.path.exists(fs) and os.path.exists(fl): continue
    t0 = time.time(); REC.clear()
    k = (pos_all['chr'] == f'chr{C}').values & ph_all.index.isin(sig)
    if k.sum() == 0:
        pd.DataFrame().to_parquet(fs); pd.DataFrame(columns=['has_cs', 'converged']).to_csv(fl, sep='\t', index=False); continue
    ph, pos = ph_all.loc[k], pos_all[k]
    pgr = pgen.PgenReader(f'{M}/genotypes/{gs}/chr{C}', select_samples=samples)
    gdf = pgr.load_dosages(); vdf = pgr.variant_df
    if not isinstance(gdf, pd.DataFrame): gdf = pd.DataFrame(gdf, index=vdf.index, columns=pgr.sample_ids)
    gdf = gdf[samples]
    sm = ts.map(gdf, vdf, ph, pos, cov, L=10, coverage=0.95, min_abs_corr=0.5, summary_only=True,
                maf_threshold=0.01, max_iter=200, window=1000000, verbose=False)
    sm = sm if isinstance(sm, pd.DataFrame) else pd.DataFrame(sm)
    used = [r for r in REC if r['has_cs'] and r['converged']]
    if len(sm):
        pids = list(dict.fromkeys(sm['phenotype_id']))
        assert len(pids) == len(used), (C, len(pids), len(used))
        pur = []
        for pid, r in zip(pids, used):
            got = set('L' + sm.loc[sm.phenotype_id == pid, 'cs_id'].astype(str).unique())
            assert got == set(r['purity'].index), (pid, got, set(r['purity'].index))
            p = r['purity'].copy(); p['phenotype_id'] = pid; p['cs_id'] = [s[1:] for s in p.index]
            p['cs_size'] = [len(r['cs'][s]) for s in p.index]
            pur.append(p)
        pur = pd.concat(pur, ignore_index=True)
        pur['cs_min_r2'] = pur['min_abs_corr'] ** 2
        sm['cs_id'] = sm['cs_id'].astype(str)
        sm = sm.merge(pur, on=['phenotype_id', 'cs_id'], how='left', validate='many_to_one')
        assert sm['min_abs_corr'].notna().all()
    sm.to_parquet(fs)
    pd.DataFrame([dict(has_cs=r['has_cs'], converged=r['converged']) for r in REC]).to_csv(fl, sep='\t', index=False)
    print(f'chr{C}: {int(k.sum())} features, {len(REC)} fits, {len(used)} with CS, '
          f'{sum(r["has_cs"] and not r["converged"] for r in REC)} with CS but not converged, {time.time() - t0:.0f}s', flush=True)
    del gdf; torch.cuda.empty_cache()
if chroms != AUTOSOMES:
    print("Chromosome checkpoints only. Run all autosomes to produce panel credible sets.")
    sys.exit(0)
sus = pd.concat([pd.read_parquet(f'{out}/susie.chr{C}.parquet') for C in chroms])
calls = pd.concat([pd.read_csv(f'{out}/calls.chr{C}.tsv', sep='\t') for C in chroms])
sus.to_csv(f'{out}/{panel}.susie_cs.tsv.gz', sep='\t', index=False, float_format='%.6g')
nc = int((calls.has_cs.astype(bool) & ~calls.converged.astype(bool)).sum())
print(f'{panel}: CS rows {len(sus)}, CS {sus.groupby(["phenotype_id", "cs_id"]).ngroups if len(sus) else 0}, '
      f'features fitted {len(calls)}, not converged with CS {nc}', flush=True)
open(f'{out}/susie_exact.done', 'w').close()
