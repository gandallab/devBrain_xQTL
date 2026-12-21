"""tensorQTL cis permutation pass for one Release 3.0 panel.
Per-feature map_cis for all panels; grouped map_cis (gene) for isoQTL/sQTL with all group members placed at the gene TSS
(GRCh38), as in the 2020 tx_grp / leafcutter_grp beds. Per-chromosome checkpoints; Storey q-values at the end.
Subsets only create checkpoints. Run with all autosomes to calculate panel q-values.
usage: run_perm.py <panel> <outdir> [mode: feature|group|both] [chroms] [nperm]"""
import sys, os, time, numpy as np, pandas as pd, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tq_common import AUTOSOMES, select_chromosomes, read_cov, read_samples, read_bed_sorted
from tensorqtl import pgen, cis, post
S = os.environ['A']; M = os.environ['R']+'/00_restricted'
R = os.environ['R']
panel, out = sys.argv[1], sys.argv[2]
mode = sys.argv[3] if len(sys.argv) > 3 else 'both'
chroms = select_chromosomes(sys.argv[4] if len(sys.argv) > 4 else 'all')
nperm = int(sys.argv[5]) if len(sys.argv) > 5 else 10000
q = panel.split('_')[0]
man = pd.read_csv(f'{S}/inputs/manifest_r3.tsv', sep='\t').set_index('panel'); gs = man.loc[panel, 'genotype_set']
inp = f'{S}/inputs/{panel}'; os.makedirs(out, exist_ok=True)
samples = read_samples(f'{inp}/samples.txt')
covf = os.environ.get('TQ_COVFILE', f'{inp}/covariates.tsv')
cov = read_cov(covf).loc[samples]
maf = float(os.environ.get('TQ_MAF', '0.01'))
print('covariates', covf, cov.shape, 'maf', maf, flush=True)
ph_all, pos_all = read_bed_sorted(f'{inp}/pheno.bed.gz'); ph_all = ph_all[samples]
modes = (['feature'] + (['group'] if q in ('isoqtl', 'sqtl') else [])) if mode == 'both' else [mode]
if 'group' in modes:
    grp = pd.read_csv(f'{inp}/groups.tsv', sep='\t', index_col=0)['grp'].astype(str)
    g = pd.read_csv(f'{R}/02-annotation/features_genes.tsv.gz', sep='\t', dtype={'chr_hg38': str}).dropna(subset=['tss_hg38'])
    g['chr'] = 'chr' + g['chr_hg38'].astype(str).str.replace('.0', '', regex=False).str.replace('chr', '', regex=False)
    tss = g.set_index('feature_id')[['chr', 'tss_hg38']]
    keep = grp.index[grp.isin(tss.index)]
    gpos = pd.DataFrame({'chr': tss.loc[grp[keep], 'chr'].values, 'pos': tss.loc[grp[keep], 'tss_hg38'].astype(int).values}, index=keep)
    same_chr = gpos['chr'].values == pos_all.loc[keep, 'chr'].values   # drop features whose gene sits on another chromosome
    gpos = gpos[same_chr]
    gpos['g'] = grp[gpos.index].values
    gpos['_c'] = gpos['chr'].str[3:].astype(int)
    gpos = gpos.sort_values(['_c', 'pos', 'g']).drop(columns='_c')
    print(f'group mode: {len(gpos)} of {len(grp)} features in {gpos.g.nunique()} genes', flush=True)
for md in modes:
    for C in chroms:
        f = f'{out}/{md}.chr{C}.parquet'
        if os.path.exists(f): continue
        t0 = time.time()
        if md == 'feature':
            k = (pos_all['chr'] == f'chr{C}').values
            ph, pos, gser = ph_all.loc[k], pos_all[k], None
        else:
            gp = gpos[gpos['chr'] == f'chr{C}']
            ph, pos, gser = ph_all.loc[gp.index], gp[['chr', 'pos']], gp['g']
        if ph.shape[0] == 0: pd.DataFrame().to_parquet(f); continue
        pgr = pgen.PgenReader(f'{M}/genotypes/{gs}/chr{C}', select_samples=samples)
        gdf = pgr.load_dosages(); vdf = pgr.variant_df
        if not isinstance(gdf, pd.DataFrame): gdf = pd.DataFrame(gdf, index=vdf.index, columns=pgr.sample_ids)
        gdf = gdf[samples]
        res = cis.map_cis(gdf, vdf, ph, pos, covariates_df=cov, group_s=gser, maf_threshold=maf, nperm=nperm,
                          window=1000000, seed=123, verbose=False, warn_monomorphic=False)
        res.to_parquet(f)
        print(f'{md} chr{C}: {len(res)} rows {time.time() - t0:.0f}s', flush=True)
        del gdf; torch.cuda.empty_cache()
    if chroms != AUTOSOMES:
        continue
    allr = pd.concat([pd.read_parquet(f'{out}/{md}.chr{C}.parquet') for C in chroms])
    allr = allr[allr['pval_beta'].notna()] if 'pval_beta' in allr else allr
    post.calculate_qvalues(allr, fdr=0.05)
    allr.to_csv(f'{out}/{panel}.{md}.cis_perm.tsv.gz', sep='\t', float_format='%.17g')
    print(md, 'significant at q<0.05:', int((allr['qval'] < 0.05).sum()), 'of', len(allr), flush=True)
if chroms == AUTOSOMES:
    open(f'{out}/perm.done', 'w').close()
else:
    print("Chromosome checkpoints only. Run all autosomes to produce panel q-values.")
