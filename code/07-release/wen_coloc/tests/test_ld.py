#!/usr/bin/env python3
"""Regression test for write_ld_imputed() in wen_coloc_locus.py v1.2 (synthetic pgen with missing calls).
Checks: r is positive semi-definite with unit diagonal when calls are missing (pairwise-complete r need not be);
a variant with no variance in the --keep subset gets r = 0 to every other variant; the counted allele is reported by its
REF/ALT role translated to the GRCh38 ID alleles, also when the pvar allele strings are on the other strand.
The function is taken from the script source with ast (the script runs a locus when executed), so the tested code is the
shipped code. Usage: python test_ld.py   (needs numpy, pandas and the plink2 named in wen_coloc_config.json)"""
import ast, json, os, subprocess, sys, tempfile
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); TOOL = os.path.dirname(HERE)
CFG = json.load(open(os.path.join(TOOL, 'wen_coloc_config.json')))
PL = os.environ.get('WEN_COLOC_TEST_PLINK2', CFG['plink2'])
src = open(os.path.join(TOOL, 'wen_coloc_locus.py')).read()
fn = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name in ('write_ld_imputed', 'standardized_genotypes')]
assert len(fn) == 2, 'write_ld_imputed / standardized_genotypes not found'
def sh(cmd): return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True, executable='/bin/bash').stdout
ns = dict(pd=pd, np=np, os=os, sh=sh, PL=PL)
exec(compile(ast.Module(body=fn, type_ignores=[]), 'write_ld_imputed', 'exec'), ns)
write_ld_imputed = ns['write_ld_imputed']; standardized_genotypes = ns['standardized_genotypes']

tmp = tempfile.mkdtemp(prefix='wen_coloc_ld_test_')
rng = np.random.default_rng(11)
n, m = 60, 40
# genotypes: correlated blocks, 15% missing calls; variant 7 is monomorphic in the first 40 samples (the --keep subset)
base = rng.normal(size=(n, 4))
G = np.zeros((m, n), dtype=int)
for j in range(m):
    lat = base[:, j % 4] + 0.8 * rng.normal(size=n)
    G[j] = np.digitize(lat, np.quantile(lat, [0.35, 0.8]))
G[7, :40] = 0; G[7, 40:] = 1
miss = rng.random((m, n)) < 0.15; miss[7, :40] = False
samples = [f's{i}' for i in range(n)]
# variants: IDs carry the GRCh38 alleles; variant 3 is a minus-strand palindromic SNP whose pvar strings are the other strand's
ids, rows = [], []
for j in range(m):
    pos = 1_000_000 + 100 * j
    ref38, alt38 = ('A', 'T') if j == 3 else ('C', 'T')
    ref_pv, alt_pv = ('T', 'A') if j == 3 else (ref38, alt38)
    vid = f'1:{pos}:{ref38}:{alt38}'; ids.append(vid); rows.append((pos, vid, ref_pv, alt_pv))
gt = {0: '0/0', 1: '0/1', 2: '1/1'}
with open(os.path.join(tmp, 'syn.vcf'), 'w') as fh:
    fh.write('##fileformat=VCFv4.2\n##contig=<ID=1>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    fh.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' + '\t'.join(samples) + '\n')
    for j, (pos, vid, r_, a_) in enumerate(rows):
        calls = ['./.' if miss[j, i] else gt[G[j, i]] for i in range(n)]
        fh.write(f'1\t{pos}\t{vid}\t{r_}\t{a_}\t.\tPASS\t.\tGT\t' + '\t'.join(calls) + '\n')
pf = os.path.join(tmp, 'syn')
sh(f'{PL} --vcf {pf}.vcf --make-pgen --allow-extra-chr --threads 1 --memory 2000 --out {pf}')
keep = os.path.join(tmp, 'keep.txt'); open(keep, 'w').write('\n'.join(samples[:40]) + '\n')
id_alleles = {v: (v.split(':')[2], v.split(':')[3]) for v in ids}
fails = []
meta, R = write_ld_imputed(pf, ids, ids, ['1'] * m, [r[0] for r in rows], os.path.join(tmp, 'ld'), keep=keep, id_alleles=id_alleles)
ev = np.linalg.eigvalsh(R.astype(np.float64))
if ev.min() < -1e-8: fails.append(f'r not PSD (min eigenvalue {ev.min():.3g})')
if not np.allclose(np.diag(R), 1): fails.append('diagonal not 1')
if not np.allclose(R, R.T): fails.append('r not symmetric')
i7 = list(meta.snp).index(ids[7])
if np.abs(np.delete(R[i7], i7)).max() > 0: fails.append('monomorphic variant has non-zero r')
i3 = list(meta.snp).index(ids[3]); c3, o3 = meta.counted_allele.values[i3], meta.other_allele.values[i3]
# which role plink2 counts (ALT or REF) is read from the ordinary variants (pvar strings = ID alleles C/T there)
others = {meta.counted_allele.values[k] for k in range(m) if meta.snp.values[k] != ids[3]}
if others not in ({'T'}, {'C'}): fails.append(f'counted allele inconsistent across ordinary variants: {others}')
counts_alt = others == {'T'}
# variant 3: pvar strings T/A are the other strand of ID alleles A/T; by role the counted allele is the ID's ALT ('T') when plink2
# counts ALT, the ID's REF ('A') when it counts REF; a string-based mapping would report the opposite letter in both cases
want3 = ('T', 'A') if counts_alt else ('A', 'T')
if (c3, o3) != want3: fails.append(f'palindrome counted allele by string, not role: {(c3, o3)} (expected {want3})')
# direction check: reference r from the same mean-imputed matrix, computed independently
X = np.where(miss[:, :40], np.nan, G[:, :40].astype(float)); mu = np.nanmean(X, axis=1, keepdims=True); X = np.where(np.isnan(X), mu, X) - mu
sd = np.sqrt((X ** 2).sum(1)); okv = sd > 0; X[okv] /= sd[okv, None]; X[~okv] = 0
order = [ids.index(s) for s in meta.snp]; Rref = (X @ X.T)[np.ix_(order, order)]; np.fill_diagonal(Rref, 1)
if np.abs(R - Rref).max() > 1e-6: fails.append(f'r differs from independent mean-imputed r ({np.abs(R - Rref).max():.2g})')
# pairwise-complete r on the same data is not guaranteed PSD (documents why the imputed form is used)
pc = pd.DataFrame(np.where(miss[:, :40], np.nan, G[:, :40].astype(float)).T).corr(min_periods=5).fillna(0).to_numpy().copy()
np.fill_diagonal(pc, 1); pc_min = np.linalg.eigvalsh(pc).min()
# QTL-side proxy gate helper: r2 to a lead from standardized_genotypes() equals the squared mean-imputed r
XA, ixA = standardized_genotypes(pf, ids, os.path.join(tmp, 'gt'), keep=keep)
lead = ids[0]; r2_lead = np.array([float(XA[ixA[v]] @ XA[ixA[lead]]) ** 2 for v in ids])
Xi = {v: k for k, v in enumerate(ids)}
r2_ref = np.array([(X @ X.T)[Xi[v], Xi[lead]] ** 2 for v in ids]); r2_ref[Xi[lead]] = 1.0
if np.abs(r2_lead - r2_ref).max() > 1e-5: fails.append(f'standardized_genotypes r2 to lead differs ({np.abs(r2_lead - r2_ref).max():.2g})')
if abs(r2_lead[Xi[lead]] - 1) > 1e-5: fails.append('lead r2 to itself != 1')
if np.abs(XA[ixA[ids[7]]]).max() > 0: fails.append('monomorphic variant row not zero')
if fails:
    print('FAIL: ' + '; '.join(fails)); sys.exit(1)
print(f'PASS: mean-imputed LD r PSD with 15% missing calls (min eigenvalue {ev.min():.2g}; pairwise-complete r {pc_min:.2g}), '
      'unit diagonal, monomorphic-in-panel variant r = 0, counted allele by REF/ALT role for a strand-swapped palindrome pvar row; '
      'QTL proxy-gate r2-to-lead equals squared mean-imputed r')
