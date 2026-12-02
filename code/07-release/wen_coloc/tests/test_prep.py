#!/usr/bin/env python3
"""Regression tests for wen_coloc_prep.py v1.2 (synthetic data; runs the real script against a synthetic UKB panel).
Usage: python test_prep.py   (needs numpy, pandas, scipy; no cluster paths)"""
import json, os, subprocess, sys, tempfile
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); TOOL = os.path.dirname(HERE)
tmp = tempfile.mkdtemp(prefix='wen_coloc_prep_test_')
# synthetic UKB EUR panel: 120 non-palindromic SNPs + 5 palindromes on chr1 (GRCh38)
rows, frq = [], []
for i in range(120):
    pos = 1_000_000 + 1000 * i; rows.append(('1', pos, f'ukb{i}', 'A', 'G')); frq.append(('1', f'ukb{i}', 'A', 'G', 0.3))
pal = {  # id: (pos, REF, ALT, UKB ALT freq)
    'palOK': (2_000_000, 'A', 'T', 0.20),     # GWAS EAF matches -> verified
    'palFLIP': (2_001_000, 'A', 'T', 0.20),   # GWAS EAF on the other strand -> rejected (discordant)
    'palEDGE': (2_002_000, 'C', 'G', 0.399),  # boundary: EAF 0.498 cannot tell strands apart -> rejected (discordant)
    'palHIGH': (2_003_000, 'A', 'T', 0.45),   # UKB MAF >= 0.4 -> rejected (maf too high)
    'palNA': (2_004_000, 'C', 'G', 0.20),     # GWAS EAF missing -> rejected (no frequency)
}
for k, (pos, ref, alt, af) in pal.items():
    rows.append(('1', pos, k, ref, alt)); frq.append(('1', k, ref, alt, af))
pfile = os.path.join(tmp, 'ukb')
with open(pfile + '.pvar', 'w') as fh:
    fh.write('#CHROM\tPOS\tID\tREF\tALT\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))
afreq = os.path.join(tmp, 'ukb.afreq')
pd.DataFrame(frq, columns=['#CHROM', 'ID', 'REF', 'ALT', 'ALT_FREQS']).assign(OBS_CT=40000).to_csv(afreq, sep='\t', index=False)
cfg = json.load(open(os.path.join(TOOL, 'wen_coloc_config.json')))
cfg.update(ukb_ld_pfile=pfile, ukb_afreq=afreq)
cfgf = os.path.join(tmp, 'config.json'); json.dump(cfg, open(cfgf, 'w'))
# GWAS rows: alleles A1 (effect) / A2; EAF of A1
base = [dict(SNP=f'rs{i}', CHR=1, BP=1_000_000 + 1000 * i, A1='G', A2='A', BETA=0.01, SE=0.01, P=0.3, EAF=0.3) for i in range(120)]
base[5]['P'] = 1e-12; base[5]['BETA'] = 0.08
gw = {'palOK': ('T', 'A', 0.21), 'palFLIP': ('T', 'A', 0.79), 'palEDGE': ('G', 'C', 0.498), 'palHIGH': ('T', 'A', 0.45), 'palNA': ('G', 'C', np.nan)}
for k, (a1, a2, eaf) in gw.items():
    base.append(dict(SNP=k, CHR=1, BP=pal[k][0], A1=a1, A2=a2, BETA=0.01, SE=0.01, P=0.3, EAF=eaf))
G = pd.DataFrame(base)


def run(df, name, extra=()):
    f = os.path.join(tmp, name + '.tsv'); df.to_csv(f, sep='\t', index=False, na_rep='NA')
    out = os.path.join(tmp, 'out_' + name)
    env = dict(os.environ, WEN_COLOC_CONFIG=cfgf)
    r = subprocess.run([sys.executable, os.path.join(TOOL, 'wen_coloc_prep.py'), '--gwas', f, '--out', out, '--build', 'GRCh38',
                        '--type', 'cc', '--s', '0.4', '--N', '10000', *extra], capture_output=True, text=True, env=env)
    assert r.returncode == 0, r.stderr[-2000:]
    return json.load(open(os.path.join(out, 'prep_report.json'))), pd.read_csv(os.path.join(out, 'gwas.GRCh38.tsv.gz'), sep='\t')


# (a) EAF GWAS: exactly one palindrome verified; flipped-strand and boundary cases counted as discordant
rep, g = run(G, 'eaf')
pr = rep['palindromes']
assert pr['palindromic_in_ukb'] == 5, pr
assert pr['palindromic_verified'] == 1 and set(g.loc[g.pal_verified, 'rsid']) == {'palOK'}, pr
assert pr['palindromic_freq_discordant'] == 2 and pr['palindromic_maf_too_high'] == 1 and pr['palindromic_no_frequency'] == 1, pr
# (b) MAF-only GWAS: no palindrome can be verified; MAF still drives --min-maf; the report says why
M = G.drop(columns=['EAF']).assign(MAF=np.minimum(G.EAF.fillna(0.2), 1 - G.EAF.fillna(0.2)))
M.loc[10, 'MAF'] = 0.005
rep, g = run(M, 'maf')
assert rep['columns'].get('maf') == 'MAF' and 'eaf' not in rep['columns'], rep['columns']
assert rep['palindromes']['palindromic_verified'] == 0 and 'MAF' in rep['palindromes']['note'], rep['palindromes']
assert rep['rows_dropped_maf'] == 1 and not g.pal_verified.any()
# (c) no SE; signed log10(P) column; one P underflows to 0 -> clamped, SNP kept with finite SE
L = G.drop(columns=['SE', 'P']).assign(LOG10P=np.log10(np.full(len(G), 0.3)))
L.loc[5, 'LOG10P'] = -400.0   # P = 1e-400 underflows to 0
rep, g = run(L, 'log10p')
assert rep['p_from'] == 'log10(P)' and rep['p_clamped_1e-300'] == 1 and rep['se_from'] == 'beta and P', rep
r5 = g[g.rsid == 'rs5'].iloc[0]
assert np.isfinite(r5.se) and r5.se > 0, r5
pp = L.assign(LOG10P=-L.LOG10P)   # the same column as -log10(P)
rep2, g2 = run(pp, 'mlog10p')
assert rep2['p_from'] == '-log10(P)', rep2
assert np.allclose(g.sort_values('rsid').se.values, g2.sort_values('rsid').se.values, rtol=1e-9)
print('PASS: MAF-only GWAS verifies 0 palindromes (with note); flipped-strand and 0.399/0.498 boundary palindromes rejected; '
      'missing EAF rejected; signed log10(P) detected; P underflow clamped and kept')
