"""Release 3.0 coloc-ready table for one panel, from the tensorQTL nominal parquet (step 4).
Same 21 columns, order and conventions as release 2.x (01-coloc-ready/<qtl>_<panel>.GRCh38.tsv.gz):
  chrom pos snp effect_allele other_allele feature_id gene_symbol ensg modality beta se z p_value maf n dataset
  variant_id rsid pos_hg19 tss_dist coloc_usable
Release 3.0 values: snp = N:pos:REF:ALT (GRCh38 genome REF/ALT); effect_allele = ALT (tensorQTL slope counts ALT dosage);
beta = tensorQTL slope (%.6g); p_value = tensorQTL pval_nominal (%.6g); z = sign(beta) * Phi^-1(1 - max(p,1e-300)/2) (%.5g);
se = |beta / z| (normal-equivalent SE, as 2.x; %.6g); maf = min(af, 1-af) in the panel's own samples (5 decimals);
n = Release 3.0 panel N; variant_id = chrN:pos:REF:ALT; rsid / pos_hg19 from the step-5 variant annotation;
tss_dist = tensorQTL start_distance (variant - feature start, GRCh38; sQTL feature start = intron start);
coloc_usable = finite, positive se (no inverted-allele or strand-swapped variants exist in Release 3.0).
bgzip + tabix (-s1 -b2 -e2 -S1), sorted by GRCh38 position, header line first.
Also writes feature_min_p.<panel>.tsv.gz (feature_id, min_p, chrom, pos_hg38_of_min_p, variant_id_of_min_p) and build_log.tsv.
usage: convert_r3.py <panel> [chroms comma list, test mode]"""
import sys, os, glob, subprocess, time, numpy as np, pandas as pd
from shlex import quote
import pyarrow as pa, pyarrow.parquet as pq, pyarrow.compute as pc, pyarrow.csv as pcsv
from scipy.stats import norm
panel = sys.argv[1]; q, pan = panel.split('_')
test = len(sys.argv) > 2
chroms = sys.argv[2].split(',') if test else [str(i) for i in range(1, 23)]
S4 = os.environ['A']; W = os.environ['A']
R = os.environ['R']
BGZ = 'bgzip'
TBX = 'tabix'
man = pd.read_csv(f'{S4}/inputs/manifest_r3.tsv', sep='\t').set_index('panel')
gs = man.loc[panel, 'genotype_set']; N = int(man.loc[panel, 'n_r3'])
work = f'{W}/coloc_ready/{panel}' + ('_test' if test else ''); tmp = f'{work}/tmp'; os.makedirs(tmp, exist_ok=True)
outd = f'{W}/01-coloc-ready' if not test else work; os.makedirs(outd, exist_ok=True)
ft = {'eqtl': 'genes', 'isoqtl': 'isoforms', 'sqtl': 'introns'}[q]
F = pd.read_csv(f'{R}/02-annotation/features_{ft}.tsv.gz', sep='\t', dtype=str, usecols=lambda c: c in ('feature_id', 'gene_name', 'gene_id'))
F['ensg'] = F.feature_id if q == 'eqtl' else F.gene_id
F = F[['feature_id', 'gene_name', 'ensg']].drop_duplicates('feature_id').rename(columns={'feature_id': 'phenotype_id', 'gene_name': 'gene_symbol'})
F = pa.Table.from_pandas(F, preserve_index=False).cast(pa.schema([('phenotype_id', pa.string()), ('gene_symbol', pa.string()), ('ensg', pa.string())]))
COLS = ['chrom', 'pos', 'snp', 'effect_allele', 'other_allele', 'feature_id', 'gene_symbol', 'ensg', 'modality', 'beta', 'se', 'z',
        'p_value', 'maf', 'n', 'dataset', 'variant_id', 'rsid', 'pos_hg19', 'tss_dist', 'coloc_usable']
wo = pcsv.WriteOptions(include_header=False, delimiter='\t', quoting_style='none')
t0 = time.time(); st = dict(panel=panel, genotype_set=gs, N=N, rows_in=0, rows_out=0, rows_no_variant_annotation=0,
                            rows_feature_unannotated=0, rows_se_not_finite=0, rows_p_zero=0, parquet_files=0, batches=0)
fmin = []
BATCH = int(os.environ.get('CONV_BATCH', '2000000'))  # v2: stream parquet row groups (v1 read whole files and hit OOM on isoQTL/sQTL)
def fmt(fmtstr, x, ok):
    return pa.array(np.where(ok, np.char.mod(fmtstr, np.where(ok, x, 0)), 'NA'))
fn = f'{outd}/{panel}.GRCh38.tsv.gz'
with open(fn,'xb') as header:
    subprocess.run([BGZ,'-c'],input=('\t'.join(COLS)+'\n').encode(),stdout=header,check=True)
for C in chroms:
    files = sorted(glob.glob(f'{S4}/nominal/{panel}/{panel}.part*.cis_qtl_pairs.chr{C}.parquet'))
    assert files, (panel, C)
    look = pq.read_table(f'{W}/variants/{gs}/lookup/chr{C}.parquet').cast(
        pa.schema([('variant_id', pa.string()), ('rsid', pa.string()), ('pos_hg19', pa.string())]))
    part_out = fn
    sp = subprocess.Popen(f"set -o pipefail; LC_ALL=C sort -t$'\\t' -k2,2n -S 6G --parallel=2 -T {quote(tmp)} | {quote(BGZ)} -@2 -c >> {quote(part_out)}",
                          shell=True, stdin=subprocess.PIPE, executable='/bin/bash')
    for f in files:
      ffmin = []
      for rb in pq.ParquetFile(f).iter_batches(batch_size=BATCH, columns=['phenotype_id', 'variant_id', 'start_distance', 'af', 'pval_nominal', 'slope']):
        t = pa.Table.from_batches([rb])
        t = t.cast(pa.schema([('phenotype_id', pa.string()), ('variant_id', pa.string()), ('start_distance', pa.int32()),
                              ('af', pa.float32()), ('pval_nominal', pa.float64()), ('slope', pa.float32())]))
        n0 = t.num_rows; st['rows_in'] += n0; st['batches'] += 1
        t = t.join(look, keys='variant_id', join_type='left outer').join(F, keys='phenotype_id', join_type='left outer')
        assert t.num_rows == n0, (f, n0, t.num_rows)
        n = n0
        st['rows_no_variant_annotation'] += int(pc.sum(pc.is_null(t['pos_hg19'])).as_py() or 0)
        st['rows_feature_unannotated'] += int(pc.sum(pc.is_null(t['ensg'])).as_py() or 0)
        parts = pc.split_pattern(t['variant_id'], ':')
        pos = pc.list_element(parts, 1); ref = pc.list_element(parts, 2); alt = pc.list_element(parts, 3)
        b = t['slope'].to_numpy(zero_copy_only=False).astype(np.float64); p = t['pval_nominal'].to_numpy(zero_copy_only=False)
        with np.errstate(divide='ignore', invalid='ignore'):
            z = np.sign(b) * norm.isf(np.clip(p, 1e-300, None) / 2); se = np.abs(b / z)
        fin = np.isfinite(se) & (se > 0); st['rows_se_not_finite'] += int((~fin).sum()); st['rows_p_zero'] += int((p <= 0).sum())
        af = t['af'].to_numpy(zero_copy_only=False).astype(np.float64)
        maf = pc.cast(pa.array(np.round(np.minimum(af, 1 - af), 5)), pa.string())
        const = lambda v: pa.array(np.full(n, v))
        out = pa.table([const(C), pos, pc.utf8_slice_codeunits(t['variant_id'], 3), alt, ref, t['phenotype_id'],
                        pc.fill_null(t['gene_symbol'], 'NA'), pc.fill_null(t['ensg'], 'NA'), const(q),
                        fmt('%.6g', b, np.isfinite(b)), fmt('%.6g', se, fin), fmt('%.5g', z, np.isfinite(z)),
                        fmt('%.6g', p, np.isfinite(p)), maf, const(str(N)), const(f'Wen2024_fetalbrain_{q}_{pan}'),
                        t['variant_id'], pc.fill_null(t['rsid'], ''), pc.fill_null(t['pos_hg19'], 'NA'),
                        pc.cast(t['start_distance'], pa.string()), pa.array(np.where(fin, 'TRUE', 'FALSE'))], names=COLS)
        buf = pa.BufferOutputStream(); pcsv.write_csv(out, buf, write_options=wo); sp.stdin.write(buf.getvalue().to_pybytes())
        st['rows_out'] += n
        d = pd.DataFrame({'feature_id': t['phenotype_id'].to_numpy(zero_copy_only=False), 'p': p,
                          'pos': pos.to_numpy(zero_copy_only=False), 'vid': t['variant_id'].to_numpy(zero_copy_only=False)})
        i = d.groupby('feature_id', sort=False)['p'].idxmin()
        ffmin.append(d.loc[i.values])
        del t, out, buf, d, parts, pos, ref, alt, b, p, z, se, fin, af, maf
      st['parquet_files'] += 1
      d = pd.concat(ffmin, ignore_index=True)  # per-file reduction across batches; first occurrence kept, as in v1
      i = d.groupby('feature_id', sort=False)['p'].idxmin()
      fmin.append(d.loc[i.values].assign(chrom=C))
    sp.stdin.close(); rc = sp.wait(); assert rc == 0, ('sort/bgzip failed', C, rc)
    print(f'chr{C}: {len(files)} files, rows so far {st["rows_out"]:,}, {time.time() - t0:.0f}s', flush=True)
subprocess.run([TBX,'-s','1','-b','2','-e','2','-S','1',fn],check=True)
fm = pd.concat(fmin)
assert fm.feature_id.is_unique, 'a feature spans parquet files'
fm = fm.rename(columns={'p': 'min_p', 'pos': 'pos_hg38_of_min_p', 'vid': 'variant_id_of_min_p'})[
    ['feature_id', 'min_p', 'chrom', 'pos_hg38_of_min_p', 'variant_id_of_min_p']]
fm.to_csv(f'{outd}/feature_min_p.{panel}.tsv.gz', sep='\t', index=False, float_format='%.6g')
st.update(features=len(fm), bytes=os.path.getsize(fn), seconds=round(time.time() - t0))
pd.Series(st).to_csv(f'{work}/build_log.tsv', sep='\t', header=False)
open(f'{work}/DONE', 'w').close(); print(st, flush=True)
