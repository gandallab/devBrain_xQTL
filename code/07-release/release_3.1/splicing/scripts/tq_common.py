"""Shared helpers for Wen Release 3.0 tensorQTL runs."""
import numpy as np, pandas as pd, scipy.stats as ss

AUTOSOMES = tuple(str(i) for i in range(1, 23))

def select_chromosomes(spec):
    """Only a complete set of 22 distinct autosomes can produce panel results."""
    if spec == 'all':
        return AUTOSOMES
    requested = spec.split(',')
    if len(set(requested)) != len(requested) or not set(requested).issubset(AUTOSOMES):
        raise ValueError("Expected 'all' or unique chromosomes from 1 through 22")
    return tuple(c for c in AUTOSOMES if c in requested)

def fastqtl_normal(df):
    """Row-wise FastQTL --normal: average ranks, qnorm((r-0.5)/max(r))."""
    X = df.values.astype(float)
    out = np.empty_like(X)
    for i in range(X.shape[0]):
        r = ss.rankdata(X[i], method='average') - 0.5
        m = r.max() + 0.5
        out[i] = ss.norm.ppf(r / m)
    return pd.DataFrame(out, index=df.index, columns=df.columns)

def encode_cov(c):
    """c: covariates x samples. Text rows (e.g. sex M/F) become k-1 0/1 dummy rows, as FastQTL factors."""
    out = []
    for name, row in c.iterrows():
        num = pd.to_numeric(row, errors='coerce')
        if num.notna().all():
            out.append(num.rename(name))
        else:
            lev = sorted(row.astype(str).unique())
            for l in lev[1:]:
                out.append((row.astype(str) == l).astype(float).rename(f'{name}_{l}'))
    return pd.DataFrame(out)

def read_cov(path):
    c = pd.read_csv(path, sep='\t', index_col=0)
    c.columns = c.columns.astype(str)
    return encode_cov(c).T  # samples x covariates

def read_samples(path):
    return [l.strip() for l in open(path) if l.strip()]

def read_bed_sorted(path, chrom=None):
    """tensorqtl.read_phenotype_bed equivalent that sorts instead of asserting order; optional chromosome filter."""
    df = pd.read_csv(path, sep='\t', index_col=3, dtype={0: str})
    df.columns = [c if i >= 3 else ['chr', 'start', 'end'][i] for i, c in enumerate(df.columns)]
    df.index = df.index.astype(str)
    df['chr'] = df['chr'].astype(str)
    if chrom is not None:
        df = df[df['chr'] == str(chrom)]
    df = df.sort_values(['start', 'end'], kind='stable')
    if chrom is None:
        order = pd.unique(df['chr'])
        df = pd.concat([df[df['chr'] == c] for c in order])
    df['start'] += 1
    pos = df[['chr', 'start', 'end']].copy()
    ph = df.drop(columns=['chr', 'start', 'end'])
    ph.columns = ph.columns.astype(str)
    if (pos['start'] == pos['end']).all():
        pos = pos[['chr', 'end']].rename(columns={'end': 'pos'})
    return ph, pos
