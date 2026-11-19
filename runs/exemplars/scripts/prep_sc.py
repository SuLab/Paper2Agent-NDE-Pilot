"""Adapt a single-cell .h5ad to CellTypist's input contract: log1p-normalised to 10,000 counts per cell in .X,
gene symbols as var_names. Only the obs columns named in KEEP_OBS are carried over.

Usage:
  python -I prep_sc.py counts IN_H5AD OUT_H5AD KEEP_OBS
      .X holds raw integer counts -> scanpy normalize_total(1e4) + log1p.
  python -I prep_sc.py raw_lognorm IN_H5AD OUT_PREFIX KEEP_OBS SPLIT_KEY N_CHUNKS
      .raw.X already holds log1p CP10k (e.g. .X is scaled HVGs) -> copied as is, then cells are split by
      SPLIT_KEY (e.g. donor) into N_CHUNKS files of similar size, OUT_PREFIX_chunk<i>.h5ad.
KEEP_OBS is a comma-separated list.
"""
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

mode, src, out, keep = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(",")


def check_lognorm(x):
    x = x[:1000]
    totals = np.asarray(np.expm1(x.toarray() if sp.issparse(x) else x).sum(1)).ravel()
    assert np.allclose(totals, 1e4, rtol=1e-3), totals[:5]


if mode == "counts":
    a = ad.read_h5ad(src)
    x = a.X[:1000]
    x = x.toarray() if sp.issparse(x) else np.asarray(x)
    assert np.allclose(x, np.round(x)) and x.min() >= 0, "expected raw integer counts in .X"
    a = ad.AnnData(sp.csr_matrix(a.X, dtype=np.float32), obs=a.obs[keep].copy(), var=pd.DataFrame(index=a.var_names.astype(str)))
    print(f"duplicate gene symbols made unique: {a.var_names.duplicated().sum()}")
    a.var_names_make_unique()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    check_lognorm(a.X)
    a.write_h5ad(out, compression="gzip")
    print(a)

elif mode == "raw_lognorm":
    split_key, n_chunks = sys.argv[5], int(sys.argv[6])
    a = ad.read_h5ad(src)
    a = ad.AnnData(a.raw.X.astype(np.float32), obs=a.obs[keep].copy(), var=pd.DataFrame(index=a.raw.var_names.astype(str)))
    print(f"duplicate gene symbols made unique: {a.var_names.duplicated().sum()}")
    a.var_names_make_unique()
    check_lognorm(a.X)
    # greedy: largest groups first, each to the currently smallest chunk
    sizes = a.obs[split_key].value_counts()
    load, assign = [0] * n_chunks, {}
    for g, n in sizes.items():
        i = int(np.argmin(load))
        assign[g], load[i] = i, load[i] + n
    chunk = a.obs[split_key].map(assign).astype(int)
    for i in range(n_chunks):
        sub = a[chunk.values == i].copy()
        sub.write_h5ad(f"{out}_chunk{i}.h5ad", compression="gzip")
        print(f"chunk{i}: {sub.n_obs} cells, {sub.obs[split_key].nunique()} groups: {sorted(sub.obs[split_key].unique())}")
    print(a)
else:
    raise SystemExit(f"unknown mode {mode}")
