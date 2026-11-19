"""Workaround for a failure in the delivered CellTypist server's majority voting on >= 8,192 cells.

In the pinned environment (scanpy 1.12.4, scipy 1.18.1), scanpy's approximate-neighbour path (pynndescent, used
for euclidean data with >= 8,192 cells) calls csr_array.getnnz, which scipy 1.18 no longer has, so
celltypist_annotate_cells(majority_voting=True) raises AttributeError when CellTypist builds its own graph.
CellTypist skips that step when the input already has obsp['connectivities'], so this script precomputes the
graph with CellTypist's own recipe (Classifier._construct_neighbor_graph: filter_genes min_cells=5, 2,500 HVGs,
scale max 10, 50 PCs, 10 neighbours), changing only the kNN search to exact (transformer='sklearn').
.X is left untouched; CellTypist still chooses the Leiden resolution and runs the over-clustering itself.

Usage: python -I add_neighbor_graph.py IN_H5AD OUT_H5AD
"""
import sys

import anndata as ad
import scanpy as sc

src, out = sys.argv[1], sys.argv[2]
a = ad.read_h5ad(src)
g = a.copy()
sc.pp.filter_genes(g, min_cells=5)
sc.pp.highly_variable_genes(g, n_top_genes=min(2500, g.n_vars))
g = g[:, g.var.highly_variable].copy()
sc.pp.scale(g, max_value=10)
sc.pp.pca(g, n_comps=50)
sc.pp.neighbors(g, n_neighbors=10, n_pcs=50, transformer="sklearn")
a.obsm["X_pca"] = g.obsm["X_pca"]
a.obsp["connectivities"], a.obsp["distances"] = g.obsp["connectivities"], g.obsp["distances"]
a.uns["neighbors"] = g.uns["neighbors"]
a.uns["neighbor_graph_workaround"] = "precomputed by add_neighbor_graph.py (CellTypist recipe, exact kNN) to avoid scanpy 1.12.4 + scipy 1.18.1 csr_array.getnnz failure"
a.write_h5ad(out, compression="gzip")
print(out, a.n_obs, "cells;", a.obsp["connectivities"].nnz, "graph edges")
