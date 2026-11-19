# CellTypist exemplar run notes

These notes were added after the label mappings were declared (2026-10-30T04:21Z). They change neither the mappings nor how results are scored.

## Attempt 1 (out of the box): 0 of 3 ran to completion

- **When:** 2026-10-29, 21:24 PDT.
- **What failed:** every `celltypist_annotate_cells(majority_voting=True)` call. The datasets were 9,631 cells, 29,989 cells and ~51k-cell chunks.
- **Error:** the server returned this MCP tool error:

  ```
  AttributeError: 'csr_array' object has no attribute 'getnnz'
    scanpy/neighbors/_common.py:131 _ind_dist_shortcut: nnzs = d.getnnz(axis=1)
  ```

- **Evidence:** logs and partial outputs are in `*/attempt1_out_of_box/`.

### Mechanism (checked)

- **Where it fails:** CellTypist builds its own neighbour graph when the input has none. It does this with `sc.pp.neighbors(n_neighbors=10, n_pcs=50)`.
- **Which path:** for euclidean data with 8,192 or more cells, scanpy 1.12.4 uses pynndescent for approximate nearest-neighbour search. See the `use_dense_distances` logic in `scanpy/neighbors/__init__.py`. That path calls `csr_array.getnnz`.
- **Why it breaks:** scipy 1.18.1 is pinned in the delivered `requirements.txt`, and it has no `csr_array.getnnz`.
- **Direct test** (`sc.pp.neighbors` in the server's own environment, on the 9,631-cell PBMC 10k PCA):

  | Cells | kNN search | Result |
  |---|---|---|
  | 8,000 | default | OK |
  | 9,631 | default | fails with the same error |
  | 9,631 | `transformer="sklearn"` (exact kNN) | OK |

### Why the build's verification missed it

Every dataset used in the build and its verification had at most 2,638 cells: CellTypist's demos had 2,000, 400 and 500 cells, and PBMC 3k had 2,638. None reached the 8,192-cell threshold.

## Attempt 2 (workaround, server unchanged)

- **What changed:** `scripts/add_neighbor_graph.py` precomputes the neighbour graph and writes it into each input (`*_graph.h5ad`). It follows CellTypist's own recipe: filter_genes min_cells=5, 2,500 HVGs, scale max 10, 50 PCs, 10 neighbours. The only difference is exact kNN instead of approximate kNN.
- **How the server uses it:** CellTypist detects the existing graph. It still picks the Leiden resolution and runs the over-clustering and majority voting itself.
- **What is unchanged:** `.X`, the server code and the environment.

### Fix for the deliverable (not done here; candidates untested)

- Pin a scipy release that still provides `csr_array.getnnz`.
- Or have the annotate tool build the graph with `transformer="sklearn"`.
- Or move to a scanpy release that no longer calls `getnnz`.

Any of these should come with a verifier test on a dataset of more than 8,192 cells.
