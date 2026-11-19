# Step 5 exemplar runs (cap: 3 per tool): status

**Done.** The runs finished on 2026-10-29 (PDT) and were written up on 2026-10-30. The full report is in [`EXEMPLARS.md`](EXEMPLARS.md). Nothing is running.

| | Exemplars | Verified executable | Verified sensible |
|---|---|---|---|
| decoupler | GSE164287, GSE153970, GSE198542 | 3 | 2 (GSE198542 negative control fails as declared) |
| CellTypist | Zenodo 20988712, Zenodo 19581815, GSE206289 | 0 out of the box; 3 with a workaround | 2 (Zenodo 20988712 Neutrophil lineage 0%) |

## Layout

- `scripts/`:
  - `mcp_call.py`: stdio MCP client.
  - `prep_geo_bulk.py`, `prep_sc.py`: adaptation to each server's input contract.
  - `add_neighbor_graph.py`: the CellTypist workaround.
  - `evaluate_decoupler.py`, `evaluate_celltypist.py`: scoring.
- `<tool>/<dataset>/` contains:
  - `predeclared_*.json`, the expectations. Their hashes are in `<tool>/EXPECTATIONS.sha256`; from this folder, `sha256sum -c decoupler/EXPECTATIONS.sha256 celltypist/EXPECTATIONS.sha256` checks them.
  - `plan*.json`, `results*.json`, `mcp_log*.txt` and `mcp_runs/`, the calls and their outputs;
  - `expectation_results.json`, the scores plus post-hoc notes;
  - decoupler only: `prep_config.json`;
  - CellTypist only: `attempt1_out_of_box/`, the log of the failed out-of-the-box attempt.
- `celltypist/RUN_NOTES.md`: the server defect (scanpy 1.12.4 + scipy 1.18.1 `csr_array.getnnz` at 8,192 or more cells) and the workaround.
- `celltypist/run_all.sh`: the command that ran the three CellTypist plans. Its paths are from the machine where the work was done.

## Not included

- The installed servers: re-extract them from `mcp-servers/*/dist/*.zip`.
- Source downloads and prepared `.h5ad` inputs, including the copies with a precomputed neighbour graph. Accessions and URLs are in the plans and in `EXEMPLARS.md`.
- CellTypist's per-cell `probability_matrix.csv` and `decision_matrix.csv` from each annotate call (6–64 MB each, about 490 MB in all). The per-cell `predicted_labels.csv` files are included.
- The copies of the CollecTRI, PROGENy and Hallmark networks saved with each decoupler run.
- The CellTypist models, which the server downloads on first use.

## Open items

- Fix the CellTypist server and add a verifier test with more than 8,192 cells. Candidate fixes are in `celltypist/RUN_NOTES.md`.
