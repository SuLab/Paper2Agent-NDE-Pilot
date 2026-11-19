"""Score the CellTypist exemplar runs against their pre-declared label mappings.

Usage: python -I evaluate_celltypist.py EXEMPLARS_CELLTYPIST_DIR
Reads each <dataset>/results.json written by mcp_call.py (predicted_labels.csv from every annotate call), joins it
to the prepared input's obs, and writes <dataset>/expectation_results.json.
"""
import json
import sys
from pathlib import Path

import anndata as ad
import pandas as pd

root = Path(sys.argv[1])


def annotations(ds):
    """{call name: predicted_labels.csv DataFrame} for every annotate call, plus the call results."""
    calls = {c["name"]: c for c in json.load(open(root / ds / "results.json"))["calls"]}
    tables = {n: pd.read_csv(Path(c["result"]["output_dir"]) / "predicted_labels.csv", index_col=0)
              for n, c in calls.items() if c["tool"] == "celltypist_annotate_cells"}
    return tables, calls


def agreement(ref, pred, accepted):
    """Per-group and cell-weighted overall fraction of cells whose prediction is in the group's accepted set."""
    ok = pd.Series([p in accepted.get(r, []) for r, p in zip(ref, pred)], index=ref.index)
    per = ok.groupby(ref, observed=True).agg(["mean", "size"])
    return float(ok.mean()), {g: {"agreement": round(float(r["mean"]), 4), "cells": int(r["size"])} for g, r in per.iterrows()}


def score(ref, pred, accepted, min_cells=50, overall_bar=0.90, group_bar=0.70):
    overall, per = agreement(ref, pred, accepted)
    small = {g: v for g, v in per.items() if v["cells"] < min_cells}
    big = {g: v for g, v in per.items() if v["cells"] >= min_cells}
    return ({"pass": overall >= overall_bar, "evidence": {"overall": round(overall, 4)}},
            {"pass": all(v["agreement"] >= group_bar for v in big.values()),
             "evidence": {"per_group": big, "below_bar": [g for g, v in big.items() if v["agreement"] < group_bar]}},
            per, small)


def top_labels(ref, pred, k=3):
    ct = pd.crosstab(ref, pred)
    return {str(g): {str(l): int(n) for l, n in row.sort_values(ascending=False).head(k).items() if n > 0}
            for g, row in ct.iterrows()}


def write(ds, expectations, report):
    doc = {"expectations": expectations, "verified_sensible": all(e["pass"] for e in expectations.values()),
           "report_only": report}
    json.dump(doc, open(root / ds / "expectation_results.json", "w"), indent=1, default=str)
    print(ds, {k: v["pass"] for k, v in expectations.items()}, "-> sensible" if doc["verified_sensible"] else "-> NOT all met")
    return doc


def features_used(calls):
    return {n: {k: v for k, v in c["result"].items() if "feature" in k or "n_cells" in k}
            for n, c in calls.items() if c["tool"] == "celltypist_annotate_cells"}


# A. Zenodo 20988712: COVID-19 / healthy PBMC, author lineages
ds = "zenodo20988712"
m = json.load(open(root / ds / "predeclared_mapping.json"))
obs = ad.read_h5ad(root / ds / "covid_pbmc_log1p_cp10k.h5ad", backed="r").obs
t, calls = annotations(ds)
hi, lo = t["annotate_high"].loc[obs.index], t["annotate_low"].loc[obs.index]
e1, e2, per, small = score(obs["large"], hi["majority_voting"], m["accepted_high_labels"])
ok = pd.Series([p in m["accepted_high_labels"][r] for r, p in zip(obs["large"], hi["majority_voting"])], index=obs.index)
pb = lo["majority_voting"].isin(["Plasmablasts", "Plasma cells"]).groupby(obs["sample"], observed=True).mean()
write(ds, {"E1": e1, "E2": e2}, {
    "per_lineage": per, "lineages_below_50_cells": small,
    "per_cell_no_voting_overall": round(agreement(obs["large"], hi["predicted_labels"], m["accepted_high_labels"])[0], 4),
    "agreement_by_batch": ok.groupby(obs["batch"], observed=True).mean().round(4).to_dict(),
    "agreement_by_sev_level": ok.groupby(obs["sev.level"], observed=True).mean().round(4).to_dict(),
    "high_top_labels_per_lineage": top_labels(obs["large"], hi["majority_voting"]),
    "low_top_labels_per_author_cluster": top_labels(obs["celltype"], lo["majority_voting"]),
    "plasmablast_plus_plasma_fraction_per_donor_low_mv": pb.round(4).to_dict(),
    "annotate_call_summaries": features_used(calls)})

# B. Zenodo 19581815: 10x Multiome PBMC 10k, Azimuth labels
ds = "zenodo19581815"
m = json.load(open(root / ds / "predeclared_mapping.json"))
obs = ad.read_h5ad(root / ds / "pbmc10k_multiome_log1p_cp10k.h5ad", backed="r").obs
t, calls = annotations(ds)
hi, lo = t["annotate_high"].loc[obs.index], t["annotate_low"].loc[obs.index]
e1, e2, per, small = score(obs["cell_type"], hi["majority_voting"], m["accepted_high_labels"])
lo_overall, lo_per = agreement(obs["cell_type"], lo["majority_voting"], m["accepted_low_labels"])
e3 = {"pass": lo_overall >= 0.70, "evidence": {"overall": round(lo_overall, 4)}}
write(ds, {"E1": e1, "E2": e2, "E3": e3}, {
    "per_label_high": per, "labels_below_50_cells": small, "per_label_low": lo_per,
    "per_cell_no_voting_overall_high": round(agreement(obs["cell_type"], hi["predicted_labels"], m["accepted_high_labels"])[0], 4),
    "per_cell_no_voting_overall_low": round(agreement(obs["cell_type"], lo["predicted_labels"], m["accepted_low_labels"])[0], 4),
    "high_top_labels_per_author_label": top_labels(obs["cell_type"], hi["majority_voting"]),
    "low_top_labels_per_author_label": top_labels(obs["cell_type"], lo["majority_voting"]),
    "annotate_call_summaries": features_used(calls)})

# C. GSE206289: infant COVID-19 / control PBMC, 4 donor chunks
ds = "GSE206289"
m = json.load(open(root / ds / "predeclared_mapping.json"))
obs = pd.concat([ad.read_h5ad(root / ds / f"infant_pbmc_log1p_cp10k_chunk{i}.h5ad", backed="r").obs for i in range(4)])
t, calls = annotations(ds)
hi = pd.concat([t[f"annotate_high_chunk{i}"] for i in range(4)]).loc[obs.index]
prefixes = [("CD4_SC", "T"), ("CD8_", "T"), ("B_cells_SC", "B"), ("CD14_mono_SC", "Mono"), ("CD16_mono_SC", "Mono"),
            ("NK_SC", "NK"), ("Mgk", "Mgk"), ("PCs_SC", "PC"), ("HSCs", "HSC"), ("pDC_SC", "pDC"), ("cDC_SC", "cDC"), ("Eryth", "Eryth")]
lineage = obs["SCs"].astype(str).map(lambda s: next(l for p, l in prefixes if s.startswith(p)))
e1, e2, per, small = score(lineage, hi["majority_voting"], m["accepted_high_labels"])
isg = {"C4_ISGhi_CD4_T": "T", "C9_ISGhi_CD4_T": "T", "C15_ISGhi_CD14_mono": "Mono", "C17_ISGhi_B": "B", "C18_ISGhi_CD8_T": "T"}
e3_detail = {}
for cl, lin in isg.items():
    sel = obs["annotated_clusters"].astype(str) == cl
    frac = float(hi.loc[sel, "majority_voting"].isin(m["accepted_high_labels"][lin]).mean())
    e3_detail[cl] = {"agreement": round(frac, 4), "cells": int(sel.sum())}
e3 = {"pass": all(v["agreement"] >= 0.70 for v in e3_detail.values()), "evidence": e3_detail}
ok = pd.Series([p in m["accepted_high_labels"][r] for r, p in zip(lineage, hi["majority_voting"])], index=obs.index)
write(ds, {"E1": e1, "E2": e2, "E3": e3}, {
    "per_lineage": per, "lineages_below_50_cells": small,
    "per_cell_no_voting_overall": round(agreement(lineage, hi["predicted_labels"], m["accepted_high_labels"])[0], 4),
    "agreement_infected_vs_control": ok.groupby(obs["Groups"], observed=True).mean().round(4).to_dict(),
    "agreement_by_chunk": {f"chunk{i}": round(float(ok.loc[t[f"annotate_high_chunk{i}"].index].mean()), 4) for i in range(4)},
    "high_top_labels_per_annotated_cluster": top_labels(obs["annotated_clusters"], hi["majority_voting"]),
    "high_top_labels_per_lineage": top_labels(lineage, hi["majority_voting"]),
    "annotate_call_summaries": features_used(calls)})
