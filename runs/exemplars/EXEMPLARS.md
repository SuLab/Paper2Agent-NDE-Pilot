# Step 5 exemplars: decoupler and CellTypist MCP servers on NDE datasets

Dates: 2026-10-29 and 2026-10-30. This is step 5 ("confirm with exemplars") of the vignettes in [*Applying Paper2Agent tools to NIAID Data Ecosystem datasets*](../../docs/nde-pilot.md), capped at **3 exemplars per tool**.

## How they were run

- **Servers.**
  - Re-extracted from the delivered ZIPs, with matching checksums: decoupler `94ff548c…`, CellTypist `a52110da…`. The ZIPs are in `mcp-servers/*/dist/`.
  - Installed fresh with uv from each ZIP's pinned `src/requirements.txt`; `uv pip check` is clean.
  - Every tool call went over stdio through an MCP client (`scripts/mcp_call.py`), as an agent would make it.
- **Expectations.** Written down, timestamped and hashed before each dataset was run (`*/predeclared_expectations.json`, `*/predeclared_mapping.json`, `*/EXPECTATIONS.sha256`). Results are scored exactly as declared. Notes added after scoring are labelled and never change a result.
- **Adaptation.** The steps that turn each source file into the server's input contract are saved as scripts: `scripts/prep_geo_bulk.py` and `scripts/prep_sc.py`, plus a per-dataset config.

## Tier counts

| | Exemplars | Verified executable | Verified sensible |
|---|---|---|---|
| decoupler | 3 | 3 | 2 |
| CellTypist | 3 | 0 out of the box; 3 with a workaround (server unchanged) | 2 |

The CellTypist server as delivered on 2026-10-27 **fails on any dataset with 8,192 or more cells** when majority voting is on. This is a dependency clash in its pinned environment, described in the CellTypist section below. The build's own tests used at most 2,638 cells, so they never reached that code path.

## decoupler

Choosing 3 of the 5 candidates: GSE193977 (chikungunya) and GSE128661 (*Aspergillus*) were dropped. Each repeats a case already covered (virus/macrophage/interferon and NF-κB/macrophage), and GSE128661 has only 3 donors. The 3 kept cover a bacterium and two viruses, macrophages and epithelium, paired and unpaired designs, and a genetic negative control.

**Adaptation (all three).**
- Input is NCBI's GEO raw counts (GRCh38.p13), mapped from GeneID to symbol with NCBI `gene_info`. Groups come from the GEO SOFT sample sheet.
- No custom processing was needed.
- Each run was 7 MCP calls: filter, PCA vs metadata, PyDESeq2, ulm × 3 networks, and inspect one regulator. Each took about 2 minutes.

| Exemplar | Design | Expectations | Verdict |
|---|---|---|---|
| **GSE164287**, *M. tuberculosis* vs uninfected monocyte-derived macrophages, 48 h | `~donor + condition`, 4 v 4 paired | E1–E4 pass | **Sensible** |
| **GSE153970**, SARS-CoV-2 vs mock primary airway epithelium, 48 h | `~condition`, 3 v 3 | E1–E4 pass | **Sensible** |
| **GSE198542**, Zika vs mock in iPSC macrophages: control lines and IFNAR2-deficient | `~condition` per genotype, 3 v 3 each | E1–E3 pass, E4 fails | **Not sensible as declared** |

**GSE164287 (Mtb).**
- NF-κB was the top signal:
  - NFKB1 ranked #1 and RELA #3 of 624 TFs (scores +9.9, +8.9).
  - PROGENy NFkB was +29.6 and TNFa +18.7.
  - Hallmark TNFα-via-NF-κB was +16.7 and inflammatory response +9.8.
- IL1B, IL6, CXCL8 and PTGS2 were induced, with log2FC +4.3 to +7.9.
- 4,295 DE genes.
- Report only: a type I IFN signal is also present (Hallmark IFN-α +8.1; STAT1, STAT2 and IRF9 significant). This fits Mtb's known induction of type I IFN in macrophages.

**GSE153970 (SARS-CoV-2).**
- The write-up's earlier hypothesis was corrected before running. It expected "interferon (STAT/IRF) and inflammatory signalling". The generating study's abstract reports NF-κB- and ATF4-driven inflammation and "a complete lack of a type I or III interferon response" (Vanderheiden *et al.* 2020, *J Virol*, [doi:10.1128/JVI.00985-20](https://doi.org/10.1128/JVI.00985-20), via PubMed). The expectations follow the paper.
- All held:
  - NFKB1 ranked #1, RELA #9 and ATF4 #20 of 664.
  - IL6, TNF and CXCL8 were induced.
  - Hallmark IFN-α, STAT2 and IRF9 were not significant, and IFNB1 and IFNL1 were not even detected.
- The original interferon hypothesis would have failed.

**GSE198542 (Zika, negative control).**
- Control macrophages showed a strong ISGF3 response:
  - Hallmark IFN-α +28.4.
  - STAT1, STAT2 and IRF9 at +16.2, +10.4 and +11.5.
  - MX1 and OAS1 induced.
- E4, "much weaker in IFNAR2-deficient cells", failed on two of its three parts:
  - The ISGF3 mean score was 7.0 vs 12.7 (55% of control; the bar was <50%).
  - MX1's fold change was as large in deficient cells (+3.6 vs +3.3).
  - Hallmark IFN-α did pass (11.0 vs 28.4).
- Post hoc, not scored: absolute expression in infected cells is 24–276× lower in deficient cells, across six ISGs (MX1 83 vs 3,097 CPM; IFI44L 2.3 vs 635). Their uninfected baselines are near zero. The defect the paper describes is in the data, but readouts that compare each genotype only with its own mock miss it.
- Lesson: declare negative controls on absolute expression or on a genotype × infection interaction.

## CellTypist

**Choosing 3 of the 4 candidates.** GSE233321 was dropped because its files are 1–12 GB each. The 3 kept are:
- two Zenodo PBMC sets: COVID-19 plus healthy donors, and a healthy donor with Azimuth labels;
- one large GEO set: 203k cells from infants with COVID-19 and controls.

The scored model is CellTypist's built-in `Immune_All_High`, with majority voting. Matches were declared beforehand in each `predeclared_mapping.json`.

### Executable: a server defect, and the workaround

- **Out of the box (attempt 1):** all 3 failed. `celltypist_annotate_cells(majority_voting=True)` returned `AttributeError: 'csr_array' object has no attribute 'getnnz'`.
- **Mechanism, checked in the server's own environment:**
  - With no neighbour graph in the input, CellTypist builds one with `sc.pp.neighbors`.
  - At 8,192 cells or more, scanpy 1.12.4 switches to approximate neighbours (pynndescent). That code calls `csr_array.getnnz`, which the pinned scipy 1.18.1 lacks.
  - On the same data, 8,000 cells worked and 9,631 failed. Exact neighbours (`transformer="sklearn"`) worked at 9,631.
- **Workaround (attempt 2):** `scripts/add_neighbor_graph.py` precomputes the graph with CellTypist's own recipe, using exact instead of approximate kNN, and saves it in the input file.
  - CellTypist detects the graph. It then picks the resolution and runs over-clustering and majority voting itself.
  - The server code and environment were not changed.
  - All 22 calls then succeeded, at 15–35 s per annotate call.
- **Details:** `celltypist/RUN_NOTES.md`. The failed attempt's logs are kept in `celltypist/*/attempt1_out_of_box/`.
- **Fix needed in the deliverable** (candidates, untested):
  - pin a scipy release that still has `csr_array.getnnz`;
  - or build the graph with `transformer="sklearn"`;
  - or upgrade scanpy.
  
  The verifier should also test a dataset of more than 8,192 cells.

**Other adaptation.**
- Both Zenodo files held raw counts. They were normalised to log1p counts per 10,000, which is CellTypist's contract.
- GSE206289 already had log1p CP10k in `.raw.X`, used as is.
- GSE206289 was split by donor into 4 chunks of about 51k cells, as a precaution: CellTypist holds the scaled cells × genes matrix in memory. Peak memory was 5.8 GB per chunk, so one 203k-cell call would likely need about 20 GB (extrapolated, not tested).

### Results

| Exemplar | Author labels | Agreement (Immune_All_High, majority voting) | Verdict |
|---|---|---|---|
| **Zenodo 20988712**: COVID-19 and healthy PBMC, 29,989 cells, 8 donors | 5 lineages | 94.5% overall. T 97.5%, Mono 99.3%, B 87.4%, Megakaryocyte 85.1%, **Neutrophil 0%** | **Not sensible as declared** (E2 fails) |
| **Zenodo 19581815**: healthy PBMC (10x Multiome 10k), 9,631 cells | 19 Azimuth labels | 99.2% overall; all labels with ≥50 cells ≥86.7%. Fine-grained model (Immune_All_Low): 87.7% | **Sensible** |
| **GSE206289**: infants with COVID-19 and controls, 203,402 cells, 40 donors | 40 subclusters → 10 lineages | 99.1% overall; every lineage ≥87.5%. All 5 interferon-high clusters ≥99.1% | **Sensible** |

**Zenodo 20988712.**
- CellTypist called none of the authors' 502 "Neutrophil" cells granulocytes: 431 were called monocytes.
- Post hoc, not scored: that cluster's markers match the authors' monocytes (LYZ 4.26 vs 4.20, CD14 1.15 vs 1.40, FCN1 2.63 vs 2.76, log1p CP10k), with only a weak neutrophil signal (FCGR3B 0.26, CXCR2 0.23).
- The cluster is HLA-DR positive (1.44), which mature neutrophils are not, so the author label is itself uncertain.
- The demo file's 14,881-gene subset lacks the neutrophil granule genes (LTF, DEFA3, MPO, ELANE, CEACAM8). Neither call can be checked on the strongest markers.
- Report only: plasmablasts and plasma cells (fine model) made up 0.2–37% of cells in COVID-19 donors and 0.02–0.4% in healthy donors.

**Zenodo 19581815.**
- At the coarse level, every Azimuth label matched except 17 HSPCs, which were called "Megakaryocyte precursor" (they match HSC/MPP at the fine level).
- Post hoc, not scored: at the fine level, CellTypist called the deposited "Naive B" cells memory and the "Memory B" cells naive. The markers side with CellTypist:
  - the cells labelled "Memory B" are IgD+, TCL1A+, CD23+ and CD27−, which is a naive profile;
  - the cells labelled "Naive B" are CD27+, IGHG1+ and AIM2+, which is a class-switched memory profile.
- **The deposited labels appear swapped.** CellTypist caught a label error in public data, which is the kind of check NDE annotations could offer.
- Report only: γδ T cells were called cytotoxic Tem/Temra, a known ambiguity for blood Vδ2 cells.

**GSE206289.**
- The authors describe most infant cell types switching to an interferon-high state. CellTypist's lineage calls were unaffected: 99.1–99.9% agreement in each ISG-high cluster.
- Agreement was 98.8% for infected infants and 99.7% for controls.
- One author cluster, C21 "CTLs", split between ILC/NK (1,022) and T cells (829). This echoes the mixed "CD8 T cell" cluster in PBMC 3k.
- Training-data overlap: this GEO series became public in 2025, after the v2 models (2022). For the two Zenodo sets, overlap with CellTypist's training data was not checked.

## What the exemplars add

- **Step 5 caught a real defect in a delivered server.** The defect passed 90 verifier tests and 33 acceptance calls, because no test dataset crossed scanpy's 8,192-cell threshold. Verification should include inputs at realistic scale. Per-dataset annotations should record "executable only with workaround" as its own state.
- **Writing expectations takes care.**
  - One NDE exemplar hypothesis (GSE153970's interferon response) contradicted the generating paper. It was corrected before running.
  - One negative control (GSE198542) was declared with a readout that cannot detect the defect it was meant to catch.
  - Expectations drafted from catalog metadata need checking against the generating paper. Negative controls need a readout that can see them.
- **Deposited labels are not ground truth.** One of the three author label sets looks swapped (Zenodo 19581815, naive vs memory B). Another, the "Neutrophil" cluster in Zenodo 20988712, is doubtful on its own markers. Agreement with author labels measures agreement, not correctness.
- **Effort.** The tool runs took minutes: about 2 minutes per decoupler dataset and under 1 minute per CellTypist call. Most of the effort went into choosing datasets, reading papers to set expectations, diagnosing the defect, and the post-hoc marker checks.

## Limits

- Three exemplars per tool is a small sample; the counts above are not rates.
- Live downloads: the decoupler networks and CellTypist models are fetched at run time. The CellTypist models are v2 (2022-07-16).
- Expectation thresholds were set by us, not taken from the papers. Agreement thresholds for CellTypist compare against author labels, which are themselves cluster-level calls.
- Only Linux x86_64 (WSL2) was tested.
