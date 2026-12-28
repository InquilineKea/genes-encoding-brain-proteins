# Genes Encoding Brain Proteins · Intelligence & Dendritic Complexity

A public educational evidence atlas. It separates population-level gene associations,
rare coding-variant gene tests, and gene expression linked to human neuronal morphology.
No individual predictions, private sequence, or personal genotype data.

**Data:** 140 exact study symbols (52 Sniekers/Posthuma 2017; 26 van den Berg/Abdellaoui/Martin 2026;
62 Driessens/Goriounova 2023). These three selected source rosters do not share an exact symbol,
which says nothing about the overlap of broader candidate-gene sets or biological mechanisms.
One 2017 locus is noncoding (ATP2A1-AS1). Reviewed human UniProtKB protein accessions map 139
entries; 135 have at least one classified compartment annotation. General cell membrane is never
interpreted as a spine. Experimental/inferred annotation tiers preserve the database's source
and evidence codes and are not direct adult human cortical-neuron localization measurements.

## Reproduction / provenance

The compact data file contains factual source table values and database annotations. Study symbols and
publication numerical facts are not personal data. No raw participant IDs or individual intelligence
scores are included. Original source citations, methods and caveats are displayed in the UI.

- [2017 common-variant paper](https://doi.org/10.1038/ng.3869). Original
  [Supplementary Note](https://pmc-oa-opendata.s3.amazonaws.com/PMC5665562.1/NIHMS871043-supplement-1.docx)
  "Gene Summaries for implicated genes" provides 47 significant MAGMA genes plus the last
  five single-SNP-only genes. The exact source list is extracted in document order.
- [2026 rare-variant paper, Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13754570/#Tab2).
  The study is published 5 Oct 2026; 26 significant genes (FDR <1%) across observed and
  combined fluid-intelligence scores, not 26 individual variants. Table 2 values are transcribed
  in `extract.py`; omnibus SKAT-O coefficients remain null, never fabricated. The 5 observed-only
  threshold-pass indicators come from the paper text, independently of most-significant test type.
- [2023 RNA/neuronal phenotype paper](https://doi.org/10.1038/s41467-023-39946-9) and
  [original source-data workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10345092.1/41467_2023_39946_MOESM4_ESM.xlsx).
  Figures 3E and 4G contain selected 42 TDL and 33 AP gene rows (13 overlap, union 62). Source
  R² and sign of the t statistic give signed r. These are expression associations, not genetic
  perturbation effects. Figure 3A has 110 numeric TDL cells matching article caption n.
  Figure 4C workbook has 258 numeric AP values (group n 53/85/53/27/14/26) whereas caption
  reports 182 analyzed cells (43/54/26/21/12/26); the web viewer prominently labels this discrepancy
  and does not assert the raw workbook is the exact analysed sample.
- [2018 Goriounova/Mansvelder eLife study](https://elifesciences.org/articles/41714) and
  [public Dryad dataset](https://doi.org/10.5061/dryad.83dv5j7) linked in separate direct human-neuron
  measurement section. No individual intelligence scores are imported.
- Reviewed human UniProtKB / GO location evidence retrieved 28 Dec 2026. `extract.py`
  uses the primary UniProt REST API and preserves accessions, source terms and evidence. Reviewed
  current symbols match six historical aliases (CCDC101, SEPT3, SEPT4, EFTUD1, FAM109B, TROVE2).
  Experimental annotation means experimental GO codes (including high-throughput codes)
  or UniProt ECO:0000269, but tissue/cell/species-specific interpretation requires reading primary citation.
  No claimed universal neuron localization or causal mechanistic map.

Recreate `data.json` by downloading primary Supplementary Note as `sniekers1.docx` and 2023
workbook as `goriounova-source.xlsx` into a temporary directory alongside `extract.py`, running
Python 3 with internet access for UniProt, then copying the generated `atlas-data.json` over
`data.json`. UniProt snapshots may change over time. No third-party npm dependencies.
All original publication and database links are available in the application.

```sh
python3 -m http.server 8080
node test.cjs
```

## Modeling notes
The branching geometry lab is a deterministic illustrative 2-D tree, not a reconstruction and not
a model of intelligence or any gene perturbation. Its cumulative length and Sholl circle intersections
are computed from drawn segments. TDL and AP figures display separately sourced cell measurements.

The passive cable workbench uses an explicit synthetic tree with segment axial conductance and
half-segment membrane leaks, steady 1 pA distal stimulation, and exact tree elimination of the
linear Kirchhoff system. It reports soma/tip voltage, input resistance and current-conservation
residuals; Rall-type radius exponents, axial resistivity and membrane resistance are adjustable.
It is an educational passive steady-state coarse compartment model, not active spiking or a
mechanistic model of the associated genes. Analytical and current-conservation tests are included.
