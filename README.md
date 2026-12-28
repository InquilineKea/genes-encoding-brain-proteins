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

## Pathways & developmental expression workbench

Open [pathways.html](pathways.html). The original 140 study symbols are preserved;
42 reviewed canonical molecular machinery context proteins are separately
marked as **not** members of the three selected study rosters. NRXN1 uses its
reviewed long alpha representative Q9ULB1, not every isoform.

- Reactome release 99 human UniProt-to-pathway all-level mapping plus hierarchy:
  1,973 distinct gene–pathway pairs across 696 pathways, evidence-code sets
  retained (2,397 raw mapping rows). Gene Ontology P/F cross-references from
  reviewed UniProt records: 2,714 annotations, with evidence attribution.
  Sixteen transparent module definitions use exact roots plus descendant
  is_a/part_of GO paths (no regulates traversal) and Reactome hierarchy.
  Molecular routes are explanatory stations, not inferred physical interactions.
- BrainSpan RNA-seq Gencode v10 gene-level RPKM source ZIP:
  https://brainspan.org/api/v2/well_known_file_download/267666525 ;
  SHA256 c0e7293bcffde300272b56643ac17706268f4d4617eb5975f3fe8e2dd38b3b66 .
  52,376 source rows, 524 tissue samples, 42 donors, 26 sampled structures.
  Exact stable Ensembl (or Entrez) matching: 139 study genes, 42 companion
  genes. ATP2A1-AS1 missing; three historical symbols matched through stable IDs.
  The public derived data contain **only donor-balanced age-bin/region
  median, quartiles, donor count, tissue count**, rounded to five significant
  digits. No donor IDs or raw sample-level profiles. A pooled neocortex
  computes median among sampled cortical regions within donor before between
  donor aggregation; its changing composition is explicitly labeled.
  Single-donor medians shown with dashed/hollow marks; quartiles suppressed.
- Raw or log display, within-gene relative heatmaps, matched region and age,
  evidence filters, overlap matrix, CSV export and explicit absent data.

Sources: [Allen BrainSpan](https://brainspan.org/static/download.html) (BrainSpan
Atlas of the Developing Human Brain, Allen Institute and collaborators,
noncommercial educational derived summaries; cite the original dataset);
[Reactome download](https://reactome.org/download/) (annotation data CC0);
[UniProt](https://www.uniprot.org/help/license) (CC BY 4.0);
[Gene Ontology Consortium](https://geneontology.org/page/use-and-license)
(CC BY 4.0 ontology version releases/2026-07-26, accessed Dec 28 2026).
The release-specific GO source URL is https://purl.obolibrary.org/obo/go/go-basic.obo .
The SHA256 of the ontology snapshot is b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc.
Rebuild compact public data from official sources using the two scripts.
Loaded source snapshots can change across retrieval dates, so exact counts may differ.

```sh
python3 pathway_fetch.py --source-dir /tmp/brain-pathway-source
python3 pathway_extract.py --source-dir /tmp/brain-pathway-source
node test.cjs
node pathway-test.cjs
```
