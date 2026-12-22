# lazyGas

`lazyGas` is an R package for genetic association studies (GWAS/QTL mapping). It
loads genotypes from GDS files (via [GBScleanR](https://github.com/tomoyukif/GBScleanR)
or `vcf2gds()`), stores association outputs in a companion Parquet dataset, and
provides a marker scan (Profile P), CDS gene tests (Profile G), peak calling,
candidate-gene listing, lead-marker sensitivity comparison (`compareAssoc()`),
variant visualization, interactive HTML reports, cross-trait analysis,
fine-mapping helpers, a thin **pipeline runner** Shiny app (`runLazyGasRunner()`),
and a **phenotype explorer** Shiny app (`runLazyGasExplorer()`; GWAS / locus plots
plus optional local LLM support). Current release: **0.12.0**. See
`inst/NEWS.md`.

## Environment setup

Follow these steps before running analyses or demos.

### 1. System requirements

| Component | Required | Notes |
|-----------|----------|-------|
| R | Yes | R ≥ 4.1 recommended (`tools::R_user_dir()` for cache paths) |
| GNU make, C++11 | Yes | Listed in `SystemRequirements` for dependency builds |
| [GBScleanR](https://github.com/tomoyukif/GBScleanR) | Yes | Hard dependency; install from GitHub before `lazyGas` |
| Network | First install | CRAN/Bioconductor/GitHub downloads; Ollama image pull if using Apptainer LLM |

### 2. Install core R packages

```R
install.packages(c(
  "ggplot2", "arrow", "jsonlite", "dplyr", "cowplot",
  "parameters", "gaston", "vcfR", "plotly", "htmltools",
  "reactable", "devtools"
))
```

Install **GBScleanR** from its GitHub repository (see link above), then install
**lazyGas**:

```R
if (!requireNamespace("devtools", quietly = TRUE))
  install.packages("devtools")

devtools::install_github("tomoyukif/lazyGas", build_vignettes = TRUE)
```

For a local checkout, load the package without installing:

```R
devtools::load_all("/path/to/lazyGas")
```

### 3. Optional R packages (by feature)

| Package | Used for |
|---------|----------|
| `shiny` | `runLazyGasRunner()` pipeline UI; `runLazyGasExplorer()` phenotype explorer |
| `base64enc` | Static Manhattan PNGs in HTML reports / explorer (`what = "scan_png"` style) |
| `rrBLUP` | Optional engine in `compareAssoc()` (P3D / EMMAX-style lead retests) |
| `DBI`, `RSQLite` | Listed in Suggests; companion storage is Parquet |
| `processx` | Background Ollama server from R |
| `httr2`, `curl` | Local LLM HTTP calls |
| `rentrez` | Literature evidence in phenotype explorer (optional) |
| `BiocStyle`, `knitr`, `rmarkdown` | Building vignettes |
| `testthat` | Running package tests |

`plotly`, `htmltools`, and `reactable` are **Imports** (interactive reports and
explorer plots). Install as needed for Suggested features, for example:

```R
install.packages(c("shiny", "base64enc", "DBI", "RSQLite", "processx", "httr2", "curl"))
```

### 4. Optional local LLM (phenotype explorer)

Ranking and evidence collection work without an LLM. For natural-language query
parsing and explanations, use either:

**A. Apptainer / Singularity (recommended on HPC; no host `ollama` binary)**

- Install [Apptainer](https://apptainer.org/) or Singularity and ensure
  `apptainer` or `singularity` is on `PATH` (or set `LAZYGAS_APPTAINER_BIN`).
- In R:

```R
library(lazyGas)
configureLazyGasOllama(model = "llama3.2:3b")  # pull image + install CLI wrapper
startLocalLLM(model = "llama3.2:3b")           # serve + pull model
```

Models and cache default to `lazyGasOllamaHome()` (override with
`LAZYGAS_OLLAMA_HOME`). Shell alternative:

```bash
bash inst/apptainer/build_ollama_sif.sh
export LAZYGAS_OLLAMA_SIF="$HOME/.cache/lazygas/ollama/ollama.sif"
```

**B. Host Ollama**

- Install [Ollama](https://ollama.com/) and ensure `ollama` is on `PATH`.
- In R: `startLocalLLM(model = "llama3.2:3b")`.

In the Shiny explorer: **Setup Ollama (Apptainer)** → **Start Ollama** → **Pull model**.

### 5. Verify the installation

```R
library(lazyGas)
out_dir <- tempfile("lazygas_check_")
runDashboardDemo(out_dir = out_dir)
# Expect: {out_dir}/lazygas_dashboard.html
```

Run tests from a source checkout:

```bash
Rscript -e 'devtools::test()'
```

## Vignette

```R
browseVignettes(package = "lazyGas")
```

The vignette walks through the full workflow and repeats the environment setup
with more detail (companion storage, optional LLM, demos).

## Demos

Bundled sample data lives under `inst/extdata/` (`sample.gds`, phenotype CSVs,
demo annotation, SnpEff VCF, expression tables, and ortholog table). After
installing or `devtools::load_all()`, run end-to-end demos without your own files.

**Dashboard demo** (variant viewer + interactive summary):

```R
runDashboardDemo(out_dir = "demo_output")
# -> demo_output/lazygas_dashboard.html
```

**MVP feature demo** (v0.6+ APIs: `runLazyGas()`, GWAS QC, multi-trait peaks,
fine-mapping):

```R
runMvpDemo(out_dir = "demo_output/mvp")
# -> demo_output/mvp/lazygas_mvp_report.html
```

**Phenotype explorer demo** (v0.7+ evidence ranking + optional local LLM;
v0.9.0+ GWAS / locus dashboard plots in the explorer; v0.9.1+ separate pipeline
runner):

```R
runExplorerDemo(out_dir = "demo_output/explorer")
# -> demo_output/explorer/phenotype_explorer_report.md

runLazyGasRunner()       # Shiny UI — run scan → candidate (paths on disk)
runLazyGasExplorer()     # Shiny UI — explore / rank (after runner or demo)
# Tabs: GWAS overview, Local LLM, Ranked genes, Evidence, Locus / variants, Chat
```

**Two-app workflow:** use **`runLazyGasRunner()`** once to build companion-store
results, then **`runLazyGasExplorer()`** to explore and rank candidates.

After **Load project**, use **GWAS overview** to set the active phenotype and
inspect phenotype/Manhattan/peak views. Configure optional local LLM settings
on **Local LLM**. Use **Ranked genes** for phenotype-query inputs and
**Rank candidates**. Then select a gene and open **Locus / variants**
(set a GFF path in the sidebar for the variant viewer; demo default is
`inst/extdata/demo_annotation.gff`).

During long-running **Rank candidates** / **Generate explanation** / **Ask**
actions, the explorer shows progress and temporarily disables action buttons to
avoid duplicate submissions.

In the explorer, enter the **filesystem path** to the GDS (not an uploaded copy).
The companion folder `sample.lazygas` must sit in the same directory.

```R
paths <- resolveLazyGasPaths("demo_output/explorer/sample.gds")
lg <- buildLazyGas(paths$gds, companion_path = paths$companion)
lg <- restorePhenoFromStore(lg)
```

From the shell at the package root:

```bash
Rscript inst/demo/run_dashboard_demo.R demo_output
Rscript inst/demo/run_mvp_demo.R demo_output/mvp
Rscript inst/demo/run_explorer_demo.R demo_output/explorer
```

## Usage

### Loading input data

Genotypes stay in the GDS file; association results go to a companion folder
`path/to/your/input.lazygas/` (Parquet).

From a VCF, `vcf2gds()` reads the file once and writes a biallelic GDS. When
the VCF contains sites with two or more ALT alleles, it also writes a
multi-allelic GDS. Pass the biallelic file to `buildLazyGas()`. Pass the
multi-allelic file when Profile G should use those sites. A GDS written by
`gbsrVCF2GDS()` can be opened the same way for Profile P and for Profile G
without multi-allelic columns.

```R
library(lazyGas)
library(GBScleanR)

converted <- vcf2gds(
  vcf_fn = "path/to/input.vcf",
  out_biallelic = "path/to/input.biallelic.gds",
  out_multi = "path/to/input.multi.gds"
)
lg <- buildLazyGas(
  gds_fn = converted$biallelic,
  multi_gds_fn = converted$multi,
  load_filter = TRUE,
  overwrite = FALSE
)
```

An existing biallelic GDS:

```R
gds_fn <- "path/to/your/input.gds"
lg <- buildLazyGas(gds_fn = gds_fn, load_filter = TRUE, overwrite = FALSE)
```

### Marker QC

`qcMarkers()` computes missingness and MAF from GT / dosage. Defaults are
missing <= 0.2 and MAF >= 0.05. Multi-allelic sites are kept or dropped as
sites.

```R
lg <- qcMarkers(object = lg, missing = 0.2, maf = 0.05)
```

### Phenotype data

```R
pheno <- read.csv("path/to/phenotype_data.csv")
lg <- assignPheno(object = lg, pheno = pheno, rename = "Trait1")
# assignPheno(..., persist = FALSE) keeps the assignment in this process only
```

### Association scan (Profile P)

Continuous phenotypes are standardized internally for regression; stored
`Coef.*` columns (e.g. `Coef.add`) are rescaled to **original phenotype units**
(change in trait per genotype unit). Binary traits use the GLM log-odds scale.
Profile P uses biallelic markers, including biallelic indels.

```R
conv_fun <- makeConvFun(geno_format = "dosage", n_levels = 3)
scanAssoc(
  object = lg,
  formula = "add + dom",
  conv_fun = conv_fun,
  geno_format = "dosage"
)
```

For GWAS with a mixed model, set `method = "mlm"` and
`geno_format = "genotype"` (or `"corrected"`). Continuous traits use a Wald
test. Binary traits use the gaston logistic mixed-model score test.

```R
scanAssoc(object = lg, geno_format = "genotype", method = "mlm")
```

### Peak calling, recalc, and candidates (Profile P)

```R
callPeakBlock(object = lg, signif = 0.05, threshold = 0.8)
recalcAssoc(object = lg, refine_position = FALSE, n_threads = 1L)

gff <- rtracklayer::import.gff("path/to/genes.gff")
listCandidate(object = lg, gff = gff, recalc = TRUE)
```

`callPeakBlock()`, `recalcAssoc()`, and `listCandidate()` accept `pheno` and
`skip_done` so unfinished phenotypes can be resumed.

Or run the core steps in one call:

```R
lg <- runLazyGas(
  object = lg,
  steps = c("scan", "peakcall", "recalc", "candidate"),
  gff = gff,
  formula = "add + dom",
  conv_fun = conv_fun,
  geno_format = "dosage"
)
```

### Gene tests (Profile G, v0.12.0+)

Profile G tests CDS exons. Markers outside those exons, including introns and
flanks, stay out of the gene test and the gene-gene r^2. Kinship and the
genome-wide PC1 come from biallelic markers. Default peak alpha is 0.05.
Candidates are peak member genes, ordered by chromosome, gene start, and
`gene_id`.

```R
gff <- rtracklayer::import.gff("path/to/genes.gff")
lg <- testGeneAssoc(object = lg, gff = gff)
lg <- callGenePeak(object = lg, gff = gff, alpha = 0.05, threshold = 0.8)
lg <- listGeneCandidate(object = lg, gff = gff)
```

Pass `use_multi = TRUE` when the multi-allelic GDS recorded by `buildLazyGas()`
or given as `multi_gds_fn` should contribute ALT dosage columns. External gene
p-values can be registered with `assignPvalues(..., unit = "gene", gff = gff)`
when every `gene_id` matches the GFF.

Or run the gene steps in one call:

```R
lg <- runLazyGas(object = lg, profile = "G", gff = gff)
```

The default `runLazyGas()` profile is P.

### Companion groups tables (v0.11.2+)

`recalc/groups` parquet files can differ in width across phenotypes (empty
stubs vs full grouping tables). From **0.11.2**, `lazyData(..., dataset =
"groups")` and `makeInteractiveSummary()` no longer assign
`meta$recalc_groups_col_names` when the length does not match `ncol(df)`, so
HTML export does not abort on heterogeneous companions. Empty groups writes
use the full six-column schema; meta colnames are not shrunk by narrower
writes. See `inst/NEWS.md`.

### Lead sensitivity comparison (`compareAssoc`, v0.11.1+)

After peak calling (and preferably `recalcAssoc()`), retest **peak lead
markers only** with alternative single-marker engines and compare them to the
primary scan (including external results brought in with `assignPvalues()`,
e.g. GEMMA):

```R
cmp <- compareAssoc(
  object = lg,
  methods = c("glm", "mlm", "rrBLUP"),  # rrBLUP skipped with a warning if not installed
  source = "recalc",
  store = TRUE
)
# cmp has P_primary / P_glm / P_mlm / P_rrBLUP (and Coef_* / negLog10P_*)
```

- Genome-wide kinship is computed once and shared by `mlm` (gaston LMM) and
  `rrBLUP` (P3D-style scores).
- Conditional / multi-locus structure stays in `recalcAssoc()` /
  `conditionalAssoc()`; FarmCPU / BLINK / MLMM are out of scope here.
- Stored tables: companion `compare/`; retrieve with
  `lazyData(lg, dataset = "compare", pheno = "Trait1")`.

### Extract results

```R
scan <- lazyData(object = lg, dataset = "scan", pheno = "Trait1")
peakcall <- lazyData(object = lg, dataset = "peakcall", pheno = "Trait1")
recalc <- lazyData(object = lg, dataset = "recalc", pheno = "Trait1")
cmp <- lazyData(object = lg, dataset = "compare", pheno = "Trait1")
gene_scan <- lazyData(object = lg, dataset = "gene_scan", pheno = "Trait1")
gene_peak <- lazyData(object = lg, dataset = "gene_peak", pheno = "Trait1")
gene_candidate <- lazyData(object = lg, dataset = "gene_candidate", pheno = "Trait1")
```

After several scans, `plotCompareManhattan()` overlays the Manhattan plots and
`comparePeakOverlap()` returns peak intervals with FDR <= 0.05 that overlap
between two peak tables. `mapTraitNames()` applies an external name map when
batch labels differ.

`haploPlot()` titles include peak `-log10P` and `Coef.add` (original units for
continuous traits).

### AI HTML report (`llm_report`, Phase 2 E path)

**Workflow:** finish the without-LLM pipeline through `listCandidate()` (and
credible sets as needed), then call `llm_report()`. There is no `use_llm`
flag — LLM entry points require a reachable local Ollama and **error** if it
is down. Non-LLM analysis ends at `listCandidate()`.

`llm_report()` ranks candidates and writes a fixed-skeleton HTML report with
per-source LLM evidence. Call `writeLazyGasExploreConfig(work_dir, ...)` first;
`work_dir` (with `config.yaml`, including `mapping_mode`) is **required**.

#### Required inputs

| Input | Required? | Role |
|-------|-----------|------|
| LazyGas object + companion store | Yes | Scan / peaks / candidates / credible sets |
| `gff` | Yes | Gene windows and Gene↔transcript/protein map |
| Credible sets for reported peaks | Yes | Fine-map channel; run `runFineMapping()` (or equivalent) beforehand |
| `work_dir` + explore `config.yaml` | Yes | E working directory (`mapping_mode` = `gwas` or `qtl`) |
| Candidate table | From store or `candidate=` | Gene_ID list for the phenotype / peaks |
| Local LLM (Ollama) | **Yes** | Health-checked at entry; unreachable → `stop()` |

#### Optional E inputs

| Input | Argument | Role |
|-------|----------|------|
| Functional annotation table | `ann` | Free text, GO, KEGG, domains (columns classified via LLM) |
| SnpEff table | `snpeff` | Variant→gene effects (E2); optional if CS+GFF suffice |
| Expression matrix | `expr_mat` | E4 tissue / specificity metrics (see below) |
| Expression sample map | `expression_sample_map` | Raw sample text for the expression score, and the text E4 labels |
| InterProScan intervals | `interpro` | Domain overlap with a variant (E2) |

Only fixed Phase 2 sources above are wired. Literature KG fetch and
GO/KEGG **de novo** acquisition are **not** part of this path (Phase 3).

#### Expression matrix (E4 / TPM)

Pass **abundance** values (TPM, counts, FPKM, logTPM, and similar)—not
row-wise Z-scores. Yanai τ and relative-height percentiles assume a
non-negative quantity scale.

If the median per-gene row SD falls in about `[0.8, 1.2]`, the pipeline
**warns** and records the check in run metadata, but does **not** hard-stop:
metrics alone cannot prove the matrix is row-Z, so the final call is yours.
To suppress τ / relative height when you know the input is row-Z, set
`matrix_scale: row_zscore` in the explore `config.yaml` from
`writeLazyGasExploreConfig()`.

Pass `expression_sample_map` with the matrix. `sample` must match column
names. Free text in `tissue`, `stage`, `condition`, or `organ` (a TENOR
`data_description` may sit in `tissue`) is matched to
`inst/extdata/expression_coarse_vocab.yaml` at word boundaries. Column names
stay sample IDs and are not read as tissue names when the map is supplied.
`llm_report()` assigns these tissue, stage, and condition labels once, before
ranking and peak sections, and reuses that table for every peak.

**Caution — first matching word.** On each axis, if several vocabulary terms
occur in the same text, the one that starts earliest is kept. A longer term
wins only when both start at the same character. A description that names a
broad organ before a more specific part is therefore labeled with the earlier
word: text that begins “shoot system” and later says “flag leaf” is `shoot`,
not `leaf`. Put the label the report should use first, or shorten the text to
that term, when this order would misstate the sample. The same earliest-start
rule applies to names the LLM accepts below.

**Unlisted plant structures.** Samples the coarse list marks as tissue
`other` are not pooled under that label when the local LLM recognizes a
leftover phrase. Gene IDs, accessions, and ontology IDs are stripped, and the
short leftovers are sent once (cached in the explore work directory). A phrase
accepted as a plant tissue, stage, or condition is stored as its own label, so
`aleurone` stays `aleurone`. A sample already labeled `shoot` or `leaf` is not
reclassified, even if a later word is more specific. Person names, methods,
and generic words are dropped. If the model omits a phrase or the call fails,
that axis stays `other` or `not_available`.

The expression **ranking** score does not use these coarse labels. A sample
counts when a query tissue or stage word occurs as a substring of the raw
sample-map text (`tissue`, `stage`, `condition`, or `organ`).

`download_tenor` on `llm_report()` does not fetch expression. Pass `expr_mat`
and `expression_sample_map`. `downloadTenorExpression()` is the fetch. If the
RAP-DB feature response is not JSON, that gene’s status is `lookup_failed`.
`no_transcript` means the JSON contained no transcript id. Either way the gene
is left out of the matrix and its expression score stays 0.

#### Numeric and implication checks

The sentence-level quality gate is not called from `llm_report()`. The report
does not rewrite prose so that every number sits on an allowlist, and it does
not append a grounding-failure list. When the model call for one source fails,
or the reply is not usable JSON, that source is replaced by a short English
template sentence. `run_metadata.json` records `quality_gate_wired: false`.

#### Narrative wording limits (A2 / E9)

- The Keywords / annotation paragraph summarizes the free-text annotation
  even when no phenotype keyword matches. A description such as a
  retrotransposon stays in that paragraph and in Integrated interpretation,
  and can count against the gene as a causal candidate. The keyword score
  itself stays unmatched. If the keyword claims are empty or do not quote a
  span, and annotation spans exist, the paragraph quotes those spans. An
  Ungrounded note is used only when the annotation text has no span.
- There is no Brief summary section. Channel prose goes straight into
  Integrated interpretation.
- Phenotype **related** expansions are **indirect lexical links**, not direct
  phenotype proof (cap 20 synonyms / related terms).
- Composite ranking scores in prose are **peak-relative**.
- Credible-set `resolution = "low"` means **not resolved** (display label);
  QTL reports must mention Wakefield ABF assumptions where PIP/CS are discussed.

#### HTML navigation (Hypothesis / Candidate → Evidence)

Per peak, the report order is **Hypothesis cards** → **Peak debate** →
**Candidate list** → **Evidence**. Gene_ID cells in Hypothesis cards and the
Candidate table link to `#evidence-gene-p<peak_ID>-<Gene_ID>` when that gene
has an Evidence block on the same peak. The peak id is part of the anchor so
the same gene on two peaks does not share one target. Champions or ranked
genes without an Evidence block stay plain text.

With the default `gene_select = "union_all"`, the pool is the composite top N
together with hypothesis-card champions and support genes. On a GWAS report,
Evidence is written for genes in that pool that have a credible-set variant in
the SnpEff table. Hypothesis-card champions in the pool are still written when
they have no such variant. A QTL report uses GFF-window overlap with the
credible-set interval in place of that SnpEff match. A supplied literature or
ortholog edge table is quoted in Evidence when a gene reaches a query phrase:
the line is the directed path, one edge is direct, and a longer path is
indirect. GO and KEGG paragraphs keep term names that match the phenotype
query. Domain prose is limited to domains that overlap a variant.

**Peak debate** compares the Candidate-list genes. Each role sees that gene's
Integrated interpretation and no score, claim row, or separate Plausibility
field. Recommend names one or more genes and the reasons, weighing the
evidence the interpretations cite rather than how firmly they are phrased.
Critique answers contradictions or weak points in those reasons; when no
counterargument holds, it says so. It may also name another listed gene when
that gene's interpretation supports it. Judge decides which side is better
supported, or that they are too close to call, and names one or more
higher-priority genes. Those genes are priority candidates, not a
determination of the causal gene. Judge text is checked for Gene_IDs outside
the candidate list and for numbers that do not appear in the supplied
interpretations.

**Genes in candidate region** (shown above the Candidate list) is the **CS∩GFF**
count for that peak: genes whose E-path GFF windows overlap the credible-set /
report region. It is **not** the Candidate list row count and **not** the
Evidence gene-set size (`gene_select`). Ranked candidates can sit near the peak
without overlapping the CS interval, so the list can be non-empty while the
region count is smaller—or vice versa when GFF windows cover more genes than
the displayed top_n table. Counting uses `gff_windows` when the E path runs;
it does not treat rank `Gene_start` alone as a zero-width gene.

#### Out of scope for Phase 2

| Item | Status |
|------|--------|
| Shiny **AI report** tab (design track C) | Deferred — not a Phase 2 completion requirement |
| Phase 3 (literature KG, AmiGO/KEGG de novo fetch, DAG/map walks) | Explicitly later; not required to close Phase 2 |
| Sub-agent orchestration (track D) | Not adopted |

Existing Shiny apps (`runLazyGasRunner()`, `runLazyGasExplorer()`) remain
supported for pipeline / ranking UI; they are not the Phase 2 AI HTML report
surface.

## Contributing

Issues and pull requests are welcome on
[GitHub](https://github.com/tomoyukif/lazyGas).

## License

GPL-3 — see [LICENSE](LICENSE).
