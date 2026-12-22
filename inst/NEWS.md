# lazyGas release history

Newest entries first. Version numbers follow semantic ordering; dates reflect
the release or documentation update for that version.

---

## Changes in version 0.12.0 (2026-12-22) — Profile G and genotype QC

### Input and QC
+ Add **`vcf2gds()`**. It reads a VCF once with `SeqArray::seqVCF2GDS()` and
  writes a biallelic GDS plus an optional multi-allelic GDS. INFO and FORMAT
  fields are kept. Sites with no ALT are omitted from both files.
+ A GDS written by `gbsrVCF2GDS()` remains valid for Profile P and for Profile G
  without multi-allelic columns.
+ Open a multi-allelic GDS with `SeqArray::seqOpen()`. `loadGDS()` is for the
  biallelic GDS.
+ Accept biallelic SNPs and indels as scan input.
+ Count alleles when the GDS stores either `REF,ALT` or `REF/ALT`.
  `buildLazyGas(create_gds =)` writes the slash form, and Profile P keeps
  those biallelic markers.
+ `qcMarkers()` reads GT from a `create_gds` file through GBScleanR when the
  SeqArray genotype node is absent.
+ Add **`qcMarkers()`**. Missingness and MAF are computed from GT / dosage.
  Defaults stay missing <= 0.2 and MAF >= 0.05. Multi-allelic QC is site-level.
+ Profile P scans biallelic markers. Profile G can split kept multi-allelic
  sites into ALT dosage columns.
+ Require **GBScleanR (>= 2.7.0)** so `validMar()` is logical.

### Profile G
+ Add **`testGeneAssoc()`**, **`callGenePeak()`**, and **`listGeneCandidate()`**.
+ Gene tests use CDS exons only. Representatives with imputed dosage r^2 >= 0.99
  are dropped. Genes with at most 40 representatives use unphased string
  haplotypes; larger genes use centered principal components.
+ Quantitative gene tests reuse one null variance (P3D) and a genome-wide GRM
  from biallelic markers. Binary Profile G reuses one logistic mixed-model null
  for score tests.
+ Genome-wide BH uses genes with finite p-values. Peaks keep Gene-FDR <= alpha
  genes and join same-chromosome genes whose maximum CDS-marker r^2 is >= 0.8.
+ Candidate rows are peak member genes, ordered by chromosome, gene start, and
  `gene_id`.
+ **`assignPvalues(unit = "gene")`** registers external gene p-values after GFF
  ID checks. The default `unit = "marker"` keeps marker registration.
+ **`runLazyGas(profile = "G")`** runs `gene_scan`, `gene_peak`, and
  `gene_candidate`. The default profile is P.
+ Retrieve Profile G tables with `lazyData(..., dataset = "gene_scan")`,
  `"gene_peak"`, or `"gene_candidate"`.

### Profile P and infrastructure
+ Binary **`scanAssoc(method = "mlm")`** uses the gaston logistic mixed-model
  score test. Quantitative `mlm` stays a Wald test. Binary `glm` and
  `recalcAssoc()` stay logistic regression.
+ Prepare an unprepared biallelic GDS once under a lock, then open later
  sessions as a read-only `GbsrGenotypeData` object.
+ **`closeGDS()`** for `LazyGas` calls `SeqArray::seqClose()` so the next open
  does not inherit the previous sample or variant selection. Filters stay in
  memory.
+ Add `pheno` and `skip_done` to peak calling, recalculation, candidate listing,
  and Profile G steps. Empty peak or candidate results are stored as completed.
+ Reuse chromosome genotypes across phenotypes in `callPeakBlock()` and use
  `n_threads` in the LD calculation.
+ Lock companion writes, including `meta.json`, snapshots, and the inputs
  manifest.
+ **`assignPheno(persist = FALSE)`** assigns phenotypes in memory and leaves
  `meta.json` and the snapshot unchanged.
+ Reduce `.snpeff_index()` memory by keeping chromosome and position for all
  variants and reading `@ANN` only inside peak ranges.
+ HTML reports distinguish an empty candidate table from a failed candidate
  step. Shared HTML titles use labels. Profile G reports show Profile and
  Gene-FDR.
+ `plotPeaks()` draws an empty peak table without requiring a hover column.
+ Add **`mapTraitNames()`**, **`plotCompareManhattan()`**, and
  **`comparePeakOverlap()`** for batch name maps, overlaid Manhattan plots, and
  FDR <= 0.05 peak-interval overlap. Scan tables record the p-value kind.
+ Document `vcf2gds()`, `qcMarkers()`, and Profile G in the README and vignette.

---

## Changes in version 0.11.2 (2026-12-03) — groups parquet colnames safety

### Companion store / interactive reports
+ Fix crash in `makeInteractiveSummary()` / `lazyData(..., dataset = "groups")`
  when per-phenotype `recalc/groups_*.parquet` tables do not share one column
  width with companion `meta$recalc_groups_col_names` (e.g. 5-column rows vs
  6-name meta, or empty stubs). Previously `colnames<-` raised
  `'names' attribute [n] must be the same length as the vector [m]`.
+ Apply meta colnames only when `length(col_names) == ncol(df)` (same rule as
  candidate tables); also harden `snpeff` reads the same way.
+ Do not shrink global `recalc_groups_col_names` when writing narrower groups
  tables. Empty recalc groups now use the full canonical six-column schema.

---

## Changes in version 0.11.1 (2026-12-02) — compareAssoc sensitivity

### compareAssoc
+ Add **`compareAssoc()`** to retest peak **lead markers only** with
  single-marker engines (`glm`, gaston `mlm`, optional `rrBLUP`) after
  `callPeakBlock()` / `recalcAssoc()`.
+ Primary scan p-values (including external GEMMA via `assignPvalues()`) are
  joined as `P_primary`; genome-wide kinship is shared by `mlm` and `rrBLUP`.
+ Results are returned as a comparison table and optionally stored under
  companion `compare/`; retrieve with `lazyData(..., dataset = "compare")`.
+ FarmCPU / BLINK / MLMM are intentionally out of scope (use `recalcAssoc` /
  `conditionalAssoc` for conditional peak structure).

---

## Changes in version 0.11.0 (2026-10-23) — LLM required on agentic

### LLM entry contract
+ Removed `use_llm` / `query_use_llm` / ignored `use_llm_relevance` from
  `llm_report()`, `phenotypeQuery()`, `classifyAnnColumns()`,
  `explainPhenotypeCandidates()`, `answerPhenotypeQuestion()`,
  `runPeakDebateV1()`, and related internals.
+ Without-LLM analysis ends at `listCandidate()`. LLM features require a
  reachable Ollama endpoint and `stop()` when unreachable (no whole-report
  template / deferred-debate path).
+ Peak debate runs recommend → critique → judge via `llmChat`.
  The input is each candidate's Integrated interpretation. Scores, claim
  rows, and the code Plausibility label are not separate inputs.
  Recommend names one or more genes and the reasons. Critique answers those
  reasons, or says when no counterargument holds, and may add another gene
  from its interpretation. Judge decides which side is better supported, or
  that they are too close to call, and names one or more priority genes.
  That list is a priority, not a determination of the causal gene.
+ GO ancestor expansion auto-downloads `go-basic.obo` into the ID cache when
  missing.
+ Expression sample labels are assigned once at the start of `llm_report()`,
  from sample-map free text matched to the coarse vocabulary at word
  boundaries. The earliest term on an axis wins. Tissue `other` may keep an
  LLM-accepted plant structure, stage, or condition as its own label.
+ Keywords / annotation still summarizes the free-text description when no
  phenotype keyword matches. If claims do not quote a span, the paragraph
  quotes the annotation text. An Ungrounded note remains only when there is
  no span. The keyword score stays unmatched.
+ Brief summary is no longer generated. Channel prose is passed directly to
  Integrated interpretation.
+ Evidence heading ids are `#evidence-gene-p<peak_ID>-<Gene_ID>`.
+ Hypothesis-card champions remain in Evidence when no credible-set variant
  is assigned to the gene. The default pool is still `gene_select = "union_all"`.
+ A supplied literature or ortholog path is quoted in Evidence. One edge is
  direct; a longer path is indirect.
+ GO and KEGG narratives keep term names that match the phenotype query.
  Domain prose keeps domains that overlap a variant.
+ The sentence-level quality gate is not called from `llm_report()`. A short
  English template remains only when that source's model call fails or the
  JSON cannot be read. The gene-by-claim grid is not rendered.
+ `llm_report(download_tenor=)` does not fetch expression. Pass `expr_mat`
  and `expression_sample_map`. The expression score matches query tissue words
  against the raw sample-map text, not the coarse labels.
+ `downloadTenorExpression()` records `lookup_failed` when the RAP-DB feature
  response is not JSON, and `no_transcript` when that JSON has no transcript.
+ `plotPeaks()` draws a white line in the gap between chromosomes.

---

## Changes in version 0.10.0 (2026-10-13) — interactive scores + finemap CS coords

### Interactive summary: phenotype rank scores
+ `makeInteractiveSummary(what = "score")` shows the phenotype-rank table.
  With `what = c("candidate", "score")`, score columns are joined onto the
  candidate list (by `Gene_ID` + `peak_ID` when present). `evidence_json` /
  `query_id` stay out of the HTML display.
+ Inactive `score_*` channels are forced to **0** when ranking and when
  reading `lazyData(..., dataset = "phenotype_rank")` (active sources from
  `phenotypeRank` metadata).
+ Finemap PIP mapping: remove `.e_enrich_cs_coords()` (including the agentic
  E0/llm_report path). Credible-set rows must already carry `Chr`/`Pos` from
  `calcCredibleSet()`; no peak-block coordinate backfill.

### Hardening track note
+ without-LLM I/O + scoring hardening on `master` is complete for this pass.
  Layer B Benchmark runner remains deferred (see
  `ai_assited_genetics/manuscript/lazygas/nollm_lazygas_benchmark_plan.md`).

---

## Changes in version 0.9.2 (2026-10-09) — agentic sync of without-LLM 01/02

### I/O + scoring contracts (from master)
+ Companion store **parquet only**; `output_list` removed (wide candidate always).
+ `inputs_manifest.json` + mismatch **warning**; HTML defaults under companion
  `reports/`; `assignPheno()` accepts `sample_id`.
+ Default ranking sources: **`snpeff` + `gwas_dist` + `gwas_peak`**. No per-peak
  min–max; inactive `score_*` = 0. YAML weights include literature/ortholog
  **0.50**.
+ Annotation tiers via `phenotypeQuery(action_phrases / noun_phrases / words)`
  (LLM path still expands synonym/related; tiers fill from keywords/phrases
  when unset).
+ Literature / ortholog: `*_graph` path reachability **1/0**.
+ Optional `compareCrossTraitCredibleSets()`; `readAnnColumnMap()` /
  `readExpressionSampleMap()`.

### Agentic-retained surfaces
+ Keep `llm_report()` / Ollama / TENOR / explorer LLM query path.
+ Keep `reinterpretPeakCandidates()` hypothesis cards; **function gate** is
  now **`score_annotation`** (default ≥ 0.5). `ann_specificity` removed.

---

## Changes in version 0.9.2 (2026-10-09)

### AI HTML report: fix Genes in candidate region = 0
+ **Genes in candidate region** counts **CS∩GFF** from E-path `gff_windows`
  when available (genes whose GFF windows overlap the peak CS / report
  region). It is distinct from Candidate list rows and from Evidence
  `gene_select` size.
+ Missing rank `Gene_end` no longer treats `Gene_start` as a zero-width
  gene (that falsely reported 0 while the Candidate list still listed
  genes, e.g. Amylose / Wx). README and vignette document the distinction.

---

## Changes in version 0.9.2 (2026-10-08)

### AI HTML report: Gene_ID → Evidence links; region gene count
+ Hypothesis cards and Candidate list Gene_ID cells link to
  `#evidence-gene-<Gene_ID>` when that gene has an Evidence block on the same
  peak; otherwise they stay plain text.
+ Candidate list shows **Genes in candidate region** (CS∩GFF via E-path
  `gff_windows`; see 2026-10-09 fix), distinct from Candidate rows and from
  Evidence gene-set size (`gene_select`).
+ `formatPeakReinterpretation(..., evidence_gene_ids=)` enables the Hypothesis
  card links; Evidence gene headings carry matching HTML `id` anchors.

---

## Changes in version 0.9.2 (2026-09-14)

### recalcAssoc: keep correlated peak groups; narrow with CS
+ `recalcAssoc()` groups redundant peak leads but **retains member peak-block
  markers** only when lead `negLog10P` fold (taller/shorter) is strictly below
  `group_retain_fold` (default 2). Same-chromosome passers merge under the
  representative peak ID; cross-chromosome passers stay as **independent peaks**.
  Relationships remain in `recalc/groups` regardless of fold.
+ With `refine_position = TRUE`, same-chr fold-passing members merge into the
  refined group block; cross-chr fold-passing members remain independent.
+ [calcCredibleSet()] uses these per-peak (same-chr) recalc blocks when
  `recalc = TRUE`. Reports list **Related peaks (grouped)** from `groups`.

### Phase 2 F peak reinterpretation (hypothesis cards)
+ Add `reinterpretPeakCandidates()` / `PeakReinterpretation`: per-peak
  proximity, function (plan-alpha strong/weak gate), impact, expression,
  and composite champions with side-by-side conflicts (no primary label).
+ Distance gate defaults **off**; function seat uses query trait keywords +
  synonym phrases only (related phrases are not strong); empty function seat
  is `NA` ("no function hypothesis").
+ `llm_report()` defaults to `reinterpret = TRUE` and
  `gene_select = "union_all"` (composite Candidate top N ∪ card
  champion/support); HTML gains **Hypothesis cards** before the candidate
  list. Each Evidence gene opens with a **Selected by** note
  (composite ranking / hypothesis cards / both).
+ Companion store section `phenotype_reinterpret/` and
  `lazyData(..., "phenotype_reinterpret")`.

### Phase 2 E pipeline (gene × source evidence)
+ Add working-directory config helpers
  `writeLazyGasExploreConfig()` / `readLazyGasExploreConfig()` and
  `classifyAnnColumns()` (E0; LLM column-name classify when `use_llm=TRUE`).
+ Add gene×source E loop (`R/llm-report-e0.R`, `R/llm-report-e.R`,
  `R/llm-report-id-cache.R`): CS+GFF gene selection (GWAS / QTL), E1–E10
  payloads/templates (E10 = integrated interpretation after Brief summary),
  GO OBO / KEGG REST / Pfam·InterPro ID→name caches,
  InterProScan×SnpEff AA overlap (same protein ID; &lt;80% match warning),
  Yanai τ / relative height, and B5 numeric allowlist grounding.
+ E2 / impact champions count **peak-block-marker-linked** SnpEff only
  (`negLog10P` finite); `llm_report` loads store snpeff and filters per peak
  via `.snpeff_for_peak()`.
+ Per gene, multiple ANN at the **same Chr/Pos/Allele** keep only the
  **worst impact** (HIGH>MODERATE>LOW>MODIFIER) and count as **one** variant;
  report HIGH effect lines are no longer multi-transcript duplicates.
+ `listCandidate()` also writes **simple candidate** Parquet and
  **Gene↔transcript/protein** map (`lazyData(..., "simple_candidate"|"gene_protein_map")`).
+ `llm_report(work_dir=...)` switches evidence to the E path; without
  `work_dir` the legacy peak-batch prose path is unchanged.
+ Ship editable `inst/extdata/expression_coarse_vocab.yaml` for E4 labels.
+ `classifyAnnColumns(use_llm=TRUE)`: normalize common label drift
  (e.g. `class-kegg`→`kegg`) and, if still invalid, run **one LLM scrutiny
  pass** that re-checks the prior JSON against the allowed class list.
+ Shared `.llm_scrutiny_pass()`: constrained LLM steps (E source JSON, B5
  numeric grounding, B2 evidence/JA translation, phenotypeQuery + synonym/
  related expand, annotation relevance) re-send prior output + rules for
  one correction pass before falling back.
+ Credible sets now carry `Chr`/`Pos` from the peak block in
  `calcCredibleSet()`; E path also enriches stored CS via peak-call
  `variant_ID` map so gene selection no longer returns empty evidence.
+ `phenotypeQuery(..., llm_timeout=)` (default 600s): query parse / synonym /
  related expand no longer hard-cap at 90s (Gemma 31B tunnel timeouts).

---

## Changes in version 0.9.2 (2026-07-24)

### Annotation keyword matching
+ Remove **`searchCandidateGenes()`**. Keyword matching helpers remain for
  ranking / `collectGeneEvidence()`.
+ Remove text2vec LSA / semantic cosine scoring from annotation evidence
  (`mode = "semantic"` / `"both"` no longer supported).
+ Rebuild keyword matching: phrase-first terms from `PhenotypeQuery`, English
  stopword filtering, word-boundary / phrase patterns, and
  `matched_keywords` / `unmatched_keywords` in evidence details.
+ Phase 2 A1/A2/A4: `use_llm = TRUE` phrase split + synonym/related expand
  (`synonym_phrases` / `related_phrases` with `from_user`); search terms are
  the union of user / context / synonym / related phrases. Family-level
  unmatched (user phrase with no self/synonym/related hit) is kept for
  reports; Keywords vs Validity prompts no longer use high/low/hit-rate
  language. `use_llm = FALSE` keeps unigram fallback and forces annotation
  LLM relevance off.
+ Update LLM report prompts for matched synonym/related (`from_user`) and
  family unmatched; never print numeric ranking scores or claim a "semantic
  match".
### Explorer UI and workflow polish
+ Reorganize **`runLazyGasExplorer()`** sidebar controls by tab so only
  context-relevant inputs are shown:
  + **GWAS overview**: project loading, phenotype selection, Manhattan mode.
  + **Local LLM**: LLM configuration and Ollama actions.
  + **Ranked genes**: phenotype-query inputs and ranking controls.
  + **Locus / variants** and **Chat / explanation**: tab-specific controls.
+ Add a dedicated **Local LLM** tab in the main panel (before **Ranked genes**)
  that summarizes runtime/model status and diagnostics.
+ Keep phenotype selection anchored to **GWAS overview** as the primary place
  to set active analysis context.

### Progress and interaction behavior
+ Add explicit progress feedback for **Rank candidates**,
  **Generate explanation**, and **Ask** actions.
+ Lock action buttons while long-running rank/chat/explanation tasks are active
  to prevent duplicate submissions and conflicting operations.
+ Remove cancel-button UI after reliability review; retain progress display and
  busy-state locking for stable synchronous execution.

### Packaging and docs
+ Bump package version to **0.9.2**.
+ Refresh **README.md** and vignette wording for updated explorer tabs and
  sidebar behavior.

---

## Changes in version 0.9.1 (2026-07-09)

### Pipeline runner (thin Shiny app)
+ Add **`runLazyGasRunner()`** (`inst/shiny/runner/`) — a separate Shiny app to
  run `buildLazyGas()` → `assignPheno()` → `runLazyGas()` (scan through
  candidate) from filesystem paths, then hand off to **`runLazyGasExplorer()`**
  for exploration and ranking.
+ Explorer sidebar links to **`runLazyGasRunner()`** when companion-store
  results are missing.
+ Bump package version to **0.9.1**; refresh **README.md**, vignette, and
  **`runLazyGasRunner()`** man page.

### Note for upgrades
+ Install Suggested **`shiny`** and **`rtracklayer`** (already required for GFF
  import elsewhere) to use the runner UI:
  `install.packages("shiny")`.

---

## Changes in version 0.9.0 (2026-07-09)

### Phenotype explorer (dashboard plots in Shiny)
+ Embed **GWAS overview** and **Locus / variants** tabs in
  **`runLazyGasExplorer()`**, reusing `plotPheno()`, `plotManhattan()`,
  `plotPeaks()`, `haploPlot()`, and `getVariantViewerData()` — the same
  building blocks as **`makeInteractiveDashboard()`**, without iframe / HTML
  export.
+ **GWAS overview** (available after Load project): phenotype distribution,
  Manhattan (static PNG by default; optional interactive plotly), peakcall,
  recalc peaks, and peak-group table.
+ **Locus / variants** (after ranking + gene selection): haplotype plot for the
  selected peak and on-demand variant viewer when a GFF path is provided
  (demo default: `inst/extdata/demo_annotation.gff`). Stored SnpEff tables are
  preferred; an optional SnpEff GDS path is used only when stored annotations
  are missing.
+ Clear ranking / chat state when the phenotype selection changes so locus
  views stay tied to the active trait.
+ Soft-fail missing companion datasets (scan, peaks, groups, etc.) with UI
  messages instead of hard errors.

### Packaging and documentation
+ Bump package version to **0.9.0**.
+ Declare **`plotly`**, **`htmltools`**, and **`reactable`** in **Imports**
  (already used by interactive HTML reports; now also required for explorer
  plots). **`shiny`** remains in Suggests.
+ Refresh **README.md**, vignette, and `runLazyGasExplorer()` man page for the
  new explorer tabs and dependency layout.
+ Add smoke test that the explorer Shiny app sources the new tab / plot helpers.

### Note for upgrades
+ Install or update Imports: `install.packages(c("plotly", "htmltools", "reactable"))`
  if upgrading an older install that lacked them as hard dependencies.
+ For explorer variant views, set the **GFF path** in the Shiny sidebar (and
  optionally SnpEff GDS). Ranking / Evidence / Chat behave as in v0.7–0.8.

---

## Changes in version 0.8.0 (2026-07-04)

### API cleanup
+ Remove **`annotateOrthologs()`**, **`summarizeOrthologMatches()`**, and
  **`plotOrthologSummary()`**. Ortholog tables remain available as an optional
  evidence channel in **`collectGeneEvidence()`** /
  **`rankPhenotypeCandidates()`** (and explorer demos); dedicated
  user-driven ortholog screening helpers are no longer exported.
+ Remove the legacy Shiny launcher **`runLazyGasShiny()`** and
  `inst/shiny/app.R`. Use **`runLazyGasExplorer()`** (`inst/shiny/explorer/`)
  instead.

### Bug fixes
+ Extend **`assignPvalues()`** with optional **`coef`** and **`any_data`**
  arguments for registering externally computed GWAS results (not merging
  into an existing `scanAssoc()` table). `coef` stores effect columns such as
  `Coef.add`; `any_data` appends extra per-marker columns. Clarify that each
  call writes a new scan table from supplied inputs.
+ Unify **`getGenoPerMarker()`** signature: generic and method both use
  **`marker_index`** (1-based index among valid markers). Legacy
  `marker_id=` is still accepted with a deprecation warning. Positional third
  arguments now correctly select a marker (previously ignored and always
  returned marker 1). Document return shapes: dosage vector; genotype/haplotype
  as `ploidy × nsam` matrices (alleles × samples).

### GWAS effect sizes and visualization
+ Rescale stored scan **`Coef.*` columns to original phenotype units** for
  continuous traits. Phenotypes are still standardized internally for regression;
  coefficients are multiplied by `sd(phenotype)` before writing to the companion
  store. Binary traits are unchanged (GLM log-odds scale). P-values and FDR are
  unaffected.
+ Show additive scan effect (`Coef.add`) and allele direction in **`haploPlot()`**
  titles when scan results are available.
+ Add regression test `tests/testthat/test-scan-coef.R` comparing stored
  coefficients with a manual GLM on non-standardized phenotypes.

### Documentation
+ Bump package version to 0.8.0; refresh `DESCRIPTION` summary text.
+ Rewrite **README.md** for current APIs (`conv_fun`, `runLazyGas()`, explorer
  demos) and add a dedicated **environment setup** section (core and optional
  dependencies, Apptainer/host Ollama, verification steps).
+ Update **vignette** (`lazygas_vignette.Rmd`): environment setup, interpreting
  `Coef.*`, haplotype plot titles, bundled `extdata` table.
+ Remove **`importLazyGasResults()`** and automatic migration from the legacy
  GDS `lazygas/` subtree into the companion store.

### Note for upgrades
+ Re-run **`scanAssoc()`** if you need rescaled `Coef.*` values for results saved
  with lazyGas versions before 0.8.0.
+ Call sites using `annotateOrthologs()` / `summarizeOrthologMatches()` /
  `plotOrthologSummary()` should pass the same table to
  `collectGeneEvidence(..., sources = "ortholog")` or
  `rankPhenotypeCandidates(..., ortholog_table = ...)` instead.
+ Replace `runLazyGasShiny()` with `runLazyGasExplorer()`.

---

## Changes in version 0.7.0 (2026-06-19)

### Phenotype explorer (Phase 4)
+ Add phenotype-guided candidate exploration:
  `phenotypeQuery()`, `collectGeneEvidence()`, `rankPhenotypeCandidates()`,
  and `explainPhenotypeCandidates()`.
+ Add **`runLazyGasExplorer()`** Shiny app (`inst/shiny/explorer/`) and
  **`runExplorerDemo()`** with bundled expression, ortholog, and multi-trait demo
  data (`demo_expression.csv`, `demo_expression_meta.csv`).
+ Extend **`lazyData()`** with `phenotype_rank` and `phenotype_query` datasets;
  companion-store sections `phenotype_query/`, `evidence/cache/`, and
  `phenotype_rank/`.
+ Add **`resolveLazyGasPaths()`** and **`restorePhenoFromStore()`** for reloading
  GDS + companion store and phenotypes in explorer workflows.

### Local LLM (optional)
+ Add official **Apptainer Ollama** setup: `configureLazyGasOllama()`,
  `buildLazyGasOllamaSif()`, `lazyGasOllamaHome()`, `startLocalLLM()`,
  `llmChat()`, and related helpers; assets under `inst/apptainer/`; Shiny
  **Setup Ollama (Apptainer)** button.
+ Host-installed [Ollama](https://ollama.com/) remains supported when `ollama` is
  on `PATH`.

---

## Changes in version 0.6.0 (2026-06-17)

### Package structure and quality
+ Refactor by splitting the monolithic `R/01_functions.R` into focused modules
  (`scan`, `peakcall`, `recalc`, `plot`, `candidate`, `store`, `interactive`,
  and related helpers).
+ Expand user-facing docs and examples; add man pages for dashboard, variant
  viewer, and import flow.
+ Add CI and packaging scaffolding (`.github/workflows/R-CMD-check.yaml`,
  `.Rbuildignore`, `.gitignore`, `LICENSE`); refresh NAMESPACE and Collate.
+ Add and extend tests for full pipeline, variant viewer, and candidate-gene
  search.
+ Bundle demo resources under `inst/extdata/` and demo scripts under `inst/demo/`.
+ Exclude large local development datasets under `R/dev/` from version control.

### Pipeline orchestration
+ Add **`runLazyGas()`** one-command pipeline with **`resume`** support and
  pipeline history in the companion store.

### GWAS QC
+ Add **`calcGenomicInflation()`**, **`plotQQ()`**, and **`summarizeGWASQC()`**
  (also in interactive reports via `what = "qq"` / `"qc"`).

### Multi-trait analysis
+ Add **`clusterCrossTraitPeaks()`**, **`summarizeCrossTraitPeaks()`**, and
  **`plotMultiTraitOverview()`** (genomic distance + peak-marker genotype
  correlation clustering).

### Fine-mapping
+ Add **`conditionalAssoc()`**, **`calcCredibleSet()`**, **`plotCredibleSet()`**,
  **`summarizeConditionalSignals()`**, **`runFineMapping()`**, and
  **`summarizeFineMapping()`** (Wakefield ABF credible sets; interpretation-focused
  summaries documented in the vignette).

### Ortholog evidence (explorer)
+ Bundle `demo_orthologs.csv` for optional ortholog evidence in phenotype
  ranking (`collectGeneEvidence()` / `rankPhenotypeCandidates()`). Standalone
  ortholog-annotation helpers were added earlier in development and later
  removed in favour of the evidence path only (see 0.8.0).

### Demos and UI
+ Add **`runMvpDemo()`** and `inst/demo/run_mvp_demo.R` for multi-trait QC and
  fine-mapping workflows.
+ Add **`runLazyGasShiny()`**; templates under `inst/shiny/` and `inst/quarto/`.

### Data access
+ Extend **`lazyData()`** with `qc`, `multitrait`, `conditional`, `credible_set`,
  `fine_mapping`, and `pipeline` datasets.

---

## Changes in version 0.5.0 (2026-06-17)

### Companion storage (Parquet by default)
+ Store association results (`scan`, `peakcall`, `recalc`, `candidate`, and
  related metadata) in a **companion Parquet dataset** (`{gds_stem}.lazygas/`)
  by default instead of a `lazygas/` subtree inside the GDS file.
+ **`buildLazyGas()`** gains **`lazygas_store`**: `"parquet"` (default),
  `"sqlite"`, `"gds"` (legacy), or `"auto"`.
+ Open GDS connections via **`loadGDS()`** (GBScleanR) in **`buildLazyGas()`**.

### Candidate search and visualization
+ Add **`searchCandidateGenes()`** — keyword and/or semantic similarity filtering
  (optional suggested package **text2vec**).
+ Add **`getVariantViewerData()`** and **`plotVariantViewer()`** for gene structure
  and SnpEff-annotated variants along a peak.
+ Add **`makeInteractiveDashboard()`** — extends **`makeInteractiveSummary()`**
  with clickable candidate **`Gene_ID`** links to embedded variant viewers.
+ Add **`runDashboardDemo()`** and bundled demo annotation files in `inst/extdata/`
  (`demo_annotation.gff`, `demo_snpeff.vcf`, `demo_ann.csv`).

### Fixes and performance
+ Fix **`assignPvalues()`** phenotype indexing when multiple traits are present.
+ Fix haplotype dimension when creating a GDS via **`create_gds`**.
+ Cache per-chromosome genotypes in peak calling and recalc; cache marker
  coordinates and SnpEff GDS index; batch companion-store scan metadata updates.
+ Static Manhattan PNGs in HTML reports (`what = "scan_png"`) require suggested
  package **base64enc**.

---

## Changes in version 0.5.1 (2026-05-18)

+ Skip recreation of existing `lazygas/scan`, `lazygas/peakcall`, `lazygas/recalc`,
  and `lazygas/candidate` GDS nodes on reruns; update peakcall attributes when
  the peakcall node already exists.
+ Document the **`limit_peakcall`** argument in **`callPeakBlock()`**.
+ Fix **`buildLazyGas()`** when creating a GDS via **`create_gds`**: create the
  `annotation/format` folder before writing haplotype or dosage data; store
  haplotype data under `annotation/format/HAP` (not `EDS`); infer sample and SNP
  counts from a 2D haplotype matrix correctly.
+ When **`create_gds`** omits genotype, store an all-zero dummy genotype matrix
  in the GDS (with a console message) so that `GbsrGenotypeData` validation
  succeeds; use dosage or haplotype for downstream analyses.

---

## Changes in version 0.4.20 (2026-03-31)

+ Minor bug fix.

---

## Changes in version 0.4.16 (2026-01-23)

+ Notify users when **`null_formula`** is specified without **`fixed_effect`**.

---

## Changes in version 0.4.13 (2025-12-22)

+ Add **`fixed_effect`** argument to incorporate additional fixed effects in
  **`scanAssoc()`** regression models.

---

## Changes in version 0.4.12 (2025-10-20)

+ Minor bug fix in **`getGenoPerMarker()`**.

---

## Changes in version 0.4.11 (2025-08-13)

+ Add **`null_formula`** argument to **`scanAssoc()`** for custom null models in
  GLM-based association tests.

---

## Changes in version 0.4.9 (2025-08-02)

+ Bug fix in **`recalcAssoc()`**, accidentally introduced in the 2025-05-16 fix.

---

## Changes in version 0.4.7 (2025-05-16)

+ Minor bug fix in **`recalcAssoc()`**.

---

## Changes in version 0.4.6 (2025-04-15)

+ Minor bug fix in **`listCandidate()`**.

---

## Changes in version 0.4.4 (2025-04-04)

First public release.

+ Core GWAS pipeline: **`buildLazyGas()`**, **`assignPheno()`**, **`scanAssoc()`**
  (GLM and mixed-model options), **`callPeakBlock()`**, **`recalcAssoc()`**, and
  **`listCandidate()`** with GFF and optional SnpEff annotation.
+ Genotype formats: dosage, genotype, corrected genotype, and haplotype via
  **`makeConvFun()`** and custom conversion functions.
+ Visualization: Manhattan plots (**`plotManhattan()`**), peak plots
  (**`plotPeaks()`**), haplotype boxplots (**`haploPlot()`**), phenotype plots
  (**`plotPheno()`**).
+ Interactive HTML reports via **`makeInteractiveSummary()`**.
+ SnpEff integration: **`snpeff2gds()`**, **`open_snpeff()`**.
+ External p-values: **`assignPvalues()`** for results from other tools.
+ Peak refinement: optional re-regression around peaks and configurable grouping
  threshold in **`recalcAssoc()`**.
