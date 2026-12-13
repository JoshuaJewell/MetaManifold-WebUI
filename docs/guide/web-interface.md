<!-- SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell -->
<!-- SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk> -->
<!-- SPDX-License-Identifier: CC-BY-SA-4.0 -->

# Web interface

The browser interface is the primary way to drive MetaManifold. Beyond creating studies and launching runs, it offers the following:

### Editing configuration

Every pipeline setting can be edited in the UI without touching a YAML file. Configuration is presented as collapsible accordion sections (study design, primer trimming, DADA2 denoising and taxonomy, OTU clustering, analysis) and can be set at any level of the cascade: the instance-wide defaults, a study, a group, or an individual run. Edits at a finer level override coarser ones (see [Configuration](configuration.md) for the cascade rules). When a setting changes, the affected pipeline stages are flagged as stale, with a tooltip listing the changed keys and their level.

### Pipeline runs and outputs

A run's page is the working surface for that run. It is where the run-level configuration above is edited, where the full pipeline or any individual stage (including the DADA2 substages) is launched, and where each stage's status is shown. Long-running jobs report progress live through a server-sent event stream, and the jobs panel lets you watch or cancel them. As stages complete, their outputs become available through the views that follow: quality reports, the results table and composition.

### QC

Raw-read QC (FastQC aggregated by MultiQC) is embedded in each run's page with a rerun control. The DADA2 quality, denoising, merging and taxonomy diagnostics sit beside their stage settings.

<p align="center">
  <img src="../../.github/screenshots/qc.png" width="800" alt="The MultiQC report embedded in a run's QC tab">
</p>

### Results explorer

Each run's merged taxonomy-and-count table, and any derived tables, can be browsed. The table supports per-column filtering (text search, numeric range, include/exclude lists) and a global text filter, column sorting, configurable pagination, and column visibility toggles including taxonomy-source presets (VSEARCH-only, DADA2-only, or all) and a switch for the per-sample count columns. Sequences carry BLAST links, and OTU rows can be expanded to their constituent sequences. Frequently used filters can be saved as named presets and reapplied; filtered tables can be saved back into the run or exported as `.xlsx`.

<p align="center">
  <img src="../../.github/screenshots/results-explorer.png" width="800" alt="Results explorer table with per-column filters and taxonomy-source column presets">
</p>

### Phylogenetic placement

Reference trees (under SYSTEM) are built once from uploaded reference sequences
and used by any study. A study's Trees tab places its ASVs on one of them: pick
runs and, for pooled runs, subgroups, a results table, a rank and taxa, or upload
a FASTA. Each step shows where it runs, its state and its log, and the align and
trim steps show a QC view of the alignment. A finished placement adds the
reference tree, the placement jplace and the accumulated jplace to the study's
tree list. See
[Configuring phylogenetic placement](configuration.md#configuring-phylogenetic-placement-phylogeny-in-pipelineyml).

### Tree viewer

Newick and jplace files in a study's tree list open in an interactive viewer:
rectangular or circular layouts, rerooting, ladderizing, collapsing and naming
clades, per-clade colours and fonts, placement symbols sized by count, and
support values carried over from another tree. The view is saved beside the
tree and exports as SVG, PNG or Newick. Reference trees open in the same viewer
from the library page.

<p align="center">
  <img src="../../.github/screenshots/tree-viewer.png" width="800" alt="The tree viewer showing a placement tree with collapsed clades, bootstrap support and placement symbols">
</p>

### Composition

The composition view classifies each ASV/OTU into a biological category and renders per-sample or pooled stacked bar charts. Category sets live in `config/composition.yml` (the bundled `default` set covers protozoa, helminths, fungi, host, plants, and invertebrates); each category references a named taxonomic filter from the `filters:` library in that same file. Both are editable from the Compositions page under SYSTEM in the sidebar. A category summary precedes the chart, and a quality filter can cap the number of unresolved taxonomic placeholders admitted.

<p align="center">
  <img src="../../.github/screenshots/composition.png" width="800" alt="Organism-category composition of two runs as stacked bars">
</p>

### Differential abundance

In a study's analysis workspace, select two conditions (runs or pooled-run
subgroups), a results table and a shared taxonomic rank. The first condition
is the reference. Counts are aggregated by taxon after applicable
`analysis.exclude_categories` filters. This workspace does not pass sample
read-count bounds to the differential-abundance request, so those bounds do
not exclude samples from this analysis.

Defaults for the `analysis.differential` options below (`method`, `offset`,
`dispersion`, `min_prevalence`, `replacement_delta`, `mc_samples`, `seed` and
`experimental_ancombc`) are resolved at study scope.
Set them in the study configuration; group and run overrides are not used
by this endpoint, including when called from a group Analysis workspace.
The browser's method selector and experimental ANCOM-BC checkbox send overrides
for that request.

`analysis.differential.method` chooses the method:

- `nb_glm` (default): a negative-binomial GLM per taxon using `MASS::glm.nb`,
  with a library-size offset. The effect is log2 fold change; positive values
  indicate greater abundance in the second condition. `offset` selects `tss`
  (default) or `rle` scaling. `dispersion` selects the fits and the test:
  `glm_nb` (default) fits `MASS::glm.nb` per taxon with its own
  maximum-likelihood theta and Wald-tests the group coefficient; `glmGamPoi`
  fits one `glmGamPoi::glm_gp` across the taxa passing `min_prevalence`,
  sharing a dispersion trend across them, and reports `glmGamPoi::test_de`'s
  quasi-likelihood F-test. Under `glmGamPoi` the p-value comes from that
  F-test, the standard error is `test_de`'s `lfc_se`, and theta is each
  taxon's own estimate before shrinkage. It requires the pinned glmGamPoi R
  package and is refused for `clr_welch`.
- `clr_welch`: Welch's t-test on centred log-ratios after multiplicative zero
  replacement with `zCompositions::cmultRepl`. The effect is a CLR difference,
  not a fold change. `replacement_delta` controls the replacement fraction
  (default 0.65); `offset` is not used.
- `aldex2` and `ancombc`: the native Julia estimators from the `CompositionalDA`
  package, on raw counts with no R session involved. `aldex2` runs Dirichlet
  posterior instances and keeps its expected within-instance BH values
  (`mc_samples`, default 128, and `seed`, default 1, control the draws); its
  effect is a log2 CLR difference. `ancombc` fits the original two-group
  sampling-bias model and reports structural-zero decisions as such rather than
  as p-values; its effect is a bias-corrected log2 fold change.

  `CompositionalDA` is a required dependency declared in `Project.toml` and
  imported when MetaManifold loads. A supported installation requires a
  registered package version and the corresponding registry-resolved
  `Manifest.toml`; `Pkg.instantiate()` then installs those resolved dependencies.
  There is no optional backend probe or on-demand package discovery. A missing
  or unloadable dependency prevents the application from starting, including
  its existing analysis methods.

  In this draft, registration and the registry-resolved Manifest are still
  pending. Normal installation is therefore blocked; the draft must not be
  deployed as a usable release. A local development checkout used for testing
  does not replace the registration prerequisite, and no development-path or
  URL-pinned dependency is shipped.

  `ancombc` additionally requires explicit `experimental_ancombc=true` (default
  false), through the checkbox, API request or study configuration. A recorded
  4-versus-16-sample complete-null pilot made discoveries at q <= 0.05 in 19 of
  29 successful fits, with three additional refusals. This warning is retained
  in results and exports. Numerical reference agreement does not establish FDR
  calibration; independent scientific review remains pending.

  When ANCOM-BC decides every retained taxon structurally (each is present in
  one condition only), the table holds those decisions, names the absent
  condition and leaves numerical statistics unset; no taxon is tested.

For every method, `min_prevalence` (default 0) filters taxa by the fraction of
samples with nonzero counts. Benjamini–Hochberg adjustment includes only taxa
that produced a p-value. Failed or filtered taxa have no substitute p-value;
inspect their status and note in the results table. Invalid input or an
unavailable required R package (`MASS`/`zCompositions`/`glmGamPoi`) produces an
explicit analysis error. The required Julia dependency's startup behavior is
described above.

Implementation and reference tests: `src/analysis/differential.jl`,
`src/server/routes/analysis.jl`, `test/unit/test_differential.jl` and
`test/unit/test_differential_native.jl`.

### Figures and report

The Figures tab lays analysis charts out on a page (A4, letter or a journal
column width), in lettered groups of panels with shared colours, fonts and
sizes, and exports it as PDF, PNG or TIFF at a chosen resolution. The
Publication Tables tab builds one table at a time: rows of taxa at a rank or of
categories from a Compositions set, columns of runs, sub-groups or samples, and
any of ASVs, reads and percentage per column, with an optional difference
between two sub-groups. A table can be copied for Word or downloaded as `.xlsx` or
`.csv`. Charts, figures, tables and trees can be added to the study's Report tab,
which downloads them together as one ZIP with a captions file.

<p align="center">
  <img src="../../.github/screenshots/figures.png" width="800" alt="The figure builder with page settings on the left and a two-panel figure of alpha diversity comparisons">
</p>
