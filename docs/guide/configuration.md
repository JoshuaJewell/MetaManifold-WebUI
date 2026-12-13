<!-- SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell -->
<!-- SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk> -->
<!-- SPDX-License-Identifier: CC-BY-SA-4.0 -->

# Configuration

Pipeline settings use a cascade: each level overrides the one above it, and any key you omit is inherited from the nearest ancestor. The merged result is written to each run's `run_config.yml`, which records the settings the run used.

Settings can be edited in the web UI (per-study, per-group, or per-run) or in the YAML files.

| File | Purpose |
|------|---------|
| `config/defaults/` | Canonical defaults for every setting; do not edit |
| `config/composition.yml` | Composition library: named taxonomic filters and the category sets that reference them |
| `config/presets/` | Saved table-view filter presets, written from the Tables view |
| `config/databases.yml` | Database URIs and optional local paths. Editable from the Databases page under SYSTEM in the sidebar |
| `config/primers.yml` | Primer sequences and pair definitions. Editable from the Primers page under SYSTEM in the sidebar |
| `config/tools.yml` | Tool binary paths (cutadapt, FastQC, MultiQC, vsearch, cd-hit-est, MAFFT, trimAl, IQ-TREE, RAxML, gappa) |
| `config/pipeline.yml` | Machine-level overrides (lowest user-editable precedence) |
| `data/{name}/pipeline.yml` | Study-level overrides |
| `data/{name}/{group}/pipeline.yml` | Group-level overrides (intermediate directories) |
| `data/{name}/{run}/pipeline.yml` | Run-level overrides (highest precedence) |
| `projects/{name}/{run}/run_config.yml` | Generated merged config (provenance); do not edit |

Each `pipeline.yml` stub is created with a comment block explaining that level's role. Write only the keys you want to change; omit the rest.

### Configuring databases (`config/databases.yml`)

This is the single place to manage DB URIs shared across all projects.

```yaml
databases:
  dir: "./databases"
  pr2:
    dada2:
      uri: "https://..."       # DADA2-format FASTA (downloaded on first use)
      local: ~                 # set to a local path to skip download
    vsearch:
      uri: "https://..."       # vsearch-format FASTA
      local: ~
```

Edit this on the Databases page under SYSTEM in the sidebar, or in the YAML. The page edits the shared cache directory (`dir`) and, per database, the dada2 and vsearch source URIs, a `local:` override for a file already on disk, `remote_path` (dada2 only) for a file already present on the remote taxonomy host, the ordered taxonomy `levels`, the `vsearch_format` parser (`pr2` or `generic`), and the taxonomy `corrections`. Adding and removing a database is supported.

Removing or renaming a database, or changing its `levels`, reports the studies that use it, including those that inherit it through the cascade.

Both formats of one database should come from the same reference release, because the consensus of the two classifiers compares their labels as text. The editor warns when the version numbers in the two URIs differ.

### Defining primer pairs (`config/primers.yml`)

Maps primer names to sequences and defines which forward/reverse sequences constitute a pair:

```yaml
Forward:
  PrimerF: "CCAGCASCYGCGGTAATTCC"

Reverse:
  Primer1R: "ACTTTCGTTCTTGATYRA"
  Primer2R: "DCTKTCGTYCTTGATYRA"

Pairs:
  - PrimerPair1:
      - PrimerF
      - Primer1R
  - PrimerPair2:
      - PrimerF
      - Primer2R
```

Store all primer pairs in here and reference whichever combinations you need per project. A primer shared by two pairs is passed to cutadapt once; to pass it twice, add the same sequence under a second name.

Edit this on the Primers page under SYSTEM in the sidebar, or in the YAML. The page adds and removes primers and composes pairs from them, checking each sequence against the IUPAC codes as you type. A pair naming a primer that does not exist is rejected on save.

Pair names are referenced by `cutadapt.primer_pairs` in `pipeline.yml`. Removing or renaming a pair reports the studies, groups and runs that use it. Renaming a primer updates the pairs that use it.

### Run-wide settings (top level of `pipeline.yml`)

```yaml
seed: 123             # random seed for every stochastic step
subsample_n: 0        # process only this many samples; 0 uses them all
pool_children: false  # set true in a group's pipeline.yml to pool its child folders
```

`seed` is the random seed for sample subsampling and for DADA2's error learning, denoising and taxonomy assignment, so a run with the same seed and inputs gives the same result; changing it marks those stages stale. Rarefaction, NMDS and PERMANOVA use the study's `seed`.

`subsample_n` picks that many samples, chosen from the seed, and leaves out the rest, which is useful for a quick trial of new settings. It counts samples, not reads; each chosen sample keeps all its reads.

`pool_children: true` in a group's `pipeline.yml` makes the group one run. The FASTQ files of all its child folders go through cutadapt and DADA2 together, so they share one error model and one set of ASV identifiers, and each sample's name is prefixed with its child folder's name (spaces become underscores), as in `Caecum_S1`. The children's own `pipeline.yml` files are not read; settings for the pooled run go in the group's file or above it. The child folders appear as sub-groups in the results and analysis views. Negative controls need a pooled run (see [Configuring negative controls](#configuring-negative-controls-negative_controls-in-pipelineyml)).

### Configuring cutadapt (`cutadapt:` in `pipeline.yml`)

Selects which primer pairs to apply and controls trimming behaviour.

```yaml
cutadapt:
  # Names must match keys in the Pairs section of config/primers.yml.
  primer_pairs:
    - PrimerPair1
    - PrimerPair2
  r1_suffix: "_R1"          # marks the forward read file of a sample
  r2_suffix: "_R2"          # marks the reverse read file
  min_length: 200           # discard reads shorter than this after trimming (-m)
  discard_untrimmed: true   # drop reads where no adapter was found (--discard-untrimmed)
  cores: 0                  # parallel cores; 0 = auto-detect (-j)
  quality_cutoff: ~         # 3' quality trimming cutoff, null to disable (-q)
  error_rate: ~             # max adapter mismatch rate, null = cutadapt default (-e)
  overlap: ~                # min adapter overlap length, null = cutadapt default (-O)
  optional_args: ""         # additional flags passed verbatim to cutadapt
```

`r1_suffix` and `r2_suffix` must match how the sequencer named the files, for example `_R1` in `S1_L001_R1_001.fastq.gz`.

### Read QC reports (`fastqc:` and `multiqc:` in `pipeline.yml`)

```yaml
fastqc:
  threads: 20           # FastQC worker threads
  optional_args: ""     # additional flags passed verbatim to FastQC
multiqc:
  optional_args: ""     # additional flags passed verbatim to MultiQC
```

FastQC runs on the raw reads and MultiQC gathers its reports into `QC/multiqc_report.html`.

### Threads and remote execution (top level of `pipeline.yml`)

Both settings sit outside the stages. Changing either does not mark completed
work stale.

```yaml
# Worker threads for the DADA2 stages learn_errors, denoise, chimera_removal
# and assign_taxonomy: true = every core, false = one, or a positive integer.
r_threads: 4

# DISCLAIMER: you are solely responsible for ensuring you are authorised to use
# the host configured here, and to place sequencing data on it.
remote:
  host: ~                        # user@hostname; ~ keeps every stage local
  rscript: "Rscript"             # Rscript on the server
  staging_dir: "/absolute/path/on/server"
  identity_file: ~               # SSH key; ~ uses the agent, then a password prompt
  threads: ~                     # threads on the server; ~ uses r_threads (DADA2) or phylogeny.threads
  stages: []                     # any of the stages below
  tools:                         # programs the phylogeny stages call on the server
    mafft: "mafft"
    iqtree: "iqtree"
    raxml: "raxmlHPC-PTHREADS-SSE3"
```

Each stage listed in `remote.stages` uploads its own inputs and downloads its
own outputs, so any combination of stages can run on the server:

| Stage | Uploads | Returns |
| --- | --- | --- |
| `learn_errors` | the reads within the `dada2.dada.nbases` budget | `ckpt_errors.RData` and the error-rate plot |
| `denoise` | filtered reads and `ckpt_errors.RData` | `ckpt_denoise.RData` |
| `chimera_removal` | two checkpoints | a checkpoint |
| `assign_taxonomy` | one checkpoint, and the database unless `dada2.remote_path` in `config/databases.yml` names a copy on the server | a checkpoint |
| `phylogeny_align` | the reference FASTA | the reference alignment (MAFFT) |
| `phylogeny_tree` | the trimmed reference alignment | the reference tree (IQ-TREE) |
| `phylogeny_add` | the queries and the trimmed reference alignment | the combined alignment (MAFFT `--addfragments`) |
| `phylogeny_place` | the trimmed combined alignment and the reference tree | the placement jplace (RAxML EPA) |

trimAl and gappa run on this machine. Reference trees belong to no study and
read `remote` from `config/pipeline.yml`; placements read it through their
study's cascade.

`filter_trim` runs on this machine with DADA2's own threading, so `r_threads`
does not apply to it.

Each workflow's stage has its own directory on the server. A local restart or
dropped SSH connection leaves the command running; run the workflow again to
reconnect or retrieve its finished outputs without uploading again. Successful
retrieval and acknowledged cancellation remove staging. Failed commands retain
their files for retry; later activity sweeps terminal attempts older than seven
days without touching live commands. See [Recovering remote stages](remote-execution.md)
for prerequisites, cancellation, checkpoint behavior and the verification boundary.

**Migrating from `dada2.taxonomy.multithread` and `dada2.taxonomy.remote`:** both
still work for `assign_taxonomy` and are deprecated. After moving them to the
top level, run this once to keep completed taxonomy work current:

```
julia --project=. -e 'include("scripts/migrate_r_threads.jl"); MigrateRThreads.run_migration("projects")'
```

### Profiling stage memory (`occupancy_probe:` in `pipeline.yml`)

A diagnostic for sizing a machine, off by default and not offered in the config
editor. Add it to a run's or study's `pipeline.yml` by hand:

```yaml
occupancy_probe:
  enabled: true
  interval_ms: 10    # sampling interval in milliseconds (at least 1)
```

Each stage then records an `occupancy` entry in the run's `attestation.yml`:

- `child_peak_rss_kib`: the largest total resident memory of the stage's tool
  processes (vsearch, swarm, cd-hit and so on) at any one sample. Tools run
  concurrently can approach the sum of their individual peaks.
- under `tasks`, each task's `peak_rss_kib` (largest sampled resident memory)
  and `hwm_kib` (the kernel's high-water mark), with `samples: 0` for a process
  too short-lived to be sampled.
- `julia_allocated_bytes`, the Julia allocation over the stage. It is
  process-wide, so it includes other runs' pipelines when several run at once.

Linux only, since it reads `/proc`. For stages run on a remote server, the
figures describe the local ssh client, not the work. With the probe off, the
records are unchanged.

### Configuring DADA2 (`dada2:` in `pipeline.yml`)

```yaml
dada2:
  verbose: true                  # progress logging from the R worker
  file_patterns:
    mode: "paired"               # paired | forward | reverse

  # Filter and trim; DADA2's filterAndTrim():
  filter_trim:
    trunc_q: 2
    trunc_len: [220, 220]        # [forward, reverse]; first value used for single-end mode
    max_ee: [3, 3]               # maximum expected errors in F and R reads
    min_len: 175
    max_n: 0
    match_ids: true
    rm_phix: true

  # Denoising; learnErrors() and dada():
  dada:                          # the random seed is the top-level `seed`
    nbases: 200000000
    max_consist: 15
    pool_method: "pseudo"        # none | pseudo | true

  # Merging; mergePairs(), paired mode only:
  merge:
    min_overlap: 20
    max_mismatch: 0
    trim_overhang: true

  # ASV length filtering and chimera removal:
  asv:
    band_size_min: 200           # null to skip length filtering
    band_size_max: 430
    denovo_method: "consensus"   # consensus | pooled | per-sample

  # Taxonomy; assignTaxonomy() against the configured database:
  taxonomy:
    enabled: true                # false skips DADA2's own classification
    database: pr2                # key into config/databases.yml
    min_boot: 0                  # minimum bootstrap confidence to retain (0-100)
    # Rank names come from `levels:` in config/databases.yml.

  # Output filename prefixes (all written to dada2/Tables/):
  output:
    seq_table_prefix: "seqtab_nochim"
    fasta_prefix: "asvs"
    taxa_prefix: "taxonomy"
```

**Outputs written to `projects/{name}/{run}/dada2/Tables/`:**

| File                      | Contents                                               |
| ---------------------------| --------------------------------------------------------|
| `seqtab_nochim.csv`       | Chimera-free ASV count table (samples x ASVs)          |
| `asvs.fasta` / `asvs.csv` | ASV sequences with short identifiers (seq1, seq2, ...) |
| `taxonomy.csv`            | Taxonomy assignments per ASV                           |
| `taxonomy_bootstraps.csv` | Bootstrap confidence values per rank                   |
| `taxonomy_combined.csv`   | Taxonomy + bootstrap columns combined                  |
| `tax_counts.csv`          | Taxonomy + per-sample counts                           |
| `asv_counts.csv`          | ASV sequences + per-sample counts (no taxonomy)        |
| `pipeline_stats.csv`      | Read counts retained at each pipeline stage            |

### Configuring vsearch (`vsearch:` in `pipeline.yml`)

Controls the alignment thresholds used when assigning taxonomy against the reference database. The same settings apply to ASVs and OTUs.

```yaml
vsearch:
  enabled: true         # false skips vsearch classification
  identity: 0.75        # minimum sequence identity (--id)
  query_cov: 0.8        # minimum fraction of query covered (--query_cov)
  maxaccepts: ~         # stop after this many hits per query, null = vsearch default
  maxrejects: ~         # max rejected candidates, null = vsearch default
  strand: ~             # "plus" or "both"; null = vsearch default
  optional_args: ""     # additional flags passed verbatim to vsearch
```

### Configuring cd-hit-est (`cdhit:` in `pipeline.yml`)

Optional clustering step that collapses near-identical ASVs before vsearch taxonomy assignment. Use it with multiplexed primers, where one template amplified by different primers yields near-identical ASVs.

```yaml
cdhit:
  enabled: false        # off by default; true adds the merged_cdhit table
  identity: 0.97        # sequence identity threshold (-c)
  threads: 0            # worker threads; 0 = all available (-T)
  optional_args: ""     # additional flags passed verbatim to cd-hit-est
```

### Configuring swarm (`swarm:` in `pipeline.yml`)

OTU clustering pipeline run in parallel with DADA2. Produces an OTU count table and FASTA which are carried through vsearch taxonomy assignment and `merge_taxa` alongside the ASV outputs.

```yaml
swarm:
  enabled: true           # false skips OTU clustering and the merged_otu table
  differences: 1          # -d: max differences between sequences in the same cluster
  threads: 0              # -t: worker threads; 0 = all available
  optional_args: ""       # additional flags passed verbatim to swarm
```

`chimera_check`, `min_abundance`, `fastq_minovlen` and `identity` under `swarm:` are not read. Older configs may still carry them, and they are left in place because they are part of those runs' stage hashes.

### Configuring phylogenetic placement (`phylogeny:` in `pipeline.yml`)

Controls building reference trees (`reference`) and placing a study's sequences on them (`placement`). A reference tree or placement can override its own keys from its page.

```yaml
phylogeny:
  threads: 4                  # MAFFT, IQ-TREE, RAxML and gappa on this machine
  reference:
    align:                    # MAFFT
      strategy: "localpair"   # auto | localpair | genafpair | globalpair | 6merpair
      maxiterate: 1000        # --maxiterate; 0 omits it
    trim:                     # trimAl
      method: "manual"
      gap_threshold: 0.3
    tree:                     # IQ-TREE
      model: "MFP"            # -m; MFP selects a model with ModelFinder
      bootstrap: "standard"   # standard (-b) | ultrafast (-bb, 1000 replicates or more)
      replicates: 100
  placement:
    align:                    # MAFFT --addfragments onto the trimmed reference alignment
      strategy: "auto"
      maxiterate: 0
    trim:                     # trimAl
      method: "manual"
      gap_threshold: 0.01
    place:                    # RAxML EPA
      model: "GTRCATI"        # -m
      heuristic: 0.2          # -G; ~ tries every branch
    accumulate:               # gappa edit accumulate
      threshold: 0.8          # --threshold, 0.5 to 1
  viewer:
    italics:
      exceptions: ["Outgroup"]  # capitalised label words that are not taxon names
```

Each step also takes `optional_args`, additional flags passed verbatim to its tool.

`method: manual` trims with the thresholds below; `gappyout`, `strict`, `strictplus`, `automated1`, `nogaps` and `noallgaps` are trimAl's own modes and ignore them. Both `trim` sections take the same keys, and `~` switches each one off:

```yaml
    trim:
      gap_threshold: 0.3          # -gt: keep columns with residues in at least this fraction of sequences
      conservation: ~             # -cons: keep at least this percentage of columns
      similarity_threshold: ~     # -st: minimum average similarity of a kept column, 0 to 1
      residue_overlap: ~          # -resoverlap and -seqoverlap, set together: remove sequences
      sequence_overlap: ~         #   with fewer than sequence_overlap percent of positions
                                  #   overlapping residue_overlap of the column
```

The tree viewer sets genus and species in italics. A capitalised word in a label that is not a taxon name, such as `Outgroup`, stays upright when it is listed in `viewer.italics.exceptions`; each entry must be a single word.

### Configuring merge_taxa (`merge_taxa:` in `pipeline.yml`)

Controls which filter configs are applied when merging taxonomy and count tables. `merged.csv` (unfiltered) is always written; each entry in `filters` produces an additional filtered CSV.

```yaml
merge_taxa:
  filters:
    - "protist_filter.yml"   # -> merged/protist_filter.csv
```

Each entry names a filter in the `filters:` library of `config/composition.yml`. Remove all entries (or set `filters: []`) to produce only the unfiltered `merged.csv`. The default, `merge_taxa: ~`, applies none.

### Tagging the merged tables (`tagging:` in `pipeline.yml`)

Controls how the merged tables are labelled when they are loaded for the results and analysis views.

```yaml
tagging:
  source: "VSEARCH"       # VSEARCH | DADA2: whose taxonomy drives categories and rank labels
  max_x: -1               # drop rows with more than this many unresolved ranks; -1 keeps all
  category_sets:          # category sets from config/composition.yml to add as columns
    - "default"
```

`max_x` counts, across the taxonomy columns of `source`, each empty or `NA` rank and each `_X` placeholder (as in `Alveolata_X`). A row with more than `max_x` of them is removed from the loaded table; the CSV files are not changed.

### Configuring negative controls (`negative_controls:` in `pipeline.yml`)

Names the sub-groups of a pooled run that hold negative controls, such as PCR or extraction blanks, and how sequences found in them are treated. Put the controls in their own child folder of the pooled group, so that they share the samples' DADA2 run and ASV identifiers:

```
data/MyStudy/
└── V4/                       # the pooled group: one run
    ├── pipeline.yml          # pool_children and negative_controls go here
    ├── Caecum/               # sample FASTQs
    ├── Large intestine/
    └── Negative controls/    # blank FASTQs; the sub-group name is Negative_controls
```

Then set this in the group's `pipeline.yml`:

```yaml
pool_children: true
negative_controls:
  subgroups: ["Negative_controls"]   # child folder names; [] turns the filter off
  rule: remove                       # remove | subtract
  min_reads: 1                       # control reads at or above this flag a sequence
```

A sub-group name is the folder's name with spaces replaced by underscores, as in the sample names. In the web UI the same settings are under Study Design in the group's config editor. Controls kept in a separate run cannot be used: their ASV identifiers are not the samples', so the run stops with an error rather than match sequences by text.

A sequence is flagged when any control sample holds at least `min_reads` of its reads. With `rule: remove` every flagged sequence is dropped. With `rule: subtract` the sequence's largest count in a single control is taken from each sample's count, never below zero, and the sequence is dropped only when no sample reads are left.

Each merged table (`merged`, `merged_otu`, `merged_cdhit`) is kept as it is and gets a filtered copy, `merged_nc` and so on, without the control samples. Analyses start on `merged_nc` when it exists; the other tables stay available in every table picker. The flagged sequences are listed with their control and sample read counts in `negative_controls/<table>.csv`, and `pipeline.log` records how many each table lost, for the Methods. The read funnel shows each sample's reads after the filter.

A run stops before its first stage when a named sub-group is not one it pools, when every sub-group is named, or when it does not pool its children.

The filter runs at the end of `merge_taxa`, so changing these settings on a finished run reruns only that stage. Setting `subgroups: []` removes the filtered tables and the report on the next run.

To report the filter, give the rule, `min_reads`, the number of control samples and the number of sequences removed from each table; the `pipeline.log` line has all four.

### Configuring analysis (`analysis:` in `pipeline.yml`)

Controls the defaults applied to the analysis charts (alpha diversity, taxa bar, NMDS, etc.). Per-chart choices such as the taxonomic rank and relative or absolute abundance are made in the UI.

```yaml
analysis:
  exclude_categories:            # composition categories to drop from figures; [] to keep all
    - {set: contamination, category: Contaminant, apply_to: [diversity, taxa, venn, differential]}
                                 # apply_to surfaces: diversity | taxa | composition | venn | differential
                                 # (omit apply_to to act on every surface)
  alpha:                         # richness, Shannon and Simpson
    normalisation: none          # none | rarefy | srs (scaling with ranked subsampling)
    depth: 0                     # rarefy/srs reads per sample; 0 = smallest non-empty sample
    rarefaction_iterations: 100  # rarefy draws averaged per value
    show_points: true            # overlay individual sample points on boxplots
    annotate_significance: true  # annotate pairwise significance on grouped alpha
    pairwise_brackets: true      # draw significance brackets between groups
    paired_samples: true         # treat samples as paired in the significance test
    paired_lines: true           # join each sample to itself across groups with a line
    significance_test: "kruskal_wallis"  # the only test offered
  beta:                          # Bray-Curtis for NMDS and PERMANOVA
    normalisation: hellinger     # hellinger | none | rarefy | srs
    depth: 0                     # rarefy/srs reads per sample; 0 = smallest non-empty sample
  differential:                  # differential abundance between two conditions
    method: nb_glm               # nb_glm | clr_welch
    offset: tss                  # nb_glm only: tss | rle
    dispersion: glm_nb           # nb_glm only: glm_nb | glmGamPoi
    min_prevalence: 0.0          # fraction of samples (0 to 1) a taxon needs reads in to be tested
    replacement_delta: 0.65      # clr_welch only: cmultRepl's frac, between 0 and 1
```

Differential abundance compares two conditions on the raw read counts, one taxon at a time, with Benjamini-Hochberg adjusted p-values.

- `method: nb_glm` fits a negative-binomial GLM to each taxon's counts, with library size as a log offset, and reports a log2 fold change. `method: clr_welch` replaces zeros with `zCompositions::cmultRepl`, takes centred log-ratios over the taxa that pass `min_prevalence`, and runs Welch's t-test; its effect is a difference in CLR units, not a fold change.
- `offset` sets the library size for `nb_glm`: `tss` is each sample's total reads, `rle` the median of ratios over the taxa present in every sample. `rle` is refused when no taxon is present in every sample.
- `dispersion: glm_nb` fits `MASS::glm.nb` per taxon and Wald-tests the group coefficient. `glmGamPoi` fits all taxa that pass `min_prevalence` together, shrinking each taxon's overdispersion towards the trend across taxa, and reports a quasi-likelihood F-test; it needs the pinned glmGamPoi R package and is refused with `clr_welch`.
- Taxa below `min_prevalence` are listed as filtered, without a p-value. For `clr_welch` the filter comes before zero replacement, and a taxon seen in fewer than 2 samples is refused.
- `replacement_delta` is the fraction of a taxon's smallest observed proportion that an imputed proportion is lowered to when it would exceed it. A replaced zero is not a measurement.

### Configuring taxonomic filtering (`filters:` in `config/composition.yml`)

Each named filter in the `filters:` library of `config/composition.yml` defines one biological group to extract from the merged table. A category set references these filters by name, and the same filters back the `merge_taxa.filters` stage, which produces one additional CSV per entry. Edit them on the Compositions page under SYSTEM in the sidebar, or in the YAML.

Saved table-view presets are a separate concern and live in `config/presets/`; the Tables view reads and writes them.

#### Database-specific filters

Each filter carries a `databases:` key so that it is only applied when the active database matches. The following filters ship in the library:

| Category | PR2 match |
|----------|-----------|
| `bacteria_archaea` | `Domain` = Bacteria\|Archaea |
| `environmental_protozoa` | `Subdivision` = Cercozoa\|Gyrista\|Ciliophora\|Chrompodellids |
| `fungi` | `Subdivision` = Fungi |
| `helminths` | `Class` = Nematoda (excl. *Miculenchus*) |
| `parasitic_protozoa` | `Subdivision` = Apicomplexa\|Parabasalia\|Fornicata\|Bigyra |
| `plants_invertebrates` | Exclusion-based (PR2 ranks) |
| `protist` | Exclusion-based (PR2 ranks) |
| `vertebrates` | `Class` = Craniata |

Example:

```yaml
# fungi.pr2.yml
databases: [pr2]

filters:
  - column: Subdivision
    pattern: Fungi
    action: keep        # keep rows matching the pattern (default action is exclude)

remove_empty:
  - Subdivision
```

#### Filter file format

```yaml
databases: [pr2]          # omit to apply regardless of active database

mappings:                 # optional column remapping applied before filters
  - source_column: Division
    target_column: Supergroup
    values: { Rhizaria: Rhizaria, Alveolata: Alveolata }

filters:
  - column: Domain
    pattern: "Bacteria|Archaea"
    regex: true           # false (default) = substring match
    action: exclude       # exclude (default) | keep

remove_empty:             # remove rows where this column is blank or "NA"
  - Domain
```
