# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
# SPDX-License-Identifier: AGPL-3.0-or-later

# Routes: pipeline execution
#
# Every job begins by calling write_run_config() for the target run(s) so that
# any config changes made in the UI are picked up before execution. The
# existing checkpoint/hash logic then skips stages whose inputs are unchanged.
using JSON3, RCall
using ..RRuntime: with_r_lock
const Provenance = MetaManifold.Provenance
const MemoryProbe = MetaManifold.MemoryProbe
const check_cancelled = MetaManifold.Cancellation.check_cancelled

## Tagging helpers

# Build the tagging dict passed to `load_results_db` from the run config and the
# project's config directory. Returns `nothing` when the tagging block is absent.
function _tagging_cfg(project, run_cfg::Dict)
    tag = get(run_cfg, "tagging", nothing)
    isnothing(tag) && return nothing

    sets = Vector{String}(get(tag, "category_sets", String[]))
    # Sets named by analysis.exclude_categories need their Category__ column
    # written here too. The exclusion path itself builds its CASE inline and
    # reads no column, and `load_results_db` recreates the database from
    # scratch - so without this the column exists only if some chart happened to
    # group by that set, and every merge rerun silently drops it again.
    excl = get(get(run_cfg, "analysis", Dict()), "exclude_categories", [])
    if excl isa AbstractVector
        for e in excl
            e isa AbstractDict || continue
            name = get(e, "set", nothing)
            isnothing(name) || push!(sets, string(name))
        end
    end

    Dict(
        "source"        => string(get(tag, "source", "VSEARCH")),
        "max_x"         => Int(get(tag, "max_x", -1)),
        "category_sets" => unique(sets),
        "library_path"  => joinpath(project.config_dir, "composition.yml"),
    )
end

## Stage execution helpers
# The R runtime is shared with the analysis endpoints; see `RRuntime`. A pipeline
# stage is work the user explicitly asked for, so it waits for the interpreter
# for as long as it takes rather than giving up.
function _with_r_lock(action::Function, run_label::String, steps::AbstractVector{<:AbstractString}=String[];
                      reset_workspace::Bool=true)
    suffix = isempty(steps) ? "" : " (" * join(steps, " -> ") * ")"
    @info "[$run_label] DADA2: Waiting for R lock$suffix..."
    with_r_lock() do
        @info "[$run_label] DADA2: R lock acquired"
        R"tryCatch({ while(sink.number() > 0) { sink(type='message'); sink() } }, error=function(e) NULL)"
        reset_workspace && R"rm(list=ls())"
        action()
    end
end

function _project_ctx(study::String, run::String,
                      group::Union{String,Nothing}=nothing)
    resolved  = isnothing(group) ? _run_group(study, run) : group
    data_rel  = isnothing(resolved) ? run : joinpath(resolved, run)
    config_dir  = joinpath(dirname(ServerState.data_dir()), "config")
    project_dir = joinpath(ServerState.projects_dir(), study, data_rel)
    data_dir    = joinpath(ServerState.data_dir(), study, data_rel)
    mkpath(project_dir)

    # When pool_children is set, collect child FASTQ directories.
    if _is_pooled(data_dir)
        child_dirs = String[]
        for (child, _, child_files) in walkdir(data_dir; follow_symlinks=true)
            child == data_dir && continue
            any(f -> endswith(f, ".fastq.gz"), child_files) && push!(child_dirs, child)
        end
        data_dirs = isempty(child_dirs) ? [data_dir] : child_dirs
    else
        data_dirs = [data_dir]
    end

    ProjectCtx(project_dir, config_dir, data_dir,
               joinpath(ServerState.projects_dir(), study),
               joinpath(ServerState.data_dir(), study),
               data_dirs)
end

## Provenance
# The R probe evaluates in the one shared interpreter, and a concurrent run may hold
# it for the length of a DADA2 denoise. `probe_r` defaults to giving up after 60s,
# which is right for an interactive analysis but wrong here: a pipeline stage is the
# work the user asked for, so it waits, exactly as `_with_r_lock` does. With the
# default, the second run of a multi-run study would abort its own preflight merely
# because the first run was busy.
#
# The probes are process-stable, so they are memoised. `_run_stage` is called once
# per stage press and would otherwise re-enter R and re-spawn six `--version`
# subprocesses each time; multiqc alone takes the better part of a second.
const _probe_cache = Dict{Any,Any}()
const _probe_lock  = ReentrantLock()

_memo(f::Function, key) = lock(_probe_lock) do
    get!(f, _probe_cache, key)
end

# Keyed on the binary's path, size and mtime, so a tool replaced mid-process is
# still noticed: the per-stage fidelity claim must survive the memoisation.
function _probe_tool_cached(probe)
    path = Provenance.default_bin_resolver(probe.name)
    stamp = isfile(path) ? (filesize(path), mtime(path)) : (0, 0.0)
    _memo(() -> Provenance.probe_tool(probe), (:tool, probe.name, path, stamp))
end

# Probing runs as one phase before any compute, so a run that cannot prove what
# produced it fails before DADA2 starts. `preflight` probes exactly the components
# this config will invoke.
#
# The database config is parsed once per process rather than once per stage, and the
# database records are memoised too: without that, the study loop's concurrent runs
# would all stampede the same multi-gigabyte FASTA on a cold sidecar cache.
function _preflight(run_cfg::Dict, db_config::String, dbs::Dict, db_name::String)
    specs = _memo(() -> Provenance.database_specs(YAML.load_file(db_config), db_name;
                                                  resolved=dbs),
                  (:dbspecs, db_config, db_name))
    Provenance.preflight(run_cfg;
                         databases     = Dict(db_name => specs),
                         julia_prober  = () -> _memo(Provenance.probe_julia, :julia),
                         r_prober      = () -> _memo(() -> Provenance.probe_r(; timeout=nothing), :r),
                         database_prober = (name, s) -> _memo(() -> Provenance.probe_database(name, s),
                                                              (:db, name)),
                         tool_prober   = _probe_tool_cached)
end

# Open (or reopen) this run's Attestation. `write_attestation` merges into whatever
# is already on disk, so re-running one stage rewrites that stage alone; a run
# directory is an accretion and the other stages' records remain true.
function _attestation(study::String, run::String,
                      group::Union{String,Nothing}, run_cfg::Dict, config_path::String)
    Provenance.Attestation(;
        run    = Dict("study" => study,
                      "group" => isnothing(group) ? nothing : group,
                      "run"   => run),
        config = run_cfg,
        config_sha256 = Provenance.file_sha256(config_path))
end

_attest_path(project) = joinpath(project.dir, "attestation.yml")

## Stage vocabulary
# The two cascades describe the same work under different names: `_run_full_pipeline`
# records DADA2 as one stage, `_run_stage` records its seven sub-stages. Since the
# Attestation merges by stage name, recording either must RETIRE the other, or a full
# run followed by a re-run of `denoise` would leave a stale `dada2` record asserting
# one environment for outputs that a newer `denoise` record attributes to another,
# with nothing superseding it. That is precisely the dishonesty the per-stage design
# exists to prevent.
const _DADA2_STAGE     = "dada2"
const _DADA2_SUBSTAGES = ["prefilter_qc", "filter_trim", "learn_errors", "denoise",
                          "filter_length", "chimera_removal", "assign_taxonomy"]

_retired_by(name::AbstractString) =
    name == _DADA2_STAGE          ? _DADA2_SUBSTAGES :
    name in _DADA2_SUBSTAGES      ? [_DADA2_STAGE]    : String[]

function _write_attestation(att, path::String)
    recorded = Set(String(s["name"]) for s in att.doc["stages"])
    retired  = Set(Iterators.flatten(_retired_by(n) for n in recorded))
    if !isempty(retired) && isfile(path)
        existing = Provenance.read_attestation(path)
        filter!(s -> !(String(s["name"]) in retired), existing.doc["stages"])
        merged = Provenance.merge_attestations(existing, att)
        return Provenance.write_attestation(merged, path; merge_existing=false)
    end
    Provenance.write_attestation(att, path)
end

# Record a stage, timing the work it wraps and marking it failed if it throws. A run
# that dies midway must still leave the record of what it did manage to produce:
# outputs on disk with no provenance is the one state this whole apparatus exists to
# forbid, and it is exactly what a failing run would otherwise create.
#
# A stage that skipped leaves its earlier record alone: writing the current
# environment over it would attribute old outputs to new tool versions.
#
# With `occupancy_probe.enabled: true` in the run config, the stage's memory is
# measured (MemoryProbe) and recorded under the stage's `occupancy` key. Off, the
# probe is `nothing` and the record is exactly what it was without it.
function _attest(f::Function, att, env, name::AbstractString; config_path::String)
    check_cancelled()   # a cancelled job starts no further stage
    started = Provenance.timestamp()
    ran_before = stage_run_count(config_path)
    probe = MemoryProbe.start(get(get(att.doc, "config", Dict()), "run_config", nothing))
    try
        result = MemoryProbe.within(f, probe)
        stage_run_count(config_path) > ran_before &&
            Provenance.record_stage!(att, name, env; started, outputs=_stage_outputs(result),
                                     occupancy=MemoryProbe.finish!(probe))
        return result
    catch
        Provenance.record_stage!(att, name, env; started, status="failed",
                                 occupancy=MemoryProbe.finish!(probe))
        rethrow()
    finally
        MemoryProbe.finish!(probe)
    end
end

# The vsearch stage's two searches: `asv()`, and `otu()` unless it is `nothing`, each
# under its occupancy probe label. The full pipeline runs them concurrently; a
# single-stage re-run runs them one after the other. These are the two shapes whose
# memory peaks the probe tells apart, and test/unit/test_occupancy_disagreement.jl runs
# both through this function. Returns the two results, `nothing` for an absent OTU
# search. Concurrently, both are waited for before a failure is rethrown, so a
# failed ASV search cannot leave the OTU search running.
function _vsearch_searches(asv::Function, otu::Union{Function,Nothing}; concurrent::Bool)
    if !concurrent
        asv_tax = MemoryProbe.task(asv, "vsearch:asv")
        return (asv_tax, isnothing(otu) ? nothing : MemoryProbe.task(otu, "vsearch:otu"))
    end
    asv_task = Threads.@spawn MemoryProbe.task(asv, "vsearch:asv")
    otu_task = isnothing(otu) ? nothing : Threads.@spawn MemoryProbe.task(otu, "vsearch:otu")
    tasks = filter(!isnothing, Any[asv_task, otu_task])
    foreach(t -> (try wait(t) catch end), tasks)
    (fetch(asv_task), isnothing(otu_task) ? nothing : fetch(otu_task))
end

# The vsearch stage for one run: `search(project, result, db)` on the ASV result and,
# unless `otus` is `nothing`, on the OTU result (_vsearch_searches). `search` is the
# pipeline's `vsearch`; it is passed in so the stage can be tested without one.
_vsearch_stage(search::Function, project, asvs, otus, db; concurrent::Bool) =
    _vsearch_searches(() -> search(project, asvs, db),
                      isnothing(otus) ? nothing : () -> search(project, otus, db); concurrent)

# The files a stage hands on, by content, for its provenance record.
_output_paths(r::ASVResult)      = [r.fasta, r.count_table, r.taxonomy]
_output_paths(r::OTUResult)      = [r.fasta, r.count_table]
_output_paths(r::TaxonomyHits)   = [r.tsv]
_output_paths(r::MergedTables)   = collect(values(r.tables))
_output_paths(r::TrimmedReads)   = isdir(r.dir) ?
    [joinpath(r.dir, f) for f in readdir(r.dir) if endswith(f, "_trimmed.fastq.gz")] : String[]
_output_paths(r::Tuple)          = reduce(vcat, (_output_paths(x) for x in r); init=String[])
_output_paths(_)                 = String[]

function _stage_outputs(result)
    [Dict{String,Any}("path" => p, "sha256" => Provenance.file_sha256(p))
     for p in sort(unique(filter(isfile, _output_paths(result))))]
end

function _run_full_pipeline(study::String, run::String, db_config::String,
                             dbs::Dict; group::Union{String,Nothing}=nothing)
    project  = _project_ctx(study, run, group)

    # The config must be resolved before anything runs, so preflight can see which
    # components this run will actually invoke, and so the database is the one
    # this run's config names rather than a global default.
    config_path = write_run_config(project)
    run_cfg     = YAML.load_file(config_path)
    # Checked here, not at merge_taxa, so a bad setting fails before DADA2 runs.
    nc_errors   = negative_control_errors(run_cfg, subgroup_names(project))
    isempty(nc_errors) || error("Negative controls: " * join(nc_errors, "; "))
    db_name     = _run_database(run_cfg)
    db_meta     = make_db_meta(db_config, db_name)
    env         = _preflight(run_cfg, db_config, dbs, db_name)
    att         = _attestation(study, run, group, run_cfg, config_path)

    classify_enabled = get(get(get(run_cfg, "dada2", Dict()), "taxonomy", Dict()), "enabled", true) != false
    vsearch_enabled  = get(get(run_cfg, "vsearch", Dict()), "enabled", true) != false
    swarm_enabled    = get(get(run_cfg, "swarm",   Dict()), "enabled", true) != false
    cdhit_enabled    = get(get(run_cfg, "cdhit",   Dict()), "enabled", false) == true
    run_label        = isnothing(group) ? run : "$group/$run"

    # The Attestation is written whatever happens: a run that dies at vsearch has
    # still produced cutadapt and DADA2 outputs, and those must not sit on disk
    # unaccounted for.
    try
        trimmed = _attest(att, env, "cutadapt"; config_path) do
            cutadapt(project)
        end

        asvs = _attest(att, env, "dada2"; config_path) do
            _with_r_lock(run_label) do
                dada2(project, trimmed;
                      taxonomy_db=classify_enabled ? dbs["$(db_name)_dada2"] : nothing,
                      skip_taxonomy=!classify_enabled)
            end
        end
        @info "[$run_label] DADA2: Complete"

        # cd-hit feeds only the collapsed merged_cdhit table; swarm, vsearch and
        # the main merge read every DADA2 ASV so no reads fall out of them.
        cd_asvs = cdhit_enabled ? _attest(att, env, "cdhit"; config_path) do
            cdhit(project, asvs)
        end : nothing

        otus = swarm_enabled ? _attest(att, env, "swarm"; config_path) do
            swarm(project, asvs)
        end : nothing

        # VSEARCH: run ASV and OTU paths concurrently when both are needed. Both are
        # fetched before the stage is recorded, or its finish time would precede the
        # OTU search it claims to cover.
        asv_tax, otu_tax = if vsearch_enabled
            _attest(att, env, "vsearch"; config_path) do
                _vsearch_stage(vsearch, project, asvs, otus, dbs["$(db_name)_vsearch"]; concurrent=true)
            end
        else
            (nothing, nothing)
        end

        merged = _attest(att, env, "merge_taxa"; config_path) do
            asv_merged = _merge_taxa_routed(project, asvs, asv_tax, db_meta; vsearch_enabled)
            tables = copy(asv_merged.tables)
            isnothing(otu_tax) || merge!(tables, merge_taxa_otu(project, otus, otu_tax, db_meta).tables)
            isnothing(cd_asvs) || merge!(tables, merge_taxa_cdhit(project, cd_asvs, db_meta).tables)
            MergedTables(tables)
        end

        _drop_disabled_tables(project.dir, run_cfg)
        write_negative_control_tables(project, run_cfg)

        # Load results into DuckDB
        swarm_dir = joinpath(project.dir, "swarm")
        load_results_db(joinpath(project.dir, "merged");
                        swarm_dir = isdir(swarm_dir) ? swarm_dir : nothing,
                        tagging   = _tagging_cfg(project, run_cfg))

        GC.gc(false)
        return merged
    finally
        _write_attestation(att, _attest_path(project))
    end
end

# Canonical pipeline order. Every stage run executes from cutadapt through to
# the target so that skip guards validate all inputs.
const _PIPELINE_ORDER = [
    "cutadapt",
    "prefilter_qc", "filter_trim", "learn_errors", "denoise",
    "filter_length", "chimera_removal",
    "assign_taxonomy",
    "cdhit", "swarm", "vsearch", "merge_taxa",
]

# Coarse UI stages map to the last sub-stage they contain
const _STAGE_STOP = Dict(
    "dada2_denoise"  => "chimera_removal",
    "dada2_classify" => "assign_taxonomy",
)

function _run_stage(study::String, run::String, stage::String,
                    db_config::String, dbs::Dict;
                    group::Union{String,Nothing}=nothing)
    project = _project_ctx(study, run, group)

    # Independent stages: run directly without entering the cascade pipeline.
    if stage == "fastqc"
        cfg_path = write_run_config(project)
        run_cfg  = YAML.load_file(cfg_path)
        db_name  = _run_database(run_cfg)
        env = _preflight(run_cfg, db_config, dbs, db_name)
        att = _attestation(study, run, group, run_cfg, cfg_path)
        try
            _attest(att, env, "fastqc"; config_path=cfg_path) do
                multiqc(project)
            end
        finally
            _write_attestation(att, _attest_path(project))
        end
        GC.gc(false)
        return
    end

    run_dir     = project.dir
    config_path = write_run_config(project)
    input_dir   = joinpath(run_dir, "cutadapt")
    ws_root     = joinpath(run_dir, "dada2")

    # A stage re-run is the accretion case: this run's other stages were produced
    # by whatever was installed when THEY ran, and their records stay true. The
    # Attestation merges, so only the stages executed here are rewritten.
    stage_cfg   = YAML.load_file(config_path)
    db_name     = _run_database(stage_cfg)
    db_meta     = make_db_meta(db_config, db_name)
    stage_env   = _preflight(stage_cfg, db_config, dbs, db_name)
    stage_att   = _attestation(study, run, group, stage_cfg, config_path)

    target = get(_STAGE_STOP, stage, stage)
    target_idx = findfirst(==(target), _PIPELINE_ORDER)
    isnothing(target_idx) && error("Unknown stage: $stage")

    steps = _PIPELINE_ORDER[1:target_idx]

    # Bind this run's Attestation and environment to the shared stage recorder.
    _record(f, name::AbstractString) = _attest(f, stage_att, stage_env, name; config_path)

    try
    # cutadapt (no R)
    if "cutadapt" in steps
        _record("cutadapt") do
            cutadapt(project)
        end
    end

    # DADA2 sub-stages, run under the shared R lock - but only the ones that
    # actually evaluate R here. A stage running on the bioserver spends its time
    # waiting on ssh, and holding the one embedded interpreter for that wait
    # would serialise every other run's denoising behind a machine that is idle:
    # the study route denoises runs on parallel threads precisely so they do not
    # queue like that. Consecutive local steps still share a single acquisition,
    # so nothing else about the locking changes.
    dada2_steps = filter(s -> s in ("prefilter_qc", "filter_trim", "learn_errors",
                                    "denoise", "filter_length", "chimera_removal",
                                    "assign_taxonomy"), steps)
    if !isempty(dada2_steps)
        run_label = basename(run_dir)

        run_step = function (step)
            _record(step) do
                if step == "assign_taxonomy"
                    assign_taxonomy(config_path; input_dir, workspace_root=ws_root,
                                    taxonomy_db=dbs["$(db_name)_dada2"])
                    R"rm(list=ls()); gc()"
                else
                    fn = getfield(DADA2, Symbol(step))
                    fn(config_path; input_dir, workspace_root=ws_root)
                    R"gc()"
                end
            end
        end

        # assign_taxonomy still evaluates R either way - it reads the chimera
        # checkpoint to decide whether there is anything to classify, and joins
        # the counts onto the result afterwards - so it counts as local work even
        # when the classification itself runs on the server.
        needs_r = step -> step == "assign_taxonomy" ||
                          isnothing(DADA2._remote_target(stage_cfg, step))

        # Walk the chain in maximal runs of like steps, so a local group is still
        # covered by one acquisition and a remote group by none.
        i = 1
        while i <= length(dada2_steps)
            j = i
            while j < length(dada2_steps) && needs_r(dada2_steps[j + 1]) == needs_r(dada2_steps[i])
                j += 1
            end
            group = dada2_steps[i:j]
            if needs_r(dada2_steps[i])
                _with_r_lock(run_label, group) do
                    foreach(run_step, group)
                end
            else
                foreach(run_step, group)
            end
            i = j + 1
        end
    end

    # Post-DADA2 stages (no R)
    vsearch_enabled = get(get(stage_cfg, "vsearch", Dict()), "enabled", true) != false
    swarm_enabled   = get(get(stage_cfg, "swarm",   Dict()), "enabled", true) != false
    for step in steps
        if step == "cdhit"
            if get(get(stage_cfg, "cdhit", Dict()), "enabled", false) == true
                _record("cdhit") do
                    cdhit(project, _asvresult_from_disk(run_dir))
                end
            end
        elseif step == "swarm"
            if swarm_enabled
                _record("swarm") do
                    swarm(project, _asvresult_from_disk(run_dir))
                end
            end
        elseif step == "vsearch"
            if vsearch_enabled
                # Serial here, concurrent in the full pipeline (_vsearch_searches).
                _record("vsearch") do
                    asvs = _asvresult_from_disk(run_dir)
                    otus = swarm_enabled ? _oturesult_from_disk(run_dir) : nothing
                    _vsearch_stage(vsearch, project, asvs, otus, dbs["$(db_name)_vsearch"]; concurrent=false)
                end
            end
            # merge_taxa follows as its own step when it is in the list.
            if vsearch_enabled && !("merge_taxa" in steps)
                _record("merge_taxa") do
                    asvs = _asvresult_from_disk(run_dir)
                    otus = swarm_enabled ? _oturesult_from_disk(run_dir) : nothing
                    _run_merge_taxa(project, asvs, otus, db_meta)
                end
            end
        elseif step == "merge_taxa"
            _record("merge_taxa") do
                asvs = _asvresult_from_disk(run_dir)
                otus = swarm_enabled ? _oturesult_from_disk(run_dir) : nothing
                _run_merge_taxa(project, asvs, otus, db_meta)
            end
        end
    end
    finally
        # Written whatever happens: a cascade that dies at vsearch has still
        # produced the stages before it, and those outputs must not go unrecorded.
        _write_attestation(stage_att, _attest_path(project))
    end

    GC.gc(false)
end

## Merge taxa helpers
# Route to the correct merge_taxa variant based on available vsearch output.
# load_results_db loads every CSV in merged/, so tables from a path that has
# since been switched off are removed rather than reloaded as current.
function _drop_disabled_tables(run_dir::String, run_cfg)
    enabled(k, default) = get(get(run_cfg, k, Dict()), "enabled", default)
    enabled("swarm", true) == false && rm(joinpath(run_dir, "merged", "merged_otu.csv"); force=true)
    enabled("cdhit", false) == true || rm(joinpath(run_dir, "merged", "merged_cdhit.csv"); force=true)
end

function _merge_taxa_routed(project, asvs, asv_tax, db_meta; vsearch_enabled::Bool=true)
    if vsearch_enabled && !isnothing(asv_tax)
        merge_taxa(project, asvs, asv_tax, db_meta)
    else
        merge_taxa_dada2_only(project, asvs, db_meta)
    end
end

# Called after vsearch (or merge_taxa) stage runs. Reads enabled flags from
# run_config.yml and uses whichever inputs are available.
function _run_merge_taxa(project, asvs, otus, db_meta)
    run_dir     = project.dir
    config_path = joinpath(run_dir, "run_config.yml")
    run_cfg     = isfile(config_path) ? YAML.load_file(config_path) : Dict()
    vsearch_enabled = get(get(run_cfg, "vsearch", Dict()), "enabled", true) != false

    asv_tax_path = joinpath(run_dir, "vsearch", "taxonomy.tsv")
    asv_tax      = (vsearch_enabled && isfile(asv_tax_path)) ?
                   TaxonomyHits(asv_tax_path) : nothing
    asv_merged   = _merge_taxa_routed(project, asvs, asv_tax, db_meta; vsearch_enabled)

    # The collapsed cd-hit table is written alongside the full one.
    if get(get(run_cfg, "cdhit", Dict()), "enabled", false) == true
        try
            merge_taxa_cdhit(project, _asvresult_from_disk(run_dir; cdhit=true), db_meta)
        catch e
            @warn "Merge taxa (CD-HIT): skipped" exception=(e, catch_backtrace())
        end
    end

    if !isnothing(otus)
        otu_tax_path = joinpath(run_dir, "swarm", "vsearch", "taxonomy.tsv")
        if vsearch_enabled && isfile(otu_tax_path)
            merge_taxa_otu(project, otus, TaxonomyHits(otu_tax_path), db_meta)
        end
    end

    _drop_disabled_tables(run_dir, run_cfg)
    write_negative_control_tables(project, run_cfg)
    swarm_dir = joinpath(run_dir, "swarm")
    load_results_db(joinpath(run_dir, "merged");
                    swarm_dir = isdir(swarm_dir) ? swarm_dir : nothing,
                    tagging   = _tagging_cfg(project, run_cfg))
    asv_merged
end

## Disk reconstruction helpers
# The ASVs a stage reads from disk: the DADA2 tables, or with `cdhit` the cd-hit
# representatives and their collapsed counts, which only merged_cdhit uses.
function _asvresult_from_disk(run_dir::String; cdhit::Bool=false)
    t = joinpath(run_dir, "dada2", "Tables")
    dada = ASVResult(joinpath(t, "asvs.fasta"),
                     joinpath(t, "seqtab_nochim.csv"),
                     joinpath(t, "taxonomy.csv"))
    cdhit || return dada
    fasta  = joinpath(run_dir, "cdhit", "asvs.fasta")
    counts = joinpath(run_dir, "cdhit", "collapsed_counts.csv")
    (isfile(fasta) && isfile(counts)) ? ASVResult(fasta, counts, dada.taxonomy) : dada
end

function _oturesult_from_disk(run_dir::String)
    p = joinpath(run_dir, "swarm", "otu_table.csv")
    isfile(p) || return nothing
    f = joinpath(run_dir, "swarm", "seeds.fasta")
    OTUResult(f, p)
end


## Routes
# One path for the editor and the pipeline; ensure_databases copies the defaults template there when missing.
_db_config_path() = _databases_path()

# The database key a run's config names. Mirrors Validation.validate_project and
# Provenance.required_database, which both read this key with the same "pr2"
# fallback, rather than inventing a third rule. The factory defaults set
# dada2.taxonomy.database, so a merged run config always carries one; the
# fallback covers only a hand-written config that omits it.
#
# This is a property of the run. _load_dbs used to read a
# `default:` section that no databases.yml in the repository defines, so it always
# answered "pr2" and silently ignored dada2.taxonomy.database while context.jl and
# validate.jl both honoured it.
function _run_database(run_cfg::AbstractDict)
    da = get(run_cfg, "dada2", Dict())
    da isa AbstractDict || return "pr2"
    tx = get(da, "taxonomy", Dict())
    tx isa AbstractDict || return "pr2"
    string(get(tx, "database", "pr2"))
end

# Resolve (and download if needed) only the databases these runs classify against.
# Called inside the job, so a slow download never holds up the HTTP request.
function _load_dbs(study::String, run_pairs)
    keys = Set{String}()
    for (grp, run) in run_pairs
        cfg_path = write_run_config(_project_ctx(study, run, grp))
        push!(keys, _run_database(YAML.load_file(cfg_path)))
    end
    ensure_databases(_db_config_path(); only=keys)
end

# 409 for a pipeline or stage request that would run alongside an active job on the
# same run or study. The body names the job in the way so the UI can point at it.
function _job_conflict_response(e::JobConflict)
    json_error(409, "run_busy",
        "Not started: $(sprint(showerror, e)). Wait for it to finish or cancel it first.";
        detail=(; job_id=e.existing.id, type=e.existing.type,
                  study=e.existing.study, run=e.existing.run, stage=e.existing.stage))
end

@post "/api/v1/studies/{study}/pipeline" function(req, study::String)
    study in _study_names() || return json_error(404, "study_not_found",
                                                     "Study '$study' not found")
    # Collect (group, run) pairs - preserves identity when run names are
    # duplicated across groups (e.g. Multiplex/Caecum and Vespa/Caecum).
    run_pairs = Tuple{Union{String,Nothing},String}[
        [(nothing, r) for r in _run_names(study)];
        [(g, r) for g in _group_names(study) for r in _group_run_names(study, g)]
    ]
    db_cfg  = _db_config_path()

    job = try submit_job!("pipeline"; study, exclusive=true) do
        dbs = _load_dbs(study, run_pairs)
        failed = fill("", length(run_pairs))

        # Not Threads.@threads: a cancel interrupts only this task, and @threads
        # workers would keep writing after the job had settled and freed the study.
        run_interruptible(length(run_pairs)) do i
            grp, run = run_pairs[i]
            try
                _run_full_pipeline(study, run, db_cfg, dbs; group=grp)
            catch e
                @error "Pipeline failed for run '$run' (group=$(repr(grp)))" exception=(e, catch_backtrace())
                failed[i] = isnothing(grp) ? run : "$grp/$run"
            end
        end

        # Consolidate the record. Each stage writes its own tool log, but nothing
        # gathers them: without this call `_TOOL_LOG_FILES` is a registry no one
        # reads, and a run's pipeline.log never carries the tool output that
        # explains it. `write_combined_log` finalises each run in turn, so the
        # runs must not be finalised individually here as well.
        projects = ProjectCtx[_project_ctx(study, r, g) for (g, r) in run_pairs]
        isempty(projects) || PipelineLog.write_combined_log(projects)

        bad = filter(!isempty, failed)
        isempty(bad) || error("$(length(bad)) of $(length(run_pairs)) runs failed: $(join(bad, ", "))")
    end
    catch e
        e isa JobConflict || rethrow()
        return _job_conflict_response(e)
    end

    json(_job_to_namedtuple(job))
end

@post "/api/v1/studies/{study}/runs/{run}/pipeline" function(req, study::String, run::String)
    err = _validate_run_request(study, run)
    isnothing(err) || return err
    grp     = let g = _req_group(req); isnothing(g) ? _run_group(study, run) : g end
    db_cfg  = _db_config_path()

    job = try submit_job!("pipeline"; study, run, group=grp, exclusive=true) do
        dbs = _load_dbs(study, [(grp, run)])
        result = _run_full_pipeline(study, run, db_cfg, dbs; group=grp)
        # Gather this run's tool logs into its pipeline.log; see the study route.
        PipelineLog.finalise_log(_project_ctx(study, run, grp))
        result
    end
    catch e
        e isa JobConflict || rethrow()
        return _job_conflict_response(e)
    end

    json(_job_to_namedtuple(job))
end

@post "/api/v1/studies/{study}/runs/{run}/stages/{stage}" function(req, study::String,
                                                                        run::String,
                                                                        stage::String)
    err = _validate_run_request(study, run)
    isnothing(err) || return err
    stage in ALL_RUNNABLE_STAGES || return json_error(400, "unknown_stage", "Unknown stage: $stage")
    grp     = let g = _req_group(req); isnothing(g) ? _run_group(study, run) : g end
    db_cfg  = _db_config_path()

    job = try submit_job!("stage"; study, run, stage, group=grp, exclusive=true) do
        dbs = _load_dbs(study, [(grp, run)])
        _run_stage(study, run, stage, db_cfg, dbs; group=grp)
    end
    catch e
        e isa JobConflict || rethrow()
        return _job_conflict_response(e)
    end

    json(_job_to_namedtuple(job))
end
