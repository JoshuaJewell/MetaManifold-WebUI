# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: MPL-2.0

module NegativeControls

using CSV, DataFrames
using ..PipelineTypes
using ..PipelineLog
using ..Validation

export NEGATIVE_CONTROL_TABLES, sample_subgroup, filter_negative_controls,
       write_negative_control_tables

    # The merged tables that get a filtered `<name>_nc` copy.
    const NEGATIVE_CONTROL_TABLES = ("merged", "merged_cdhit", "merged_otu")

    """
        sample_subgroup(column, subgroups) -> Union{String,Nothing}

    The sub-group whose prefix (`<sub-group>_`) the column name carries, taking
    the longest when one name begins another; `nothing` for a column that is
    not a sample of any of `subgroups`.
    """
    function sample_subgroup(column::AbstractString, subgroups)
        best = nothing
        for sg in subgroups
            startswith(column, sg * "_") || continue
            (isnothing(best) || length(sg) > length(best)) && (best = sg)
        end
        return best
    end

    _counts(df, c) = coalesce.(df[!, c], 0)
    _row_sums(df, cols, n) = isempty(cols) ? zeros(Int, n) : sum(_counts(df, c) for c in cols)

    """
        filter_negative_controls(df, control_cols, sample_cols; rule="remove", min_reads=1)
            -> (filtered, report)

    Flag every row (sequence) that has at least `min_reads` reads in some column
    of `control_cols`, and filter the table on them.

    - `rule = "remove"` drops flagged rows.
    - `rule = "subtract"` takes the row's largest control count from each column
      of `sample_cols`, never below zero, and drops a flagged row left with no
      sample reads.

    `filtered` has the control columns removed and every other column kept in
    order. `report` has one row per flagged sequence: the columns that are
    neither samples nor controls, the control counts, `control_reads_max`,
    `sample_reads_before`, `samples_present_before`, `sample_reads_after` and
    `action` (`removed` or `subtracted`).
    """
    function filter_negative_controls(df::AbstractDataFrame,
                                      control_cols::AbstractVector{<:AbstractString},
                                      sample_cols::AbstractVector{<:AbstractString};
                                      rule::AbstractString="remove", min_reads::Integer=1)
        rule in NEGATIVE_CONTROL_RULES ||
            throw(ArgumentError("rule must be one of $(join(NEGATIVE_CONTROL_RULES, ", ")) (got: $(repr(rule)))"))
        min_reads >= 1 || throw(ArgumentError("min_reads must be at least 1 (got: $min_reads)"))
        n = nrow(df)
        control_max = isempty(control_cols) ? zeros(Int, n) :
                      reduce((a, b) -> max.(a, b), (_counts(df, c) for c in control_cols))
        flagged = control_max .>= min_reads

        filtered = select(df, Not(control_cols))
        before   = _row_sums(df, sample_cols, n)
        present  = isempty(sample_cols) ? zeros(Int, n) : sum(_counts(df, c) .> 0 for c in sample_cols)
        if rule == "subtract"
            for c in sample_cols
                filtered[!, c] = [f ? max(coalesce(v, 0) - m, zero(m)) : v
                                  for (v, m, f) in zip(df[!, c], control_max, flagged)]
            end
            after = _row_sums(filtered, sample_cols, n)
        else
            after = ifelse.(flagged, zero.(before), before)
        end
        keep = .!flagged .| (after .> 0)

        others = [c for c in names(df) if !(c in control_cols) && !(c in sample_cols)]
        report = df[flagged, vcat(others, collect(control_cols))]
        report.control_reads_max      = control_max[flagged]
        report.sample_reads_before    = before[flagged]
        report.samples_present_before = present[flagged]
        report.sample_reads_after     = after[flagged]
        report.action = [k ? "subtracted" : "removed" for k in keep[flagged]]
        return filtered[keep, :], report
    end

    """
        write_negative_control_tables(project, run_cfg) -> Dict{String,String}

    Apply the run's `negative_controls` setting to each merged table present in
    `merged/` (see `NEGATIVE_CONTROL_TABLES`): write the filtered table as
    `merged/<table>_nc.csv` and the flagged sequences as
    `negative_controls/<table>.csv`, outside `merged/` so they are not loaded as
    results tables. The unfiltered tables are left as they are.

    Earlier outputs are removed first, so turning the setting off leaves none.
    Returns the written tables by name (`merged_nc` and so on), empty when the
    setting names no sub-group. Throws when the setting is invalid for this run
    (`negative_control_errors`).
    """
    function write_negative_control_tables(project::ProjectCtx, run_cfg::AbstractDict)
        merge_dir  = joinpath(project.dir, "merged")
        report_dir = joinpath(project.dir, "negative_controls")
        for t in NEGATIVE_CONTROL_TABLES
            rm(joinpath(merge_dir, t * "_nc.csv"); force=true)
        end
        rm(report_dir; force=true, recursive=true)

        written = Dict{String,String}()
        nc    = something(get(run_cfg, "negative_controls", nothing), Dict())
        named = nc isa AbstractDict ? something(get(nc, "subgroups", nothing), Any[]) : Any[]
        isempty(named) && return written

        subgroups = subgroup_names(project)
        errs = negative_control_errors(run_cfg, subgroups)
        isempty(errs) || error("Negative controls: " * join(errs, "; "))
        controls  = Set(replace(string(n), " " => "_") for n in named)
        rule      = string(get(nc, "rule", "remove"))
        min_reads = Int(get(nc, "min_reads", 1))

        mkpath(report_dir)
        for t in NEGATIVE_CONTROL_TABLES
            src = joinpath(merge_dir, t * ".csv")
            isfile(src) || continue
            df = CSV.read(src, DataFrame)
            group_of     = Dict(c => sample_subgroup(c, subgroups) for c in names(df))
            control_cols = [c for c in names(df) if group_of[c] in controls]
            sample_cols  = [c for c in names(df) if !isnothing(group_of[c]) && !(group_of[c] in controls)]
            filtered, report = filter_negative_controls(df, control_cols, sample_cols; rule, min_reads)

            out = joinpath(merge_dir, t * "_nc.csv")
            CSV.write(out, filtered)
            log_written(project, out)
            report_path = joinpath(report_dir, t * ".csv")
            CSV.write(report_path, report)
            log_written(project, report_path)
            pipeline_log(project, "Negative controls on $t ($rule, min_reads $min_reads): " *
                         "$(length(control_cols)) control samples flagged $(nrow(report)) of $(nrow(df)) sequences; " *
                         "$(nrow(df) - nrow(filtered)) removed")
            written[t * "_nc"] = out
        end
        return written
    end

end
