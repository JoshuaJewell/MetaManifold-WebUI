# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: MPL-2.0

# Negative-control sub-groups of a pooled run: the filter on one table, the
# config checks, and the files written beside the unfiltered merged tables.
using MetaManifold
using MetaManifold.NegativeControls, MetaManifold.PipelineTypes, MetaManifold.Validation
using CSV, DataFrames

# Four sequences over two samples and two controls, one of which is empty (as a
# blank that yields no reads is).
function _nc_table()
    DataFrame(SeqName  = ["s1", "s2", "s3", "s4"],
              Genus    = ["Giardia", "Blastocystis", missing, "Homo"],
              Gut_a    = [100, 5, 0, 40],
              Gut_b    = [50, 0, 0, 30],
              Blank_n1 = [0, 2, 7, 1],
              Blank_n2 = [0, 0, 0, 0])
end

@testset "sample_subgroup" begin
    @test sample_subgroup("Gut_a", ["Gut", "Blank"]) == "Gut"
    @test sample_subgroup("Genus", ["Gut", "Blank"]) === nothing
    # The longest prefix wins when one sub-group name begins another.
    @test sample_subgroup("Gut_wall_a", ["Gut", "Gut_wall"]) == "Gut_wall"
end

@testset "filter_negative_controls" begin
    df = _nc_table()
    controls, samples = ["Blank_n1", "Blank_n2"], ["Gut_a", "Gut_b"]

    @testset "remove drops every sequence found in a control" begin
        filtered, report = filter_negative_controls(df, controls, samples)
        @test filtered.SeqName == ["s1"]
        @test names(filtered) == ["SeqName", "Genus", "Gut_a", "Gut_b"]
        @test report.SeqName == ["s2", "s3", "s4"]
        @test report.control_reads_max == [2, 7, 1]
        @test report.sample_reads_before == [5, 0, 70]
        @test report.samples_present_before == [1, 0, 2]
        @test report.sample_reads_after == [0, 0, 0]
        @test all(==("removed"), report.action)
        # The input table is left as it was.
        @test isequal(df, _nc_table())
    end

    @testset "subtract keeps what is left after the largest control count" begin
        filtered, report = filter_negative_controls(df, controls, samples; rule="subtract")
        @test filtered.SeqName == ["s1", "s2", "s4"]
        @test filtered.Gut_a == [100, 3, 39]
        @test filtered.Gut_b == [50, 0, 29]
        @test report.sample_reads_after == [3, 0, 68]
        @test report.action == ["subtracted", "removed", "subtracted"]
    end

    @testset "min_reads is the threshold, inclusive" begin
        filtered, report = filter_negative_controls(df, controls, samples; min_reads=2)
        @test filtered.SeqName == ["s1", "s4"]
        @test report.SeqName == ["s2", "s3"]
        filtered, _ = filter_negative_controls(df, controls, samples; min_reads=8)
        @test nrow(filtered) == 4
    end

    @testset "no control columns flags nothing" begin
        filtered, report = filter_negative_controls(select(df, Not(controls)), String[], samples)
        @test nrow(filtered) == 4 && nrow(report) == 0
    end

    @test_throws ArgumentError filter_negative_controls(df, controls, samples; rule="ignore")
    @test_throws ArgumentError filter_negative_controls(df, controls, samples; min_reads=0)
end

@testset "negative_control_errors" begin
    cfg(nc) = Dict("negative_controls" => nc)
    pooled = ["Gut", "Blank"]
    @test isempty(negative_control_errors(Dict(), pooled))
    @test isempty(negative_control_errors(cfg(Dict("subgroups" => [])), String[]))
    @test isempty(negative_control_errors(cfg(Dict("subgroups" => ["Blank"], "rule" => "subtract", "min_reads" => 3)), pooled))

    has(errs, text) = any(e -> occursin(text, e), errs)
    @test has(negative_control_errors(cfg(Dict("subgroups" => ["Blank"])), String[]), "pool_children: true")
    @test has(negative_control_errors(cfg(Dict("subgroups" => ["Blanks"])), pooled), "names 'Blanks'")
    @test has(negative_control_errors(cfg(Dict("subgroups" => ["Gut", "Blank"])), pooled), "every sub-group")
    @test has(negative_control_errors(cfg(Dict("subgroups" => ["Blank"], "rule" => "drop")), pooled), "rule must be one of")
    for bad in (0, 1.5, true, "1")
        @test has(negative_control_errors(cfg(Dict("subgroups" => ["Blank"], "min_reads" => bad)), pooled), "min_reads")
    end
    @test has(negative_control_errors(cfg(Dict("subgroups" => "Blank")), pooled), "must be a list")
    @test has(negative_control_errors(cfg("Blank"), pooled), "must be a mapping")
    # A sub-folder name with a space matches the sample prefix it becomes.
    @test isempty(negative_control_errors(cfg(Dict("subgroups" => ["PCR blanks"])), ["Gut", "PCR_blanks"]))
end

@testset "write_negative_control_tables" begin
    tmp = mktempdir()
    try
        pooled   = joinpath(tmp, "data", "S", "pool")
        children = [joinpath(pooled, "Gut"), joinpath(pooled, "Blank")]
        foreach(mkpath, children)
        proj = joinpath(tmp, "projects", "S", "pool")
        merged = joinpath(proj, "merged"); mkpath(merged)
        ctx = ProjectCtx(proj, joinpath(tmp, "config"), pooled, dirname(proj), dirname(pooled), children)
        CSV.write(joinpath(merged, "merged.csv"), _nc_table())
        CSV.write(joinpath(merged, "merged_otu.csv"), rename(_nc_table(), "SeqName" => "OTU"))
        on = Dict("negative_controls" => Dict("subgroups" => ["Blank"], "rule" => "remove", "min_reads" => 1))

        written = write_negative_control_tables(ctx, on)
        @test Set(keys(written)) == Set(["merged_nc", "merged_otu_nc"])
        nc = CSV.read(joinpath(merged, "merged_nc.csv"), DataFrame)
        @test nc.SeqName == ["s1"]
        @test !("Blank_n1" in names(nc))
        @test isequal(CSV.read(joinpath(merged, "merged.csv"), DataFrame), _nc_table())
        report = CSV.read(joinpath(proj, "negative_controls", "merged.csv"), DataFrame)
        @test report.SeqName == ["s2", "s3", "s4"]
        @test isfile(joinpath(proj, "negative_controls", "merged_otu.csv"))
        @test occursin("Negative controls on merged (remove, min_reads 1)", read(joinpath(proj, "pipeline.log"), String))

        @testset "turning the filter off removes its outputs" begin
            off = Dict("negative_controls" => Dict("subgroups" => []))
            @test isempty(write_negative_control_tables(ctx, off))
            @test !isfile(joinpath(merged, "merged_nc.csv"))
            @test !isfile(joinpath(merged, "merged_otu_nc.csv"))
            @test !isdir(joinpath(proj, "negative_controls"))
            @test isfile(joinpath(merged, "merged.csv"))
        end

        @testset "a sub-group the run does not pool is an error" begin
            bad = Dict("negative_controls" => Dict("subgroups" => ["Blanks"]))
            @test_throws ErrorException write_negative_control_tables(ctx, bad)
            @test !isfile(joinpath(merged, "merged_nc.csv"))
        end

        @testset "an unpooled run is an error" begin
            single = ProjectCtx(proj, joinpath(tmp, "config"), children[1], dirname(proj), dirname(pooled))
            @test_throws ErrorException write_negative_control_tables(single, on)
        end
    finally
        rm(tmp; recursive=true, force=true)
    end
end
