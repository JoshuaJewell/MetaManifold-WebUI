# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: MPL-2.0

# Cutadapt on a run whose read files do not carry the configured read markers
# (here SRA-style x_1/x_2 names under the default _R1/_R2). No cutadapt binary is
# needed: the stage must refuse before it would run one.
using MetaManifold
using MetaManifold.Tools, MetaManifold.PipelineTypes

@testset "Cutadapt refuses a run with no matching read files" begin
    tmp = mktempdir()
    try
        repo = joinpath(@__DIR__, "..", "..")
        cfg  = joinpath(tmp, "config")
        mkpath(joinpath(cfg, "defaults"))
        cp(joinpath(repo, "config", "defaults", "pipeline.yml"), joinpath(cfg, "defaults", "pipeline.yml"))
        cp(joinpath(repo, "config", "defaults", "primers.yml"), joinpath(cfg, "primers.yml"))
        study = joinpath(tmp, "data", "S")
        run   = joinpath(study, "run_A")
        mkpath(run)
        for f in ("x_1.fastq.gz", "x_2.fastq.gz", "y_1.fastq.gz", "y_2.fastq.gz")
            write(joinpath(run, f), "not really gzip")
        end
        proj = joinpath(tmp, "projects", "S", "run_A")
        mkpath(proj)
        ctx = ProjectCtx(proj, cfg, run, dirname(proj), study, [run])

        @testset "the stage fails with a message naming the read markers" begin
            err = try
                Tools.cutadapt(ctx; cutadapt_bin="false")
                nothing
            catch e
                e
            end
            @test err isa ErrorException
            @test err isa ErrorException && occursin("'_R1'", err.msg)
            @test err isa ErrorException && occursin("x_1.fastq.gz", err.msg)
            @test err isa ErrorException && occursin("cutadapt.r1_suffix", err.msg)
            # Nothing marks the stage as done.
            @test !isfile(joinpath(proj, "cutadapt", "config.hash"))
        end

        @testset "run_cutadapt refuses the same inputs" begin
            out = joinpath(tmp, "out"); mkpath(joinpath(out, "logs"))
            entries = [FastqEntry(joinpath(run, f), f) for f in readdir(run)]
            @test_throws ErrorException Tools.run_cutadapt("", "", entries, out, "false")
            @test_throws ErrorException Tools.run_cutadapt("", "", FastqEntry[], out, "false")
        end

        @testset "matching markers are still accepted" begin
            # With the markers set to _1/_2 the files are found; the stage then gets
            # as far as running the (stand-in) binary, which fails.
            write(joinpath(study, "pipeline.yml"), "cutadapt:\n  r1_suffix: \"_1\"\n  r2_suffix: \"_2\"\n")
            err = try
                Tools.cutadapt(ctx; cutadapt_bin="false")
                nothing
            catch e
                e
            end
            @test err isa ErrorException && occursin("cutadapt failed for sample 'x'", err.msg)
        end
    finally
        rm(tmp; recursive=true, force=true)
    end
end
