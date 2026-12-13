# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: AGPL-3.0-or-later

# The samples the run page lists must be the samples cutadapt will trim: same
# read markers (cutadapt.r1_suffix / r2_suffix), same mode.
using MetaManifold
SV = MetaManifold.Server
using JSON3

_sn_get(path) = SV.Oxygen.internalrequest(SV.HTTP.Request("GET", path,
    ["Host" => "127.0.0.1:8080"]); middleware=SV._MIDDLEWARE)

@testset "Run sample names follow the configured read markers" begin
    tmp = mktempdir()
    old_root = SV.ServerState._root[]
    old_host, old_port = SV._bound_host[], SV._bound_port[]
    SV.ServerState.set_root!(tmp)
    SV._bound_host[] = "127.0.0.1"
    SV._bound_port[] = 8080
    try
        repo = joinpath(@__DIR__, "..", "..")
        mkpath(joinpath(tmp, "config", "defaults"))
        cp(joinpath(repo, "config", "defaults", "pipeline.yml"),
           joinpath(tmp, "config", "defaults", "pipeline.yml"))
        study = joinpath(tmp, "data", "S")
        mk(rel, files...) = (mkpath(joinpath(study, rel)); foreach(f -> touch(joinpath(study, rel, f)), files))

        # SRA-style names, with the run's markers set to match.
        mk("sra", "x_1.fastq.gz", "x_2.fastq.gz", "y_1.fastq.gz", "y_2.fastq.gz")
        write(joinpath(study, "sra", "pipeline.yml"), "cutadapt:\n  r1_suffix: \"_1\"\n  r2_suffix: \"_2\"\n")
        # Reverse-only reads.
        mk("rev", "a_R2.fastq.gz")
        write(joinpath(study, "rev", "pipeline.yml"), "dada2:\n  file_patterns:\n    mode: reverse\n")
        # The defaults, with lanes and a marker inside the sample name.
        mk("ill", "Pond_R1_S5_L001_R1_001.fastq.gz", "Pond_R1_S5_L001_R2_001.fastq.gz",
                  "Pond_R1_S5_L002_R1_001.fastq.gz", "Pond_R1_S5_L002_R2_001.fastq.gz")

        body(r) = JSON3.read(r.body)
        r = _sn_get("/api/v1/studies/S/runs/sra")
        @test r.status == 200
        @test body(r).sample_count == 2
        @test collect(body(r).samples) == ["x", "y"]

        r = _sn_get("/api/v1/studies/S/runs/rev")
        @test body(r).sample_count == 1
        @test collect(body(r).samples) == ["a"]

        r = _sn_get("/api/v1/studies/S/runs/ill")
        @test collect(body(r).samples) == ["Pond_R1_S5"]

        # The study's run list carries the same counts.
        runs = JSON3.read(_sn_get("/api/v1/studies/S/runs").body)
        counts = Dict(String(x.name) => x.sample_count for x in runs)
        @test counts == Dict("sra" => 2, "rev" => 1, "ill" => 1)
    finally
        SV.ServerState.set_root!(old_root)
        SV._bound_host[], SV._bound_port[] = old_host, old_port
        rm(tmp; recursive=true, force=true)
    end
end
