# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: AGPL-3.0-or-later

# Errors a newcomer causes by hand get a message that says what to fix:
# a settings file that is not YAML or not a mapping, and a name longer than any
# file name.
using MetaManifold
SV = MetaManifold.Server

_ie_request(method, path, body="") =
    SV.Oxygen.internalrequest(SV.HTTP.Request(method, path,
        ["Host" => "127.0.0.1:8080", "Content-Type" => "application/json"], body);
        middleware=SV._MIDDLEWARE)
_ie_body(r) = SV.JSON3.read(r.body)

@testset "Input errors name their cause" begin
    tmp = mktempdir()
    old_root = SV.ServerState._root[]
    old_host, old_port = SV._bound_host[], SV._bound_port[]
    SV.ServerState.set_root!(tmp)
    SV._bound_host[] = "127.0.0.1"; SV._bound_port[] = 8080
    cp(joinpath(pkgdir(MetaManifold), "config"), joinpath(tmp, "config"))
    run_dir = joinpath(tmp, "data", "StudyY", "run1"); mkpath(run_dir)
    for m in ("R1", "R2"); touch(joinpath(run_dir, "S1_L001_$(m)_001.fastq.gz")); end
    study_yml = joinpath(tmp, "data", "StudyY", "pipeline.yml")
    try
        @testset "a tab in pipeline.yml" begin
            write(study_yml, "cutadapt:\n\tr1_suffix: _1\n")
            for u in ("/api/v1/studies/StudyY/runs", "/api/v1/studies/StudyY/config",
                      "/api/v1/studies/StudyY/runs/run1")
                r = _ie_request("GET", u)
                @test r.status == 500
                b = _ie_body(r)
                @test String(b.error) == "config_unreadable"
                @test occursin(study_yml, String(b.message))
                @test occursin("tabs", String(b.message))
            end
            e = try SV.Config.load_merged_config([joinpath(tmp, "config", "defaults", "pipeline.yml"), study_yml]); nothing catch x; x end
            @test e isa SV.Config.ConfigFileError
        end
        @testset "a list instead of a mapping" begin
            write(study_yml, "- cutadapt\n- min_length: 3\n")
            r = _ie_request("GET", "/api/v1/studies/StudyY/config")
            @test r.status == 500
            @test occursin("mapping", String(_ie_body(r).message))
            # The pipeline no longer ignores such a file without a word.
            @test_throws SV.Config.ConfigFileError SV.Config.load_merged_config(
                [joinpath(tmp, "config", "defaults", "pipeline.yml"), study_yml])
        end
        @testset "an empty file is still fine" begin
            write(study_yml, "")
            @test _ie_request("GET", "/api/v1/studies/StudyY/config").status == 200
        end
        @testset "a name longer than a file name" begin
            long = repeat("a", 300)
            for u in ("/api/v1/studies/$long/trees", "/api/v1/studies/$long/placements",
                      "/api/v1/studies/$long/figures", "/api/v1/filter-presets/$long")
                m = endswith(u, long) && occursin("filter-presets", u) ? "DELETE" : "GET"
                @test _ie_request(m, u).status == 400
            end
            # 255 bytes is still a name.
            @test _ie_request("GET", "/api/v1/studies/$(repeat("a", 255))/trees").status == 404
        end
    finally
        SV.ServerState.set_root!(old_root)
        SV._bound_host[], SV._bound_port[] = old_host, old_port
        rm(tmp; recursive=true, force=true)
    end
end
