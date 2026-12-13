# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: MPL-2.0

# run_config.yml follows every change to its sources, not only changes that make
# a source newer than it: a file restored with its old mtime (cp -p, rsync -a,
# tar x, a clock stepped back) and a deleted level must both take effect.
using MetaManifold, YAML
Cfg_rs = MetaManifold.Config

@testset "run_config.yml follows its sources" begin
    dir = mktempdir()
    try
        config_dir = joinpath(dir, "config"); mkpath(joinpath(config_dir, "defaults"))
        write(joinpath(config_dir, "defaults", "pipeline.yml"), "cutadapt:\n  min_length: 200\n")
        data_dir = joinpath(dir, "data", "study", "run"); mkpath(data_dir)
        study_yml = joinpath(dir, "data", "study", "pipeline.yml")
        proj_dir = joinpath(dir, "projects", "study", "run"); mkpath(proj_dir)
        ctx = MetaManifold.PipelineTypes.ProjectCtx(proj_dir, config_dir, data_dir,
                    joinpath(dir, "projects", "study"), joinpath(dir, "data", "study"))
        value() = YAML.load_file(Cfg_rs.write_run_config(ctx))["cutadapt"]["min_length"]
        past(path, secs) = run(`touch -m -d @$(round(Int, time()) - secs) $path`)

        write(study_yml, "cutadapt:\n  min_length: 150\n")
        @test value() == 150

        @testset "an edit that keeps an older mtime" begin
            # As `cp -p` of a backup, or an editor saving after the clock went back.
            write(study_yml, "cutadapt:\n  min_length: 175\n")
            past(study_yml, 3600)
            @test value() == 175
        end

        @testset "a level that is deleted" begin
            rm(study_yml)
            @test value() == 200
        end

        @testset "a level that comes back with an old mtime" begin
            write(study_yml, "cutadapt:\n  min_length: 120\n")
            past(study_yml, 86400)
            @test value() == 120
        end

        @testset "nothing changed: not rewritten" begin
            path = Cfg_rs.write_run_config(ctx)
            before = mtime(path)
            sleep(0.05)
            Cfg_rs.write_run_config(ctx)
            @test mtime(path) == before
            @test value() == 120
        end
    finally
        rm(dir; recursive=true, force=true)
    end
end
