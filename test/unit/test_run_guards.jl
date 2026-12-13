# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: AGPL-3.0-or-later

# The guards that refuse to delete or rename a run, group or study while a job may
# still be writing into it. Requests go through the app middleware in-process.
using MetaManifold
SV = MetaManifold.Server
JQ_rg = MetaManifold.Server.JobQueue

_rg_request(method, path, body="") =
    SV.Oxygen.internalrequest(SV.HTTP.Request(method, path,
        ["Host" => "127.0.0.1:8080", "Content-Type" => "application/json"], body);
        middleware=SV._MIDDLEWARE)

_rg_wait(f) = timedwait(f, 60.0; pollint=0.01)

@testset "Run, group and study guards against active jobs" begin
    tmp = mktempdir()
    old_root = SV.ServerState._root[]
    old_host, old_port = SV._bound_host[], SV._bound_port[]
    SV.ServerState.set_root!(tmp)
    SV._bound_host[] = "127.0.0.1"
    SV._bound_port[] = 8080
    data = joinpath(tmp, "data", "StudyG")
    for rel in ("run_A", "run_B", joinpath("gX", "Caecum"), joinpath("gY", "Caecum"))
        mkpath(joinpath(data, rel))
        touch(joinpath(data, rel, "s_R1.fastq.gz"))
        touch(joinpath(data, rel, "s_R2.fastq.gz"))
        mkpath(joinpath(tmp, "projects", "StudyG", rel))
    end
    gates = Channel{Nothing}[]
    function park!(; kw...)
        gate = Channel{Nothing}(1); push!(gates, gate)
        started = Channel{Nothing}(1)
        job = JQ_rg.submit_job!(() -> (put!(started, nothing); take!(gate)), "pipeline";
                                study="StudyG", exclusive=true, kw...)
        take!(started)
        job, gate
    end
    try
        @testset "a study-wide pipeline keeps every run of the study busy" begin
            job, gate = park!()
            r = _rg_request("DELETE", "/api/v1/studies/StudyG/runs/run_A")
            @test r.status == 409
            @test isdir(joinpath(data, "run_A"))
            @test isdir(joinpath(tmp, "projects", "StudyG", "run_A"))
            r = _rg_request("POST", "/api/v1/studies/StudyG/runs/run_B/rename", """{"name":"run_C"}""")
            @test r.status == 409
            @test isdir(joinpath(data, "run_B"))
            put!(gate, nothing)
            @test _rg_wait(() -> JQ_rg._is_settled(job)) === :ok
        end

        @testset "a cancelled run job still unwinding keeps its run busy" begin
            release = Channel{Nothing}(1)
            entered = Channel{Nothing}(1)
            job = JQ_rg.submit_job!("stage"; study="StudyG", run="run_A", stage="swarm", exclusive=true) do
                try
                    put!(entered, nothing)
                    while true
                        MetaManifold.Cancellation.check_cancelled(); sleep(0.01)
                    end
                catch
                    take!(release)       # unwinding: still writing for a while
                end
            end
            take!(entered)
            @test JQ_rg.cancel_job!(job.id)
            @test _rg_wait(() -> JQ_rg.is_terminal(job.status)) === :ok
            @test !JQ_rg._is_settled(job)
            @test _rg_request("DELETE", "/api/v1/studies/StudyG/runs/run_A").status == 409
            @test _rg_request("DELETE", "/api/v1/studies/StudyG").status == 409
            @test isdir(joinpath(data, "run_A"))
            put!(release, nothing)
            @test _rg_wait(() -> JQ_rg._is_settled(job)) === :ok
        end

        @testset "a job on one group's run does not hold a same-named run in another group" begin
            job, gate = park!(run="Caecum", group="gX")
            @test _rg_request("DELETE", "/api/v1/studies/StudyG/runs/Caecum?group=gX").status == 409
            r = _rg_request("DELETE", "/api/v1/studies/StudyG/runs/Caecum?group=gY")
            @test r.status == 200
            @test !isdir(joinpath(data, "gY", "Caecum"))
            @test isdir(joinpath(data, "gX", "Caecum"))
            put!(gate, nothing)
            @test _rg_wait(() -> JQ_rg._is_settled(job)) === :ok
        end

        @testset "with nothing active, a run can be deleted" begin
            @test _rg_request("DELETE", "/api/v1/studies/StudyG/runs/run_B").status == 200
            @test !isdir(joinpath(data, "run_B"))
        end

        @testset "a delete that fails on the project tree keeps the raw reads" begin
            if Sys.isunix() && ccall(:geteuid, Cuint, ()) != 0
                project = joinpath(tmp, "projects", "StudyG", "run_A")
                touch(joinpath(project, "output"))
                chmod(project, 0o555)
                try
                    status = try
                        _rg_request("DELETE", "/api/v1/studies/StudyG/runs/run_A").status
                    catch err
                        err isa Base.IOError || rethrow()
                        500
                    end
                    @test status >= 500
                    @test isfile(joinpath(data, "run_A", "s_R1.fastq.gz"))
                finally
                    chmod(project, 0o755)
                end
            end
        end
    finally
        foreach(g -> isready(g) || put!(g, nothing), gates)
        SV.ServerState.set_root!(old_root)
        SV._bound_host[], SV._bound_port[] = old_host, old_port
        rm(tmp; recursive=true, force=true)
    end
end
