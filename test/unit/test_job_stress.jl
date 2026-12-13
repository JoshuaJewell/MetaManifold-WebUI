# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: AGPL-3.0-or-later

# Stress tests of the job queue: simultaneous exclusive submissions, random
# submit/cancel storms over study-wide and per-run jobs, and SSE subscriber churn.
# The invariant throughout: no two jobs ever write into the same run at once.
using MetaManifold, Random
JQ_st = MetaManifold.Server.JobQueue

_st_settled(j) = lock(() -> JQ_st._is_settled(j), JQ_st._jobs_lock)
_st_wait_all(jobs; t=120.0) = timedwait(() -> all(_st_settled, jobs), t; pollint=0.01)

@testset "Job queue under stress" begin
    @testset "64 simultaneous exclusive submissions: exactly one wins" begin
        gate = Channel{Nothing}(1)
        accepted = Threads.Atomic{Int}(0); refused = Threads.Atomic{Int}(0)
        jobs = Vector{Any}(undef, 64)
        @sync for i in 1:64
            Threads.@spawn try
                jobs[i] = JQ_st.submit_job!(() -> take!(gate), "stage";
                                            study="StressA", run="r1", stage="cutadapt", exclusive=true)
                Threads.atomic_add!(accepted, 1)
            catch e
                e isa JQ_st.JobConflict || rethrow()
                jobs[i] = nothing
                Threads.atomic_add!(refused, 1)
            end
        end
        @test accepted[] == 1
        @test refused[] == 63
        put!(gate, nothing)
        @test _st_wait_all(filter(!isnothing, jobs)) === :ok
    end

    @testset "random submit/cancel storm keeps runs exclusive" begin
        rng = MersenneTwister(20261124)
        runs = ["r$i" for i in 1:4]
        writers = Dict(r => Threads.Atomic{Int}(0) for r in runs)
        overlap = Threads.Atomic{Int}(0)
        function write_run(r)
            n = Threads.atomic_add!(writers[r], 1) + 1
            n > 1 && Threads.atomic_add!(overlap, 1)
            try
                sleep(0.001 + 0.004 * rand())
            finally
                Threads.atomic_sub!(writers[r], 1)
            end
        end
        all_jobs = Any[]
        for step in 1:600
            op = rand(rng)
            if op < 0.45
                r = rand(rng, runs)
                try
                    push!(all_jobs, JQ_st.submit_job!(() -> (for _ in 1:3; write_run(r); end), "stage";
                                                      study="StressB", run=r, stage="s", exclusive=true))
                catch e
                    e isa JQ_st.JobConflict || rethrow()
                end
            elseif op < 0.6
                try
                    push!(all_jobs, JQ_st.submit_job!("pipeline"; study="StressB", exclusive=true) do
                        JQ_st.run_interruptible(i -> write_run(runs[i]), length(runs); ntasks=2)
                    end)
                catch e
                    e isa JQ_st.JobConflict || rethrow()
                end
            elseif !isempty(all_jobs)
                JQ_st.cancel_job!(rand(rng, all_jobs).id)
            end
            rand(rng) < 0.3 && sleep(0.002)
        end
        @test _st_wait_all(all_jobs) === :ok
        @test overlap[] == 0
        @test all(r -> writers[r][] == 0, runs)
        @test all(j -> JQ_st.is_terminal(j.status), all_jobs)
        @test length(all_jobs) > 50
    end

    @testset "a cancelled job never turns complete" begin
        jobs = [JQ_st.submit_job!(() -> sleep(0.01), "stage"; study="StressC", run="r$i", stage="s")
                for i in 1:200]
        accepted = filter(j -> JQ_st.cancel_job!(j.id), jobs[1:2:end])
        @test _st_wait_all(jobs) === :ok
        @test !isempty(accepted)
        @test all(j -> j.status == JQ_st.cancelled, accepted)
    end

    @testset "SSE subscriber churn during broadcasts" begin
        before = lock(() -> length(JQ_st._subscribers), JQ_st._subscribers_lock)
        stop = Threads.Atomic{Bool}(false)
        sender = Threads.@spawn while !stop[]
            JQ_st.broadcast_event!("job_update", "{}")
            yield()
        end
        @sync for _ in 1:8
            Threads.@spawn for _ in 1:250
                ch = JQ_st.subscribe_events()
                isready(ch) && take!(ch)
                JQ_st.unsubscribe_events(ch)
            end
        end
        stop[] = true
        wait(sender)
        @test lock(() -> length(JQ_st._subscribers), JQ_st._subscribers_lock) == before
    end
end

# Cancelling study-wide jobs while their run_interruptible workers are running or
# finishing must not abort the process. With workers interrupted by schedule(...; error=true)
# this testset ends the whole Julia process ("fatal: error thrown and no exception
# handler available"), usually within a few rounds.
@testset "cancel storm on study-wide jobs does not abort the process" begin
    for round in 1:25
        jobs = Any[]
        for _ in 1:300
            try
                push!(jobs, JQ_st.submit_job!("pipeline"; study="StressD$round", exclusive=true) do
                    JQ_st.run_interruptible(i -> sleep(0.001 + 0.004 * rand()), 4; ntasks=2)
                end)
            catch e
                e isa JQ_st.JobConflict || rethrow()
            end
            isempty(jobs) || JQ_st.cancel_job!(rand(jobs).id)
            rand() < 0.3 && sleep(0.002)
        end
        @test _st_wait_all(jobs) === :ok
    end
end
