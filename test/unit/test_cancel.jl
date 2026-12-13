# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: AGPL-3.0-or-later

# Cooperative cancellation: a cancel reaches child processes, spawned tasks and the
# wait for the R lock, and nothing new starts after it.
using MetaManifold
JQ_c = MetaManifold.Server.JobQueue
C_c = MetaManifold.Cancellation
_c_settled(j) = timedwait(() -> lock(() -> JQ_c._is_settled(j), JQ_c._jobs_lock), 60.0; pollint=0.01)

@testset "cooperative cancellation" begin
    @testset "a child process is killed, also from a spawned task" begin
        entered = Channel{Nothing}(1)
        proc = Ref{Any}(nothing)
        job = JQ_c.submit_job!("stage"; study="c1", run="r", stage="s") do
            wait(Threads.@spawn begin
                proc[] = run(`sleep 600`; wait=false)
                put!(entered, nothing)
                C_c.wait_cancellable(proc[])
            end)
        end
        take!(entered)
        @test JQ_c.cancel_job!(job.id)
        @test _c_settled(job) === :ok
        @test !process_running(proc[])
        @test job.status == JQ_c.cancelled
    end

    @testset "a child ignoring SIGTERM is gone before the job settles" begin
        old = C_c.KILL_AFTER[]; C_c.KILL_AFTER[] = 0.5
        proc = Ref{Any}(nothing)
        entered = Channel{Nothing}(1)
        job = JQ_c.submit_job!("stage"; study="c4", run="r", stage="s") do
            proc[] = run(`sh -c "trap '' TERM; exec sleep 600"`; wait=false)
            put!(entered, nothing)
            C_c.wait_cancellable(proc[])
        end
        take!(entered); sleep(0.3)
        @test JQ_c.cancel_job!(job.id)
        @test _c_settled(job) === :ok
        @test !process_running(proc[])
        C_c.KILL_AFTER[] = old
    end

    @testset "a command that finishes as the cancel arrives is not carried on from" begin
        flag = Threads.Atomic{Bool}(false)
        Base.ScopedValues.with(C_c.TOKEN => flag) do
            p = run(`true`; wait=false); wait(p)
            flag[] = true
            @test_throws InterruptException C_c.wait_cancellable(p)
            @test_throws InterruptException MetaManifold.Tools._run_killable(`true`)
        end
    end

    @testset "waiting for the R lock ends on cancel" begin
        R = MetaManifold.RRuntime
        held, free = Channel{Nothing}(1), Channel{Nothing}(1)
        holder = Threads.@spawn R.with_r_lock(() -> (put!(held, nothing); take!(free)))
        take!(held)
        ran = Threads.Atomic{Bool}(false)
        job = JQ_c.submit_job!(() -> R.with_r_lock(() -> (ran[] = true)), "stage"; study="c2", run="r", stage="s")
        sleep(0.3)
        @test JQ_c.cancel_job!(job.id)
        @test _c_settled(job) === :ok
        @test !ran[]
        put!(free, nothing); wait(holder)
    end

    @testset "no item is claimed after a cancel; flags do not leak between jobs" begin
        started = Threads.Atomic{Int}(0)
        release = Channel{Nothing}(Inf)
        job = JQ_c.submit_job!("pipeline"; study="c3") do
            JQ_c.run_interruptible(8; ntasks=2) do _
                Threads.atomic_add!(started, 1)
                take!(release)
            end
        end
        @test timedwait(() -> started[] == 2, 60.0; pollint=0.01) === :ok
        @test JQ_c.cancel_job!(job.id)
        put!(release, nothing); put!(release, nothing)
        @test _c_settled(job) === :ok
        @test started[] == 2
        @test !C_c.cancel_requested()
        ok = JQ_c.submit_job!(() -> C_c.check_cancelled(), "stage"; study="c3", run="r", stage="s")
        @test _c_settled(ok) === :ok
        @test ok.status == JQ_c.complete
    end
end
