# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: AGPL-3.0-or-later

module JobQueue

# In-memory job store. Single-user local server - no persistence needed.
    using Base.ScopedValues: with
    using ...Cancellation: TOKEN, cancel_requested, check_cancelled
    using Dates, UUIDs, JSON3

export Job, JobStatus, JobConflict, submit_job!, get_job, list_jobs, cancel_job!,
        run_interruptible, broadcast_event!, subscribe_events, unsubscribe_events

    @enum JobStatus queued running complete failed cancelled

    mutable struct Job
        id          :: String
        type        :: String          # "pipeline" | "stage" | "db_download"
        study       :: Union{String, Nothing}
        run         :: Union{String, Nothing}
        stage       :: Union{String, Nothing}
        status      :: JobStatus
        created_at  :: DateTime
        finished_at :: Union{DateTime, Nothing}
        message     :: Union{String, Nothing}
        task        :: Union{Task, Nothing}
        group       :: Union{String, Nothing}
    end
    Job(id, type, study, run, stage, status, created_at, finished_at, message, task) =
        Job(id, type, study, run, stage, status, created_at, finished_at, message, task, nothing)

    const _jobs      = Dict{String, Job}()
    const _jobs_lock = ReentrantLock()
    # Job id -> cancel flag, for jobs whose task has not finished.
    const _cancel_tokens = Dict{String, Threads.Atomic{Bool}}()

    # Keep at most this many settled jobs (prevents unbounded growth).
    const _MAX_FINISHED_JOBS = 50

    # SSE subscriber channels: each connected client gets a Channel{String}
    const _subscribers      = Vector{Channel{String}}()
    const _subscribers_lock = ReentrantLock()

    function _new_id()
        "job_" * replace(string(uuid4())[1:8], "-" => "")
    end

    ## Status transitions
    # complete, failed and cancelled are terminal: once a job reaches one of them its
    # status never changes again. Cancellation merely sets a flag, so
    # without this invariant the still-running task would demote a cancelled job to
    # failed (the InterruptException lands in its catch) or promote it to complete.
    const _TERMINAL_STATUSES = (complete, failed, cancelled)

    is_terminal(status::JobStatus) = status in _TERMINAL_STATUSES

    # Apply a status transition, refusing to move a job out of a terminal state.
    # Caller must hold `_jobs_lock`. Returns true when the transition was applied.
    function _transition!(job::Job, status::JobStatus;
                          message::Union{String,Nothing}=nothing,
                          finished::Bool=false)
        is_terminal(job.status) && return false
        job.status = status
        isnothing(message) || (job.message = message)
        finished && (job.finished_at = now(UTC))
        return true
    end

    # A job may be terminal and yet still executing, because cancel_job! only asks the
    # task to stop. Such a job is not settled: pruning it would orphan it, leaving its
    # task to mutate a Job the store no longer lists and to broadcast updates for it.
    # Caller must hold `_jobs_lock`.
    _is_settled(job::Job) = is_terminal(job.status) &&
                            (isnothing(job.task) || istaskdone(job.task))

    # Remove oldest settled jobs when the store exceeds the cap.
    # Must be called inside a lock(_jobs_lock) block.
    function _prune_finished!()
        settled = filter(p -> _is_settled(p.second), collect(_jobs))
        length(settled) <= _MAX_FINISHED_JOBS && return
        sort!(settled; by = p -> something(p.second.finished_at, p.second.created_at))
        n_remove = length(settled) - _MAX_FINISHED_JOBS
        for i in 1:n_remove
            id, job = settled[i]
            job.task = nothing  # release Task closure (large captured data)
            delete!(_jobs, id)
        end
    end

    ## Per-run exclusivity
    # Two pipeline or stage jobs on the same run write the same files: trimmed reads,
    # vsearch hits, merged tables, the results database. Only the embedded-R DADA2
    # steps serialise on the R lock; everything else would interleave, and a stage's
    # skip check could read the other job's half-written output. A study-wide job
    # touches every run in the study, so it conflicts with any job in that study.
    struct JobConflict <: Exception
        existing :: Job
    end

    Base.showerror(io::IO, e::JobConflict) = print(io,
        "a $(e.existing.type) job ($(e.existing.id)) is already active for " *
        (isnothing(e.existing.run) ? "study '$(e.existing.study)'" :
                                     "run '$(e.existing.run)' of study '$(e.existing.study)'"))

    const _RUN_SCOPED_TYPES = ("pipeline", "stage")

    # The active job an exclusive submission would collide with, or nothing.
    # "Active" is `!_is_settled`: a cancelled job whose task is still unwinding is
    # still writing files. Caller must hold `_jobs_lock`.
    # Runs are identified by group and name: Multiplex/Caecum and VESPA/Caecum are different runs.
    function _conflicting_job(type::String, study, run, group=nothing)
        type in _RUN_SCOPED_TYPES || return nothing
        for job in values(_jobs)
            job.type in _RUN_SCOPED_TYPES || continue
            _is_settled(job) && continue
            job.study == study || continue
            (isnothing(job.run) || isnothing(run) || (job.run == run && job.group == group)) && return job
        end
        nothing
    end

    """
        submit_job!(f, type; study, run, stage, exclusive=false) -> Job

    Queue `f` as a background job. With `exclusive=true` a pipeline or stage job is
    refused with `JobConflict` while another such job for the same run (or, for a
    study-wide job, the same study) is active; the check and the insert happen under
    one lock, so two simultaneous submissions cannot both pass it.
    """
    function submit_job!(f::Function, type::String;
                        study=nothing, run=nothing, stage=nothing, group=nothing,
                        exclusive::Bool=false)
        id  = _new_id()
        job = Job(id, type, study, run, stage,
                queued, now(UTC), nothing, nothing, nothing, group)
        token = Threads.Atomic{Bool}(false)
        task = with(TOKEN => token) do
            Task(() -> _run_job!(job, f))   # captures the scope, and so the flag
        end
        # As Threads.@spawn does, let the task run on any thread of the default pool.
        # It is created unscheduled and published under `_jobs_lock` before it starts,
        # because cancel_job! reads `job.task` under the same lock and would otherwise
        # find nothing there for a job that is already running.
        task.sticky = false
        lock(_jobs_lock) do
            if exclusive
                existing = _conflicting_job(type, study, run, group)
                isnothing(existing) || throw(JobConflict(existing))
            end
            job.task  = task
            _cancel_tokens[id] = token
            _jobs[id] = job
            _prune_finished!()
        end
        schedule(task)
        return job
    end

    function _run_job!(job::Job, f::Function)
        started = lock(_jobs_lock) do
            _transition!(job, running)
        end
        # A job cancelled before its task got going is already terminal, so `f` is
        # never run and the cancelled status stands.
        if started
            _emit_job_update(job)
            try
                f()
                lock(_jobs_lock) do
                    _transition!(job, complete; finished=true)
                end
            catch e
                lock(_jobs_lock) do
                    _transition!(job, failed; message=sprint(showerror, e), finished=true)
                end
            end
        end
        _emit_job_update(job)
        if !isnothing(job.stage) && !isnothing(job.study)
            _emit_stage_update(job)
        end
        # Release the Task's closure so captured data (DataFrames, dbs, etc.) can be
        # garbage-collected. Held until the final broadcast has gone out, since a job
        # whose task is nothing counts as settled and may be pruned from under us.
        lock(_jobs_lock) do
            job.task = nothing
            delete!(_cancel_tokens, job.id)
        end
        GC.gc(false)  # hint to the GC - non-full collection
        return nothing
    end

    function get_job(id::String)
        lock(_jobs_lock) do
            get(_jobs, id, nothing)
        end
    end

    function list_jobs(; study=nothing, status=nothing)
        lock(_jobs_lock) do
            jobs = collect(values(_jobs))
            isnothing(study)  || filter!(j -> j.study == study,         jobs)
            isnothing(status) || filter!(j -> string(j.status) == status, jobs)
            sort!(jobs; by = j -> j.created_at, rev=true)
        end
    end

    function cancel_job!(id::String)
        job = get_job(id)
        isnothing(job) && return false
        transitioned = lock(_jobs_lock) do
            _transition!(job, cancelled; finished=true) || return false
            # The job notices at its next safe point (see Cancellation).
            token = get(_cancel_tokens, job.id, nothing)
            isnothing(token) || (token[] = true)
            return true
        end
        # False when the job had already settled: there was nothing to cancel, and
        # saying otherwise tells the caller a cancellation happened that did not.
        transitioned && _emit_job_update(job)
        return transitioned
    end

    """
        run_interruptible(f, n; ntasks=Threads.nthreads())

    Call `f(i)` for `i in 1:n` on up to `ntasks` worker tasks, for a job that
    fans out (a study-wide pipeline). After a cancel no further item is claimed,
    items already running stop at their next safe point, and this returns (throwing
    `InterruptException`) only once every worker has finished. Until then the job
    stays unsettled and its study stays busy.
    """
    function run_interruptible(f::Function, n::Integer; ntasks::Integer=Threads.nthreads())
        n < 1 && return nothing
        next = Ref(1)
        stop = Threads.Atomic{Bool}(false)
        # Claimed under the lock cancel_job! holds, so a claim is wholly before or
        # wholly after a cancel.
        claim() = lock(_jobs_lock) do
            (stop[] || cancel_requested() || next[] > n) && return 0
            i = next[]
            next[] += 1
            return i
        end
        worker() = while (i = claim()) != 0
            f(i)
        end
        tasks = [Threads.@spawn(worker()) for _ in 1:min(max(ntasks, 1), n)]
        try
            foreach(wait, tasks)
        finally
            # Never return while a worker may still be writing.
            stop[] = true
            for t in tasks
                try wait(t) catch end
            end
        end
        check_cancelled()
        return nothing
    end

    ## SSE helpers
    function subscribe_events()
        ch = Channel{String}(256)
        lock(_subscribers_lock) do
            push!(_subscribers, ch)
        end
        return ch
    end

    function unsubscribe_events(ch::Channel{String})
        lock(_subscribers_lock) do
            filter!(!=(ch), _subscribers)
        end
        close(ch)
    end

    # Offer a message to one subscriber without ever blocking. `put!` on a bounded
    # Channel blocks once the buffer is full, so the buffer is inspected under the
    # channel's own lock, which we keep held across the put! so that no other producer
    # can take the slot we just found. Returns false for a closed or full channel.
    function _offer!(ch::Channel{String}, msg::String)
        lock(ch)
        try
            isopen(ch) || return false
            length(ch.data) >= ch.sz_max && return false
            put!(ch, msg)
            return true
        catch
            return false  # channel was closed underneath us
        finally
            unlock(ch)
        end
    end

    function broadcast_event!(event::String, data::String)
        msg = "event: $event\ndata: $data\n\n"
        # Nothing that can block may run under `_subscribers_lock`: one stalled client
        # would otherwise hold it while its buffer stayed full, stopping every other
        # broadcast, subscribe and unsubscribe behind it, the _emit_job_update calls of
        # running jobs included. Deliver from a snapshot taken under the lock instead.
        subs = lock(_subscribers_lock) do
            copy(_subscribers)
        end
        dropped = Channel{String}[]
        for ch in subs
            _offer!(ch, msg) || push!(dropped, ch)
        end
        isempty(dropped) && return nothing
        # A subscriber that is closed, or too far behind to accept the message, is
        # disconnected: closing its channel ends its SSE loop, and the browser's
        # EventSource reconnects and resynchronises. A slow client degrades only itself.
        lock(_subscribers_lock) do
            filter!(ch -> !any(d -> d === ch, dropped), _subscribers)
        end
        for ch in dropped
            isopen(ch) && close(ch)
        end
        return nothing
    end

    function _job_json(j::Job)
        JSON3.write((
            id          = j.id,
            type        = j.type,
            study       = j.study,
            run         = j.run,
            group       = j.group,
            stage       = j.stage,
            status      = string(j.status),
            created_at  = string(j.created_at),
            finished_at = isnothing(j.finished_at) ? nothing : string(j.finished_at),
            message     = j.message,
        ))
    end

    # The job is serialised under `_jobs_lock` so that the payload is a coherent
    # snapshot even while the job's own task is mutating it; the broadcast itself runs
    # outside the lock.
    function _emit_job_update(j::Job)
        payload = lock(_jobs_lock) do
            _job_json(j)
        end
        broadcast_event!("job_update", payload)
    end

    function _emit_stage_update(j::Job)
        payload = lock(_jobs_lock) do
            (isnothing(j.study) || isnothing(j.stage)) && return nothing
            JSON3.write((study  = j.study,
                         run    = j.run,
                         group  = j.group,
                         stage  = j.stage,
                         status = string(j.status)))
        end
        isnothing(payload) && return nothing
        broadcast_event!("stage_update", payload)
    end

end
