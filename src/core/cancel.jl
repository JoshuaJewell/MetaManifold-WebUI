# SPDX-FileCopyrightText: 2026 Joshua Benjamin Jewell
# SPDX-License-Identifier: MPL-2.0

# Cooperative cancellation. A cancel only sets a flag; the job's own tasks notice it
# at safe points and stop themselves. Nothing is ever thrown into another task:
# `schedule(task, exc; error=true)` on a task that another thread is waking, or that
# is running or finishing, aborts the whole Julia process.
module Cancellation

    using Base.ScopedValues: ScopedValue

    export cancel_requested, check_cancelled, wait_cancellable, stop_process

    # The flag of the job this code runs under; tasks spawned inside inherit it.
    const TOKEN = ScopedValue{Union{Nothing,Threads.Atomic{Bool}}}(nothing)

    cancel_requested() = (t = TOKEN[]; !isnothing(t) && t[])

    "Throw `InterruptException` in the calling task if its job has been cancelled."
    check_cancelled() = cancel_requested() ? throw(InterruptException()) : nothing

    # Seconds a cancelled child gets to exit after SIGTERM before SIGKILL.
    const KILL_AFTER = Ref(10.0)

    "Signal a process to stop and return only once it has: SIGTERM, then SIGKILL."
    function stop_process(p)
        kill(p)
        timedwait(() -> !process_running(p), KILL_AFTER[]; pollint=0.05) === :ok ||
            kill(p, Base.SIGKILL)
        wait(p)
        nothing
    end

    """
    Wait for a started process; stop it and throw if the job is cancelled meanwhile.
    Also throws if the cancel came as the process finished, so that the caller does
    not go on to publish its output. Only the process itself is signalled, not any
    children it leaves behind.
    """
    function wait_cancellable(p)
        while process_running(p)
            if cancel_requested()
                stop_process(p)
                throw(InterruptException())
            end
            sleep(0.05)
        end
        wait(p)   # also drains redirected output
        check_cancelled()
    end

end
