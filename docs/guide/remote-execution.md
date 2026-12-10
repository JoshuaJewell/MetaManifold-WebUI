<!-- SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk> -->
<!-- SPDX-License-Identifier: CC-BY-SA-4.0 -->

# Recovering remote stages

All eight SSH stages use the same runner: `learn_errors`, `denoise`,
`chimera_removal`, `assign_taxonomy`, `phylogeny_align`, `phylogeny_tree`,
`phylogeny_add`, and `phylogeny_place`.

After restarting MetaManifold, run the interrupted workflow again. Reference
trees and placements whose saved status says running without a live local job
are marked interrupted, enabling Build again. The stage reconnects to its
remote command, or downloads its completed outputs, without uploading again.
This is recovery on an explicit run request, not automatic job submission at
server startup. The local queue remains an in-memory queue.

The runner requires Unix locally (including WSL), and Linux on the remote host,
with Bash, OpenSSH, util-linux `flock`/`setsid`, and coreutils `nohup`, `dd` and
`sha256sum`. The configured staging filesystem must implement advisory locks
and atomic rename correctly. It must retain the stage directory across the
interruption. No scheduler or new Julia package is required.

## What is retained

`<stage log>.remote.json` records one workflow's attempt. Keep it with the
workflow when restarting. Its sibling `.lock` is an advisory OS lock: the kernel
releases ownership when a caller dies, and the file itself is deliberately not
unlinked. Another simultaneous caller for the same stage log is refused.
Different workflows receive separate attempt directories even for equal data.

An attempt's identity includes the input SHA-256 checksums and relative names,
the command with a fixed staging placeholder, stage name, target host and root,
thread setting, output names, worker version, and any externally stored database
checksums supplied by the caller. Uploads are checked against those checksums
before launch. A changed identity creates a separate attempt and archives the
old journal as `.superseded-<id>`; it never borrows the old command's outputs.
The superseded attempt is cancelled and reclaimed on a best-effort basis before
the new one launches, so a preparation interrupted before its worker was
installed does not strand its uploads. Only a directory with no installed worker
is removed directly; every other one is removed by the worker's `cleanup`, under
the execution lock, because `status` reports `cancelled` and `exit` while the
process group or the wrapper's tail may still hold that lock. A reclamation the
server declines, or one whose lock is still held, is logged and left to the
retention sweep; it never blocks the new attempt.
Phylogeny outputs are retained only when the journal identity matches and its
retrieval receipt verifies the current local files. Otherwise they are removed
before contacting SSH, so a failed new attempt cannot expose an older tree.

The remote `.metamanifold` directory contains the command, worker, log, process
identity, locks and exit marker. The worker is detached with `nohup setsid` and
has no SSH standard streams. Repeating a launch request after losing its reply
cannot start another workload while the attempt's execution lock is held.
Successful exit markers also prevent relaunch. The log is read in bounded
chunks on each connection.
Start acknowledges the worker's durable launch marker before polling begins,
and the worker tolerates the brief execution-lock ownership of a status probe.
A missing startup acknowledgement is a bounded, retryable error; a detached
child that exits before recording its marker is one, rather than a launch that
is still starting. If the worker cannot publish its exit marker (a full or
read-only filesystem), it records a retryable failure instead of leaving the
controller waiting for a state that can never appear, and a watcher whose
wrapper vanished does the same.
Control scripts are uploaded to unique temporary names, checksummed, and renamed
into place. A partial upload is never executed as the installed status worker.

The exit status is published by rename. Outputs are downloaded to unique
temporary local files and checked against remote SHA-256 checksums. All required
downloads must verify before any output is published. A transfer failure keeps
the remote directory and journal. After retrieval a receipt records the local
output hashes, then remote cleanup runs. The receipt survives cleanup so that a
restart before the caller commits its checkpoint can recover the verified files.
A completed attempt whose transfer was interrupted is retrieved again on the
next run instead of being relaunched, so a short read cannot wedge the stage.
Recovering a completed attempt is a separate `replay` request rather than a
retry, because a retry must never rerun a successful command. A zero exit that
did not write a required output is different: no replay can make the file
appear. That run reports the missing output and retires the attempt -- the
worker's `cleanup` removes it and the journal is archived as
`.missing-outputs-<id>` -- so the next run launches a fresh attempt. If the host
refuses the cleanup, the journal is kept, the attempt keeps its owner, and the
next run retries the retirement. Stage diagnostics are replayed from
the retained remote log, and the DADA2 stage entry points open a fresh log
through the runner so a recovery merges the remote text instead of losing it.
Receipt recovery does not repeat preparation checks against staging inputs that
cleanup has removed. A separate callback restores caller metadata when needed.
An interrupt raised inside a callback still requests cancellation, including
when the callback reports it as another error with `catch; error(...)`, as the
tool and database probes do: the runner finds the interrupt anywhere on the
exception stack, inside a `CompositeException` or a failed task, so a rewrapped
interrupt cannot leave the detached workload running. A callback that swallows
an interrupt and returns normally leaves nothing to observe; none does.

## Cancellation, failures and retention

Cancelling a local job writes a durable cancellation request, fences remote
launch with a tombstone, and has a watchdog inside the worker's own process
group kill that group. The stop is sent over the SSH master the stage already
authenticated; that master is closed only after the stop, so cancelling needs no
second authentication from inside the interrupt handler, where a password prompt
cannot be answered. The master is reused only for the host it authenticated; a
journal for another host is stopped over a connection of its own. It waits for the execution lock to be released before
removing staging. The controller never signals a PID read from a previous run:
even a process-start-time check followed by a kill would have a PID-reuse race.
The boot ID and process start time are retained only for diagnosis.
Cancellation handling covers recovery preparation too, including input hashing
and command construction. It reads the saved journal to stop the original
attempt even if the new run has not yet reconnected or its settings changed.
If the wrapper dies without recording completion, its watchdog stops the
remaining group, releasing the lock so the retained checkpoint can be retried.
A cancellation that cannot reach the host is reported as unacknowledged
and retained locally. Running that stage again first retries cancellation,
including when settings now select different content or another host.
Network partitions cannot guarantee immediate remote cancellation.
To abandon an interrupted computation, run the workflow again and cancel its
new local job before deleting the workflow and its recovery journals.

A command failure keeps its files. A subsequent explicit retry clears the
failure marker under the execution lock and runs in the same directory. Retry
waits for the terminating wrapper to release that lock after publishing its
exit marker. A
remote reboot likewise permits retry once no command holds that lock. IQ-TREE
remote commands omit `-redo`, allowing its own checkpoint recovery. DADA2 and
other tools without internal checkpointing restart their command after a remote
process failure; they still retain their uploads. A local interruption while the
remote process stays alive does not restart these commands.

Successful retrieval and acknowledged cancellation remove their attempt's
directory. The maintenance sweep removes terminal directories older than seven
days only when their execution lock is free. It never deletes a running command
because its directory is old. Sweeping occurs during later runner activity;
without further activity, administrators can remove abandoned terminal attempts
using the same worker's `cleanup` operation. Superseded journals record the old
identity and directory for diagnosis. Do not delete a live attempt by hand.

## Verification and its boundary

Run the regression suite with the pinned toolchain:

```sh
julia --project=. -t 2 test/runtests.jl test_remote_stages.jl test_phylogeny.jl test_jobs.jl
julia --project=. -t 2 test/remote_protocol.jl
julia --project=. -t 2 test/remote_ssh.jl
bash proofs/tests/axiom-audit.sh
cd proofs/agda && agda MetaManifold/All.agda
```

The remote protocol tests run the actual Bash worker and OS process groups over
a local transport. They cover a real Julia-process SIGKILL and fresh-process
recovery, connection failure, completed work, partial downloads, process-group
cancellation, distinct concurrent workflows, changed content/settings, and tool
checkpoint retry. The standalone `remote_protocol.jl` entry point loads the same
production runner and logger without R or the web server. `remote_ssh.jl` creates
a dedicated loopback OpenSSH server, keys and staging root, then kills the Julia
caller and closes its SSH connection. It checks reattachment to live and completed
commands without uploads, and cancellation through SSH. It requires Linux,
`openssh-server`, and the system privilege-separation directory `/run/sshd`.
CI runs this fixture as well as the full unit and integration suite.

`MetaManifold.RemoteExecution` in the existing Agda proof suite proves properties
of an explicit transition system, by induction over arbitrary finite traces:

| Theorem | Protocol property | Implementation boundary |
|---|---|---|
| `one-live-command` | At most one live workload per attempt. | Exclusive `run.lock`; inherited by the synchronous workload. |
| `reachable-coherent` | In every reachable state the live-workload count is exactly what the phase implies. | The lock is held exactly while the workload runs. |
| `cancel-request-keeps-live-count` | A cancellation request is not a stop: in `stopping` the workload is live. | The tombstone is not an acknowledgement; cleanup waits for the lock. |
| `trace-key` | An attempt never changes owner/content identity. | Exact journal-identity comparison and a new directory for a changed identity. |
| `different-attempts-stay-different` | Independent attempt identities remain distinct through any traces. | Fresh UUID directory names and distinct workflow journals. |
| `cleanup-needs-no-live-command` | Cleanup cannot enter the removed phase with a live workload. | Cleanup must acquire the execution lock. |
| `fetch-needs-success` | A new fetched state requires successful exit. | Exit status zero and all required output checksums verified. |
| `different-content-cannot-attach` | Unequal keys cannot reattach. | Checked identity equality. |
| `disconnect-preserves-state` | Transport loss does not transition the remote state (a modelling choice, true by definition). | Detached session with redirected standard streams. |
| `step-launches` | Only `launch`, and only from `ready`, adds a command. | `run` checks `ready` and the absence of exit and cancel markers under `control.lock`. |
| `duplicate-launch-preserves-count` | No step out of `running` adds a command. | Nonblocking execution lock in the worker. |
| `replay-preserves-launch-count` | No step out of `succeeded`, replay included, adds a command. | A separate `replay` request keeps both remote markers. |
| `success-never-relaunched` | From `succeeded`, no trace of any length reaches `ready` or `running`, and the launch count is frozen. | `retry` refuses exit status 0; `start` refuses a terminal attempt. |
| `recoverable`, `reachable-recoverable` | No reachable state is wedged: each has a trace to `removed`. | Retirement of zero exits with missing outputs; retry; cancellation; cleanup. |
| `removed-final` | `removed` is final. | The directory is gone; a new attempt has a new directory. |

`MetaManifold.RemoteWorker` refines `remote_worker.sh` onto that model. Its
`Config` type lists the marker-file configurations the worker can produce, its
`status` function is the worker's `status` case chain, and `_⟶_` lists the
worker's file-system actions and the controller's direct removal:

| Theorem | Property |
|---|---|
| `simulate`, `simulate*` | Every worker action, and every sequence of them, is a trace of the protocol model, so the model's theorems apply to the worker. |
| `success-never-relaunched-worker` | After a published zero exit no worker action sequence starts a workload. |
| `removal-respects-lock` | Every action that deletes an attempt starts with `run.lock` free and no workload alive. |
| `direct-removal-is-safe` | The controller's direct removal (status `missing`) never meets a held lock or a live workload. |
| `old-reclaim-deletes-live-workload`, `old-reclaim-ignores-lock` | Counterexamples: the previous superseded-attempt rule (delete unless `running`) admits deleting a directory whose workload is still alive or whose lock is held. |
| `running-is-ambiguous`, `cancelled-is-ambiguous` | `status` cannot distinguish a probe's lock from a workload, or a dying workload from a finished cancellation, so neither is used to decide removal. |
| `wedge-free` | Every configuration reaches removal by worker actions alone. |
| `failure-is-retryable` | A failed attempt, including one whose exit marker could not be written, can run again. |

`MetaManifold.RemoteRecovery` proves the controller's recovery decisions:

| Theorem | Decision | Property |
|---|---|---|
| `interrupted-iff` | `_interrupted` / `_is_interrupt` | Reports an interrupt exactly when one occurs anywhere in the exception tree: on the stack, in a `CompositeException` or in a failed task. |
| `previous-check-misses-rewrapped` | (the check it replaces) | Counterexample: a probe's `catch; error(...)` hid the interrupt. |
| `cancel-before-close`, `cancel-after-close` | master lifetime in `run_remote` | A workload's life, cancellation included, costs one authentication; the previous order cost two. |
| `reuse-only-same-host` | `_request_cancellation` | A master is reused only for the host it authenticated. |
| `replay-keeps-local`, `replay-contains`, `replay-idempotent` | `_replay_remote_log` | Local log text is never lost, the remote diagnostics end up in the stage log, and a second recovery adds nothing. |
| `keep-sound`, `changed-identity-clears` | `_verified_receipt` with `prepare_local` | Published outputs are kept only for the current identity and only when every file matches the receipt. |
| `Install.installed-is-checked` | control-script installation | Under any interleaving of partial uploads and failed checks, an installed worker or command has the recorded digest. |

Each `Remote*` model mirrors the code by inspection. The correspondence is
reviewed, not mechanised.

These are machine-checked protocol theorems, not a proof of equivalence between
Agda, Julia and Bash. OS locking, process groups, atomic rename, truthful exit
status, synchronous commands, filesystem durability, SSH integrity, SHA-256
collision resistance and fresh UUID allocation are trusted implementation
assumptions. A remote command must wait for its work rather than launch an
untracked daemon. Keep remote executables and their runtime environment unchanged
through an attempt and its recovery; this protocol does not snapshot installed
tools or libraries. Host failure can destroy data or a tool checkpoint; indefinite
network failure prevents liveness. Hash equality is not a mathematical proof of
byte equality for all possible inputs. Tests and these theorems therefore do not
justify a claim of unconditional, 100% end-to-end correctness.
