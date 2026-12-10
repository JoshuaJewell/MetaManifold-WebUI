-- SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
-- SPDX-License-Identifier: MPL-2.0

{-# OPTIONS --safe --without-K #-}

-- The marker-file level of src/pipeline/remote_worker.sh, refined onto the
-- protocol model of MetaManifold.RemoteExecution.
--
-- A `Config` is one configuration of an attempt directory: which of the files
-- `worker.sh`, `ready`, `pid`, `exit` and `cancel` exist, whether `run.lock` is
-- held, and whether a workload process is alive. The last is ghost state: no
-- file records it, which is exactly why the controller must never infer it
-- from `status`. Only configurations the worker can produce are constructors,
-- so the invariants that hold between files (a live workload holds the lock
-- and has published its pid, ...) hold by construction.
--
-- `_⟶_` lists the worker's file-system actions and the controller's direct
-- removal. `simulate` shows every action is matched by a trace of the protocol
-- model, so the model's theorems (one live command, a success is never
-- relaunched, no wedge) apply to the worker. The correspondence between this
-- table and the Bash text is by inspection; it is not a mechanised semantics
-- of Bash or of the kernel's lock and rename primitives.

module MetaManifold.RemoteWorker where

open import Data.Bool using (Bool; true; false)
open import Data.Nat using (ℕ; suc)
open import Data.Product using (_×_; _,_; Σ)
open import Data.Sum using (_⊎_; inj₁; inj₂)
open import Relation.Binary.PropositionalEquality using (_≡_; _≢_; refl)
open import MetaManifold.RemoteExecution
open State

data Code : Set where
  zero-exit nonzero-exit : Code

-- `l` is whether run.lock is held: by the wrapper's tail after its marker is
-- published, by a `run` that has just acquired it, or by a status probe.
data Config : Set where
  gone : Config                       -- directory removed
  staging : Config                    -- inputs only; worker.sh not installed
  unready : Config                    -- worker.sh installed; `ready` not yet
  idle-ready : (l : Bool) → Config    -- `ready`; no pid, exit or cancel
  running-cmd : Config                -- workload alive under the lock; pid written
  stopping-cmd : Config               -- `cancel` written; workload still alive
  exited : Code → (l : Bool) → Config -- exit marker published
  interrupted : (l : Bool) → Config   -- pid but no exit marker or workload
  tombstoned : (l : Bool) → Config    -- `cancel`; no workload

-- What `_remote_state` (and `worker.sh status` behind it) prints.
data Status : Set where
  missing cancelled ready running interrupted-s preparing : Status
  exit : Code → Status

-- The Bash `status` case chain, in its order: cancel, exit, lock, pid, ready.
status : Config → Status
status gone = missing
status staging = missing
status unready = preparing
status (idle-ready false) = ready
status (idle-ready true) = running
status running-cmd = running
status stopping-cmd = cancelled
status (exited c _) = exit c
status (interrupted false) = interrupted-s
status (interrupted true) = running
status (tombstoned _) = cancelled

lock-held : Config → Bool
lock-held (idle-ready l) = l
lock-held running-cmd = true
lock-held stopping-cmd = true
lock-held (exited _ l) = l
lock-held (interrupted l) = l
lock-held (tombstoned l) = l
lock-held _ = false

workload-alive : Config → Bool
workload-alive running-cmd = true
workload-alive stopping-cmd = true
workload-alive _ = false

-- The abstraction onto the protocol model.
α : Key → ℕ → Config → State
α k n gone = state k removed 0 n
α k n staging = state k preparing 0 n
α k n unready = state k preparing 0 n
α k n (idle-ready _) = state k ready 0 n
α k n running-cmd = state k running 1 n
α k n stopping-cmd = state k stopping 1 n
α k n (exited zero-exit _) = state k succeeded 0 n
α k n (exited nonzero-exit _) = state k failed 0 n
α k n (interrupted _) = state k failed 0 n
α k n (tombstoned _) = state k cancelled 0 n

-- Worker and controller actions. Names follow the Bash operation they occur in.
infix 4 _⟶_
data _⟶_ : Config → Config → Set where
  -- `_prepare`: rename the checked worker.sh into place, then touch `ready`.
  install : staging ⟶ unready
  publish-ready : unready ⟶ idle-ready false
  -- `run` (or a status probe) takes run.lock, and releases it unused.
  acquire : idle-ready false ⟶ idle-ready true
  acquire-stale : interrupted false ⟶ interrupted true
  acquire-exited : ∀ {c} → exited c false ⟶ exited c true
  acquire-tombstoned : tombstoned false ⟶ tombstoned true
  release : idle-ready true ⟶ idle-ready false
  release-stale : interrupted true ⟶ interrupted false
  release-exited : ∀ {c} → exited c true ⟶ exited c false
  release-tombstoned : tombstoned true ⟶ tombstoned false
  -- `run`, under control.lock, with no cancel or exit marker: publish pid, start.
  launch-cmd : idle-ready true ⟶ running-cmd
  -- The same over a stale pid that `retry` did not clear (pid is overwritten).
  relaunch-stale : interrupted true ⟶ running-cmd
  -- The workload ends and the wrapper publishes its status; the tail holds the lock.
  finish : ∀ c → running-cmd ⟶ exited c true
  -- The marker cannot be written (full or read-only filesystem): `interrupted`.
  publish-failed : running-cmd ⟶ interrupted true
  -- The group dies without a marker (reboot, SIGKILL): the kernel frees the lock.
  group-died : running-cmd ⟶ interrupted false
  -- `cancel`: touch the tombstone under control.lock.
  cancel-unready : unready ⟶ tombstoned false
  cancel-idle : ∀ {l} → idle-ready l ⟶ tombstoned l
  cancel-running : running-cmd ⟶ stopping-cmd
  cancel-stopping : stopping-cmd ⟶ stopping-cmd
  cancel-exited : ∀ {c l} → exited c l ⟶ tombstoned l
  cancel-interrupted : ∀ {l} → interrupted l ⟶ tombstoned l
  cancel-tombstoned : ∀ {l} → tombstoned l ⟶ tombstoned l
  -- The watcher kills its own group; or the wrapper finishes before it does.
  stop-group : stopping-cmd ⟶ tombstoned false
  finish-while-stopping : stopping-cmd ⟶ tombstoned true
  -- `retry` holds the lock: clear a nonzero exit marker and the stale pid.
  retry-exited : exited nonzero-exit false ⟶ idle-ready false
  retry-interrupted : interrupted false ⟶ idle-ready false
  retry-idle : idle-ready false ⟶ idle-ready false
  -- `replay` changes no file: both markers stay for the next retrieval.
  replay-exited : ∀ {l} → exited zero-exit l ⟶ exited zero-exit l
  -- `cleanup` and the retention sweep hold the lock and need exit or cancel.
  cleanup-exited : ∀ {c} → exited c false ⟶ gone
  cleanup-tombstoned : tombstoned false ⟶ gone
  -- `_cancel_remote` removes directly only a directory with no worker.
  remove-staging : staging ⟶ gone

------------------------------------------------------------------------
-- Refinement: every action is a trace of the protocol model.

simulate : ∀ {c c′} → c ⟶ c′ → ∀ {k n} → Σ ℕ (λ n′ → α k n c ↦* α k n′ c′)
simulate install = _ , done
simulate publish-ready = _ , next verified done
simulate acquire = _ , done
simulate acquire-stale = _ , done
simulate (acquire-exited {zero-exit}) = _ , done
simulate (acquire-exited {nonzero-exit}) = _ , done
simulate acquire-tombstoned = _ , done
simulate release = _ , done
simulate release-stale = _ , done
simulate (release-exited {zero-exit}) = _ , done
simulate (release-exited {nonzero-exit}) = _ , done
simulate release-tombstoned = _ , done
simulate launch-cmd = _ , next launch done
simulate relaunch-stale = _ , next retry (next launch done)
simulate (finish zero-exit) = _ , next finish-ok done
simulate (finish nonzero-exit) = _ , next finish-error done
simulate publish-failed = _ , next finish-error done
simulate group-died = _ , next finish-error done
simulate cancel-unready = _ , next cancel-preparing done
simulate cancel-idle = _ , next cancel-ready done
simulate cancel-running = _ , next request-cancel done
simulate cancel-stopping = _ , done
simulate (cancel-exited {zero-exit}) = _ , next cancel-succeeded done
simulate (cancel-exited {nonzero-exit}) = _ , next cancel-failed done
simulate cancel-interrupted = _ , next cancel-failed done
simulate cancel-tombstoned = _ , done
simulate stop-group = _ , next stop-ack done
simulate finish-while-stopping = _ , next stop-ack done
simulate retry-exited = _ , next retry done
simulate retry-interrupted = _ , next retry done
simulate retry-idle = _ , done
simulate replay-exited = _ , next replay done
simulate (cleanup-exited {zero-exit}) = _ , next expire-succeeded done
simulate (cleanup-exited {nonzero-exit}) = _ , next expire-failed done
simulate cleanup-tombstoned = _ , next cleanup-cancelled done
simulate remove-staging = _ , next cancel-preparing (next cleanup-cancelled done)

infix 4 _⟶*_
data _⟶*_ : Config → Config → Set where
  stay : ∀ {c} → c ⟶* c
  then : ∀ {c d e} → c ⟶ d → d ⟶* e → c ⟶* e

simulate* : ∀ {c c′} → c ⟶* c′ → ∀ {k n} → Σ ℕ (λ n′ → α k n c ↦* α k n′ c′)
simulate* stay = _ , done
simulate* (then a rest) with simulate a
... | _ , p with simulate* rest
...   | _ , q = _ , trace-append p q

-- Corollaries transferred from the model.

-- A configuration that the model reads as `running` is the live workload.
running-is-workload : ∀ {k n} c → phase (α k n c) ≡ running → c ≡ running-cmd
running-is-workload running-cmd refl = refl
running-is-workload gone ()
running-is-workload staging ()
running-is-workload unready ()
running-is-workload (idle-ready _) ()
running-is-workload stopping-cmd ()
running-is-workload (exited zero-exit _) ()
running-is-workload (exited nonzero-exit _) ()
running-is-workload (interrupted _) ()
running-is-workload (tombstoned _) ()

-- Once a zero exit is published the worker never runs a workload again.
success-never-relaunched-worker : ∀ {l c} → exited zero-exit l ⟶* c → c ≢ running-cmd
success-never-relaunched-worker {l} path refl with simulate* path {0 , 0} {0}
... | _ , trace with success-never-relaunched trace
...   | _ , not-running , _ = not-running refl

------------------------------------------------------------------------
-- Removal respects the execution lock.

-- Every action that deletes an attempt directory starts with the lock free and
-- no workload alive.
removal-respects-lock : ∀ {c} → c ⟶ gone → lock-held c ≡ false × workload-alive c ≡ false
removal-respects-lock cleanup-exited = refl , refl
removal-respects-lock cleanup-tombstoned = refl , refl
removal-respects-lock remove-staging = refl , refl

-- `_cancel_remote` decides from `status` alone whether to delete directly.
-- Its decision now is: only when no worker is installed.
removes-directly : Status → Bool
removes-directly missing = true
removes-directly _ = false

direct-removal-is-safe : ∀ c → removes-directly (status c) ≡ true →
  lock-held c ≡ false × workload-alive c ≡ false
direct-removal-is-safe gone _ = refl , refl
direct-removal-is-safe staging _ = refl , refl
direct-removal-is-safe unready ()
direct-removal-is-safe (idle-ready false) ()
direct-removal-is-safe (idle-ready true) ()
direct-removal-is-safe running-cmd ()
direct-removal-is-safe stopping-cmd ()
direct-removal-is-safe (exited _ _) ()
direct-removal-is-safe (interrupted false) ()
direct-removal-is-safe (interrupted true) ()
direct-removal-is-safe (tombstoned _) ()

-- The superseded-attempt rule it replaces deleted any installed attempt whose
-- status was not `running` (its other guard, `stopping`, is never printed).
removed-directly-before : Status → Bool
removed-directly-before running = false
removed-directly-before _ = true

-- That rule deletes a directory whose workload is still alive: `cancel` is
-- printed from the tombstone while the group is still being killed.
old-reclaim-deletes-live-workload :
  Σ Config (λ c → removed-directly-before (status c) ≡ true × workload-alive c ≡ true)
old-reclaim-deletes-live-workload = stopping-cmd , refl , refl

-- And one whose lock is held: the exit marker is published before the wrapper's
-- tail releases run.lock.
old-reclaim-ignores-lock :
  Σ Config (λ c → removed-directly-before (status c) ≡ true × lock-held c ≡ true)
old-reclaim-ignores-lock = exited zero-exit true , refl , refl

-- `status` cannot tell a probe's transient lock from a workload, nor a dying
-- workload from a finished cancellation. The controller therefore waits for a
-- launch marker rather than trusting `running`, and removes through `cleanup`.
running-is-ambiguous : status (idle-ready true) ≡ status running-cmd ×
  phase (α (0 , 0) 0 (idle-ready true)) ≢ phase (α (0 , 0) 0 running-cmd)
running-is-ambiguous = refl , λ ()

cancelled-is-ambiguous : status stopping-cmd ≡ status (tombstoned false) ×
  workload-alive stopping-cmd ≢ workload-alive (tombstoned false)
cancelled-is-ambiguous = refl , λ ()

------------------------------------------------------------------------
-- No configuration is wedged.
--
-- Every configuration reaches `gone` by worker actions alone. In particular a
-- zero exit with a missing required output is retired by `cleanup`, an attempt
-- whose marker could not be published is retried, and a preparation that never
-- installed its worker is removed.

wedge-free : ∀ c → c ⟶* gone
wedge-free gone = stay
wedge-free staging = then remove-staging stay
wedge-free unready = then cancel-unready (then cleanup-tombstoned stay)
wedge-free (idle-ready false) = then (cancel-idle {false}) (then cleanup-tombstoned stay)
wedge-free (idle-ready true) = then release (wedge-free (idle-ready false))
wedge-free running-cmd = then cancel-running (wedge-free stopping-cmd)
wedge-free stopping-cmd = then stop-group (then cleanup-tombstoned stay)
wedge-free (exited c false) = then cleanup-exited stay
wedge-free (exited c true) = then release-exited (then cleanup-exited stay)
wedge-free (interrupted false) = then (cancel-interrupted {false}) (then cleanup-tombstoned stay)
wedge-free (interrupted true) = then release-stale (wedge-free (interrupted false))
wedge-free (tombstoned false) = then cleanup-tombstoned stay
wedge-free (tombstoned true) = then release-tombstoned (then cleanup-tombstoned stay)

-- A failed attempt, including one whose exit marker could not be written, can
-- run again without manual repair.
failure-is-retryable : ∀ c → c ≡ exited nonzero-exit false ⊎ c ≡ interrupted false →
  c ⟶* running-cmd
failure-is-retryable .(exited nonzero-exit false) (inj₁ refl) =
  then retry-exited (then acquire (then launch-cmd stay))
failure-is-retryable .(interrupted false) (inj₂ refl) =
  then retry-interrupted (then acquire (then launch-cmd stay))
