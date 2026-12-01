-- SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
-- SPDX-License-Identifier: MPL-2.0

{-# OPTIONS --safe --without-K #-}

module MetaManifold.RemoteExecution where

open import Data.Nat using (ℕ; zero; suc; _≤_; z≤n; s≤s)
open import Data.Product using (_×_; _,_; Σ; ∃; proj₁; proj₂)
open import Data.Sum using (_⊎_; inj₁; inj₂)
open import Relation.Binary.PropositionalEquality using (_≡_; _≢_; refl; trans; sym; cong)
open import Data.Empty using (⊥; ⊥-elim)

-- One journal-owned attempt. Owner and content are abstract identities, not
-- machine hashes. A key equality means equality of BOTH components. The mapping
-- to UUIDs, SHA-256, OS locks and acknowledgements is described in the README;
-- those primitives are assumptions of this protocol model, not proved here.
Key = ℕ × ℕ

data Phase : Set where
  preparing ready running stopping succeeded failed fetched cancelled removed : Phase

record State : Set where
  constructor state
  field
    key : Key
    phase : Phase
    active launches : ℕ
open State

infix 4 _↦_
data _↦_ : State → State → Set where
  verified : ∀ {k n} → state k preparing 0 n ↦ state k ready 0 n
  launch : ∀ {k n} → state k ready 0 n ↦ state k running 1 (suc n)
  -- Repeated start requests are refused by the held remote lock.
  duplicate-start : ∀ {k n} → state k running 1 n ↦ state k running 1 n
  disconnect : ∀ {s} → s ↦ s
  finish-ok : ∀ {k n} → state k running 1 n ↦ state k succeeded 0 n
  finish-error : ∀ {k n} → state k running 1 n ↦ state k failed 0 n
  -- A cancel request alone is NOT an acknowledgement that the process stopped.
  request-cancel : ∀ {k n} → state k running 1 n ↦ state k stopping 1 n
  stop-ack : ∀ {k n} → state k stopping 1 n ↦ state k cancelled 0 n
  cancel-ready : ∀ {k n} → state k ready 0 n ↦ state k cancelled 0 n
  cancel-preparing : ∀ {k n} → state k preparing 0 n ↦ state k cancelled 0 n
  cancel-succeeded : ∀ {k n} → state k succeeded 0 n ↦ state k cancelled 0 n
  cancel-failed : ∀ {k n} → state k failed 0 n ↦ state k cancelled 0 n
  cancel-fetched : ∀ {k n} → state k fetched 0 n ↦ state k cancelled 0 n
  fetch-verified : ∀ {k n} → state k succeeded 0 n ↦ state k fetched 0 n
  cleanup-fetched : ∀ {k n} → state k fetched 0 n ↦ state k removed 0 n
  cleanup-cancelled : ∀ {k n} → state k cancelled 0 n ↦ state k removed 0 n
  -- Retention may remove old terminal attempts without a client fetching them.
  -- The clock/age policy is outside this safety model; the free lock is not.
  expire-succeeded : ∀ {k n} → state k succeeded 0 n ↦ state k removed 0 n
  expire-failed : ∀ {k n} → state k failed 0 n ↦ state k removed 0 n
  retry : ∀ {k n} → state k failed 0 n ↦ state k ready 0 n
  -- A succeeded attempt whose outputs were never retrieved is fetched again from
  -- the same attempt. Repeated replay requests are idempotent: a failed
  -- retrieval leaves both the phase and the launch count untouched.
  replay : ∀ {k n} → state k succeeded 0 n ↦ state k succeeded 0 n

-- Induction over arbitrarily long traces, not a bounded enumeration.
infix 4 _↦*_
data _↦*_ : State → State → Set where
  done : ∀ {s} → s ↦* s
  next : ∀ {s t u} → s ↦ t → t ↦* u → s ↦* u

step-exclusive : ∀ {s t} → s ↦ t → active s ≤ 1 → active t ≤ 1
step-exclusive verified _ = z≤n
step-exclusive launch _ = s≤s z≤n
step-exclusive duplicate-start p = p
step-exclusive disconnect p = p
step-exclusive finish-ok _ = z≤n
step-exclusive finish-error _ = z≤n
step-exclusive request-cancel p = p
step-exclusive stop-ack _ = z≤n
step-exclusive cancel-ready _ = z≤n
step-exclusive cancel-preparing _ = z≤n
step-exclusive cancel-succeeded _ = z≤n
step-exclusive cancel-failed _ = z≤n
step-exclusive cancel-fetched _ = z≤n
step-exclusive fetch-verified _ = z≤n
step-exclusive cleanup-fetched _ = z≤n
step-exclusive cleanup-cancelled _ = z≤n
step-exclusive expire-succeeded _ = z≤n
step-exclusive expire-failed _ = z≤n
step-exclusive retry _ = z≤n
step-exclusive replay _ = z≤n

trace-exclusive : ∀ {s t} → s ↦* t → active s ≤ 1 → active t ≤ 1
trace-exclusive done p = p
trace-exclusive (next st rest) p = trace-exclusive rest (step-exclusive st p)

one-live-command : ∀ {k t} → state k preparing 0 0 ↦* t → active t ≤ 1
one-live-command path = trace-exclusive path z≤n

step-key : ∀ {s t} → s ↦ t → key s ≡ key t
step-key verified = refl
step-key launch = refl
step-key duplicate-start = refl
step-key disconnect = refl
step-key finish-ok = refl
step-key finish-error = refl
step-key request-cancel = refl
step-key stop-ack = refl
step-key cancel-ready = refl
step-key cancel-preparing = refl
step-key cancel-succeeded = refl
step-key cancel-failed = refl
step-key cancel-fetched = refl
step-key fetch-verified = refl
step-key cleanup-fetched = refl
step-key cleanup-cancelled = refl
step-key expire-succeeded = refl
step-key expire-failed = refl
step-key retry = refl
step-key replay = refl

trace-key : ∀ {s t} → s ↦* t → key s ≡ key t
trace-key done = refl
trace-key (next st rest) = trans (step-key st) (trace-key rest)

different-attempts-stay-different : ∀ {a b a′ b′} →
  key a ≢ key b → a ↦* a′ → b ↦* b′ → key a′ ≢ key b′
different-attempts-stay-different different pa pb equal
  with trace-key pa | trace-key pb
... | refl | refl = different equal

-- These statements concern a newly entered phase, excluding disconnect stutter.
cleanup-needs-no-live-command : ∀ {k p a n k′ a′ n′} →
  p ≢ removed → state k p a n ↦ state k′ removed a′ n′ → a ≡ 0
cleanup-needs-no-live-command not-removed disconnect =
  Data.Empty.⊥-elim (not-removed refl)
cleanup-needs-no-live-command _ cleanup-fetched = refl
cleanup-needs-no-live-command _ cleanup-cancelled = refl
cleanup-needs-no-live-command _ expire-succeeded = refl
cleanup-needs-no-live-command _ expire-failed = refl

fetch-needs-success : ∀ {k p a n k′ a′ n′} →
  p ≢ fetched → state k p a n ↦ state k′ fetched a′ n′ → p ≡ succeeded
fetch-needs-success not-fetched disconnect = Data.Empty.⊥-elim (not-fetched refl)
fetch-needs-success _ fetch-verified = refl

-- A reattachment is admitted by exact journal identity equality. Fingerprint
-- collision resistance is deliberately not asserted as an injectivity theorem.
data Attaches (expected : Key) (actual : State) : Set where
  checked : expected ≡ key actual → Attaches expected actual

different-content-cannot-attach : ∀ {expected actual} →
  expected ≢ key actual → Attaches expected actual → ⊥
different-content-cannot-attach different (checked equal) = different equal

disconnect-preserves-state : ∀ (s : State) → s ↦ s
disconnect-preserves-state s = disconnect

------------------------------------------------------------------------
-- Liveness bookkeeping is coherent with the phase.
--
-- `active` is not free data: in every reachable state it is exactly the number
-- of live workloads that the phase implies. A cancellation request therefore
-- leaves a live workload (`stopping`), and only a stop acknowledgement ends it.

live : Phase → ℕ
live running = 1
live stopping = 1
live _ = 0

Coherent : State → Set
Coherent s = active s ≡ live (phase s)

step-coherent : ∀ {s t} → s ↦ t → Coherent s → Coherent t
step-coherent verified _ = refl
step-coherent launch _ = refl
step-coherent duplicate-start _ = refl
step-coherent disconnect c = c
step-coherent finish-ok _ = refl
step-coherent finish-error _ = refl
step-coherent request-cancel _ = refl
step-coherent stop-ack _ = refl
step-coherent cancel-ready _ = refl
step-coherent cancel-preparing _ = refl
step-coherent cancel-succeeded _ = refl
step-coherent cancel-failed _ = refl
step-coherent cancel-fetched _ = refl
step-coherent fetch-verified _ = refl
step-coherent cleanup-fetched _ = refl
step-coherent cleanup-cancelled _ = refl
step-coherent expire-succeeded _ = refl
step-coherent expire-failed _ = refl
step-coherent retry _ = refl
step-coherent replay _ = refl

trace-coherent : ∀ {s t} → s ↦* t → Coherent s → Coherent t
trace-coherent done c = c
trace-coherent (next st rest) c = trace-coherent rest (step-coherent st c)

reachable-coherent : ∀ {k n t} → state k preparing 0 n ↦* t → Coherent t
reachable-coherent path = trace-coherent path refl

-- A cancellation request is not a stop: in `stopping` the workload is live.
cancel-request-keeps-live-count : ∀ {s} → Coherent s → phase s ≡ stopping → active s ≡ 1
cancel-request-keeps-live-count c refl = c

------------------------------------------------------------------------
-- Only `launch` admits a command, and only from `ready`.

step-launches : ∀ {s t} → s ↦ t →
  launches t ≡ launches s ⊎ (phase s ≡ ready × launches t ≡ suc (launches s))
step-launches launch = inj₂ (refl , refl)
step-launches verified = inj₁ refl
step-launches duplicate-start = inj₁ refl
step-launches disconnect = inj₁ refl
step-launches finish-ok = inj₁ refl
step-launches finish-error = inj₁ refl
step-launches request-cancel = inj₁ refl
step-launches stop-ack = inj₁ refl
step-launches cancel-ready = inj₁ refl
step-launches cancel-preparing = inj₁ refl
step-launches cancel-succeeded = inj₁ refl
step-launches cancel-failed = inj₁ refl
step-launches cancel-fetched = inj₁ refl
step-launches fetch-verified = inj₁ refl
step-launches cleanup-fetched = inj₁ refl
step-launches cleanup-cancelled = inj₁ refl
step-launches expire-succeeded = inj₁ refl
step-launches expire-failed = inj₁ refl
step-launches retry = inj₁ refl
step-launches replay = inj₁ refl

-- Every step out of `running` keeps the launch count: a repeated start request
-- while the workload is live adds no command (stated over all steps, not only
-- over the stuttering constructor).
duplicate-launch-preserves-count : ∀ {s t} → s ↦ t → phase s ≡ running →
  launches t ≡ launches s
duplicate-launch-preserves-count st p with step-launches st
... | inj₁ same = same
... | inj₂ (from-ready , _) with trans (sym p) from-ready
...   | ()

-- Every step out of `succeeded`, replay included, keeps the launch count.
replay-preserves-launch-count : ∀ {s t} → s ↦ t → phase s ≡ succeeded →
  launches t ≡ launches s
replay-preserves-launch-count st p with step-launches st
... | inj₁ same = same
... | inj₂ (from-ready , _) with trans (sym p) from-ready
...   | ()

------------------------------------------------------------------------
-- A successful command is never run again.
--
-- From `succeeded` the attempt can only be replayed, fetched, cancelled or
-- removed. No trace returns to `ready` or `running`, and the launch count is
-- frozen, however long the trace. This is the property `retry` (which refuses
-- exit status 0) and `replay` (which keeps the exit marker) jointly implement.

data AfterSuccess : Phase → Set where
  s-succeeded : AfterSuccess succeeded
  s-fetched : AfterSuccess fetched
  s-cancelled : AfterSuccess cancelled
  s-removed : AfterSuccess removed

step-after-success : ∀ {s t} → s ↦ t → AfterSuccess (phase s) →
  AfterSuccess (phase t) × launches t ≡ launches s
step-after-success disconnect a = a , refl
step-after-success cancel-succeeded _ = s-cancelled , refl
step-after-success cancel-fetched _ = s-cancelled , refl
step-after-success fetch-verified _ = s-fetched , refl
step-after-success cleanup-fetched _ = s-removed , refl
step-after-success cleanup-cancelled _ = s-removed , refl
step-after-success expire-succeeded _ = s-removed , refl
step-after-success replay _ = s-succeeded , refl
step-after-success verified ()
step-after-success launch ()
step-after-success duplicate-start ()
step-after-success finish-ok ()
step-after-success finish-error ()
step-after-success request-cancel ()
step-after-success stop-ack ()
step-after-success cancel-ready ()
step-after-success cancel-preparing ()
step-after-success cancel-failed ()
step-after-success expire-failed ()
step-after-success retry ()

trace-after-success : ∀ {s t} → s ↦* t → AfterSuccess (phase s) →
  AfterSuccess (phase t) × launches t ≡ launches s
trace-after-success done a = a , refl
trace-after-success (next st rest) a with step-after-success st a
... | a′ , same with trace-after-success rest a′
...   | a″ , same′ = a″ , trans same′ same

success-never-relaunched : ∀ {k n t} → state k succeeded 0 n ↦* t →
  launches t ≡ n × phase t ≢ running × phase t ≢ ready
success-never-relaunched path with trace-after-success path s-succeeded
... | a , same = same , not-running a , not-ready a
  where
  not-running : ∀ {p} → AfterSuccess p → p ≢ running
  not-running s-succeeded ()
  not-running s-fetched ()
  not-running s-cancelled ()
  not-running s-removed ()
  not-ready : ∀ {p} → AfterSuccess p → p ≢ ready
  not-ready s-succeeded ()
  not-ready s-fetched ()
  not-ready s-cancelled ()
  not-ready s-removed ()

------------------------------------------------------------------------
-- No reachable state is wedged.
--
-- From every reachable state some trace reaches `removed`, after which a new
-- attempt can start. A stage whose attempt cannot be fetched (a zero exit with a
-- missing output), cannot be relaunched (a succeeded attempt) or never launched
-- (a superseded preparation) is therefore never stuck: it can be retired. The
-- witness traces are the recovery paths the runner takes; that the environment
-- eventually performs the stop acknowledgement and terminal markers is the
-- liveness assumption stated in docs/guide/remote-execution.md.

recoverable : ∀ {s} → Coherent s → Σ State (λ t → s ↦* t × phase t ≡ removed)
recoverable {state k preparing .0 n} refl =
  _ , next cancel-preparing (next cleanup-cancelled done) , refl
recoverable {state k ready .0 n} refl =
  _ , next cancel-ready (next cleanup-cancelled done) , refl
recoverable {state k running .1 n} refl =
  _ , next request-cancel (next stop-ack (next cleanup-cancelled done)) , refl
recoverable {state k stopping .1 n} refl =
  _ , next stop-ack (next cleanup-cancelled done) , refl
recoverable {state k succeeded .0 n} refl = _ , next expire-succeeded done , refl
recoverable {state k failed .0 n} refl = _ , next expire-failed done , refl
recoverable {state k fetched .0 n} refl = _ , next cleanup-fetched done , refl
recoverable {state k cancelled .0 n} refl = _ , next cleanup-cancelled done , refl
recoverable {state k removed .0 n} refl = _ , done , refl

reachable-recoverable : ∀ {k n t} → state k preparing 0 n ↦* t →
  Σ State (λ u → t ↦* u × phase u ≡ removed)
reachable-recoverable path = recoverable (reachable-coherent path)

-- `removed` is final: only transport stutter leaves it, and it changes nothing.
removed-final : ∀ {k a n t} → state k removed a n ↦ t → t ≡ state k removed a n
removed-final disconnect = refl

trace-append : ∀ {s t u} → s ↦* t → t ↦* u → s ↦* u
trace-append done q = q
trace-append (next st p) q = next st (trace-append p q)
