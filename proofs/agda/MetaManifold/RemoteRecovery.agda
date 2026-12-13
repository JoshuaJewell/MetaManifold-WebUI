-- SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
-- SPDX-License-Identifier: MPL-2.0

{-# OPTIONS --safe --without-K #-}

-- Controller-side recovery decisions of src/pipeline/remote_session.jl.
--
-- Each section models one decision function of the Julia runner and proves the
-- property the PR review asked of it. The models are total functions over
-- finite data; each mirrors the Julia function named in its heading by
-- inspection, not by a mechanised semantics of Julia.

module MetaManifold.RemoteRecovery where

open import Data.Bool using (Bool; true; false; _∨_; _∧_; if_then_else_)
open import Data.List using (List; []; _∷_; _++_; [_])
open import Data.List.Relation.Unary.All using (All; []; _∷_)
open import Data.List.Relation.Unary.Any using (Any; here; there)
open import Data.List.Membership.Propositional using (_∈_)
open import Data.Maybe using (Maybe; just; nothing)
open import Data.Nat using (ℕ; zero; suc; _≡ᵇ_)
open import Data.Nat.Properties using (_≟_; ≡ᵇ⇒≡)
open import Data.Product using (_×_; _,_; Σ; proj₁; proj₂)
open import Data.Sum using (_⊎_; inj₁; inj₂)
open import Data.Empty using (⊥; ⊥-elim)
open import Relation.Nullary using (yes; no; ¬_)
open import Relation.Binary.PropositionalEquality using (_≡_; _≢_; refl; sym; trans; cong)
open import Data.List.Relation.Binary.Prefix.Heterogeneous using (Prefix; []; _∷_)
open import Data.List.Relation.Binary.Infix.Heterogeneous using (Infix; here; there)
open import Data.List.Relation.Binary.Infix.Heterogeneous.Properties using (infix?)

∨-true : ∀ {a b} → a ∨ b ≡ true → a ≡ true ⊎ b ≡ true
∨-true {true} _ = inj₁ refl
∨-true {false} p = inj₂ p

∨-intro₁ : ∀ {a} b → a ≡ true → a ∨ b ≡ true
∨-intro₁ _ refl = refl

∨-intro₂ : ∀ a {b} → b ≡ true → a ∨ b ≡ true
∨-intro₂ true _ = refl
∨-intro₂ false p = p

∧-true : ∀ {a b} → a ∧ b ≡ true → a ≡ true × b ≡ true
∧-true {true} {true} _ = refl , refl

------------------------------------------------------------------------
-- 1. `_interrupted` / `_is_interrupt` (Codex finding: propagate interrupts
--    from reattachment probes).
--
-- A Julia exception is an interrupt, another error, a CompositeException of
-- exceptions, or a TaskFailedException carrying the failed task's exception
-- stack. The stack at a `catch` site lists every exception still being handled,
-- the newest last: a probe that runs `catch; error(...)` while an interrupt is
-- in flight leaves `[interrupt, error]`.

data Exn : Set where
  interrupt other : Exn
  composite task-failed : List Exn → Exn

Stack : Set
Stack = List Exn

mutual
  is-interrupt : Exn → Bool
  is-interrupt interrupt = true
  is-interrupt other = false
  is-interrupt (composite es) = any-interrupt es
  is-interrupt (task-failed st) = any-interrupt st

  -- `_interrupted(stack)`: `any(x -> _is_interrupt(x.exception), stack)`.
  any-interrupt : List Exn → Bool
  any-interrupt [] = false
  any-interrupt (e ∷ es) = is-interrupt e ∨ any-interrupt es

-- "An interrupt occurs somewhere in this exception tree."
mutual
  data Has : Exn → Set where
    is : Has interrupt
    in-composite : ∀ {es} → HasAny es → Has (composite es)
    in-task : ∀ {st} → HasAny st → Has (task-failed st)

  data HasAny : List Exn → Set where
    at : ∀ {e es} → Has e → HasAny (e ∷ es)
    later : ∀ {e es} → HasAny es → HasAny (e ∷ es)

mutual
  is-interrupt-sound : ∀ e → is-interrupt e ≡ true → Has e
  is-interrupt-sound interrupt _ = is
  is-interrupt-sound other ()
  is-interrupt-sound (composite es) p = in-composite (any-interrupt-sound es p)
  is-interrupt-sound (task-failed st) p = in-task (any-interrupt-sound st p)

  any-interrupt-sound : ∀ es → any-interrupt es ≡ true → HasAny es
  any-interrupt-sound [] ()
  any-interrupt-sound (e ∷ es) p with ∨-true {is-interrupt e} p
  ... | inj₁ q = at (is-interrupt-sound e q)
  ... | inj₂ q = later (any-interrupt-sound es q)

mutual
  is-interrupt-complete : ∀ {e} → Has e → is-interrupt e ≡ true
  is-interrupt-complete is = refl
  is-interrupt-complete (in-composite h) = any-interrupt-complete h
  is-interrupt-complete (in-task h) = any-interrupt-complete h

  any-interrupt-complete : ∀ {es} → HasAny es → any-interrupt es ≡ true
  any-interrupt-complete {e ∷ es} (at h) = ∨-intro₁ (any-interrupt es) (is-interrupt-complete h)
  any-interrupt-complete {e ∷ es} (later h) = ∨-intro₂ (is-interrupt e) (any-interrupt-complete h)

-- The decision is exact: an interrupt is reported iff one is in the tree.
interrupted-iff : ∀ st → (any-interrupt st ≡ true → HasAny st) × (HasAny st → any-interrupt st ≡ true)
interrupted-iff st = any-interrupt-sound st , any-interrupt-complete

-- The check it replaces looked only at the caught exception (the newest) and at
-- the direct members of a CompositeException.
direct : Exn → Bool
direct interrupt = true
direct _ = false

direct-any : List Exn → Bool
direct-any [] = false
direct-any (e ∷ es) = direct e ∨ direct-any es

previous-check : Stack → Bool
previous-check [] = false
previous-check (e ∷ []) = direct e ∨ (top-composite e)
  where
  top-composite : Exn → Bool
  top-composite (composite es) = direct-any es
  top-composite _ = false
previous-check (_ ∷ e ∷ es) = previous-check (e ∷ es)

-- A probe that rewraps the interrupt defeats the previous check but not the new.
rewrapped : Stack
rewrapped = interrupt ∷ other ∷ []

previous-check-misses-rewrapped :
  HasAny rewrapped × previous-check rewrapped ≡ false × any-interrupt rewrapped ≡ true
previous-check-misses-rewrapped = at is , refl , refl

------------------------------------------------------------------------
-- 2. Master reuse on cancellation (Codex finding: reuse the authenticated
--    master when cancelling).
--
-- OpenSSH with ControlMaster=auto authenticates on the first request over a
-- ControlPath that has no master, and again after `-O exit` closed it.

data Ev : Set where
  request close : Ev

-- Authentications performed by a sequence of events, given whether a master
-- is open.
auths : Bool → List Ev → ℕ
auths _ [] = 0
auths false (request ∷ es) = suc (auths true es)
auths true (request ∷ es) = auths true es
auths _ (close ∷ es) = auths false es

Requests : List Ev → Set
Requests = All (_≡ request)

auths-open-requests : ∀ rs es → Requests rs → auths true (rs ++ es) ≡ auths true es
auths-open-requests [] es [] = refl
auths-open-requests (.request ∷ rs) es (refl ∷ ps) = auths-open-requests rs es ps

auths-open-all : ∀ rs → Requests rs → auths true rs ≡ 0
auths-open-all [] [] = refl
auths-open-all (.request ∷ rs) (refl ∷ ps) = auths-open-all rs ps

-- Now: the stop requests run before the master is closed, so a workload's
-- whole life, cancellation included, costs one authentication.
cancel-before-close : ∀ r rs → Requests (r ∷ rs) → auths false ((r ∷ rs) ++ [ close ]) ≡ 1
cancel-before-close .request rs (refl ∷ ps) = cong suc (auths-open-requests rs _ ps)

-- Before: the inner `finally` closed the master first, so the stop request had
-- to authenticate a second time, from inside the interrupt handler.
cancel-after-close : ∀ w c cs → Requests (w ∷ []) → Requests (c ∷ cs) →
  auths false ((w ∷ []) ++ close ∷ c ∷ cs) ≡ 2
cancel-after-close .request .request cs (refl ∷ []) (refl ∷ ps) =
  cong (λ n → suc (suc n)) (auths-open-all cs ps)

-- A master is reused only for the host it authenticated.
Host : Set
Host = ℕ

reuse : Maybe Host → Host → Bool
reuse (just h) journal-host = h ≡ᵇ journal-host
reuse nothing _ = false

reuse-only-same-host : ∀ m h′ → reuse m h′ ≡ true → m ≡ just h′
reuse-only-same-host (just h) h′ p = cong just (≡ᵇ⇒≡ h h′ (subst-T p))
  where
  open import Data.Bool using (T)
  subst-T : ∀ {b} → b ≡ true → T b
  subst-T refl = _
reuse-only-same-host nothing _ ()

------------------------------------------------------------------------
-- 3. `_replay_remote_log` (Codex finding: preserve DADA2 logs when recovering
--    a receipt).
--
-- The remote log is appended unless its bytes already occur in the local log.

Bytes : Set
Bytes = List ℕ

Contains : Bytes → Bytes → Set
Contains emitted existing = Infix _≡_ emitted existing

replay-log : Bytes → Bytes → Bytes
replay-log emitted existing with infix? _≟_ emitted existing
... | yes _ = existing
... | no _ = existing ++ emitted

prefix-refl : ∀ (e : Bytes) → Prefix _≡_ e e
prefix-refl [] = []
prefix-refl (x ∷ xs) = refl ∷ prefix-refl xs

contains-suffix : ∀ l (e : Bytes) → Contains e (l ++ e)
contains-suffix [] e = here (prefix-refl e)
contains-suffix (x ∷ l) e = there (contains-suffix l e)

-- What was already written locally is never lost.
replay-keeps-local : ∀ e l → Σ Bytes (λ added → replay-log e l ≡ l ++ added)
replay-keeps-local e l with infix? _≟_ e l
... | yes _ = [] , sym (++-[] l)
  where
  ++-[] : ∀ (xs : Bytes) → xs ++ [] ≡ xs
  ++-[] [] = refl
  ++-[] (x ∷ xs) = cong (x ∷_) (++-[] xs)
... | no _ = e , refl

-- Afterwards the remote diagnostics are in the stage log.
replay-contains : ∀ e l → Contains e (replay-log e l)
replay-contains e l with infix? _≟_ e l
... | yes c = c
... | no _ = contains-suffix l e

-- Recovering twice merges the text once.
replay-idempotent : ∀ e l → replay-log e (replay-log e l) ≡ replay-log e l
replay-idempotent e l with infix? _≟_ e l
... | yes c with infix? _≟_ e l
...   | yes _ = refl
...   | no ¬c = ⊥-elim (¬c c)
replay-idempotent e l | no _ with infix? _≟_ e (l ++ e)
...   | yes _ = refl
...   | no ¬c = ⊥-elim (¬c (contains-suffix l e))

------------------------------------------------------------------------
-- 4. `_verified_receipt` and `prepare_local` (Codex finding: clear outputs
--    unless the journal matches the step).
--
-- A receipt maps each output path to the digest retrieved, or to `nothing` for
-- an optional output that did not exist. The local file system is a map from
-- path to the digest of the file there, or `nothing` if there is none.

Path Digest Identity : Set
Path = ℕ
Digest = ℕ
Identity = ℕ

FS : Set
FS = Path → Maybe Digest

Receipt : Set
Receipt = List (Path × Maybe Digest)

same : Maybe Digest → Maybe Digest → Bool
same (just a) (just b) = a ≡ᵇ b
same nothing nothing = true
same _ _ = false

same-sound : ∀ x y → same x y ≡ true → x ≡ y
same-sound (just a) (just b) p = cong just (≡ᵇ⇒≡ a b (T-of p))
  where
  open import Data.Bool using (T)
  T-of : ∀ {b} → b ≡ true → T b
  T-of refl = _
same-sound nothing nothing _ = refl
same-sound (just _) nothing ()
same-sound nothing (just _) ()

entries-match : FS → Receipt → Bool
entries-match fs [] = true
entries-match fs ((p , h) ∷ r) = same (fs p) h ∧ entries-match fs r

recorded : Receipt → Path → Bool
recorded [] _ = false
recorded ((p , just _) ∷ r) q = (p ≡ᵇ q) ∨ recorded r q
recorded ((p , nothing) ∷ r) q = recorded r q

all-recorded : Receipt → List Path → Bool
all-recorded r [] = true
all-recorded r (q ∷ qs) = recorded r q ∧ all-recorded r qs

-- `prepare_local(verified)`: keep the published outputs only when this holds.
keep-outputs : Identity → Identity → Receipt → List Path → FS → Bool
keep-outputs journal current r required fs =
  (journal ≡ᵇ current) ∧ (all-recorded r required ∧ entries-match fs r)

Matches : FS → Path × Maybe Digest → Set
Matches fs (p , h) = fs p ≡ h

entries-sound : ∀ fs r → entries-match fs r ≡ true → All (Matches fs) r
entries-sound fs [] _ = []
entries-sound fs ((p , h) ∷ r) q with ∧-true {same (fs p) h} q
... | here′ , rest = same-sound (fs p) h here′ ∷ entries-sound fs r rest

-- Kept outputs belong to the current identity, and every local file named by
-- the receipt is exactly the retrieved one (absent where the receipt says so).
-- A failed new attempt can therefore never leave an older tree in place.
keep-sound : ∀ j c r req fs → keep-outputs j c r req fs ≡ true →
  j ≡ c × All (Matches fs) r
keep-sound j c r req fs p with ∧-true {j ≡ᵇ c} p
... | same-id , rest with ∧-true {all-recorded r req} rest
...   | _ , entries = ≡ᵇ⇒≡ j c (T-of same-id) , entries-sound fs r entries
  where
  open import Data.Bool using (T)
  T-of : ∀ {b} → b ≡ true → T b
  T-of refl = _

-- A changed identity always clears.
changed-identity-clears : ∀ j c r req fs → j ≢ c → keep-outputs j c r req fs ≡ false
changed-identity-clears j c r req fs j≢c with j ≡ᵇ c in eq
... | false = refl
... | true = ⊥-elim (j≢c (≡ᵇ⇒≡ j c (T-of eq)))
  where
  open import Data.Bool using (T)
  T-of : ∀ {b} → b ≡ true → T b
  T-of refl = _

------------------------------------------------------------------------
-- 5. Control-script installation (Codex finding: install the status worker
--    with an atomic rename).
--
-- Uploads go to a temporary name. The installed name is written only by a
-- rename that runs after `sha256sum -c` accepted the temporary file. `digest`
-- is the checksum function and `expected` the digest recorded in the attempt
-- identity; the invariant is about checksum agreement, so it assumes nothing
-- about collision resistance.

module Install (digest : ℕ → ℕ) (expected : ℕ) where

  record Ctl : Set where
    constructor ctl
    field
      part installed : Maybe ℕ
  open Ctl

  data _⇒_ : Ctl → Ctl → Set where
    -- an upload, possibly truncated by an interruption, writes only the part
    upload : ∀ {p i} x → ctl p i ⇒ ctl (just x) i
    -- `sha256sum -c && mv`: the rename happens only after the check succeeds
    install : ∀ {i} x → digest x ≡ expected → ctl (just x) i ⇒ ctl nothing (just x)
    -- an interrupted or failed check leaves both names as they were
    check-failed : ∀ {s} → s ⇒ s

  data _⇒*_ : Ctl → Ctl → Set where
    none : ∀ {s} → s ⇒* s
    more : ∀ {s t u} → s ⇒ t → t ⇒* u → s ⇒* u

  Checked : Ctl → Set
  Checked s = ∀ {x} → installed s ≡ just x → digest x ≡ expected

  step-checked : ∀ {s t} → s ⇒ t → Checked s → Checked t
  step-checked (upload _) ok = ok
  step-checked (install x d) _ refl = d
  step-checked check-failed ok = ok

  -- Whatever sequence of uploads, interruptions and retries occurs, an
  -- installed worker or command always has the recorded digest.
  installed-is-checked : ∀ {t} → ctl nothing nothing ⇒* t → Checked t
  installed-is-checked = go (λ ())
    where
    go : ∀ {s t} → Checked s → s ⇒* t → Checked t
    go ok none = ok
    go ok (more st rest) = go (step-checked st ok) rest
