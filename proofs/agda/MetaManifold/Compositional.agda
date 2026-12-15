-- SPDX-FileCopyrightText: 2026 Jonathan D.A. Jewell (hyperpolymath) <j.d.a.jewell@open.ac.uk>
-- SPDX-License-Identifier: MPL-2.0

{-# OPTIONS --safe --without-K #-}

-- The decisions `differential_abundance` makes for itself in the multinomial
-- and Dirichlet-multinomial methods (src/analysis/differential.jl), rather than
-- taking from MGLM:
--
-- 1. Complete separation. A taxon is refused when it has no reads in every
--    sample of one group. The multinomial maximum-likelihood estimate of a
--    two-group design is the pooled proportions of each group, so the log ratio
--    is finite exactly when both pooled counts are positive. `separation-exact`
--    shows the per-sample check the code makes is that pooled-count condition.
-- 2. The reference taxon. It is always one of the fitted taxa and never tested.
-- 3. The overdispersion boundary. `DM_EXCESS_FLOOR` relies on the Dirichlet-
--    multinomial variance factor (m + alpha0) / (1 + alpha0) being
--    1 + (m - 1) theta with theta = 1 / (1 + alpha0); `variance-factor` proves
--    it over the rationals.

module MetaManifold.Compositional where

open import Data.Bool using (Bool; true; false; _∧_; T)
open import Data.List using (List; []; _∷_; sum; _++_; [_])
open import Data.List.Membership.Propositional using (_∈_; _∉_)
open import Data.List.Relation.Unary.Any using (here; there)
open import Data.List.Membership.Propositional.Properties using (∈-++⁺ʳ)
open import Data.Empty using (⊥-elim)
open import Relation.Nullary using (Dec; yes; no)
open import Data.Nat using (ℕ; zero; suc; _+_; _≡ᵇ_)
open import Data.Nat.Properties using (≡ᵇ⇒≡; ≡⇒≡ᵇ; m+n≡0⇒m≡0; m+n≡0⇒n≡0)
open import Data.Product using (_×_; _,_; proj₁; proj₂)
open import Relation.Binary.PropositionalEquality using (_≡_; _≢_; refl; cong; cong₂; sym; trans)
open import Relation.Binary.PropositionalEquality using (module ≡-Reasoning)

------------------------------------------------------------------------
-- 1. Complete separation

-- `all(i -> groups[i] != l || counts[i, j] == 0, ...)` over the samples of
-- group l: every count of the taxon in that group is zero.
all-zero : List ℕ → Bool
all-zero [] = true
all-zero (x ∷ xs) = (x ≡ᵇ 0) ∧ all-zero xs

∧-split : ∀ {a b} → a ∧ b ≡ true → a ≡ true × b ≡ true
∧-split {true} {true} _ = refl , refl

T-of : ∀ {b} → b ≡ true → T b
T-of refl = _

of-T : ∀ {b} → T b → b ≡ true
of-T {true} _ = refl

separation-sound : ∀ xs → all-zero xs ≡ true → sum xs ≡ 0
separation-sound [] _ = refl
separation-sound (x ∷ xs) p with ∧-split {x ≡ᵇ 0} p
... | x0 , rest = cong₂ _+_ (≡ᵇ⇒≡ x 0 (T-of x0)) (separation-sound xs rest)

separation-complete : ∀ xs → sum xs ≡ 0 → all-zero xs ≡ true
separation-complete [] _ = refl
separation-complete (x ∷ xs) p
  rewrite of-T (≡⇒≡ᵇ x 0 (m+n≡0⇒m≡0 x p)) = separation-complete xs (m+n≡0⇒n≡0 x p)

-- The code's per-sample check is exactly "the pooled count of the group is 0".
separation-exact : ∀ xs → (all-zero xs ≡ true → sum xs ≡ 0) × (sum xs ≡ 0 → all-zero xs ≡ true)
separation-exact xs = separation-sound xs , separation-complete xs

-- Hence a taxon the code keeps has a positive pooled count in each group, so
-- its closed-form log ratio log(b_j / b_r) - log(a_j / a_r) is finite.
kept-is-positive : ∀ xs → all-zero xs ≡ false → sum xs ≢ 0
kept-is-positive xs not-separated pooled-zero with separation-complete xs pooled-zero
... | all-zero-true = false≢true (trans (sym not-separated) all-zero-true)
  where
  false≢true : false ≢ true
  false≢true ()

------------------------------------------------------------------------
-- 2. The reference taxon

-- `order = [filter(!=(ref), tested); ref]`: the tested rows are the taxa of
-- `order` before the reference, so the reference is fitted but never tested.
module Reference {Taxon : Set} (_≟_ : (a b : Taxon) → Dec (a ≡ b)) where

  without : Taxon → List Taxon → List Taxon
  without ref [] = []
  without ref (t ∷ ts) with t ≟ ref
  ... | yes _ = without ref ts
  ... | no _ = t ∷ without ref ts

  order : Taxon → List Taxon → List Taxon
  order ref tested = without ref tested ++ [ ref ]

  reference-never-tested : ∀ ref ts → ref ∉ without ref ts
  reference-never-tested ref (t ∷ ts) p with t ≟ ref
  ... | yes _ = reference-never-tested ref ts p
  reference-never-tested ref (t ∷ ts) (here t≡ref) | no t≢ref = t≢ref (sym t≡ref)
  reference-never-tested ref (t ∷ ts) (there p) | no _ = reference-never-tested ref ts p

  reference-is-fitted : ∀ ref ts → ref ∈ order ref ts
  reference-is-fitted ref ts = ∈-++⁺ʳ (without ref ts) (here refl)

  -- Every other tested taxon is fitted and tested.
  others-are-tested : ∀ ref ts t → t ∈ ts → t ≢ ref → t ∈ without ref ts
  others-are-tested ref (u ∷ ts) t (here t≡u) t≢ref with u ≟ ref
  ... | yes u≡ref = ⊥-elim (t≢ref (trans t≡u u≡ref))
  ... | no _ = here t≡u
  others-are-tested ref (u ∷ ts) t (there p) t≢ref with u ≟ ref
  ... | yes _ = others-are-tested ref ts t p t≢ref
  ... | no _ = there (others-are-tested ref ts t p t≢ref)

------------------------------------------------------------------------
-- 3. The Dirichlet-multinomial variance factor

open import Data.Rational using (ℚ; 1ℚ) renaming (_+_ to _+ℚ_; _*_ to _*ℚ_; _-_ to _-ℚ_)
open import Data.Rational.Solver using (module +-*-Solver)

-- With theta (1 + alpha0) = 1, a count's multinomial variance is multiplied
-- by (1 + (m - 1) theta), which is (m + alpha0) / (1 + alpha0): stated here
-- without division, as (1 + (m - 1) theta) (1 + alpha0) = m + alpha0.
variance-factor : ∀ m θ a → θ *ℚ (1ℚ +ℚ a) ≡ 1ℚ →
  (1ℚ +ℚ (m -ℚ 1ℚ) *ℚ θ) *ℚ (1ℚ +ℚ a) ≡ m +ℚ a
variance-factor m θ a h = begin
  (1ℚ +ℚ (m -ℚ 1ℚ) *ℚ θ) *ℚ (1ℚ +ℚ a)   ≡⟨ expand m θ a ⟩
  (1ℚ +ℚ a) +ℚ (m -ℚ 1ℚ) *ℚ (θ *ℚ (1ℚ +ℚ a)) ≡⟨ cong (λ x → (1ℚ +ℚ a) +ℚ (m -ℚ 1ℚ) *ℚ x) h ⟩
  (1ℚ +ℚ a) +ℚ (m -ℚ 1ℚ) *ℚ 1ℚ           ≡⟨ collect m a ⟩
  m +ℚ a ∎
  where
  open ≡-Reasoning
  open +-*-Solver
  expand : ∀ m θ a → (1ℚ +ℚ (m -ℚ 1ℚ) *ℚ θ) *ℚ (1ℚ +ℚ a) ≡ (1ℚ +ℚ a) +ℚ (m -ℚ 1ℚ) *ℚ (θ *ℚ (1ℚ +ℚ a))
  expand = solve 3 (λ m θ a → (con 1ℚ :+ (m :- con 1ℚ) :* θ) :* (con 1ℚ :+ a)
                              := (con 1ℚ :+ a) :+ (m :- con 1ℚ) :* (θ :* (con 1ℚ :+ a))) refl
  collect : ∀ m a → (1ℚ +ℚ a) +ℚ (m -ℚ 1ℚ) *ℚ 1ℚ ≡ m +ℚ a
  collect = solve 2 (λ m a → (con 1ℚ :+ a) :+ (m :- con 1ℚ) :* con 1ℚ := m :+ a) refl
