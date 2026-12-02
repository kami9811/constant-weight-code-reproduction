import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Finset.Powerset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! Deficit budget for a binary constant-weight incidence matrix.
Each column is represented by its subset of the M labelled rows.
Pairs of rows are unordered two-element subsets. -/
namespace ConstantWeight
open Finset
variable {M n : ℕ}

def pairs (M : ℕ) := (univ : Finset (Fin M)).powersetCard 2

def overlap (col : Fin n → Finset (Fin M)) (p : Finset (Fin M)) : ℕ :=
  ∑ j, if p ⊆ col j then 1 else 0

def deficit (s : ℕ) (col : Fin n → Finset (Fin M)) : ℕ :=
  ∑ p ∈ pairs M, (s - overlap col p)

theorem pair_count (col : Fin n → Finset (Fin M)) :
    ∑ p ∈ pairs M, overlap col p = ∑ j, (col j).card.choose 2 := by
  unfold overlap
  rw [sum_comm]
  apply sum_congr rfl
  intro j _
  have hf : (pairs M).filter (· ⊆ col j) = (col j).powersetCard 2 := by
    ext p
    simp [pairs, and_comm]
  simpa using congrArg Finset.card hf

theorem incidence_count (col : Fin n → Finset (Fin M)) (w : ℕ)
    (weight : ∀ i, (∑ j, if i ∈ col j then 1 else 0) = w) :
    ∑ j, (col j).card = M*w := by
  calc
    _ = ∑ j, ∑ i : Fin M, if i ∈ col j then 1 else 0 := by simp
    _ = ∑ i : Fin M, ∑ j, if i ∈ col j then 1 else 0 := sum_comm
    _ = _ := by simp [weight]

private theorem twice_choose (c : ℕ) :
    2 * (c.choose 2 : ℚ) = (c:ℚ)*(c-1) := by
  cases c with
  | zero => norm_num
  | succ k =>
    have h := Nat.add_one_mul_choose_eq k 1
    simp only [Nat.choose_one_right] at h
    have h' : ((k:ℚ)+1)*k = ((k+1).choose 2 : ℚ)*2 := by exact_mod_cast h
    push_cast
    linarith

/-- Budget after subtracting the balanced column contribution. For
a=floor(Mw/n), r=Mw-na columns in the balanced profile have load a+1. -/
def budget (M n w s a : ℕ) : ℚ :=
  (s:ℚ) * M.choose 2 - n * (a.choose 2 : ℚ) - a * ((M:ℚ)*w - n*a)

/-- The column penalty is an integer-valued quadratic on signed deviations. -/
def penalty (c a : ℕ) : ℚ := ((c:ℚ)-a)*(c-a-1)/2

theorem budget_identity (col : Fin n → Finset (Fin M)) (w s a : ℕ)
    (weight : ∀ i, (∑ j, if i ∈ col j then 1 else 0) = w)
    (cap : ∀ p ∈ pairs M, overlap col p ≤ s) :
    (deficit s col : ℚ) + ∑ j, penalty (col j).card a = budget M n w s a := by
  have tot := incidence_count col w weight
  have occ := pair_count col
  have hd : deficit s col + ∑ j, (col j).card.choose 2 = s*M.choose 2 := by
    rw [← occ,deficit,← sum_add_distrib]
    calc
      _ = ∑ _p ∈ pairs M, s := sum_congr rfl (fun p hp => Nat.sub_add_cancel (cap p hp))
      _ = _ := by simp [pairs,mul_comm]
  have hq : (deficit s col : ℚ) + ∑ j, ((col j).card.choose 2 : ℚ) =
      (s:ℚ)*M.choose 2 := by exact_mod_cast hd
  have ht : (∑ j, ((col j).card : ℚ)) = (M:ℚ)*w := by exact_mod_cast tot
  have expand (c : ℕ) : penalty c a = (c.choose 2 : ℚ) - (a:ℚ)*c +
      ((a:ℚ)*a - a.choose 2) := by
    unfold penalty
    nlinarith only [twice_choose c, twice_choose a]
  simp_rw [expand]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ht]
  simp only [sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul]
  unfold budget
  linarith

theorem deficit_le_budget (col : Fin n → Finset (Fin M)) (w s a : ℕ)
    (weight : ∀ i, (∑ j, if i ∈ col j then 1 else 0) = w)
    (cap : ∀ p ∈ pairs M, overlap col p ≤ s) : (deficit s col : ℚ) ≤ budget M n w s a := by
  rw [← budget_identity col w s a weight cap]
  apply le_add_of_nonneg_right
  apply sum_nonneg
  intro j _
  unfold penalty
  by_cases h : (col j).card ≤ a
  · have h' : ((col j).card : ℚ) ≤ a := by exact_mod_cast h
    exact div_nonneg (mul_nonneg_of_nonpos_of_nonpos (by linarith) (by linarith)) (by norm_num)
  · have h' : (a:ℚ)+1 ≤ (col j).card := by exact_mod_cast (by omega : a+1 ≤ (col j).card)
    exact div_nonneg (mul_nonneg (by linarith) (by linarith)) (by norm_num)

/-- Balanced-column budgets in the three nonexistence tests, in order of increasing length. -/
theorem paper_budgets : budget 20 27 12 5 8 = 2 ∧ budget 29 29 11 4 11 = 29 ∧
    budget 26 32 13 5 10 = 5 := by
  norm_num [budget, Nat.choose_two_right]

#print axioms paper_budgets
#print axioms budget_identity
#print axioms deficit_le_budget
end ConstantWeight
