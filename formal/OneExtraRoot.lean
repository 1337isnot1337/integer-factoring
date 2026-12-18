/-
SPDX-License-Identifier: Apache-2.0

One extra level of positive roots suffices to generate the two-primary part.
The arithmetic root engine and its complexity are not assumed to be constructed.
Contributed by Sasha Kolpakov with substantial OpenAI Codex assistance.
-/
module

public import Mathlib.Algebra.Group.Subgroup.Basic
public import Mathlib.GroupTheory.QuotientGroup.Basic
public import Mathlib.Data.Fintype.Card

@[expose] public section

namespace Factoring.OneExtraRoot

variable {G : Type*} [CommGroup G]

/-- Products of an element of H and an arbitrary square. -/
def squareCover (H : Subgroup G) : Subgroup G where
  carrier := {x | ∃ h ∈ H, ∃ z : G, x = h * z ^ 2}
  one_mem' := ⟨1, H.one_mem, 1, by simp⟩
  mul_mem' := by
    rintro a b ⟨h, hh, z, rfl⟩ ⟨k, hk, w, rfl⟩
    refine ⟨h * k, H.mul_mem hh hk, z * w, ?_⟩
    rw [mul_pow]
    ac_rfl
  inv_mem' := by
    rintro a ⟨h, hh, z, rfl⟩
    exact ⟨h⁻¹, H.inv_mem hh, z⁻¹, by simp [mul_inv_rev, mul_comm]⟩

/-- A square cover can be iterated without requiring compatible chosen roots. -/
theorem iterated_cover (H : Subgroup G) (hc : squareCover H = ⊤) (x : G) :
    ∀ k : ℕ, ∃ h ∈ H, ∃ z : G, x = h * z ^ (2 ^ k) := by
  intro k
  induction k with
  | zero => exact ⟨1, H.one_mem, x, by simp⟩
  | succ k ih =>
    obtain ⟨h, hh, z, hz⟩ := ih
    have hzmem : z ∈ squareCover H := by rw [hc]; trivial
    obtain ⟨a, ha, y, hy⟩ := hzmem
    refine ⟨h * a ^ (2 ^ k), H.mul_mem hh (H.pow_mem ha _), y, ?_⟩
    rw [hz, hy, mul_pow, Nat.pow_succ, mul_assoc]
    congr 2
    rw [← pow_mul, Nat.mul_comm 2]

/-- A subgroup killed by 2^L and spanning modulo squares is the entire two-part.
The ambient bounded-exponent hypothesis replaces any group-order bound. -/
theorem equals_two_primary (H : Subgroup G) (L : ℕ)
    (hbounded : ∀ x : G, (∃ k : ℕ, x ^ (2 ^ k) = 1) → x ^ (2 ^ L) = 1)
    (hkill : ∀ h ∈ H, h ^ (2 ^ L) = 1)
    (hcover : squareCover H = ⊤) (x : G) :
    x ∈ H ↔ ∃ k : ℕ, x ^ (2 ^ k) = 1 := by
  constructor
  · intro hx
    exact ⟨L, hkill x hx⟩
  · intro hx
    obtain ⟨h, hh, z, heq⟩ := iterated_cover H hcover x L
    have hxp := hbounded x hx
    have hzp : z ^ (2 ^ (L + L)) = 1 := by
      rw [heq, mul_pow, hkill h hh, one_mul, ← pow_mul, ← Nat.pow_add] at hxp
      exact hxp
    have hz := hbounded z ⟨L + L, hzp⟩
    simpa [heq, hz] using hh

/-- The certificate identity places each corrected input in the bounded two-part. -/
theorem corrected_killed (g z : G) (L : ℕ)
    (hroot : z ^ (2 ^ (L + 1)) = g ^ (2 ^ L)) :
    (g / z ^ 2) ^ (2 ^ L) = 1 := by
  rw [div_pow, ← pow_mul]
  have hexp : 2 * 2 ^ L = 2 ^ (L + 1) := by
    rw [Nat.pow_succ, Nat.mul_comm]
  simp only [hexp, hroot, div_self']

/-- Full generators are unnecessary: their images need only span modulo squares.
Every valid choice of the positive roots gives generators of the whole two-part. -/
theorem corrected_generate_two_primary {ι : Type*} (g z : ι → G) (L : ℕ)
    (hbounded : ∀ x : G, (∃ k : ℕ, x ^ (2 ^ k) = 1) → x ^ (2 ^ L) = 1)
    (hspan : Subgroup.closure
      (Set.range g ∪ Set.range (fun x : G => x ^ 2)) = ⊤)
    (hroot : ∀ i, z i ^ (2 ^ (L + 1)) = g i ^ (2 ^ L)) (x : G) :
    x ∈ Subgroup.closure (Set.range (fun i => g i / z i ^ 2)) ↔
      ∃ k : ℕ, x ^ (2 ^ k) = 1 := by
  let H := Subgroup.closure (Set.range (fun i => g i / z i ^ 2))
  have hkill : ∀ h ∈ H, h ^ (2 ^ L) = 1 := by
    let K : Subgroup G :=
      { carrier := {a | a ^ (2 ^ L) = 1}
        one_mem' := by simp
        mul_mem' := by intro a b ha hb; simp_all only [Set.mem_ofPred_eq, mul_pow, mul_one]
        inv_mem' := by intro a ha; simp_all only [Set.mem_ofPred_eq, inv_pow, inv_one] }
    have hle : H ≤ K := by
      apply (Subgroup.closure_le _).mpr
      rintro a ⟨i, rfl⟩
      exact corrected_killed (g i) (z i) L (hroot i)
    exact fun h hh => hle hh
  have hcover : squareCover H = ⊤ := by
    apply top_unique
    rw [← hspan]
    apply (Subgroup.closure_le _).mpr
    rintro a (⟨i, rfl⟩ | ⟨y, rfl⟩)
    · refine ⟨g i / z i ^ 2, Subgroup.subset_closure ⟨i, rfl⟩, z i, ?_⟩
      simp
    · exact ⟨1, H.one_mem, y, by simp⟩
  exact equals_two_primary H L hbounded hkill hcover x

/-- A finite square-covered quotient has no nontrivial two-primary element. -/
theorem equals_two_primary_of_finite [Finite G] (H : Subgroup G) (L : ℕ)
    (hkill : ∀ h ∈ H, h ^ (2 ^ L) = 1)
    (hcover : squareCover H = ⊤) (x : G) :
    x ∈ H ↔ ∃ k : ℕ, x ^ (2 ^ k) = 1 := by
  let : Finite (G ⧸ H) := Finite.of_surjective _ (QuotientGroup.mk'_surjective H)
  have hsurj : Function.Surjective (fun q : G ⧸ H => q ^ 2) := by
    intro q
    obtain ⟨a, rfl⟩ := QuotientGroup.mk'_surjective H q
    have hamem : a ∈ squareCover H := by rw [hcover]; trivial
    obtain ⟨h, hh, z, haz⟩ := hamem
    refine ⟨QuotientGroup.mk' H z, ?_⟩
    rw [haz, map_mul, map_pow,
      show QuotientGroup.mk' H h = 1 from (QuotientGroup.eq_one_iff h).mpr hh,
      one_mul]
  have hinj : Function.Injective (fun q : G ⧸ H => q ^ 2) :=
    Finite.injective_iff_surjective.mpr hsurj
  have hpow : ∀ k : ℕ, ∀ q : G ⧸ H, q ^ (2 ^ k) = 1 → q = 1 := by
    intro k
    induction k with
    | zero => intro q hq; simpa using hq
    | succ k ih =>
      intro q hq
      apply ih q
      apply hinj
      simpa [Nat.pow_succ, pow_mul] using hq
  constructor
  · exact fun hx => ⟨L, hkill x hx⟩
  · rintro ⟨k, hx⟩
    apply (QuotientGroup.eq_one_iff x).mp
    apply hpow k
    change (QuotientGroup.mk' H x) ^ (2 ^ k) = 1
    rw [← map_pow, hx, map_one]

/-- In a finite ambient group valid certificates and spanning suffice;
no exponent bound is needed for the conditional generation conclusion. -/
theorem corrected_generate_two_primary_finite [Finite G] {ι : Type*}
    (g z : ι → G) (L : ℕ)
    (hspan : Subgroup.closure
      (Set.range g ∪ Set.range (fun x : G => x ^ 2)) = ⊤)
    (hroot : ∀ i, z i ^ (2 ^ (L + 1)) = g i ^ (2 ^ L)) (x : G) :
    x ∈ Subgroup.closure (Set.range (fun i => g i / z i ^ 2)) ↔
      ∃ k : ℕ, x ^ (2 ^ k) = 1 := by
  let H := Subgroup.closure (Set.range (fun i => g i / z i ^ 2))
  have hkill : ∀ h ∈ H, h ^ (2 ^ L) = 1 := by
    let K : Subgroup G :=
      { carrier := {a | a ^ (2 ^ L) = 1}
        one_mem' := by simp
        mul_mem' := by intro a b ha hb; simp_all only [Set.mem_ofPred_eq, mul_pow, mul_one]
        inv_mem' := by intro a ha; simp_all only [Set.mem_ofPred_eq, inv_pow, inv_one] }
    have hle : H ≤ K := by
      apply (Subgroup.closure_le _).mpr
      rintro a ⟨i, rfl⟩
      exact corrected_killed (g i) (z i) L (hroot i)
    exact fun h hh => hle hh
  have hcover : squareCover H = ⊤ := by
    apply top_unique
    rw [← hspan]
    apply (Subgroup.closure_le _).mpr
    rintro a (⟨i, rfl⟩ | ⟨y, rfl⟩)
    · refine ⟨g i / z i ^ 2, Subgroup.subset_closure ⟨i, rfl⟩, z i, ?_⟩
      simp
    · exact ⟨1, H.one_mem, y, by simp⟩
  exact equals_two_primary_of_finite H L hkill hcover x

end Factoring.OneExtraRoot

#print axioms Factoring.OneExtraRoot.corrected_generate_two_primary
#print axioms Factoring.OneExtraRoot.corrected_generate_two_primary_finite
