import SectorPlane

/-! The complete ten-field R118 adapter, first for even/odd traces, then for
given periodic and twisted partitions with the physical center ratios. -/
set_option autoImplicit false
noncomputable section
namespace YMA08
open YMA07
open scoped Classical

private theorem flux_fields (E O : Box → ℝ) (D : PlaneData E O) (a b c d : ℕ) :
    let F := lifted (total E O)
    let V := lifted (twist E O)
    let r := flux E O a b c d
    0 ≤ r ∧ r ≤ (F a b c d-V a b c d)/2 ∧
      (r ≤ 1/100 → F a b c d-V a b c d ≤ 201/100*r) := by
  let x := rect a b c d
  by_cases hx : PositiveBox x
  · simpa [flux,lifted,extend,show PositiveBox (rect a b c d) from hx,total,twist,x] using ratio_bounds (D.even_pos x hx) (D.odd_pos x hx).le (D.twist_pos x hx)
  · simp [flux,lifted,extend,show ¬PositiveBox (rect a b c d) from hx]

theorem r118_from_sectors (E O : Box → ℝ) (D : PlaneData E O)
    (t3 : Along (total E O) 2) (t4 : Along (total E O) 3)
    (v3 : Along (twist E O) 2) (v4 : Along (twist E O) 3) :
    YMR118.Hyp (lifted (total E O)) (lifted (twist E O)) (flux E O) := by
  have tp : Positive (total E O) := fun x hx => add_pos (D.even_pos x hx) (D.odd_pos x hx)
  have vp : Positive (twist E O) := fun x hx => sub_pos.mpr (D.twist_pos x hx)
  refine ⟨?_,?_,?_,lifted_third _ vp v3,lifted_fourth _ vp v4,?_,?_,?_,?_,?_⟩
  · intro a b c d
    have h := flux_fields E O D a b c d
    linarith only [h.1,h.2.1]
  · intro a b c d; exact (lifted_third _ tp t3 a b d).nonneg c
  · intro a b c d; exact (lifted_fourth _ tp t4 a b c).nonneg d
  · intro a b c d; exact (flux_fields E O D a b c d).1
  · intro a b c d; exact (flux_fields E O D a b c d).2.1
  · intro a b c d; exact (flux_fields E O D a b c d).2.2
  · intro n c d sm; exact (sector_plane E O D n c d sm).1
  · intro n c d sm; exact (sector_plane E O D n c d sm).2

def evenPart (Z V : Box → ℝ) (x : Box) := (Z x+V x)/2
def oddPart  (Z V : Box → ℝ) (x : Box) := (Z x-V x)/2

def physicalFlux (Z V : Box → ℝ) (a b c d : ℕ) : ℝ :=
  extend (fun x => (Z x-V x)/(Z x+V x)) (rect a b c d)

/-- This targets R118's actual hypothesis record. The period and twist need
transverse positive transfer only. The projected sectors need positive
transfer only along the first axis, plus exchange of the plane axes. -/
theorem r118_hyp (Z V : Box → ℝ) (zp : Positive Z) (vp : Positive V)
    (odd : ∀ x, PositiveBox x → V x < Z x)
    (zs : Swap Z 1) (vs : Swap V 1)
    (evenT : Along (evenPart Z V) 0) (oddT : Along (oddPart Z V) 0)
    (z3 : Along Z 2) (z4 : Along Z 3) (v3 : Along V 2) (v4 : Along V 3) :
    YMR118.Hyp (lifted Z) (lifted V) (physicalFlux Z V) := by
  let E := evenPart Z V
  let O := oddPart Z V
  have epos : Positive E := fun x h => half_pos (add_pos (zp x h) (vp x h))
  have opos : Positive O := fun x h => half_pos (sub_pos.mpr (odd x h))
  have less (x : Box) (h : PositiveBox x) : O x < E x := by
    dsimp [O,E,oddPart,evenPart]
    linarith [vp x h]
  have et : Swap E 1 := by intro x h; simp only [E,evenPart,zs x h,vs x h]
  have ot : Swap O 1 := by intro x h; simp only [O,oddPart,zs x h,vs x h]
  have D : PlaneData E O := ⟨epos,opos,less,evenT,oddT,et,ot⟩
  have idZ : total E O = Z := by funext x; dsimp [total,E,O,evenPart,oddPart]; ring
  have idV : twist E O = V := by funext x; dsimp [twist,E,O,evenPart,oddPart]; ring
  have idR : flux E O = physicalFlux Z V := by
    funext a b c d
    unfold flux physicalFlux
    congr 1
    funext x
    dsimp [O,E,oddPart,evenPart]
    by_cases h : Z x+V x = 0
    · simp [h]
    · field_simp
  have ans := r118_from_sectors E O D (idZ ▸ z3) (idZ ▸ z4) (idV ▸ v3) (idV ▸ v4)
  rwa [idZ,idV,idR] at ans

#print axioms r118_from_sectors
#print axioms r118_hyp
end YMA08
end
