import FullLinkSlices

set_option autoImplicit false
set_option synthInstance.maxHeartbeats 100000
set_option maxHeartbeats 500000
noncomputable section
namespace YM.BinningReview.Winding
open Function Set MeasureTheory Lattice Slice
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius
variable {G : Gauge} {a : Axis} {n : Side}

/-- A line is based at coordinate zero along the measured direction; every
assignment of the other two transverse coordinates selects one such line. -/
abbrev Base (d : Flat a) (n : Side) := {j : Flat a // j ≠ d} → Per n

def site (d : Flat a) (u : Base d n) (m : ℕ) : Row a n :=
  fun j => if h : j=d then (m : Per n) else u ⟨j,h⟩

theorem site_next (d : Flat a) (u : Base d n) (m : ℕ) :
    site d u (m+1)=forward a (site d u m) d := by
  funext j
  by_cases h : j=d
  · subst j; simp [site,forward]
  · simp [site,forward,h]

/-- Start at the identity and append each positive spatial link on the right. -/
def walk (X : Leaf G a n) (d : Flat a) (u : Base d n) : ℕ → G.El
  | 0 => 1
  | m+1 => walk X d u m * X (site d u m,d)

def halfTrace (x : G.El) := (G.mat x).trace.re / 2

def total (d : Flat a) (X : Leaf G a n) : ℝ :=
  ∑ u : Base d n, halfTrace (walk X d u n.val)

theorem walk_cont (d : Flat a) (u : Base d n) (m : ℕ) :
    Continuous (fun X : Leaf G a n => walk X d u m) := by
  induction m with
  | zero => exact continuous_const
  | succ m ih => exact ih.mul (continuous_apply _)

theorem total_cont (d : Flat a) : Continuous (total (G:=G) (n:=n) d) := by
  apply continuous_finsetSum
  intro u _
  have h : Continuous (fun x : G.El => halfTrace x) := by
    unfold halfTrace Matrix.trace; fun_prop
  exact h.comp (walk_cont d u n.val)

def tied (X : Leaf G a n) := ∃ d : Flat a,total d X=0
def bits (X : Leaf G a n) (d : Flat a) : Bool := if total d X<0 then true else false

/-- None is the ninth bin. It includes every configuration with an exactly zero total. -/
def outcome (X : Leaf G a n) : Option (Flat a → Bool) := if tied X then none else some (bits X)

def bin (v : Option (Flat a → Bool)) : Set (Leaf G a n) := outcome ⁻¹' {v}

private theorem tied_measurable : MeasurableSet {X : Leaf G a n | tied X} := by
  have eq : {X : Leaf G a n | tied X} = ⋃ d : Flat a,{X | total d X=0} := by
    ext X; simp [tied]
  rw [eq]
  exact MeasurableSet.iUnion fun d => (isClosed_eq (total_cont d) continuous_const).measurableSet

theorem bin_measurable (v : Option (Flat a → Bool)) : MeasurableSet (bin (G:=G) (n:=n) v) := by
  letI : MeasurableSpace (Option (Flat a → Bool)) := ⊤
  have mb : Measurable (bits (G:=G) (a:=a) (n:=n)) := by
    apply measurable_pi_lambda
    intro d
    exact Measurable.ite ((isOpen_lt (total_cont d) continuous_const).measurableSet)
      measurable_const measurable_const
  have hm : Measurable (outcome (G:=G) (a:=a) (n:=n)) :=
    Measurable.ite tied_measurable measurable_const ((measurable_of_countable some).comp mb)
  exact hm (show @MeasurableSet _ ⊤ {v} from trivial)

theorem bins_disjoint : Pairwise (Disjoint on (bin (G:=G) (a:=a) (n:=n))) := by
  intro v w hv
  exact (Set.disjoint_singleton.mpr hv).preimage outcome

theorem bins_cover : (⋃ v,bin (G:=G) (a:=a) (n:=n) v)=Set.univ := by
  ext X; simp [bin]

/-- The center factor acts only on links in its direction whose initial site lies on plane zero. -/
def flip (z : G.El) (d : Flat a) (X : Leaf G a n) : Leaf G a n :=
  fun e => if e.2=d ∧ e.1 d=0 then z*X e else X e

private theorem walk_other (z : G.El) (d j : Flat a) (ne : j≠d) (X : Leaf G a n)
    (u : Base j n) (m : ℕ) : walk (flip z d X) j u m=walk X j u m := by
  induction m with
  | zero => rfl
  | succ m ih => simp only [walk,ih,flip,ne,false_and,if_false]

private theorem walk_hit (z : G.El) (d : Flat a) (X : Leaf G a n) (u : Base d n) (m : ℕ)
    (h : m+1≤n.val) : walk (flip z d X) d u (m+1) = z*walk X d u (m+1) := by
  induction m with
  | zero => simp [walk,flip,site]
  | succ m ih =>
    have nz : ((m+1 : ℕ) : Per n) ≠ 0 := by
      intro eq
      have hh := congrArg ZMod.val eq
      rw [ZMod.val_natCast_of_lt (by omega),ZMod.val_zero] at hh
      omega
    change walk (flip z d X) d u (m+1) * flip z d X (site d u (m+1),d) =
      z * (walk X d u (m+1) * X (site d u (m+1),d))
    rw [ih (by omega)]
    have off : site d u (m+1) d ≠ 0 := by
      unfold site; rw [dif_pos rfl]; exact nz
    simp [flip,off,mul_assoc]

theorem total_flip (z : G.El) (hz : G.mat z = -(1 : G.Mat)) (d j : Flat a) (X : Leaf G a n) :
    total j (flip z d X) = if j=d then -(total j X) else total j X := by
  by_cases eq : j=d
  · subst j
    rw [if_pos rfl]
    unfold total
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl
    intro u _
    have he : n.val-1+1=n.val := Nat.sub_add_cancel n.property
    have hw := walk_hit z d X u (n.val-1) he.le
    rw [he] at hw
    simp [halfTrace,hw,hz,neg_div]
  · simp only [if_neg eq,total,walk_other z d j eq]

theorem bit_flip (z : G.El) (hz : G.mat z = -(1 : G.Mat)) (d : Flat a) (X : Leaf G a n)
    (h : ¬tied X) (j : Flat a) :
    bits (flip z d X) j = if j=d then !(bits X j) else bits X j := by
  have ne : total j X ≠ 0 := fun eq => h ⟨j,eq⟩
  by_cases jd : j=d
  · subst j
    rcases lt_or_gt_of_ne ne with hn|hp
    · simp [bits,total_flip z hz,hn,not_lt_of_ge hn.le]
    · simp [bits,total_flip z hz,hp,not_lt_of_ge hp.le]
  · simp [bits,total_flip z hz,jd]


theorem outcome_flip (z : G.El) (hz : G.mat z = -(1 : G.Mat)) (d : Flat a) (X : Leaf G a n) :
    outcome (flip z d X) = (outcome X).map (fun pattern j => if j=d then !(pattern j) else pattern j) := by
  have same : tied (flip z d X) ↔ tied X := by
    apply exists_congr
    intro j
    by_cases eq : j=d <;> simp [total_flip z hz,eq]
  by_cases h : tied X
  · simp [outcome,h,same]
  · simp only [outcome,same,h,if_false,Option.map_some,Option.some.injEq]
    exact funext (bit_flip z hz d X h)

theorem bin_count (a : Axis) : Fintype.card (Option (Flat a → Bool))=9 := by
  have c := Fintype.card_congr (Equiv.optionSubtypeNe a)
  have f : Fintype.card (Flat a)=3 := by
    change Fintype.card (Option (Flat a))=Fintype.card (Fin 4) at c
    rw [Fintype.card_fin,Fintype.card_option] at c
    omega
  rw [Fintype.card_option,Fintype.card_fun,Fintype.card_bool,f]
  decide

theorem full_winding_bin_mass (a : Axis) (β : ℝ) (k : ℕ) (v w : Option (Flat a → Bool)) :
    (∫ U : GraphWilson.FullField (r49Dims a k) G,
      ((((bin v) ×ˢ (bin w)).indicator (fun _ => (1:ℝ)) (r49Slices a k U):ℝ):ℂ) *
      ((Real.exp (-β*GraphWilson.spaceEnergy U):ℝ):ℂ) ∂GraphWilson.fullLaw (r49Dims a k) G).re =
      CompactCenter.mass ((trans (r49Space k) G a).restrict (bin v))
        ((trans (r49Space k) G a).restrict (bin w)) (slab a β k) :=
  r49_full_bin_mass a β k (bin v) (bin w) (bin_measurable v) (bin_measurable w)

#print axioms site_next
#print axioms outcome_flip
#print axioms bin_count
#print axioms full_winding_bin_mass

#print axioms walk_cont
#print axioms total_cont
#print axioms bin_measurable
#print axioms bins_disjoint
#print axioms bins_cover
#print axioms total_flip
#print axioms bit_flip
end YM.BinningReview.Winding
