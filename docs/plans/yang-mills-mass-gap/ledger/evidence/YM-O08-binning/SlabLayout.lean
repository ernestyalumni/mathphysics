import YM.Slice.Tour

set_option autoImplicit false
noncomputable section
namespace YM.BinningReview
open Function MeasureTheory YM.TimeKernel
open scoped BigOperators Topology

variable {b k : ℕ} {X U : Type*}

/-- A rectangular strip has its own temporal period, independent of its spatial state space. -/
abbrev Fields (b k : ℕ) (X U : Type*) :=
  (Fin (b*(k+1)) → X) × (Fin (b*(k+1)) → U)
abbrev Interior (k : ℕ) (X U : Type*) := (Fin k → X) × (Fin (k+1) → U)
abbrev Arena (b k : ℕ) (X U : Type*) := (Fin b → X) × (Fin b → Interior k X U)

def atIndex (i : Fin b) (j : Fin (k+1)) : Fin (b*(k+1)) := finProdFinEquiv (i,j)

private lemma forward {m : ℕ} (p : Fin m) (hp : p.val+1<m) : (finRotate m p).val=p.val+1 := by
  cases m with
  | zero => exact Fin.elim0 p
  | succ m => exact congr_arg Fin.val (finRotate_of_lt (n:=m) (show p.val<m by omega))

private lemma wrap {m : ℕ} (p : Fin m) (hp : p.val+1=m) : (finRotate m p).val=0 := by
  cases m with
  | zero => exact Fin.elim0 p
  | succ m =>
    rw [show p=Fin.last m by apply Fin.ext; simp; omega, finRotate_last]
    rfl

private lemma index_interior (i : Fin b) (j : Fin k) :
    finRotate _ (atIndex i j.castSucc) = atIndex i j.succ := by
  have h := (atIndex i j.succ).isLt
  change j.val+1+(k+1)*i.val < b*(k+1) at h
  apply Fin.ext
  rw [forward _ (show (atIndex i j.castSucc).val+1<b*(k+1) by
    change j.val+(k+1)*i.val+1 < _; omega)]
  change j.val+(k+1)*i.val+1 = j.val+1+(k+1)*i.val
  omega

private lemma index_boundary (i : Fin b) :
    finRotate _ (atIndex i (Fin.last k)) = atIndex (finRotate _ i) (0 : Fin (k+1)) := by
  apply Fin.ext
  by_cases he : i.val+1=b
  · rw [wrap _ (show (atIndex i (Fin.last k)).val+1=b*(k+1) by
      change k+(k+1)*i.val+1=b*(k+1)
      exact (show k+(k+1)*i.val+1=(i.val+1)*(k+1) by ring).trans (congrArg (fun j => j*(k+1)) he))]
    change 0=0+(k+1)*(finRotate b i).val
    rw [wrap i he]; simp
  · have lt : i.val+1<b := by omega
    have h := Nat.mul_lt_mul_of_pos_right lt (Nat.zero_lt_succ k)
    rw [forward _ (show (atIndex i (Fin.last k)).val+1 < b*(k+1) by
      change k+(k+1)*i.val+1 < b*(k+1); exact lt_of_eq_of_lt (show k+(k+1)*i.val+1=(i.val+1)*(k+1) by ring) h)]
    change k+(k+1)*i.val+1=0+(k+1)*(finRotate b i).val
    rw [forward i lt]
    ring

def cut (p : Fields b k X U) : Arena b k X U :=
  (fun i => p.1 (atIndex i 0), fun i =>
    (fun j => p.1 (atIndex i j.succ), fun j => p.2 (atIndex i j)))

def join (q : Arena b k X U) : Fields b k X U :=
  (fun l => let p := finProdFinEquiv.symm l
            Fin.cons (α := fun _ => X) (q.1 p.1) (q.2 p.1).1 p.2,
   fun l => let p := finProdFinEquiv.symm l
            (q.2 p.1).2 p.2)

@[simp] lemma join_at (q : Arena b k X U) (i : Fin b) (j : Fin (k+1)) :
    (join q).1 (atIndex i j)=Fin.cons (α := fun _ => X) (q.1 i) (q.2 i).1 j := by simp only [join,atIndex,Equiv.symm_apply_apply]
@[simp] lemma thread_at (q : Arena b k X U) (i : Fin b) (j : Fin (k+1)) :
    (join q).2 (atIndex i j)=(q.2 i).2 j := by simp only [join,atIndex,Equiv.symm_apply_apply]

lemma cut_join (q : Arena b k X U) : cut (join q)=q := by
  apply Prod.ext
  · funext i; simp [cut]
  · funext i; apply Prod.ext <;> funext j <;> simp [cut]

lemma join_cut (p : Fields b k X U) : join (cut p)=p := by
  apply Prod.ext
  · funext l
    obtain ⟨⟨i,j⟩,rfl⟩ := finProdFinEquiv.surjective l
    change (join (cut p)).1 (atIndex i j)=_
    rw [join_at]
    refine Fin.cases ?_ (fun j => ?_) j <;> rfl
  · funext l
    obtain ⟨⟨i,j⟩,rfl⟩ := finProdFinEquiv.surjective l
    exact thread_at (cut p) i j

def slabFrame (w : X → X → U → ℂ) (x y : X) (a : Interior k X U) : ℂ :=
  ∏ j : Fin (k+1),w (packet a.1 x y j.castSucc) (packet a.1 x y j.succ) (a.2 j)

def ringFrame (w : X → X → U → ℂ) (p : Fields b k X U) : ℂ :=
  ∏ l,w (p.1 l) (p.1 (finRotate _ l)) (p.2 l)

theorem ring_join (w : X → X → U → ℂ) (q : Arena b k X U) :
    ringFrame w (join q) = ∏ i, slabFrame w (q.1 i) (q.1 (finRotate _ i)) (q.2 i) := by
  unfold ringFrame
  rw [←Equiv.prod_comp (finProdFinEquiv : Fin b × Fin (k+1) ≃ Fin (b*(k+1))),Fintype.prod_prod_type]
  apply Finset.prod_congr rfl
  intro i _
  apply Finset.prod_congr rfl
  intro j _
  change w ((join q).1 (atIndex i j)) ((join q).1 (finRotate _ (atIndex i j))) ((join q).2 (atIndex i j))=_
  rw [join_at,thread_at]
  unfold packet
  rw [Fin.snoc_castSucc]
  congr 1
  refine Fin.lastCases ?_ (fun j => ?_) j
  · rw [index_boundary,join_at,Fin.cons_zero,Fin.succ_last,Fin.snoc_last]
  · rw [index_interior,join_at,Fin.cons_succ,Fin.succ_castSucc,Fin.snoc_castSucc,Fin.cons_succ]

#print axioms join_cut
#print axioms ring_join
end YM.BinningReview
