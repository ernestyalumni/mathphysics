import ZeroFaces
import FluxScalar
import TwoDirectionAt

/-! The plane theorem uses the logs of the even and odd electric flux
partitions. Their sum is the periodic partition, their difference the
twisted one. The center-sector hypotheses are stated on the actual functions. -/
set_option autoImplicit false
noncomputable section
namespace YMA08
open YMA07
open scoped Classical

def total (E O : Box → ℝ) (x : Box) : ℝ := E x+O x
def twist (E O : Box → ℝ) (x : Box) : ℝ := E x-O x
def flux (E O : Box → ℝ) (a b c d : ℕ) : ℝ := extend (fun x => O x/E x) (rect a b c d)
def plane (Z : Box → ℝ) (c d : ℕ) (a b : ℕ) : ℝ := lifted Z a b c d

theorem plane_transfer (Z : Box → ℝ) (zp : Positive Z) (T : Along Z 0) (swap : Swap Z 1)
    (c d : ℕ) : YMR107.TwoDir (plane Z c d) := by
  let F := plane Z c d
  have sym (a b : ℕ) : F a b=F b a := first_second Z swap a b c d
  have two (a b : ℕ) : YMR107.p2 F a b = YMR107.p1 F b a := by
    dsimp only [YMR107.p2,YMR107.p1]; rw [sym a b,sym a (2*b)]
  have one (a b : ℕ) := lifted_first Z zp T a b c d
  refine ⟨fun a b _ _ => sym a b,fun a b _ _ => (one a b).1,?_,fun a b _ _ => (one a b).2.2,?_⟩
  · intro a b _ _; rw [two]; exact (one b a).1
  · intro a b _ _; rw [two,two]; exact (one b a).2.2

private theorem lifted_pos (Z : Box → ℝ) {a b c d : ℕ} (h : PositiveBox (rect a b c d)) :
    lifted Z a b c d = Real.log (Z (rect a b c d)) := by simp [lifted,extend,h]

private theorem flux_pos (E O : Box → ℝ) {a b c d : ℕ} (h : PositiveBox (rect a b c d)) :
    flux E O a b c d = O (rect a b c d)/E (rect a b c d) := by simp [flux,extend,h]

/-- The two physical planes need the positive projected traces and exchange
of their two axes, with both sectors present. -/
structure PlaneData (E O : Box → ℝ) : Prop where
  even_pos : Positive E
  odd_pos : Positive O
  twist_pos : ∀ x, PositiveBox x → O x < E x
  even_axis : Along E 0
  odd_axis : Along O 0
  even_swap : Swap E 1
  odd_swap : Swap O 1

private theorem power_bound {x y : ℝ} (xp : 0 < x) (yp : 0 < y)
    (h : 0 ≤ 2*Real.log x-Real.log y) : y ≤ x^2 := by
  apply (Real.log_le_log_iff yp (sq_pos_of_pos xp)).mp
  rw [Real.log_pow]; push_cast; linarith

theorem sector_plane_pos (E O : Box → ℝ) (D : PlaneData E O) {n c d : ℕ}
    (hn : 0<n) (hc : 0<c) (hd : 0<d)
    (small : YMR118.p1 (lifted (total E O)) n (2*n) c d ≤ 1/200) :
    flux E O n (2*n) c d ≤ 1/300 ∧
    flux E O (2*n) (2*(2*n)) c d ≤ 102/100*(flux E O n (2*n) c d)^4 := by
  let X := rect n (2*n) c d
  let Y := rect (2*n) (2*n) c d
  let W := rect (2*n) (2*(2*n)) c d
  have nx : PositiveBox X := rect_pos.mpr ⟨hn,by omega,hc,hd⟩
  have ny : PositiveBox Y := rect_pos.mpr ⟨by omega,by omega,hc,hd⟩
  have nw : PositiveBox W := rect_pos.mpr ⟨by omega,by omega,hc,hd⟩
  let p := YMR118.p1 (lifted (total E O)) n (2*n) c d
  have pu : p = 2*Real.log (E X+O X)-Real.log (E Y+O Y) := by
    simp only [p,YMR118.p1,lifted_pos _ nx,lifted_pos _ ny,total,X,Y]
  have even := plane_transfer E D.even_pos D.even_axis D.even_swap c d
  have odd := plane_transfer O D.odd_pos D.odd_axis D.odd_swap c d
  have ne := even.nonneg1 n (2*n) hn (by omega)
  have no := odd.nonneg1 n (2*n) hn (by omega)
  simp only [YMR107.p1,plane,lifted_pos _ nx,lifted_pos _ ny] at ne no
  have h := sector_seed (D.even_pos X nx) (D.odd_pos X nx) (D.twist_pos X nx) (D.even_pos Y ny)
    (D.odd_pos Y ny) (power_bound (D.even_pos X nx) (D.even_pos Y ny) ne)
    (power_bound (D.odd_pos X nx) (D.odd_pos Y ny) no) (pu ▸ small)
  rw [flux_pos _ _ nx,flux_pos _ _ nw]
  refine ⟨h.1,?_⟩
  let F0 := plane E c d
  let F1 := plane O c d
  have charge : YMR107.kappa F0 n ≤ 2*(p/2) := by
    rw [pu]; simp only [F0,plane,YMR107.kappa,YMR107.p1,lifted_pos _ nx,lifted_pos _ ny]
    linarith only [h.2]
  have sp : p ≤ 1/200 := small
  have step := YMR107.area_law_seed F0 F1 even odd n hn (p/2) (F0 n (2*n)-F1 n (2*n))
    (by linarith) charge le_rfl 1
  norm_num only [pow_one,show 1+1=2 by decide,show (2:ℕ)^2=4 by decide] at step
  rw [show 4*n=2*(2*n) by ring] at step
  simp only [F0,F1,plane,lifted_pos _ nx,lifted_pos _ nw] at step
  have rx : 0 < O X/E X := div_pos (D.odd_pos X nx) (D.even_pos X nx)
  have rw' : 0 < O W/E W := div_pos (D.odd_pos W nw) (D.even_pos W nw)
  have logstep : Real.log (O W/E W) ≤ 4*Real.log (O X/E X) + (68/25)*p := by
    rw [Real.log_div (D.odd_pos W nw).ne' (D.even_pos W nw).ne',
        Real.log_div (D.odd_pos X nx).ne' (D.even_pos X nx).ne']
    linarith only [step]
  have ew := Real.exp_le_exp.mpr logstep
  rw [Real.exp_log rw', Real.exp_add,
    show (4:ℝ)*Real.log (O X/E X)=Real.log ((O X/E X)^4) by rw [Real.log_pow]; norm_num,
    Real.exp_log (pow_pos rx _)] at ew
  have ec := exp_small (by linarith : 68/25*p ≤ 17/1250) (by norm_num)
  calc
    O W/E W ≤ (O X/E X)^4*Real.exp (68/25*p) := ew
    _ ≤ (O X/E X)^4*(102/100) := mul_le_mul_of_nonneg_left (ec.trans (by norm_num)) (by positivity)
    _ = _ := by ring

theorem sector_plane (E O : Box → ℝ) (D : PlaneData E O) (n c d : ℕ)
    (h : YMR118.p1 (lifted (total E O)) n (2*n) c d ≤ 1/200) :
    flux E O n (2*n) c d ≤ 1/300 ∧ flux E O (2*n) (2*(2*n)) c d ≤ 102/100*(flux E O n (2*n) c d)^4 := by
  by_cases pos : 0<n ∧ 0<c ∧ 0<d
  · exact sector_plane_pos E O D pos.1 pos.2.1 pos.2.2 h
  · have x : ¬ PositiveBox (rect n (2*n) c d) := by rw [rect_pos]; omega
    have w : ¬ PositiveBox (rect (2*n) (2*(2*n)) c d) := by rw [rect_pos]; omega
    norm_num [flux,extend,x,w]

#print axioms plane_transfer
#print axioms sector_plane
end YMA08
end
