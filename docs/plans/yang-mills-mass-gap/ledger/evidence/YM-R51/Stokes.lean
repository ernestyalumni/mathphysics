import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

set_option autoImplicit false
noncomputable section
namespace YM.Independent.WilsonStrips
open Finset
open scoped BigOperators
variable {G : Type*} [Monoid G]

def walk (a : ℕ → G) : ℕ → G
  | 0 => 1
  | n+1 => walk a n*a n

variable (d : G → G → ℝ) (zero : ∀ x,d x x=0)
    (tri : ∀ x y z,d x z≤d x y+d y z)
    (left : ∀ x y z,d (z*x) (z*y)=d x y)
    (right : ∀ x y z,d (x*z) (y*z)=d x y)

def face (d : G → G → ℝ) (a v : ℕ → ℕ → G) (t x : ℕ) :=
  d (a t x*v (x+1) t) (v x t*a (t+1) x)

include zero tri left right

/-- Move a vertical edge across a row by successive elementary Wilson squares. -/
theorem row_move (a v : ℕ → ℕ → G) (t n : ℕ) :
    d (walk (a t) n*v n t) (v 0 t*walk (a (t+1)) n) ≤ ∑ x∈range n,face d a v t x := by
  induction n with
  | zero => simp [walk,zero]
  | succ n ih =>
    rw [sum_range_succ]
    calc
      _ ≤ d (walk (a t) (n+1)*v (n+1) t) (walk (a t) n*(v n t*a (t+1) n))+
          d (walk (a t) n*(v n t*a (t+1) n)) (v 0 t*walk (a (t+1)) (n+1)) := tri .. 
      _ = face d a v t n+d (walk (a t) n*v n t) (v 0 t*walk (a (t+1)) n) := by
        simp only [walk,mul_assoc,left,face]
        rw [←mul_assoc,←mul_assoc,right]
      _ ≤ _ := by linarith

/-- Compare the two increasing boundary paths of any lattice rectangle.
The upper bound is the sum of the chordal plaquette errors over its area. -/
theorem rectangle_move (a v : ℕ → ℕ → G) (width height : ℕ) :
    d (walk (a 0) width*walk (v width) height) (walk (v 0) height*walk (a height) width) ≤
      ∑ t∈range height,∑ x∈range width,face d a v t x := by
  induction height with
  | zero => simp [walk,zero]
  | succ h ih =>
    rw [sum_range_succ]
    calc
      _ ≤ d (walk (a 0) width*walk (v width) (h+1))
          ((walk (v 0) h*walk (a h) width)*v width h) +
        d ((walk (v 0) h*walk (a h) width)*v width h)
          (walk (v 0) (h+1)*walk (a (h+1)) width) := tri ..
      _ = d (walk (a 0) width*walk (v width) h) (walk (v 0) h*walk (a h) width) +
        d (walk (a h) width*v width h) (v 0 h*walk (a (h+1)) width) := by
          dsimp only [walk]
          rw [←mul_assoc,right,mul_assoc,mul_assoc,left]
      _ ≤ _ := add_le_add ih (row_move d zero tri left right a v h width)

#print axioms row_move
#print axioms rectangle_move
end YM.Independent.WilsonStrips
end
