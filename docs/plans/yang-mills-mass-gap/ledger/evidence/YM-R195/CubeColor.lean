import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 2200000

noncomputable section
namespace YMR195

abbrev Vertex := Bool × Bool × Bool × Bool
inductive Axis | one | two | three | four deriving DecidableEq
open Axis

instance : Fintype Axis := ⟨{one, two, three, four}, by intro i; cases i <;> simp⟩

/-- Equal on the pair of vertices of each selected edge. -/
def color : Vertex → Axis
  | (false,false,false,false) | (true,false,false,false)
  | (false,true,true,true) | (true,true,true,true) => one
  | (false,false,true,false) | (false,true,true,false)
  | (true,false,false,true) | (true,true,false,true) => two
  | (false,false,false,true) | (false,false,true,true)
  | (true,true,false,false) | (true,true,true,false) => three
  | _ => four

def flipBit (v : Vertex) (i : Axis) : Vertex :=
  let (a,b,c,d) := v
  match i with
  | one => (!a,b,c,d)
  | two => (a,!b,c,d)
  | three => (a,b,!c,d)
  | four => (a,b,c,!d)

def paint (v : Vertex) (i : Axis) : ℕ := if color v = i then 1 else 0

def countFace (v : Vertex) (i j : Axis) : ℕ :=
  paint v i + paint v j + paint (flipBit v i) j + paint (flipBit v j) i

theorem consistent : ∀ v : Vertex, ∀ i : Axis, paint (flipBit v i) i = paint v i := by
  decide +kernel

theorem one_per_face : ∀ v : Vertex, ∀ i j : Axis, i ≠ j → countFace v i j = 1 := by
  decide +kernel

theorem one_per_vertex : ∀ v : Vertex,
    paint v one + paint v two + paint v three + paint v four = 1 := by
  decide +kernel

#print axioms consistent
#print axioms one_per_face
#print axioms one_per_vertex

end YMR195
end
