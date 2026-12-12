import SphereTensors

set_option autoImplicit false
set_option maxHeartbeats 2200000

noncomputable section
namespace YMR195

def comb (p q r : ℝ) (a b c : Vec) : Vec :=
  ⟨p*a.x+q*b.x+r*c.x, p*a.y+q*b.y+r*c.y, p*a.z+q*b.z+r*c.z⟩

def cross (a b : Vec) : Vec :=
  ⟨a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x⟩

def vel (a b c : Vec) := comb 1 1 1 a b c
def diff (a c : Vec) := comb 1 0 (-1) a a c
def bend (a b c : Vec) := comb 1 (-2) 1 a b c

theorem velocityCross (a b c : Vec) :
    comb 2 2 2 (cross a b) (cross a c) (cross b c) =
    comb (4/3) (1/3) 0 (cross (vel a b c) (diff c a))
                        (cross (bend a b c) (diff a c)) a := by
  simp only [bend, vel, diff, comb, cross, Vec.mk.injEq]
  constructor
  · ring
  constructor <;> ring

theorem velocityEnergy (a b c : Vec) :
    n2 a + n2 b + n2 c = n2 (vel a b c)/3 + n2 (diff a c)/2 + n2 (bend a b c)/6 := by
  simp only [n2, ip, vel, diff, bend, comb]
  ring

theorem junctions (a b c : Vec) :
    (n2 (diff a c) + n2 (bend a b c))/2 = n2 (diff a b) + n2 (diff b c) := by
  simp only [n2, ip, diff, bend, comb]
  ring

theorem kappaRange (k z : ℝ) (hz : z^2 ≤ k*(10-k)) :
    0 ≤ k ∧ k ≤ 10 ∧ z^2 ≤ 25 := by
  constructor
  · nlinarith [sq_nonneg z, sq_nonneg k]
  constructor
  · nlinarith [sq_nonneg z, sq_nonneg (k-10)]
  · nlinarith [sq_nonneg (k-5)]

theorem factorWeight (k z r c : ℝ) (hk : 0 < k) (hc : k = 6-c)
    (hr : z^2 = r^2 - c^2) :
    (36 - r^2) / k - c = 6 - z^2/k := by
  field_simp
  rw [hr, hc]
  ring

theorem youngRoute (k z u v : ℝ) (hk : 0 < k) :
    (6 - z^2/k)*u^2 + 4/3*z*u*v ≤ 6*u^2 + 4*k/9*v^2 := by
  field_simp
  linarith only [sq_nonneg (3*z*u - 2*k*v)]

theorem determinant (k z : ℝ) (hz : z^2 ≤ k*(10-k)) :
    27/25 ≤ 36*(31/5 - 4*k/9)/5 - z^2 := by
  linarith only [hz, sq_nonneg (k - 33/5)]

theorem cornerGain (k z v d : ℝ) (hz : z^2 ≤ k*(10-k)) :
    14/5*(v^2 + d^2) ≤ (9 - 4*k/9)*v^2 + 3*d^2 - z/3*d*v := by
  linarith only [mul_le_mul_of_nonneg_right (determinant k z hz) (sq_nonneg v),
    sq_nonneg (6*d - 5*z*v), sq_nonneg v]

theorem bracketNonneg (u v d E P : ℝ)
    (he : E = u^2/3 + v^2/2 + d^2/6) (hp : 2*P = v^2 + d^2) :
    0 ≤ 18*E - 28/5*P := by
  linarith only [he, hp, sq_nonneg u, sq_nonneg v, sq_nonneg d]

/-- J is a route contribution after weighted Cauchy on the six velocities.
The two branches separate the nonpositive case at the maximum. -/
theorem routeUpper (u v d E P J k z : ℝ)
    (he : E = u^2/3 + v^2/2 + d^2/6) (hp : 2*P = v^2 + d^2)
    (hz : z^2 ≤ k*(10-k))
    (hJ : J ≤ 0 ∨ (0 < k ∧ J ≤ (6-z^2/k)*u^2+4/3*z*u*v+z/3*d*v)) :
    J ≤ 18*E - 28/5*P := by
  rcases hJ with h | ⟨hk, h⟩
  · exact h.trans (bracketNonneg u v d E P he hp)
  linarith only [h, he, hp, youngRoute k z u v hk, cornerGain k z v d hz]

theorem scaleUpper (t q J B : ℝ) (hq : 0 ≤ q) (hu : q ≤ t^2/4)
    (hj : J ≤ B) (hb : 0 ≤ B) :
    q * J ≤ t^2/4 * B :=
  (mul_le_mul_of_nonneg_left hj hq).trans (mul_le_mul_of_nonneg_right hu hb)

/-- Six scalar components of velocities on three opposite pairs.
Sum this identity over the three components of the common frame. -/
def sides (a b c d : ℝ) := (a+c)^2 + (a+d)^2 + (b+c)^2 + (b+d)^2

theorem vertexIdentity (a b c d e f : ℝ) :
    sides a b c d + sides a b e f + sides c d e f =
    4*(a^2+b^2+c^2+d^2+e^2+f^2) + (a+b+c+d+e+f)^2 -
      ((a+b)^2 + (c+d)^2 + (e+f)^2) := by
  unfold sides
  ring

theorem vertexCost (a b c d e f : ℝ) :
    2*(a^2+b^2+c^2+d^2+e^2+f^2) ≤ sides a b c d + sides a b e f + sides c d e f := by
  rw [vertexIdentity]
  linarith only [sq_nonneg (a+b+c+d+e+f), sq_nonneg (a-b), sq_nonneg (c-d), sq_nonneg (e-f)]

theorem residualHessian (t E P J X : ℝ) (he : E = 6*X) (hp : 4*X ≤ P)
    (hj : J ≤ t^2/4*(18*E - 28/5*P)) :
    J ≤ 107/5*t^2*X := by
  rw [he] at hj
  linarith only [hj, mul_le_mul_of_nonneg_left hp (sq_nonneg t)]

#print axioms velocityCross
#print axioms velocityEnergy
#print axioms junctions
#print axioms kappaRange
#print axioms factorWeight
#print axioms youngRoute
#print axioms determinant
#print axioms cornerGain
#print axioms bracketNonneg
#print axioms routeUpper
#print axioms scaleUpper
#print axioms vertexIdentity
#print axioms vertexCost
#print axioms residualHessian

end YMR195
end
