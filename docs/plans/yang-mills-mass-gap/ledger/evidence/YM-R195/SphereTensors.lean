import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 2200000

noncomputable section
namespace YMR195

structure Vec where
  x : ℝ
  y : ℝ
  z : ℝ

def ip (a b : Vec) := a.x*b.x + a.y*b.y + a.z*b.z

def n2 (a : Vec) := ip a a

structure Symm where
  xx : ℝ
  yy : ℝ
  zz : ℝ
  xy : ℝ
  yz : ℝ
  zx : ℝ

def tr (T : Symm) := T.xx + T.yy + T.zz

def hs (T U : Symm) :=
  T.xx*U.xx + T.yy*U.yy + T.zz*U.zz + 2*(T.xy*U.xy + T.yz*U.yz + T.zx*U.zx)

def tf (a b : Vec) : Symm :=
  ⟨a.x*b.x - ip a b / 3, a.y*b.y - ip a b / 3, a.z*b.z - ip a b / 3,
   (a.x*b.y+a.y*b.x)/2, (a.y*b.z+a.z*b.y)/2, (a.z*b.x+a.x*b.z)/2⟩

def evalSym (T : Symm) (a b : Vec) :=
  T.xx*a.x*b.x + T.yy*a.y*b.y + T.zz*a.z*b.z +
  T.xy*(a.x*b.y+a.y*b.x) + T.yz*(a.y*b.z+a.z*b.y) + T.zx*(a.z*b.x+a.x*b.z)

theorem tfTrace (v a : Vec) : tr (tf v a) = 0 := by
  unfold tr tf ip
  dsimp only
  ring

theorem tfPair (T : Symm) (hT : tr T = 0) (v a : Vec) :
    hs T (tf v a) = evalSym T v a := by
  have h : hs T (tf v a) = evalSym T v a - tr T * ip v a / 3 := by
    simp only [hs, tf, tr, ip, evalSym]
    ring
  simpa [hT] using h

theorem tfNorm (v a : Vec) :
    hs (tf v a) (tf v a) = n2 v * n2 a / 2 + ip v a ^ 2 / 6 := by
  simp only [hs, tf, n2, ip]
  ring

theorem tfSelf (a : Vec) :
    hs (tf a a) (tf a a) = 2 * n2 a ^ 2 / 3 := by
  rw [tfNorm]
  unfold n2
  ring

theorem tfCross (v a : Vec) :
    hs (tf v a) (tf a a) = 2 * n2 a * ip v a / 3 := by
  simp only [hs, tf, n2, ip]
  ring

theorem scalarSquare (p q r u : ℝ) :
    0 ≤ 3/2*p^2 + 3/4*p*q - 6/5*u*p*r + 3/32*q^2 - 3/10*u*q*r + 6/25*u^2*r^2 := by
  linarith only [sq_nonneg (p + q/4 - 2/5*u*r)]

theorem sixSquares (T Q R : Symm) (u : ℝ) :
    0 ≤ 3/2*hs T T + 3/4*hs T Q - 6/5*u*hs T R +
        3/32*hs Q Q - 3/10*u*hs Q R + 6/25*u^2*hs R R := by
  unfold hs
  linarith only [scalarSquare T.xx Q.xx R.xx u, scalarSquare T.yy Q.yy R.yy u,
    scalarSquare T.zz Q.zz R.zz u, scalarSquare T.xy Q.xy R.xy u,
    scalarSquare T.yz Q.yz R.yz u, scalarSquare T.zx Q.zx R.zx u]

/-- Here u is the reciprocal of the positive test value. -/
theorem tensorSquare (T : Symm) (hT : tr T = 0) (v a : Vec) (u : ℝ) :
    0 ≤ 3/2*hs T T + 3/4*evalSym T v a - 6/5*u*evalSym T a a +
      3/64*n2 v*n2 a + 1/64*ip v a ^ 2 - 1/5*u*ip v a*n2 a + 4/25*u^2*n2 a ^ 2 := by
  have h := sixSquares T (tf v a) (tf a a) u
  rw [tfPair T hT, tfPair T hT, tfNorm, tfCross, tfSelf] at h
  linarith only [h]

theorem lastSquare (X Y u : ℝ) :
    0 ≤ 11/25*(X*u)^2 + 3/5*Y*X*u + 9/44*Y^2 := by
  linarith only [sq_nonneg (X*u + 15/22 * Y)]

/-- All inputs are numbers. The geometric integrations by parts and the
passage from the pointwise squares to their means are explicit premises. -/
theorem weightedMean (X Y2 VX phi H2 T2 d2 D Q C W B A J : ℝ)
    (htrace : d2 = 3*(H2 - T2))
    (hdiv : D = -(phi + Y2) - Q - D/3)
    (hboch : d2 - H2 - 2*X = Q - 2/3*D)
    (hcross : C + W + 2*A + 2/3*C - B = 0)
    (hexp : J = H2 + C + W)
    (htensor : 0 ≤ 3/2*T2 + 3/4*Q - 6/5*A + 3/64*VX + 1/64*Y2 - 1/5*W + 4/25*B)
    (hlast : 0 ≤ 11/25*B + 3/5*W + 9/44*Y2) :
    X + phi/4 - 3/64*VX + 21/704*Y2 ≤ J := by
  linarith

theorem productGain (J X VX phi Y2 R H K : ℝ)
    (hY : 0 ≤ Y2)
    (hJ : X + phi/4 - 3/64*VX + 21/704*Y2 ≤ J)
    (hR : 3/64*VX - phi/4 ≤ R*X)
    (hK : (2-H)*X ≤ K) :
    (3-H-R)*X ≤ J + K := by
  linarith

#print axioms tfTrace
#print axioms tfPair
#print axioms tfNorm
#print axioms tfSelf
#print axioms tfCross
#print axioms scalarSquare
#print axioms sixSquares
#print axioms tensorSquare
#print axioms lastSquare
#print axioms weightedMean
#print axioms productGain

end YMR195
end
