/- Algebra and conditional existence bridges for the common-transport manuscript. -/
import Mathlib

open scoped BigOperators NNReal

set_option autoImplicit false

namespace BMRTransport

/-- A left angular quaternion rate is tangent to every quaternion norm sphere. -/
theorem hamiltonTangent (w x y z a b c : ℝ) :
    w * (-(a*x + b*y + c*z)/2) + x * ((w*a + b*z - c*y)/2) +
      y * ((w*b + c*x - a*z)/2) + z * ((w*c + a*y - b*x)/2) = 0 := by
  ring

/-- The aligned horizontal exact spin satisfies the displayed reduced stationary equations. -/
theorem alignedSpin (r : ℝ) (hr : 37 * r^2 = 1) :
    let p₁ := 6*r
    let p₂ := r
    let e₁ := -(2/3)*r
    let e₂ := 4*r
    p₁^2 + p₂^2 = 1 ∧
    p₁*e₁ + p₂*e₂ = 0 ∧
    ((3:ℝ)/8 - 75/8)*e₁ - p₁ = 0 ∧
    ((3:ℝ)/8 - 1/8)*e₂ - p₂ = 0 ∧
    1 - ((40:ℝ)/27)*(3/8) - (e₁^2 + e₂^2) = 0 ∧
    -e₂ = -(2/3)*p₁ ∧ e₁ = -(2/3)*p₂ := by
  dsimp only
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · nlinarith only [hr]
  · ring
  · ring
  · ring
  · nlinarith only [hr]
  · ring
  · ring

/-- The \(3π\)-second duration advances the aligned spin by one full turn. -/
theorem alignedSpinTurn : (2 / 3 : ℝ) * (3 * Real.pi) = 2 * Real.pi := by
  ring

/-- The rank-one cross term for the analytic witness is uniformly bounded for the full gain range. -/
theorem alignedStorageCrossBound (x y lam : ℝ) (hlam : 0 ≤ lam) (hlam' : lam ≤ 1/5) :
    2*lam*x*y ≤ x^2/25+y^2 := by
  have hlam2 : lam^2 ≤ 1/25 := by
    have hp := mul_nonneg (sub_nonneg.mpr hlam') (show 0 ≤ 1/5+lam by positivity)
    nlinarith only [hp]
  calc
    2*lam*x*y ≤ lam^2*x^2+y^2 := by nlinarith only [sq_nonneg (lam*x-y)]
    _ ≤ x^2/25+y^2 := by
      have hp := mul_le_mul_of_nonneg_right hlam2 (sq_nonneg x)
      linarith only [hp]

/-- The aligned witness has five normal coordinates and exact rational certificate matrices. -/
abbrev RationalFive := Matrix (Fin 5) (Fin 5) ℚ

/-- The unperturbed normal Jacobian in the scaled transverse coordinates. -/
def alignedJacobian : RationalFive :=
  !![0,2/3,0,0,0;
     -2/3,0,-36/37,-1/37,0;
     1/6,0,-9,0,-1/9;
     -6,0,0,1/4,4;
     0,-1,8/37,-8/37,-40/27]

/-- The symmetric rational metric used in the aligned-field stability witness. -/
def alignedStorage : RationalFive := fun i j =>
  (!![877518,-248539,35912,59052,169272;
      -248539,1056691,-115971,-58518,-112147;
      35912,-115971,12893,7008,14107;
      59052,-58518,7008,6880,17794;
      169272,-112147,14107,17794,49977] : RationalFive) i j / 100000

/-- A concrete five-coordinate sum for kernel evaluation with exact fractions. -/
def sumFive (f : Fin 5 → ℚ) : ℚ := f 0+f 1+f 2+f 3+f 4

/-- The shifted storage margin \(S-I/2500\). -/
def storageMargin : RationalFive := fun i j =>
  alignedStorage i j - if i=j then 1/2500 else 0

/-- The shifted dissipation margin, using the same \(A,S,b,C\) as the supplement. -/
def dissipationMargin : RationalFive := fun i j =>
  let b : Fin 5 → ℚ := ![1,0,-2/3,-2/3,0]
  let Sb := fun k => sumFive (fun t => alignedStorage k t * b t)
  (-sumFive (fun t => alignedJacobian t i * alignedStorage t j)
    - sumFive (fun t => alignedStorage i t * alignedJacobian t j)
    - (if i=j ∧ i.val<2 then 1 else 0) - Sb i*Sb j/25
    - (if i=j then 1/1500 else 0))

/-- The scalar block identity behind each Schur elimination. -/
theorem schurCompletion (d x y z : ℝ) (hd : d ≠ 0) :
    d*x^2+2*x*y+z = d*(x+y/d)^2+(z-y^2/d) := by
  field_simp
  ring

/-- Eliminate one pivot, retaining the entries needed at later indices. -/
def eliminatePivot (M : RationalFive) (pivot : Fin 5) : RationalFive := fun i j =>
  M i j - M i pivot * M pivot j / M pivot pivot

/-- The five rational pivots for symmetric Gaussian elimination. -/
def positivePivots (M : RationalFive) : Prop :=
  let M₁ := eliminatePivot M 0
  let M₂ := eliminatePivot M₁ 1
  let M₃ := eliminatePivot M₂ 2
  let M₄ := eliminatePivot M₃ 3
  M 0 0 > 0 ∧ M₁ 1 1 > 0 ∧ M₂ 2 2 > 0 ∧ M₃ 3 3 > 0 ∧ M₄ 4 4 > 0

set_option maxRecDepth 4096 in
set_option maxHeartbeats 1000000 in
/-- Exact rational sign checks for the two margins of the analytical orbit. -/
theorem alignedMarginPivots : positivePivots storageMargin ∧ positivePivots dissipationMargin := by
  unfold positivePivots
  decide +kernel

/-- Expansion of the polynomial yaw coefficient used by the interval kernel. -/
theorem magneticYawExpansion
    (w x y z bx byy bz nx ny lam : ℝ) :
    lam * (byy * (bx * (1 - 2*(y^2+z^2)) + 2*byy*(x*y-w*z) + bz*nx) -
           bx * (2*bx*(x*y+w*z) + byy * (1-2*(x^2+z^2)) + bz*ny)) =
      2*lam*bx*byy*(x^2-y^2) + 2*lam*(byy^2-bx^2)*x*y -
        2*lam*(bx^2+byy^2)*w*z + lam*byy*bz*nx - lam*bx*bz*ny := by
  ring

/-- Constant coefficient of the held-rate characteristic quartic. -/
noncomputable def rateConstant (k₁ k₂ h₁ h₂ a b x : ℝ) : ℝ :=
  (k₁-b*x)*(k₂-a*x) + h₁*h₂*x

/-- The two-by-two pencil determinant expands to the advertised quartic. -/
theorem heldPencil (k₁ k₂ h₁ h₂ a b x s : ℝ) :
    (s^2+h₁*s+k₁-b*x)*(s^2+h₂*s+k₂-a*x) +
        x*((1+a)*s+h₂)*((1+b)*s+h₁) =
    s^4+(h₁+h₂)*s^3+(h₁*h₂+k₁+k₂+(1+a*b)*x)*s^2+
        (h₁*k₂+h₂*k₁+(h₁+h₂)*x)*s+rateConstant k₁ k₂ h₁ h₂ a b x := by
  unfold rateConstant
  ring

/-- Closed forms of the second and third Hurwitz determinants. -/
theorem heldMinors (k₁ k₂ h₁ h₂ a b x : ℝ) :
    let H := h₁+h₂
    let μ := h₁*h₂
    let u := h₁*k₂+h₂*k₁
    let v := h₁*k₁+h₂*k₂
    let a₂ := μ+k₁+k₂+(1+a*b)*x
    let a₃ := u+H*x
    H*a₂-a₃ = H*μ+v+H*a*b*x ∧
    a₃*(H*a₂-a₃)-H^2*rateConstant k₁ k₂ h₁ h₂ a b x =
      H*μ*u+μ*(k₁-k₂)^2+H*x*(v+a*b*u+H*(a*k₁+b*k₂)) := by
  dsimp [rateConstant]
  constructor <;> ring

/-- Positive leading Hurwitz minors reduce exactly to the sign of the constant coefficient. -/
theorem heldHurwitzSign
    (k₁ k₂ h₁ h₂ a b x : ℝ)
    (hk₁ : 0 < k₁) (hk₂ : 0 < k₂) (hh₁ : 0 < h₁) (hh₂ : 0 < h₂)
    (ha : 0 < a) (hb : 0 < b) (hx : 0 ≤ x) :
    let H := h₁+h₂
    let a₂ := h₁*h₂+k₁+k₂+(1+a*b)*x
    let a₃ := h₁*k₂+h₂*k₁+H*x
    let a₄ := rateConstant k₁ k₂ h₁ h₂ a b x
    let d₂ := H*a₂-a₃
    let d₃ := a₃*d₂-H^2*a₄
    (0 < H ∧ 0 < d₂ ∧ 0 < d₃ ∧ 0 < a₄*d₃) ↔ 0 < a₄ := by
  dsimp only
  obtain ⟨m₂,m₃⟩ := heldMinors k₁ k₂ h₁ h₂ a b x
  rw [m₃,m₂]
  have h₁pos : 0 < h₁+h₂ := by positivity
  have h₂pos : 0 < (h₁+h₂)*(h₁*h₂)+(h₁*k₁+h₂*k₂)+(h₁+h₂)*a*b*x := by positivity
  have h₃pos : 0 < (h₁+h₂)*(h₁*h₂)*(h₁*k₂+h₂*k₁) +
      h₁*h₂*(k₁-k₂)^2+(h₁+h₂)*x*
        ((h₁*k₁+h₂*k₂)+a*b*(h₁*k₂+h₂*k₁)+(h₁+h₂)*(a*k₁+b*k₂)) := by
    positivity
  constructor
  · intro hs
    by_contra! h
    exact (not_lt_of_ge (mul_nonpos_of_nonpos_of_nonneg h h₃pos.le)) hs.2.2.2
  · intro h
    exact ⟨h₁pos,h₂pos,h₃pos,mul_pos h h₃pos⟩

/-- Completing the square gives the exact all-nonnegative-rate sign threshold. -/
theorem rateSquareThreshold (a b μ : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (∀ x : ℝ, 0 ≤ x → 0 < (a*x-b)^2+μ*x) ↔ 0 < μ := by
  constructor
  · intro h
    have hrate : 0 < b / a := div_pos hb ha
    have hz : a*(b/a)-b = 0 := by
      field_simp
      ring
    have hp := h (b/a) hrate.le
    rw [hz, zero_pow (by decide : (2:ℕ) ≠ 0), zero_add] at hp
    by_contra! hm
    exact (not_lt_of_ge (mul_nonpos_of_nonpos_of_nonneg hm hrate.le)) hp
  · intro hm x hx
    rcases eq_or_lt_of_le hx with heq | hp
    · subst x
      simp
      positivity
    · exact add_pos_of_nonneg_of_pos (sq_nonneg _) (mul_pos hm hp)

/-- The sphere contribution cancels the quadratic term in the pole-coordinate bound. -/
theorem poleSquareInterpolation (a v ℓ q : ℝ) :
    (a-ℓ*q*v)^2+ℓ^2*q*(2-q)*v^2 =
      (1-q/2)*a^2+(q/2)*(a-2*ℓ*v)^2 := by
  ring

/-- Squared norms of affine scalar coordinates are bounded by their endpoint interpolation. -/
theorem yawSquareInterpolation (x y t : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1) :
    ((1-t)*x+t*y)^2 ≤ (1-t)*x^2+t*y^2 := by
  have he : (1-t)*x^2+t*y^2-((1-t)*x+t*y)^2 =
      t*(1-t)*(x-y)^2 := by ring
  have hp : 0 ≤ t*(1-t)*(x-y)^2 :=
    mul_nonneg (mul_nonneg ht (sub_nonneg.mpr ht')) (sq_nonneg _)
  linarith only [he,hp]

/-- A strict radii inequality gives a unique fixed point in a complete shooting tube. -/
theorem validatedShootingTube {X : Type} [MetricSpace X] [CompleteSpace X]
    (F : X → X) (x₀ : X) (r η : ℝ) (q : ℝ≥0)
    (hr : 0 ≤ r) (hq : q < 1)
    (h₀ : dist (F x₀) x₀ ≤ η) (hin : η+(q:ℝ)*r < r)
    (hLip : ∀ x ∈ Metric.closedBall x₀ r, ∀ y ∈ Metric.closedBall x₀ r,
      dist (F x) (F y) ≤ (q:ℝ)*dist x y) :
    ∃! x : X, x ∈ Metric.closedBall x₀ r ∧ F x = x := by
  let ball := Metric.closedBall x₀ r
  have hcenter : x₀ ∈ ball := by
    change dist x₀ x₀ ≤ r
    simpa using hr
  have hmaps : ∀ x ∈ ball, F x ∈ ball := by
    intro x hx
    change dist (F x) x₀ ≤ r
    have hxr : dist x x₀ ≤ r := Metric.mem_closedBall.mp hx
    calc
      dist (F x) x₀ ≤ dist (F x) (F x₀)+dist (F x₀) x₀ := dist_triangle _ _ _
      _ ≤ (q:ℝ) * r + η :=
        add_le_add ((hLip x hx x₀ hcenter).trans (mul_le_mul_of_nonneg_left hxr q.coe_nonneg)) h₀
      _ ≤ r := by linarith only [hin]
  have hclosed : IsClosed ball := Metric.isClosed_closedBall
  let _ : CompleteSpace ball := hclosed.isComplete.completeSpace_coe
  let _ : Nonempty ball := ⟨⟨x₀,hcenter⟩⟩
  let f : ball → ball := fun x => ⟨F x,hmaps x x.property⟩
  have contract : ContractingWith q f := ⟨hq,LipschitzWith.of_dist_le_mul
    (fun x y => hLip x x.property y y.property)⟩
  let root := ContractingWith.fixedPoint f contract
  have fix : f root = root := contract.fixedPoint_isFixedPt
  refine ⟨(root:X),⟨root.property,congrArg Subtype.val fix⟩,?_⟩
  intro x hx
  let y : ball := ⟨x,hx.1⟩
  have fy : f y = y := Subtype.ext hx.2
  exact congrArg Subtype.val (contract.fixedPoint_unique fy)

/-- Bounds on consecutive quadratic metrics multiply around one full cycle. -/
theorem cyclicMetricBound (b v : ℕ → ℝ) (hb : ∀ i, 0 ≤ b i)
    (h : ∀ i, v (i+1) ≤ b i*v i) (n : ℕ) :
    v n ≤ (∏ i ∈ Finset.range n, b i)*v 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.prod_range_succ]
    calc
      v (n+1) ≤ b n*v n := h n
      _ ≤ b n*((∏ i ∈ Finset.range n,b i)*v 0) := mul_le_mul_of_nonneg_left ih (hb n)
      _ = ((∏ i ∈ Finset.range n,b i)*b n)*v 0 := by ring

/-- Conservative rational bounds on the accepted shooting margins. -/
theorem checkedShootingMargins :
    (377447:ℚ)/10^6 < 1 ∧
    (2953829:ℚ)/10^13 + ((377447:ℚ)/10^6)*(1/2^21) < 1/2^21 := by
  norm_num

/-- Sixteen exact decimal upper bounds for the reported block gains. -/
def blockBounds : List ℚ :=
  [986817,986817,982667,991211,983399,990479,997315,1070111,
   1031849,993409,983155,991944,983887,989502,989258,1007825].map (·/10^6)

/-- Their kernel-checked product is smaller than the advertised return bound. -/
theorem checkedReturnProduct : blockBounds.prod < (957 : ℚ)/1000 := by
  norm_num [blockBounds, List.prod_cons]

#print axioms hamiltonTangent
#print axioms alignedSpin
#print axioms alignedSpinTurn
#print axioms alignedStorageCrossBound
#print axioms alignedMarginPivots
#print axioms schurCompletion
#print axioms magneticYawExpansion
#print axioms heldPencil
#print axioms heldHurwitzSign
#print axioms rateSquareThreshold
#print axioms poleSquareInterpolation
#print axioms yawSquareInterpolation
#print axioms validatedShootingTube
#print axioms cyclicMetricBound
#print axioms checkedShootingMargins
#print axioms checkedReturnProduct

end BMRTransport
