module

public import Mathlib.Tactic

/-!
# Link 1 — Generalized Minami–Komatsu foreground cancellation (Paper 1)

Exact algebraic identity behind the Minami–Komatsu multi-frequency likelihood
used in (`spin2_master_birefringence.rs`).

The full intrinsic foreground EB spectra are kept as free symbols: the EE and BB
coefficients cancel identically, leaving an explicit EB residual. The physical
"no intrinsic EB" cancellation is then a corollary, not an assumption.
-/

public section

namespace MasterBirefringence

variable {K : Type*} [Field K]

/-- Rotation-model data for one frequency pair. All spectra are elements of `K`. -/
structure Data (K : Type*) [Field K] where
  ci : K
  si : K
  cj : K
  sj : K
  Ci : K
  Si : K
  Cj : K
  Sj : K
  FEE : K
  FBB : K
  X : K
  Y : K
  CEE : K
  CBB : K

namespace Data

variable (d : Data K)

/-- `Delta = ci^2 cj^2 - si^2 sj^2`. -/
def Delta : K := d.ci ^ 2 * d.cj ^ 2 - d.si ^ 2 * d.sj ^ 2

/-- `cEE = cj sj / Delta`. -/
def cEE : K := d.cj * d.sj / d.Delta

/-- `cBB = - ci si / Delta`. -/
def cBB : K := -(d.ci * d.si / d.Delta)

/-- CMB response coefficient of `C_EE`. -/
def NEE : K := d.Ci * d.Sj - d.cEE * d.Ci * d.Cj - d.cBB * d.Si * d.Sj

/-- CMB response coefficient of `C_BB`. -/
def NBB : K := -(d.Si * d.Cj) - d.cEE * d.Si * d.Sj - d.cBB * d.Ci * d.Cj

/-- Observed `E_i E_j` spectrum (single dust field, intrinsic EB kept). -/
def obsEE : K :=
  d.ci * d.cj * d.FEE + d.si * d.sj * d.FBB - d.ci * d.sj * d.X - d.si * d.cj * d.Y
    + d.Ci * d.Cj * d.CEE + d.Si * d.Sj * d.CBB

/-- Observed `B_i B_j` spectrum. -/
def obsBB : K :=
  d.si * d.sj * d.FEE + d.ci * d.cj * d.FBB + d.si * d.cj * d.X + d.ci * d.sj * d.Y
    + d.Si * d.Sj * d.CEE + d.Ci * d.Cj * d.CBB

/-- Observed `E_i B_j` spectrum. -/
def obsEB : K :=
  d.ci * d.sj * d.FEE - d.si * d.cj * d.FBB + d.ci * d.cj * d.X - d.si * d.sj * d.Y
    + d.Ci * d.Sj * d.CEE - d.Si * d.Cj * d.CBB

/-- The likelihood residual `EB - cEE EE - cBB BB`. -/
def residual : K := d.obsEB - d.cEE * d.obsEE - d.cBB * d.obsBB

end Data

section Coeffs

variable (d : Data K)

theorem Delta_eq_one_sub (hi : d.ci ^ 2 + d.si ^ 2 = 1)
    (hj : d.cj ^ 2 + d.sj ^ 2 = 1) :
    d.Delta = 1 - d.si ^ 2 - d.sj ^ 2 := by
  have hci : d.ci ^ 2 = 1 - d.si ^ 2 := by linear_combination hi
  have hcj : d.cj ^ 2 = 1 - d.sj ^ 2 := by linear_combination hj
  unfold Data.Delta
  rw [hci, hcj]
  ring

theorem Delta_eq_cj_sq_sub_si_sq (hi : d.ci ^ 2 + d.si ^ 2 = 1)
    (hj : d.cj ^ 2 + d.sj ^ 2 = 1) :
    d.Delta = d.cj ^ 2 - d.si ^ 2 := by
  have hci : d.ci ^ 2 = 1 - d.si ^ 2 := by linear_combination hi
  have hcj : d.cj ^ 2 = 1 - d.sj ^ 2 := by linear_combination hj
  unfold Data.Delta
  rw [hci, hcj]
  ring

theorem Delta_eq_ci_sq_sub_sj_sq (hi : d.ci ^ 2 + d.si ^ 2 = 1)
    (hj : d.cj ^ 2 + d.sj ^ 2 = 1) :
    d.Delta = d.ci ^ 2 - d.sj ^ 2 := by
  have hci : d.ci ^ 2 = 1 - d.si ^ 2 := by linear_combination hi
  have hcj : d.cj ^ 2 = 1 - d.sj ^ 2 := by linear_combination hj
  unfold Data.Delta
  rw [hci, hcj]
  ring

/-- Coefficient of `C_fg^{EE}` in the residual is exactly zero. -/
theorem fg_EE_coeff_zero (hi : d.ci ^ 2 + d.si ^ 2 = 1)
    (hj : d.cj ^ 2 + d.sj ^ 2 = 1) (hne : d.Delta ≠ 0) :
    d.ci * d.sj - d.cEE * (d.ci * d.cj) - d.cBB * (d.si * d.sj) = 0 := by
  have hΔ : d.Delta = d.cj ^ 2 - d.si ^ 2 := Delta_eq_cj_sq_sub_si_sq d hi hj
  unfold Data.cEE Data.cBB
  field_simp
  rw [hΔ]
  ring

/-- Coefficient of `C_fg^{BB}` in the residual is exactly zero. -/
theorem fg_BB_coeff_zero (hi : d.ci ^ 2 + d.si ^ 2 = 1)
    (hj : d.cj ^ 2 + d.sj ^ 2 = 1) (hne : d.Delta ≠ 0) :
    -(d.si * d.cj) - d.cEE * (d.si * d.sj) - d.cBB * (d.ci * d.cj) = 0 := by
  have hΔ : d.Delta = d.ci ^ 2 - d.sj ^ 2 := Delta_eq_ci_sq_sub_sj_sq d hi hj
  unfold Data.cEE Data.cBB
  field_simp
  rw [hΔ]
  ring

/-- Coefficient of the intrinsic `C_fg^{E_iB_j}` (equals `ci cj / Delta`). -/
theorem fg_EB_coeff (hi : d.ci ^ 2 + d.si ^ 2 = 1) (hj : d.cj ^ 2 + d.sj ^ 2 = 1)
    (hne : d.Delta ≠ 0) :
    d.ci * d.cj + d.cEE * (d.ci * d.sj) - d.cBB * (d.si * d.cj) = d.ci * d.cj / d.Delta := by
  have hΔ : d.Delta = 1 - d.si ^ 2 - d.sj ^ 2 := Delta_eq_one_sub d hi hj
  unfold Data.cEE Data.cBB
  field_simp
  rw [hΔ]
  ring

/-- Coefficient of the intrinsic `C_fg^{B_iE_j}` (equals `si sj / Delta`). -/
theorem fg_BE_coeff (hi : d.ci ^ 2 + d.si ^ 2 = 1) (hj : d.cj ^ 2 + d.sj ^ 2 = 1)
    (hne : d.Delta ≠ 0) :
    -(d.si * d.sj) + d.cEE * (d.si * d.cj) - d.cBB * (d.ci * d.sj) = d.si * d.sj / d.Delta := by
  have hΔ : d.Delta = 1 - d.si ^ 2 - d.sj ^ 2 := Delta_eq_one_sub d hi hj
  have hci : d.ci ^ 2 = 1 - d.si ^ 2 := by linear_combination hi
  have hcj : d.cj ^ 2 = 1 - d.sj ^ 2 := by linear_combination hj
  unfold Data.cEE Data.cBB
  field_simp
  rw [hΔ, hci, hcj]
  ring

end Coeffs

/-- **Link 1, Theorem 1.1a**: generalized foreground cancellation with explicit
intrinsic-EB residual. -/
theorem mk_general (d : Data K) (hi : d.ci ^ 2 + d.si ^ 2 = 1)
    (hj : d.cj ^ 2 + d.sj ^ 2 = 1) (hne : d.Delta ≠ 0) :
    d.residual =
      d.NEE * d.CEE + d.NBB * d.CBB
        + (d.ci * d.cj * d.X + d.si * d.sj * d.Y) / d.Delta := by
  have h1 := fg_EE_coeff_zero d hi hj hne
  have h2 := fg_BB_coeff_zero d hi hj hne
  have h3 := fg_EB_coeff d hi hj hne
  have h4 := fg_BE_coeff d hi hj hne
  have heq : d.residual =
      d.FEE * (d.ci * d.sj - d.cEE * (d.ci * d.cj) - d.cBB * (d.si * d.sj))
      + d.FBB * (-(d.si * d.cj) - d.cEE * (d.si * d.sj) - d.cBB * (d.ci * d.cj))
      + d.X * (d.ci * d.cj + d.cEE * (d.ci * d.sj) - d.cBB * (d.si * d.cj))
      + d.Y * (-(d.si * d.sj) + d.cEE * (d.si * d.cj) - d.cBB * (d.ci * d.sj))
      + d.CEE * d.NEE + d.CBB * d.NBB := by
    unfold Data.residual Data.obsEB Data.obsEE Data.obsBB Data.NEE Data.NBB
    ring
  rw [heq, h1, h2, h3, h4]
  field_simp
  ring

/-- **Link 1, Corollary 1.1b**: with no intrinsic foreground EB the foreground
cancels exactly, leaving only the CMB response. -/
theorem mk_no_intrinsic_EB (d : Data K) (hi : d.ci ^ 2 + d.si ^ 2 = 1)
    (hj : d.cj ^ 2 + d.sj ^ 2 = 1) (hne : d.Delta ≠ 0)
    (hX : d.X = 0) (hY : d.Y = 0) :
    d.residual = d.NEE * d.CEE + d.NBB * d.CBB := by
  rw [mk_general d hi hj hne, hX, hY]
  ring


/-- **Link 1, Theorem 1.2 (PR4 solar-dipole / CMB temperature clearing).**
In thermodynamic units both the CMB monopole and the solar dipole enter the
intensity maps additively and frequency-independently, so the difference
`I_353 - I_143` (and the CO probe) is exactly independent of them. -/
theorem dipole_cleared {R : Type*} [CommRing R] (Tcmb Tdip d143 d353 : R) :
    (Tcmb + Tdip + d353) - (Tcmb + Tdip + d143) = d353 - d143 := by
  ring

/-- Independence form: any two choices of `(T_CMB, T_dipole)` give the same `D_353`. -/
theorem d353_independent {R : Type*} [CommRing R] (T1 t1 T2 t2 d143 d353 : R) :
    (T1 + t1 + d353) - (T1 + t1 + d143) = (T2 + t2 + d353) - (T2 + t2 + d143) := by
  ring

/-- **Link 1, Theorem 1.2 (CO probe).** `M_CO = (I_100 - I_143) + lam * D_353` also
clears both the CMB monopole and the solar dipole. -/
theorem co_probe_cleared {R : Type*} [CommRing R] (Tcmb Tdip d100 d143 d353 lam : R) :
    ((Tcmb + Tdip + d100) - (Tcmb + Tdip + d143))
        + lam * ((Tcmb + Tdip + d353) - (Tcmb + Tdip + d143))
      = (d100 - d143) + lam * (d353 - d143) := by
  ring

/-- **Link 1, Theorem 1.3 (canonical dust template is bounded).**
For any `x, y` with `x^2 + y^2 > 0`, `2xy/(x^2+y^2) = sin(4 psi)` lies in `[-1,1]`. -/
theorem canonical_sin4psi_bounded {x y : ℝ} (h : 0 < x ^ 2 + y ^ 2) :
    -1 ≤ 2 * x * y / (x ^ 2 + y ^ 2) ∧ 2 * x * y / (x ^ 2 + y ^ 2) ≤ 1 := by
  constructor
  · rw [le_div_iff₀ h]
    nlinarith [sq_nonneg (x + y)]
  · rw [div_le_iff₀ h]
    nlinarith [sq_nonneg (x - y)]

end MasterBirefringence

end
