/-
  LgtRecoverabilityWilsonV2.lean
  Standalone Mathlib-free Lean 4.36.0 formalization for ARR-2026-4P264G2DC08DTTKP v2:
  "Recoverability Length Scales, Center Duality, and Wilson Loops in 2D Z2 Lattice Gauge Theory"

  Zero external dependencies (pure Lean 4 Core/Init), -DwarningAsError=true, 0 sorry.
-/

namespace LgtRecoverabilityWilsonV2

/-! ## Group I: Lattice Gauge Topology, Euler-Betti Counts & Creutz Cancellation -/

/-- T1: Open height-1 ladder (Lx x 1, Lx >= 1) Euler-Betti count:
    V = 2*(Lx+1) vertices, E = 3*Lx + 1 links (Lx bottom + Lx top + (Lx+1) rungs), P = Lx plaquettes ->
    physical gauge-invariant Hilbert dimension exponent E - (V - 1) = P (zero topological qubits).
    For Lx = 4 (v1 testbed): V = 10, E = 13 (correcting v1's "14 links" typo), E - 9 = 4 = P. -/
theorem open_ladder_euler_betti_exact (Lx : Nat) (hLx : 1 ≤ Lx) :
    let V := 2 * (Lx + 1)
    let E := 3 * Lx + 1
    let P := Lx
    E - (V - 1) = P ∧ V - 1 ≤ E := by
  omega

/-- T2: Height-1 open ladder area-perimeter degeneracy:
    Every 1 x R Wilson loop has area A = R and perimeter P = 2*R + 2 = 2*A + 2,
    making area and perimeter linearly degenerate so 2D Creutz ratios cannot be formed. -/
theorem open_ladder_area_perimeter_degenerate (R : Nat) :
    let area := R
    let perim := 2 * R + 2
    perim = 2 * area + 2 := by
  omega

/-- T3: Open height-1 ladder boundary-link multiplicity sum (Lx >= 2):
    Two end plaquettes touch 3 boundary links each and (Lx - 2) interior plaquettes
    touch 2 boundary links each, summing to 2*Lx + 2 boundary links (every plaquette >= 2). -/
theorem open_ladder_boundary_field_count (Lx : Nat) (hLx : 2 ≤ Lx) :
    3 + 3 + 2 * (Lx - 2) = 2 * Lx + 2 := by
  omega

/-- T4: Periodic-in-y, open-in-x 2D Cylinder (Lx x Ly, Lx, Ly >= 1) Euler-Betti count:
    V = (Lx+1)*Ly vertices, E = (2*Lx+1)*Ly links, P = Lx*Ly plaquettes ->
    E - (V - 1) = P + 1 (exact 1 non-contractible topological flux qubit!). -/
theorem cylinder_euler_betti_topological_qubit (Lx Ly : Nat) (hLx : 1 ≤ Lx) (hLy : 1 ≤ Ly) :
    let V := (Lx + 1) * Ly
    let E := (2 * Lx + 1) * Ly
    let P := Lx * Ly
    E + 1 = V + P + 1 ∧ 1 ≤ V := by
  have h1 : (2 * Lx + 1) * Ly = (Lx + 1) * Ly + Lx * Ly := by
    rw [← Nat.add_mul]
    have hcoeff : 2 * Lx + 1 = (Lx + 1) + Lx := by omega
    rw [hcoeff]
  have hV : 0 < (Lx + 1) * Ly := Nat.mul_pos (by omega) (by omega)
  constructor
  · omega
  · omega

/-- T5: Full 2D Torus (Lx x Ly, Lx, Ly >= 1) Euler-Betti & topological sector count:
    V = Lx*Ly vertices, E = 2*Lx*Ly links, P = Lx*Ly plaquettes ->
    E - (V - 1) = P + 1 = (P - 1) + 2 (1 global Bianchi constraint prod B_p = 1 + 2 non-contractible flux sectors). -/
theorem torus_euler_betti_two_sectors (Lx Ly : Nat) (hLx : 1 ≤ Lx) (hLy : 1 ≤ Ly) :
    let V := Lx * Ly
    let E := 2 * (Lx * Ly)
    let P := Lx * Ly
    1 ≤ P ∧ E - (V - 1) = (P - 1) + 2 := by
  have hP : 0 < Lx * Ly := Nat.mul_pos (by omega) (by omega)
  omega

/-- Negative log Wilson loop model: -ln W(R, T) = c0 + mu * 2*(R + T) + sigma * R * T. -/
def negLogWilson (c0 mu sigma R T : Int) : Int :=
  c0 + mu * (2 * (R + T)) + sigma * (R * T)

/-- T6: Exact Universal 2D Creutz Ratio Perimeter & Constant Cancellation:
    chi(R, T) = (-ln W(R,T)) + (-ln W(R-1,T-1)) - (-ln W(R,T-1)) - (-ln W(R-1,T)) = sigma
    identically for ALL c0, mu, sigma, R, T in Z! -/
theorem creutz_ratio_exact_perimeter_cancellation (c0 mu sigma R T : Int) :
    negLogWilson c0 mu sigma R T + negLogWilson c0 mu sigma (R - 1) (T - 1)
    - negLogWilson c0 mu sigma R (T - 1) - negLogWilson c0 mu sigma (R - 1) T = sigma := by
  unfold negLogWilson
  have hRT : R * T + (R - 1) * (T - 1) - R * (T - 1) - (R - 1) * T = 1 := by
    have h1 : (R - 1) * (T - 1) = R * T - R - T + 1 := by
      rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.one_mul, Int.mul_one]
      omega
    have h2 : R * (T - 1) = R * T - R := by
      rw [Int.mul_sub, Int.mul_one]
    have h3 : (R - 1) * T = R * T - T := by
      rw [Int.sub_mul, Int.one_mul]
    rw [h1, h2, h3]
    omega
  have hS : sigma * (R * T) + sigma * ((R - 1) * (T - 1))
            - sigma * (R * (T - 1)) - sigma * ((R - 1) * T) = sigma := by
    have ha : sigma * (R * T) + sigma * ((R - 1) * (T - 1))
              = sigma * (R * T + (R - 1) * (T - 1)) := (Int.mul_add sigma _ _).symm
    have hb : sigma * (R * (T - 1)) + sigma * ((R - 1) * T)
              = sigma * (R * (T - 1) + (R - 1) * T) := (Int.mul_add sigma _ _).symm
    have hc : sigma * (R * T + (R - 1) * (T - 1)) - sigma * (R * (T - 1) + (R - 1) * T)
              = sigma * ((R * T + (R - 1) * (T - 1)) - (R * (T - 1) + (R - 1) * T)) :=
      (Int.mul_sub sigma _ _).symm
    have hd : (R * T + (R - 1) * (T - 1)) - (R * (T - 1) + (R - 1) * T) = 1 := by omega
    rw [hd, Int.mul_one] at hc
    omega
  have hM : mu * (2 * (R + T)) + mu * (2 * (R - 1 + (T - 1)))
            - mu * (2 * (R + (T - 1))) - mu * (2 * (R - 1 + T)) = 0 := by
    have hlin : 2 * (R + T) + 2 * (R - 1 + (T - 1)) = 2 * (R + (T - 1)) + 2 * (R - 1 + T) := by omega
    have ha := (Int.mul_add mu (2 * (R + T)) (2 * (R - 1 + (T - 1)))).symm
    have hb := (Int.mul_add mu (2 * (R + (T - 1))) (2 * (R - 1 + T))).symm
    rw [hlin] at ha
    omega
  omega

/-- T7: Exact Vanishing of Creutz Ratio under Pure Perimeter Law (sigma = 0). -/
theorem creutz_ratio_zero_in_perimeter_law (c0 mu R T : Int) :
    negLogWilson c0 mu 0 R T + negLogWilson c0 mu 0 (R - 1) (T - 1)
    - negLogWilson c0 mu 0 R (T - 1) - negLogWilson c0 mu 0 (R - 1) T = 0 :=
  creutz_ratio_exact_perimeter_cancellation c0 mu 0 R T

/-- T8: Superselection Center-Entropy Decomposition of Tripartite CMI:
    If S_R = H_R + Q_R for each block R in {AB, BC, B, ABC}, then
    I_EHS(A:C|B) = I_classical(A:C|B) + I_quantum(A:C|B) identically. -/
theorem block_diagonal_center_cmi_decomposition
    (hAB hBC hB hABC qAB qBC qB qABC : Int) :
    (hAB + qAB) + (hBC + qBC) - (hB + qB) - (hABC + qABC) =
    (hAB + hBC - hB - hABC) + (qAB + qBC - qB - qABC) := by
  omega

/-- T9: Kramers-Wannier Center Duality Sign-Flip Antisymmetry:
    If (I_ZE, I_ZM) = (L, 0) in the deconfined limit and (0, L) in the confined limit (L > 0),
    then DeltaI = I_ZE - I_ZM flips strictly from +L > 0 to -L < 0 with total swing 2*L. -/
theorem center_duality_sign_flip_antisymmetry (L : Int) (hL : 0 < L) :
    let dDec := L - 0
    let dConf := 0 - L
    0 < dDec ∧ dConf < 0 ∧ dDec - dConf = 2 * L := by
  omega

/-- T10: Minimum Torus Circumference for Disjoint Two-Sided Collar Separation:
    To place two 1-column regions A, C on a periodic ring with >= 1 collar column on BOTH sides,
    Lx >= 1 + 1 + 1 + 1 = 4 (explaining why Lx = 3 has a direct periodic A-C seam). -/
theorem disjoint_collar_torus_minimum_Lx_four (Lx a c b1 b2 : Nat)
    (ha : 1 ≤ a) (hc : 1 ≤ c) (hb1 : 1 ≤ b1) (hb2 : 1 ≤ b2)
    (hsum : a + b1 + c + b2 ≤ Lx) : 4 ≤ Lx := by
  omega

/-- T11: Open-x Cylinder Multi-Width Collar Embedding (no back-wrap):
    For Lx >= 5 and collar widths w in {1, 2, 3}, A={0}, B={1..w}, C={w+1} fit strictly inside [0, Lx). -/
theorem cylinder_open_x_no_backwrap (Lx w : Nat) (hLx : 5 ≤ Lx) (hw1 : 1 ≤ w) (hw3 : w ≤ 3) :
    0 < 1 ∧ 1 + w < Lx ∧ (1 + w) + 1 ≤ Lx := by
  omega

/-- T12: Regularized Petz Trace Excess on Rank-Deficient Gauge-Invariant Subspaces:
    For rho_{B,delta} = rho_B + delta*I on dim d with rank r < d and delta > 0,
    the nullspace contributes strictly positive artificial weight (d - r)*delta > 0. -/
theorem delta_reg_trace_excess_on_nullity (d r delta : Nat) (hr : r < d) (hd : 0 < delta) :
    0 < (d - r) * delta ∧ r * delta + (d - r) * delta = d * delta := by
  constructor
  · exact Nat.mul_pos (by omega) hd
  · rw [← Nat.add_mul]
    have hsum : r + (d - r) = d := by omega
    rw [hsum]

/-! ## Group II: Elementary Discrete / Order Sanity Lemmas -/

/-- T13: Strong-coupling separation between sigma^-1 and sigma^-1/2 scaling:
    For integer s >= 2 (representing sqrt(sigma) >= 2, i.e., sigma >= 4), s^2 >= 2*s. -/
theorem strong_coupling_inverse_sigma_vs_sqrt_separation (s : Nat) (hs : 2 ≤ s) :
    2 * s ≤ s * s := by
  exact Nat.mul_le_mul_right s hs

/-- T14: Phase-asymmetric tracking refutation (order contradiction):
    If sigma1 < sigma2 and xi1 < xi2 (deconfined phase), then no non-increasing function
    f (sigma1 <= sigma2 -> f sigma2 <= f sigma1) can match both points. -/
theorem phase_asymmetric_tracking_sign_reversal
    (f : Nat → Nat) (sig1 sig2 : Nat)
    (hAnti : ∀ a b, a ≤ b → f b ≤ f a)
    (hSig : sig1 ≤ sig2) (hXi : f sig1 < f sig2) : False := by
  have hle := hAnti sig1 sig2 hSig
  omega

/-- T15: Linear order transitivity sanity check for JRSWW envelope 0 <= E_rec <= I. -/
theorem jrsww_neglogF_cmi_envelope_order (Erec I : Int) (h0 : 0 ≤ Erec) (h1 : Erec ≤ I) :
    0 ≤ I ∧ 0 ≤ I - Erec := by
  omega

/-! ## Group I (Finite F2 Incidence Certificates via kernel `decide`, 0 sorry) -/

/-- Popcount parity (mod 2) of a bounded Nat bitmask over n bits. -/
def parityBits (n : Nat) (x : Nat) : Nat :=
  match n with
  | 0 => 0
  | k + 1 => (parityBits k (x >>> 1) + (x &&& 1)) % 2

/-- Bitmask of plaquette (x, y) on an Lx x Ly periodic 2D torus (2*Lx*Ly links). -/
def torusPlaqMask (Lx Ly x y : Nat) : Nat :=
  let h0 := (y % Ly) * Lx + (x % Lx)
  let h1 := ((y + 1) % Ly) * Lx + (x % Lx)
  let v0 := Lx * Ly + (y % Ly) * Lx + (x % Lx)
  let v1 := Lx * Ly + (y % Ly) * Lx + ((x + 1) % Lx)
  (1 <<< h0) ^^^ (1 <<< h1) ^^^ (1 <<< v0) ^^^ (1 <<< v1)

/-- Bitmask of Gauss star G_(x,y) on an Lx x Ly periodic 2D torus (2*Lx*Ly links). -/
def torusStarMask (Lx Ly x y : Nat) : Nat :=
  let h0 := (y % Ly) * Lx + (x % Lx)
  let hL := (y % Ly) * Lx + ((x + Lx - 1) % Lx)
  let v0 := Lx * Ly + (y % Ly) * Lx + (x % Lx)
  let vD := Lx * Ly + ((y + Ly - 1) % Ly) * Lx + (x % Lx)
  (1 <<< h0) ^^^ (1 <<< hL) ^^^ (1 <<< v0) ^^^ (1 <<< vD)

/-- T16: Exhaustive F2 Gauge-Incidence Certificate on the 12-link 3x2 2D Torus (decide):
    (1) All 36 pairs (G_v, B_p) share an EVEN number of links ([G_v, B_p] = 0);
    (2) Global Gauss identity XOR_v G_v = 0;
    (3) Global Bianchi identity XOR_p B_p = 0. -/
theorem cert_torus_3x2_gauss_plaquette_commutation :
    (∀ vx : Fin 3, ∀ vy : Fin 2, ∀ px : Fin 3, ∀ py : Fin 2,
      parityBits 12 (torusStarMask 3 2 vx.val vy.val &&& torusPlaqMask 3 2 px.val py.val) = 0) ∧
    ((List.finRange 3).foldl (fun acc x =>
      (List.finRange 2).foldl (fun a y => a ^^^ torusStarMask 3 2 x.val y.val) acc) 0 = 0) ∧
    ((List.finRange 3).foldl (fun acc x =>
      (List.finRange 2).foldl (fun a y => a ^^^ torusPlaqMask 3 2 x.val y.val) acc) 0 = 0) := by
  decide

/-- Non-contractible electric-flux loops Phi_x, Phi_y on the 4x2 Torus (16 links). -/
def torus4x2PhiY : Nat := (1 <<< 0) ^^^ (1 <<< 4)
def torus4x2PhiX : Nat := (1 <<< 8) ^^^ (1 <<< 9) ^^^ (1 <<< 10) ^^^ (1 <<< 11)
def torus4x2ColMask (x : Nat) : Nat :=
  (1 <<< x) ^^^ (1 <<< (4 + x)) ^^^ (1 <<< (8 + x)) ^^^ (1 <<< (12 + x))

/-- T17: Exhaustive F2 Gauge-Incidence & Disjoint-Collar Certificate on the 16-link 4x2 2D Torus (decide):
    (1) All 64 pairs [G_v, B_p] = 0;
    (2) Both non-contractible loops Phi_x, Phi_y commute with all 8 plaquettes;
    (3) Global Gauss & Bianchi identities XOR_v G_v = 0, XOR_p B_p = 0;
    (4) Column tripartition A=col0, B=col1|col3, C=col2 is pairwise disjoint across ALL 6 column pairs
        and covers all 16 links (col0 | col1 | col2 | col3 = 65535). -/
theorem cert_torus_4x2_gauss_plaquette_and_loops :
    (∀ vx : Fin 4, ∀ vy : Fin 2, ∀ px : Fin 4, ∀ py : Fin 2,
      parityBits 16 (torusStarMask 4 2 vx.val vy.val &&& torusPlaqMask 4 2 px.val py.val) = 0) ∧
    (∀ px : Fin 4, ∀ py : Fin 2,
      parityBits 16 (torus4x2PhiX &&& torusPlaqMask 4 2 px.val py.val) = 0 ∧
      parityBits 16 (torus4x2PhiY &&& torusPlaqMask 4 2 px.val py.val) = 0) ∧
    ((List.finRange 4).foldl (fun acc x =>
      (List.finRange 2).foldl (fun a y => a ^^^ torusStarMask 4 2 x.val y.val) acc) 0 = 0) ∧
    ((List.finRange 4).foldl (fun acc x =>
      (List.finRange 2).foldl (fun a y => a ^^^ torusPlaqMask 4 2 x.val y.val) acc) 0 = 0) ∧
    (∀ i : Fin 4, ∀ j : Fin 4, i.val < j.val →
      (torus4x2ColMask i.val &&& torus4x2ColMask j.val) = 0) ∧
    ((torus4x2ColMask 0 ||| torus4x2ColMask 1 ||| torus4x2ColMask 2 ||| torus4x2ColMask 3) = 65535) := by
  decide

/-- 13-link open 4x1 ladder (v1 testbed: 2 x 5 = 10 vertices, 4 plaquettes):
    Links 0..3: bottom horiz (x=0..3); Links 4..7: top horiz (x=0..3); Links 8..12: vert rungs (x=0..4).
    Exact link count is E = 4 + 4 + 5 = 13 (correcting v1's "14 links" typographical error). -/
def ladder4x1PlaqMask (p : Nat) : Nat :=
  (1 <<< p) ^^^ (1 <<< (4 + p)) ^^^ (1 <<< (8 + p)) ^^^ (1 <<< (9 + p))

def ladder4x1StarMask (v : Nat) : Nat :=
  -- v in 0..4: bottom vertices (x=0..4); v in 5..9: top vertices (x=0..4)
  if v < 5 then
    let x := v
    let mV := 1 <<< (8 + x)
    let mR := if x < 4 then (1 <<< x) else 0
    let mL := if 0 < x then (1 <<< (x - 1)) else 0
    mV ^^^ mR ^^^ mL
  else
    let x := v - 5
    let mV := 1 <<< (8 + x)
    let mR := if x < 4 then (1 <<< (4 + x)) else 0
    let mL := if 0 < x then (1 <<< (4 + x - 1)) else 0
    mV ^^^ mR ^^^ mL

/-- T18: Exhaustive F2 Incidence Certificate on the Open 4x1 Ladder (10 vertices, 13 links, 4 plaquettes, decide):
    (1) All 40 pairs (G_v, B_p) commute ([G_v, B_p] = 0);
    (2) Global Gauss identity XOR_v G_v = 0;
    (3) Note: exact open 4x1 ladder has E = 3*4 + 1 = 13 links (4+4+5), V = 10, E - (V-1) = 4 = P!
        (Also resolves v1's 14-link typo: 2x5 vertices with 4 plaquettes has 13 links, not 14!). -/
theorem cert_ladder_4x1_exact_incidence :
    (∀ v : Fin 10, ∀ p : Fin 4,
      parityBits 13 (ladder4x1StarMask v.val &&& ladder4x1PlaqMask p.val) = 0) ∧
    ((List.finRange 10).foldl (fun acc v => acc ^^^ ladder4x1StarMask v.val) 0 = 0) := by
  decide

end LgtRecoverabilityWilsonV2
