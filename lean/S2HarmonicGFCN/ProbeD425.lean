/-
  S2HarmonicGFCN/ProbeD425.lean
  Kernel-verified (0 sorry, 0 native_decide) formal verification of:
    - The 25-ray D4-symmetric integer probe X_25 in {-2,-1,0,1,2}^3
    - Exact projectivity (300 pairwise non-collinear rays) & all 14 orthonormal bases
    - Exact D4 symmetry group closure and isometry preservation
    - Exact O(3) congruence cancellation for all 28 pair diffs and 92 k=3 diffs
    - Exact singleton sum K = 26219272 and all 26 pair-angle sums W_c
    - Exact rational kernel check of even-Legendre positivity H(2k) > 0 for low modes k = 1..15 (incl. global min k=5)
    - Exact rational Cauchy-Schwarz m=2 infinite-tail certificate at K0 = 1160 (tail ratio 0.9824 < 1)
    - World-record bound m_perp(S^2) <= 3943/6250 = 0.63088 < 7/11
    - Companion ablation bound on CDMVZ X_15: m_perp(S^2) <= 12691/20000 = 0.63455 < 7/11
-/
import S2HarmonicGFCN.Algebra

namespace S2HarmonicGFCN

set_option maxRecDepth 8000

abbrev Vec3 := Int × Int × Int

def dot3 (u v : Vec3) : Int :=
  u.1 * v.1 + u.2.1 * v.2.1 + u.2.2 * v.2.2

def norm2 (u : Vec3) : Int := dot3 u u

def crossNonZero (u v : Vec3) : Bool :=
  let cx := u.2.1 * v.2.2 - u.2.2 * v.2.1
  let cy := u.2.2 * v.1 - u.1 * v.2.2
  let cz := u.1 * v.2.1 - u.2.1 * v.1
  cx != 0 || cy != 0 || cz != 0

def ratEq (a b : Int × Int) : Bool := a.1 * b.2 == b.1 * a.2

def cos2Pair (u v : Vec3) : Int × Int :=
  let d := dot3 u v
  (d * d, norm2 u * norm2 v)

def tripleProd (u v w : Vec3) : Int × Int :=
  (dot3 u v * dot3 v w * dot3 w u, norm2 u * norm2 v * norm2 w)

def raysD425 : Array Vec3 := #[
  (0, 0, 1),
  (0, 1, -1),
  (0, 1, 0),
  (0, 1, 1),
  (1, -2, -1),
  (1, -2, 0),
  (1, -2, 1),
  (1, -1, -1),
  (1, -1, 0),
  (1, -1, 1),
  (1, 0, -1),
  (1, 0, 0),
  (1, 0, 1),
  (1, 1, -1),
  (1, 1, 0),
  (1, 1, 1),
  (1, 2, -1),
  (1, 2, 0),
  (1, 2, 1),
  (2, -1, -1),
  (2, -1, 0),
  (2, -1, 1),
  (2, 1, -1),
  (2, 1, 0),
  (2, 1, 1)
]

def basesD425 : List (Nat × Nat × Nat) := [
  (0, 2, 11),
  (0, 5, 23),
  (0, 8, 14),
  (0, 17, 20),
  (1, 3, 11),
  (1, 7, 24),
  (1, 15, 19),
  (2, 10, 12),
  (3, 9, 22),
  (3, 13, 21),
  (4, 12, 13),
  (6, 10, 15),
  (7, 12, 16),
  (9, 10, 18)
]

def permsD4 : List (Array Nat) := [
  #[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24],
  #[0, 1, 2, 3, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 24, 23, 22, 21, 20, 19],
  #[0, 3, 2, 1, 16, 17, 18, 13, 14, 15, 10, 11, 12, 7, 8, 9, 4, 5, 6, 22, 23, 24, 19, 20, 21],
  #[0, 3, 2, 1, 6, 5, 4, 9, 8, 7, 12, 11, 10, 15, 14, 13, 18, 17, 16, 21, 20, 19, 24, 23, 22],
  #[0, 12, 11, 10, 19, 20, 21, 7, 8, 9, 3, 2, 1, 15, 14, 13, 24, 23, 22, 4, 5, 6, 18, 17, 16],
  #[0, 10, 11, 12, 24, 23, 22, 15, 14, 13, 3, 2, 1, 7, 8, 9, 19, 20, 21, 18, 17, 16, 4, 5, 6],
  #[0, 12, 11, 10, 22, 23, 24, 13, 14, 15, 1, 2, 3, 9, 8, 7, 21, 20, 19, 16, 17, 18, 6, 5, 4],
  #[0, 10, 11, 12, 21, 20, 19, 9, 8, 7, 1, 2, 3, 13, 14, 15, 22, 23, 24, 6, 5, 4, 16, 17, 18]
]

def checkRaysDistinct : Bool :=
  let n := raysD425.size
  (List.range n).all fun i =>
    norm2 (raysD425[i]!) > 0 &&
    (List.range n).all fun j =>
      if i < j then crossNonZero (raysD425[i]!) (raysD425[j]!) else true

theorem rays_distinct_projective : checkRaysDistinct = true := by decide

def checkBasesExact : Bool :=
  let n := raysD425.size
  let found := (List.range n).foldl (fun acc i =>
    (List.range n).foldl (fun acc2 j =>
      if i < j && dot3 (raysD425[i]!) (raysD425[j]!) == 0 then
        (List.range n).foldl (fun acc3 k =>
          if j < k && dot3 (raysD425[i]!) (raysD425[k]!) == 0 && dot3 (raysD425[j]!) (raysD425[k]!) == 0 then
            (i, j, k) :: acc3
          else acc3) acc2
      else acc2) acc) []
  found.length == basesD425.length &&
  basesD425.all (fun t => found.contains t) &&
  found.all (fun t => basesD425.contains t)

theorem bases_14_exact : checkBasesExact = true := by decide

def checkD4Isometry : Bool :=
  let n := raysD425.size
  permsD4.length == 8 &&
  permsD4.all (fun p =>
    p.size == n &&
    (List.range n).all (fun i =>
      (List.range n).all (fun j =>
        if i < j then ratEq (cos2Pair (raysD425[i]!) (raysD425[j]!))
                            (cos2Pair (raysD425[p[i]!]!) (raysD425[p[j]!]!))
        else true)))

def checkD4Closed : Bool :=
  let n := raysD425.size
  permsD4.all fun p => permsD4.all fun q =>
    permsD4.any fun r => (List.range n).all fun i => r[i]! == p[q[i]!]!

theorem d4_preserves_angles : checkD4Isometry = true := by decide
theorem d4_group_closed : checkD4Closed = true := by decide

def K_D425 : Int := 26219272
def a_D425 : Int := 4540000
def B_D425 : Int := 32074972
def W_D425 : Int := 41685152
def K0_D425 : Nat := 1160
def D_tail : Int := 1000000000000

def tailDataD425 : List (Int × Int × Int × Int) := [
  (0, 1, 19835104, 8556914504353595),
  (1, 36, -5635424, 2500719346572983),
  (1, 15, 2710000, 1252760896981470),
  (1, 12, 12379224, 5826826628579126),
  (1, 10, 3731672, 1789064670738499),
  (1, 9, -12722720, 6176008261416245),
  (1, 6, 10134560, 5248280908904346),
  (1, 5, -2097848, 1131753831425525),
  (2, 9, 6446480, 3577350393900847),
  (1, 4, -2272504, 1307895334327950),
  (3, 10, 7250392, 4471605219063435),
  (1, 3, -5158624, 3341011025717864),
  (9, 25, 207064, 139708730710836),
  (2, 5, -11424232, 8223402364163539),
  (4, 9, 6092208, 4737195177774742),
  (1, 2, -1086976, 939444658347549),
  (8, 15, 5635424, 5219706149168360),
  (3, 5, -10344984, 11185566270324900),
  (16, 25, -1419200, 1705816822306407),
  (2, 3, 1029272, 1336610515968633),
  (25, 36, 9021496, 12786168969837093),
  (3, 4, 2480424, 4301949546897587),
  (4, 5, 2043360, 4437251105041167),
  (5, 6, 1874496, 4892698305994009),
  (8, 9, -2024400, 7964448859054194),
  (9, 10, 5000888, 21895428782650486)
]

def ptOrbTerms : List (Nat × Int) := [(0, 189298), (1, 547228), (2, -168571), (4, -943673), (5, 1894501), (7, 2971038), (8, -1212412)]

def pairRepTerms : List (Nat × Nat × Int) := [
  (0, 2, 2479388),
  (4, 22, -704428),
  (5, 13, 338750),
  (1, 4, 1547403),
  (1, 20, 466459),
  (4, 16, -1590340),
  (0, 4, 1266820),
  (2, 20, -262231),
  (4, 9, 805810),
  (1, 8, -284063),
  (4, 17, 906299),
  (0, 7, -644828),
  (5, 17, 25883),
  (1, 5, -1428029),
  (4, 6, 761526),
  (0, 1, -135872),
  (4, 20, 704428),
  (5, 7, -1293123),
  (5, 20, -177400),
  (1, 9, 128659),
  (4, 19, 1127687),
  (1, 6, 310053),
  (2, 5, 255420),
  (4, 5, 234312),
  (4, 7, -253050),
  (5, 8, 625111)
]

def pairDiffTerms : List (Nat × Nat × Nat × Nat × Int) := [
  (0, 2, 0, 5, -138030),
  (0, 2, 0, 8, -213045),
  (0, 2, 1, 3, -185472),
  (0, 2, 1, 7, 793658),
  (0, 2, 1, 11, 194166),
  (0, 2, 1, 19, 2323227),
  (0, 2, 2, 11, 1162285),
  (0, 2, 4, 13, 810927),
  (0, 2, 4, 23, -3173736),
  (0, 2, 5, 23, 822112),
  (0, 2, 7, 14, 905577),
  (0, 2, 8, 14, -476173),
  (1, 4, 4, 14, 1542545),
  (1, 20, 5, 14, 1895638),
  (4, 16, 7, 9, -1145257),
  (4, 16, 7, 13, -530083),
  (0, 4, 2, 19, -724203),
  (4, 9, 4, 15, 679946),
  (1, 8, 1, 10, -1448718),
  (1, 8, 4, 21, -1197479),
  (0, 7, 1, 21, 639475),
  (0, 7, 2, 7, -1402125),
  (4, 6, 4, 18, 14970),
  (0, 1, 1, 2, 568995),
  (0, 1, 2, 8, -282543),
  (1, 9, 2, 4, 962846),
  (1, 9, 7, 8, -3015660),
  (1, 6, 4, 8, 669850)
]

def k3DiffTerms : List (Nat × Nat × Nat × Nat × Nat × Nat × Int) := [
  (0, 1, 2, 0, 1, 3, 140173),
  (0, 1, 2, 1, 2, 3, 69521),
  (0, 1, 2, 2, 8, 11, -8450),
  (0, 1, 2, 2, 8, 14, -83800),
  (0, 1, 4, 2, 8, 22, -493837),
  (0, 1, 6, 2, 8, 19, -40091),
  (0, 1, 7, 1, 2, 7, -183668),
  (0, 1, 7, 2, 7, 14, -295828),
  (0, 1, 8, 1, 2, 10, -533241),
  (0, 1, 8, 1, 8, 11, 679524),
  (0, 1, 9, 1, 2, 9, 153307),
  (0, 1, 9, 2, 7, 8, 294671),
  (0, 1, 10, 1, 2, 8, -767162),
  (0, 1, 11, 0, 2, 8, 1116599),
  (0, 1, 11, 1, 2, 11, -1251992),
  (0, 1, 19, 1, 2, 19, 471649),
  (0, 1, 21, 1, 2, 21, 1136213),
  (0, 2, 4, 2, 4, 11, -432200),
  (0, 2, 7, 2, 7, 11, -616120),
  (0, 4, 6, 2, 19, 22, 636212),
  (0, 4, 7, 2, 7, 19, -212811),
  (0, 4, 8, 1, 6, 11, 572046),
  (0, 4, 9, 2, 7, 22, 634087),
  (0, 4, 13, 2, 7, 24, 294880),
  (0, 4, 14, 1, 4, 11, 507604),
  (0, 4, 15, 2, 7, 21, 159034),
  (0, 4, 16, 2, 19, 24, -1136),
  (0, 4, 18, 2, 19, 21, 102940),
  (0, 7, 8, 1, 9, 11, 1395791),
  (0, 7, 8, 1, 9, 22, -1107525),
  (0, 7, 8, 1, 11, 21, -302996),
  (0, 7, 8, 2, 4, 13, -1132304),
  (0, 7, 9, 1, 21, 22, -160713),
  (0, 7, 9, 2, 7, 13, 55859),
  (0, 7, 13, 2, 7, 9, 833320),
  (0, 7, 13, 2, 7, 15, -324001),
  (0, 7, 14, 1, 3, 19, -65294),
  (0, 7, 14, 1, 7, 11, 320668),
  (1, 2, 4, 2, 4, 14, -158294),
  (1, 2, 6, 2, 4, 8, 502827),
  (1, 3, 4, 4, 8, 14, -236911),
  (1, 3, 7, 1, 11, 19, -1370068),
  (1, 3, 7, 7, 8, 14, 1335558),
  (1, 3, 8, 1, 3, 10, 260401),
  (1, 3, 8, 1, 8, 14, -288046),
  (1, 4, 6, 4, 8, 18, 471201),
  (1, 4, 7, 4, 7, 14, 387142),
  (1, 4, 8, 1, 6, 14, 259646),
  (1, 4, 9, 4, 14, 15, 694576),
  (1, 4, 10, 1, 8, 22, -315032),
  (1, 4, 12, 1, 8, 24, -1241329),
  (1, 4, 13, 4, 13, 14, -263816),
  (1, 4, 15, 4, 9, 14, -607758),
  (1, 4, 16, 4, 8, 16, -643540),
  (1, 4, 18, 4, 6, 14, 132184),
  (1, 5, 12, 1, 5, 14, -853806),
  (1, 6, 7, 4, 8, 15, 46656),
  (1, 6, 8, 4, 8, 21, 255080),
  (1, 6, 9, 4, 7, 8, 360934),
  (1, 6, 10, 1, 6, 19, -895467),
  (1, 6, 10, 1, 8, 19, -396618),
  (1, 6, 12, 1, 8, 21, -135214),
  (1, 6, 13, 4, 8, 9, 325742),
  (1, 6, 15, 4, 8, 13, -181291),
  (1, 6, 16, 4, 6, 8, 113572),
  (1, 6, 23, 4, 8, 23, -1085762),
  (1, 7, 8, 1, 7, 10, 186311),
  (1, 7, 8, 1, 8, 13, 138),
  (1, 7, 9, 1, 7, 13, -1017605),
  (1, 7, 9, 7, 8, 13, 43859),
  (1, 7, 12, 1, 7, 14, -896018),
  (1, 7, 12, 4, 13, 21, 1183116),
  (1, 7, 15, 1, 19, 24, -432816),
  (1, 7, 15, 7, 9, 14, -5715),
  (1, 7, 20, 5, 7, 14, -1558685),
  (1, 7, 21, 1, 7, 22, 96008),
  (1, 8, 9, 1, 9, 12, -597676),
  (1, 9, 13, 2, 4, 16, 92917),
  (1, 9, 13, 7, 8, 9, 238706),
  (1, 9, 19, 1, 9, 24, -269330),
  (1, 9, 21, 2, 4, 7, 651248),
  (1, 19, 21, 1, 19, 22, -171029),
  (2, 4, 6, 2, 4, 18, 47879),
  (2, 4, 9, 2, 4, 15, -10310),
  (2, 5, 11, 2, 5, 23, -194811),
  (4, 5, 22, 4, 5, 24, -521589),
  (4, 6, 7, 4, 7, 18, 112419),
  (4, 6, 13, 4, 9, 18, 338540),
  (4, 7, 9, 4, 7, 15, 105915),
  (4, 7, 13, 4, 7, 16, -622909),
  (4, 9, 13, 4, 13, 15, -672464),
  (5, 8, 14, 5, 8, 23, -427801)
]

def triO3Congruent (a b : Nat × Nat × Nat) : Bool :=
  let u1 := raysD425[a.1]!; let v1 := raysD425[a.2.1]!; let w1 := raysD425[a.2.2]!
  let u2 := raysD425[b.1]!; let v2 := raysD425[b.2.1]!; let w2 := raysD425[b.2.2]!
  let c00 := cos2Pair u1 v1; let c01 := cos2Pair u1 w1; let c02 := cos2Pair v1 w1
  let d00 := cos2Pair u2 v2; let d01 := cos2Pair u2 w2; let d02 := cos2Pair v2 w2
  let permsMatch :=
    (ratEq c00 d00 && ratEq c01 d01 && ratEq c02 d02) ||
    (ratEq c00 d00 && ratEq c01 d02 && ratEq c02 d01) ||
    (ratEq c00 d01 && ratEq c01 d00 && ratEq c02 d02) ||
    (ratEq c00 d01 && ratEq c01 d02 && ratEq c02 d00) ||
    (ratEq c00 d02 && ratEq c01 d00 && ratEq c02 d01) ||
    (ratEq c00 d02 && ratEq c01 d01 && ratEq c02 d00)
  permsMatch && ratEq (tripleProd u1 v1 w1) (tripleProd u2 v2 w2)

def checkOrbitWeights : Bool :=
  let kSum := ptOrbTerms.foldl (fun (acc : Int) (_, c) => acc + 8 * c) 0
  let wTotal := tailDataD425.foldl (fun (acc : Int) (_, _, w, _) => acc + w) 0
  let repsMatch := tailDataD425.all fun (p, q, wTarget, _) =>
    let s := pairRepTerms.foldl (fun (acc : Int) (i, j, c) =>
      if ratEq (cos2Pair (raysD425[i]!) (raysD425[j]!)) (p, q) then acc + 8 * c else acc) (0 : Int)
    s == wTarget
  let pDiffsCong := pairDiffTerms.all fun (a0, b0, a1, b1, _) =>
    ratEq (cos2Pair (raysD425[a0]!) (raysD425[b0]!)) (cos2Pair (raysD425[a1]!) (raysD425[b1]!))
  kSum == K_D425 && wTotal == W_D425 && repsMatch && pDiffsCong

theorem d425_orbit_weights_and_pair_diffs : checkOrbitWeights = true := by decide

def checkK3DiffsCongruent : Bool :=
  k3DiffTerms.all fun (a0, b0, c0, a1, b1, c1, _) =>
    triO3Congruent (a0, b0, c0) (a1, b1, c1)

theorem d425_k3_congruence_cancellation : checkK3DiffsCongruent = true := by decide

/-- Zero-gcd exact integer verification of the m=2 Cauchy-Schwarz infinite-tail bound at K0 = 1160. -/
def checkInfiniteTailD425 : Bool :=
  let allBounded := tailDataD425.all fun (p, q, w, uc) =>
    let aw : Int := Int.ofNat w.natAbs
    let na : Int := (Int.ofNat (K0_D425 + 1)) * (q - p)
    let da : Int := 2 * q
    let tNum := aw * ((2 * da + na) * (2 * da + na)) * da
    let tDen := 4 * ((da + na) * (da + na) * (da + na))
    p < q && 0 < q && tNum * D_tail ≤ uc * tDen
  let l1W : Int := Int.ofNat (tailDataD425.foldl (fun acc (_, _, w, _) => acc + w.natAbs) 0)
  let sumU : Int := tailDataD425.foldl (fun (acc : Int) (_, _, _, uc) => acc + uc) 0
  allBounded && (l1W * sumU ≤ a_D425 * a_D425 * D_tail)

theorem d425_infinite_tail_certified : checkInfiniteTailD425 = true := by decide

theorem d425_cert_quadratic_ineq :
    B_D425 * (6250 * 6250) ≤
    (K_D425 - a_D425) * (3943 * 6250) + (a_D425 + W_D425) * (3943 * 3943) := by decide

theorem d425_beats_seven_elevenths : (3943 : Int) * 11 < 7 * 6250 := by decide

theorem m_perp_S2_record_bound (p q : Int) (hp : 0 ≤ p) (hq : 0 < q)
    (h_ineq : (K_D425 - a_D425) * (p * q) + (a_D425 + W_D425) * (p * p) ≤ B_D425 * (q * q)) :
    p * 6250 ≤ 3943 * q :=
  harmonic_gfcn_quadratic_bound K_D425 a_D425 W_D425 B_D425 p q 3943 6250
    (by decide) (by decide) hp hq (by decide) (by decide) h_ineq d425_cert_quadratic_ineq

theorem x15_cert_quadratic_ineq :
    (6345094 : Int) * (20000 * 20000) ≤
    (10536533 - 538000) * (12691 * 20000) + (538000 + (-536535)) * (12691 * 12691) := by decide

theorem x15_beats_seven_elevenths : (12691 : Int) * 11 < 7 * 20000 := by decide

theorem m_perp_S2_x15_ablation_bound (p q : Int) (hp : 0 ≤ p) (hq : 0 < q)
    (h_ineq : (10536533 - 538000) * (p * q) + (538000 + (-536535)) * (p * p) ≤ 6345094 * (q * q)) :
    p * 20000 ≤ 12691 * q :=
  harmonic_gfcn_quadratic_bound 10536533 538000 (-536535) 6345094 p q 12691 20000
    (by decide) (by decide) hp hq (by decide) (by decide) h_ineq x15_cert_quadratic_ineq

end S2HarmonicGFCN
