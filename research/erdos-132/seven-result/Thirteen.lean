import Std

/-! Exact spectra for the four seven-concyclic thirteen-site configurations. -/
namespace SevenConcyclic

abbrev Point := Int × Int

def squared (p q : Point) : Int :=
  (p.1 - q.1)^2 + (p.2 - q.2)^2

def sites (e f : Int) : List Point :=
  [(-2,-1), (-2,1), (2,-1), (-1,-2), (-1,2), (1,-2), (1,2),
    (1,0), (-1,0), (0,1), (0,-1), (3*e,0), (0,3*f)]

def pairs : List Point → List Int
  | [] => []
  | p :: ps => ps.map (squared p) ++ pairs ps

def labels : List Int := [2,4,8,10,16,18,20,26]
def configurations := [sites (-1) (-1), sites (-1) 1, sites 1 (-1), sites 1 1]

def spectrum (ps : List Point) : List Nat :=
  labels.map fun d => (pairs ps).count d

set_option maxRecDepth 16384
set_option maxHeartbeats 1600000

theorem four_witnesses :
    configurations.all (fun ps =>
      ps.length == 13 && decide ps.Nodup &&
      (ps.filter (fun p => squared (0,0) p == 5)).length == 7 &&
      (pairs ps).length == 78 && (pairs ps).all labels.contains) = true := by decide

theorem four_spectra :
    configurations.map spectrum =
      [[18,14,11,17,5,4,6,3], [18,14,10,17,5,4,7,3],
       [17,14,11,17,5,4,6,4], [17,14,10,17,5,4,7,4]] := by decide

theorem spectra_distinct : (configurations.map spectrum).Nodup := by decide

#print axioms four_witnesses
#print axioms four_spectra
#print axioms spectra_distinct
end SevenConcyclic
