import Std

/-! Exact squared Euclidean distances among fourteen explicit lattice points.
    Run with Lean 4.33.1: lean Fourteen.lean. -/
namespace EightConcyclic

abbrev Point := Int × Int

def squared (p q : Point) : Int :=
  (p.1 - q.1)^2 + (p.2 - q.2)^2

def sites : List Point :=
  [(-2,-1), (-2,1), (2,-1), (2,1), (-1,-2), (-1,2), (1,-2), (1,2),
   (0,-1), (0,1), (-1,0), (1,0), (3,0), (0,3)]

def pairs : List Point → List Int
  | [] => []
  | p :: ps => ps.map (squared p) ++ pairs ps

def labels : List Int := [2,4,8,10,16,18,20,26]

set_option maxRecDepth 8192
set_option maxHeartbeats 800000

theorem fourteen_distinct : sites.length = 14 ∧ sites.Nodup := by decide

theorem eight_on_circle :
    (sites.filter fun p => squared (0,0) p == 5).length = 8 ∧
    (3,0) ∈ sites ∧ squared (0,0) (3,0) = 9 := by decide

theorem full_spectrum :
    (pairs sites).length = 91 ∧ labels.Nodup ∧ labels.length = 8 ∧
    (pairs sites).all (fun t => labels.contains t) = true ∧
    labels.map (fun d => (pairs sites).count d) = [20,16,12,20,6,5,8,4] := by decide

#print axioms fourteen_distinct
#print axioms eight_on_circle
#print axioms full_spectrum
end EightConcyclic
