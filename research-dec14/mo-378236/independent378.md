# Independent review of MO 378236

I found no mismatch, vacuous case or circular dependency in the proof sources. This review covers the supplied [MathOverflow question](https://mathoverflow.net/questions/378236/lengths-of-cycles-in-non-crossing-partitions), the saved statement and metadata, both Lean proof files, and the replay script. I examined the source and carried out an independent finite check. I did not repeat the Lean builds.

## What the theorem counts

The four definitions are byte-for-byte identical to the supplied statement. Its theorem agrees with the JSON target, the standalone solution, the internal result, and the replay example after adjusting declaration names. The two proof files share the same body in `JointCycles`. The site wrapper uses `type_of% @OMA.S_mo_378236.main` as its target and `JointCycles.result` as its proof.

In Mathlib, `finRotate_apply` sends a label to its successor modulo n and `Equiv.Perm.mul_apply` composes right to left. Thus the complement is exactly h = η⁻¹ ∘ g. Profile index i records length i + 1. The equality in `site_count` includes fixed points, and `site_profile` proves that comparison at these n indices is exhaustive. The parameter k is the sum of the first profile. When an external k is specified, the count is zero unless that sum equals k.

## Why the geometric interpretation agrees for every positive n

The source takes the cycle-total criterion as given. The following independent argument explains its equivalence with the usual oriented noncrossing permutations. This argument is outside the formal Lean target.

For n = 1 the unique permutation has one cycle in each profile. For n > 1, if neither g nor h fixes a label, each has at most n/2 cycles. If one fixes x, the other moves x, since η has no fixed point. Erase x from the cycle notation of g, h and η. The resulting permutations still satisfy h′ = (η′)⁻¹ ∘ g′. Indeed, when g fixes x, erasing x from η⁻¹ ∘ g simply skips x in η⁻¹. When h fixes x, use g = η ∘ h in the same way. The sum of the two cycle counts drops by one. This proves the upper bound n + 1 by induction and shows that equality descends and ascends in each deletion.

In the first case, reinserting x adds a singleton to g. In the second, g(x) = η(x), so reinsertion places x immediately before its circular successor in that successor's block. Both preserve cyclic orientation and noncrossing, since the two adjacent labels have no intervening vertex. Thus equality implies the geometric condition by induction.

Conversely, an oriented noncrossing partition has a singleton or two circularly adjacent labels in the same block. In the absence of singletons, choose a shortest forward gap between consecutive elements of a block. If the gap contains a vertex, the entire block of that vertex lies in the gap to avoid crossing its chord. This gives a shorter gap, a contradiction. Hence g fixes a point or g(x) = η(x). Either deletion preserves the geometric condition, giving equality by induction.

## Counting and edge cases

The tally uses pairs (g, h) with h ∘ g⁻¹ a long cycle. Fixing that product to η⁻¹ recovers the required h uniquely. Conjugation identifies all such sections, and `long_fin` gives (n − 1)! sections, including one when n = 1. The proof cancels a strictly positive factorial. Neither the repeated parts nor the choice of a particular long cycle introduces an extra factor.

Marking a singleton in the first profile counts each pair once per fixed point of g. In the other profile, a distinct length d contributes (d − 1) times the multiplicity of d − 1 **after** shortening one d. This counts the insertion positions even when d − 1 was present already. The summation uses distinct d and `cancellation` supplies the old multiplicity of d when weights are included. For d = 1 the coefficient is zero and induction is never invoked on a profile with a zero part. The initial singleton case is separate. All compatible profiles at positive n have positive cycle totals and a strictly positive right side in the formula, so the positive branch forces an actual witness.

The zero branch for an incorrect cycle total follows immediately from the definition of `jointCount`. A wrong weighted size is excluded by `valid_of_match` on either side. Since the permutation subtype is finite, `Nat.card` cannot be zero through infinitude.

## Independent attempt to find counterexamples

The predeclared test was to find a difference between the direct geometric criterion and the cycle-total criterion, or a wrong count for any ordered pair of size-n profiles, for 1 ≤ n ≤ 8. The accompanying `independent378.py` constructs cycles from images and checks orientation and polygon edge crossings directly. It also checks the Narayana marginals. It passed for 46,233 permutations and 918 ordered profile pairs. The finite check does not address unbounded malformed profiles, which the weighted-size argument handles.

| n | Permutations | Profile pairs | Nonempty pairs | Noncrossing |
|---|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 |
| 2 | 2 | 4 | 2 | 2 |
| 3 | 6 | 9 | 3 | 5 |
| 4 | 24 | 25 | 6 | 14 |
| 5 | 120 | 49 | 10 | 42 |
| 6 | 720 | 121 | 20 | 132 |
| 7 | 5,040 | 225 | 33 | 429 |
| 8 | 40,320 | 484 | 60 | 1,430 |

## Trust and attribution

The standalone proof imports Mathlib and does not declare the upstream placeholder. The site source mentions the upstream theorem only to obtain its type. The replay script checks dependencies reachable from the standalone solution, including opaque bodies, rejects the source theorem, unsafe or partial declarations and axioms beyond `propext`, `Classical.choice`, and `Quot.sound`, and requests a replay in an empty Lean environment at trust level zero. Its default import is the standalone module. A claim of replaying the site module itself would require a separate run against that module.

The two-factor formula appears in [Bédard and Goupil, Theorem 3.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/5E75D5E791537FD14E66F836D13620C1/S0008439500009784a.pdf/poset_of_conjugacy_classes_and_decomposition_of_products_in_the_symmetric_group.pdf#page=7). [Goulden and Jackson, p. 358](https://uwaterloo.ca/math/sites/default/files/uploads/documents/gjeurjc1992.pdf#page=2) explicitly identify Theorem 2.2 as the two-factor result and Theorem 3.2 as its generalization. Both theorem numbers used across the source and the proof are appropriate. The formula is classical.
