# Obstructions to some candidate orders

These calculations concern the events defined by [Borga, Gwynne and Park, Sections 2.4 and 2.5](https://arxiv.org/pdf/2212.00534v2#page=17). They do not give negative unconditional covariances for the diagonal crossings in Question 2.2.

## The uniform noncrossing partition

Order noncrossing partitions by coarsening, so that connectivity indicators are increasing. In NC(4), each of the two opposite diagonals 1~3 and 2~4 is present in exactly four of the fourteen partitions. Their intersection requires the top partition. The covariance is 1/14 − (4/14)² = −1/98.

## One infinite row

Index successive orange gaps by the integers, each unit corresponding to two signs. Write C_m for the m-th Catalan number and t_m=C_m/4^m. A pair of gaps at distance m is connected in the upper half exactly when the intervening 2m signs form a Dyck word, an event of probability t_m. For positive a,b,c the two events

- 0~(a+b)
- a~(a+b+c)

force all four endpoints to be in the same block, by noncrossing. The joint probability is t_a t_b t_c because the three successive Dyck intervals are disjoint. Taking a=b=1,c=2 gives marginal probabilities 2/16 and 5/64, and joint probability 2/256. The covariance is −1/512.

The same counterexample persists for a left-wired partition if the wired wall is sufficiently distant. The only possible change requires a distinguished vertex to be a prefix minimum from that wall, an event whose probability is at most the half-line survival probability of a simple random walk over that distance. This tends to zero by the reflection principle. There are just four such vertices. The same holds with both ends wired separately at large distances.

## A shared opposite row

Conditioning on the whole lower row can produce negative covariance for nested orange crossings even though the lower row is common to the boxes. In the following examples orange gaps have even absolute indices and a gap interval [a,b] uses sites a+1 through b. An incoming occupied lower stub at gap j means a minus sign at site j. An outgoing occupied stub at j means a plus sign at site j+1.

- For the inclusive rule use [0,11] and [7,8]. Occupy just the incoming lower stubs at 6 and 8, and outgoing stubs at 0,6,10. The lower word is given in the check below. Among 2048 upper words, the two events have counts 964 and 1024, with intersection 480. The conditional covariance is −1/1024.
- For the literal rule use [−1,6] and [1,4]. Occupy just the incoming lower stub at 4 and outgoing stub at 0. Among 128 upper words, the counts are 25 and 16, with intersection 3. The conditional covariance is −1/1024.

The short script in 'defects.py' independently checks these counts by direct Dyck classes and boundary minima.
