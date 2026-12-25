# Fourteen points in a square: the optimum in Heilbronn's triangle problem

BIOSxDELIRIUM lab (with Claude Opus 5.6), 25 December 2026.

**Theorem.** Among 14 points in a closed square of area one, the smallest of the 364 triangles has area at most

    A14 = 0.024303979620992486748201957810015583...,

the smallest positive root of 320 A^3 + 768 A^2 - 60 A + 1. Equality holds only for the arrangement below, up to the symmetries of the square and relabelling.

The arrangement was found by Mark Beyleveld (August 2006); its exact form is due to Rhys Chappell (August 2026). What is new here is the upper bound and the uniqueness.

## 1. The arrangement

Let a = 0.0776206... be the root of 8 a^3 - 12 a^2 - 12 a + 1 between 0.07762 and 0.077621. With

    s = (1 - a + 2a^2)/5,  u = (5 - 12a + 4a^2)/14,  v = (9 + 26a + 38a^2)/35,  w = (1 + 4a + 12a^2)/10

the points are (a,0), (1-a,0), (a,1), (1-a,1), (0,s), (0,1-s), (1,s), (1,1-s), (u,v), (1-u,v), (u,1-v), (1-u,1-v), (1/2,w), (1/2,1-w). Eight of them lie on the sides, two on each. The least determinant (twice the area) is

    m = 1/10 - (3/5) a - (4/5) a^2 = 0.048607959241984973496...

`last/local_square.py` checks in the field Q(a) that 26 triangles attain m, and with interval arithmetic that every other triangle is larger by a factor above 1.0140.

## 2. What a competitor must satisfy

Measure determinants in units of m. A competitor has 14 points in the unit square and every determinant at least 1 in absolute value.

* (a) Twice the hull area is at most 2/m < 41.146, a single determinant is at most 1/m < 20.573.
* (b) For probability weights w on the points, the sum of w_i w_j w_k D_ijk^2 over i < j < k is the determinant of the weighted covariance matrix. Each coordinate has variance at most 1/4, so the sum is at most 1/16, that is at most 1/(16 m^2) < 26.452506 in our units.
* (c) Deleting a hull vertex that exposes e new hull vertices lowers the doubled hull area by at least e + 1, because the part cut off consists of e + 1 triangles.
* (d) A triangle with k of the points inside has determinant at least 7.4, 8, 14, 17.4, 20.5, 22.5 for k = 2,...,7. Twelve points in convex position need a doubled hull area above 43.6.

The value 8 in (d) for k = 3 is the theorem of Yang, Zhang and Zeng on six points in a triangle (Chinese Ann. Math. Ser. A 13, 1992, 503–515). We do not quote it: `check/constants.sh` proves all bounds of (d) with the same search and the same checker. These runs use neither (a) nor (b), and the run for k uses only the entries for smaller k. (The script also proves bounds for 11 and 13 points in convex position. Only our disk cases need them. The checker has entries for eight and more points inside, too; they decide nothing here, because 22.5 > 20.573 already excludes such a triangle.)

(a), (b) and (d) hold for every subset of a competitor. The caps on the hull area used for 13, 12 and 11 points are stronger, and they hold only for *peeled* subsets, those obtained from the competitor by deleting hull vertices one after another. A hull with three vertices is impossible: at least eight points would lie inside, and 22.5 > 20.573. So is a hull with twelve or more, because 43.6 > 41.146. Now let n points with h hull vertices remain after k = 14 - n deletions. The hull had at most 11 vertices at the start, so the deletions exposed at least h - 11 + k vertices, and by (c) the doubled hull area is at most

    2/m - max(k, h - 11 + 2k).

| points | h = 4 to 8 | h = 9 | h = 10 | h = 11 |
|---:|---:|---:|---:|---:|
| 14 | 41.146 | 41.146 | 41.146 | 41.146 |
| 13 | 40.146 | 40.146 | 40.146 | 39.146 |
| 12 | 39.146 | 39.146 | 38.146 | 37.146 |
| 11 | 38.2 | 37.2 | 36.2 | 35.2 |

These are the caps used by the programs, rounded up; `check/caps.py` derives them in fractions.

## 3. The search

The method is Rhys Chappell's (*Optimal Heilbronn configurations*, Zenodo 25134829, December 2026, MIT licence), who used it for 11, 12 and 13 points in the square. List the sign tables that a peeled subset of 11 points can have. Glue tables of n-1 points into tables of n points, for n = 12, 13, 14, keeping a table only if all its hull deletions are in the previous list. Exclude a table by an integer combination of weighted AM–GM inequalities in the logarithms of the determinants. We use his program with new caps for this problem and with (a) and (b) switched on at every level.

**What excludes a table.** Let y_t be the logarithm of |D_t|. It is at least 0, and at least the logarithm of 3 or of the entry in (d) if the triangle has one or more points inside; it is at most the logarithm of 20.573. Three kinds of relations are used: the three-term relations [oab][ocd] - [oac][obd] + [oad][obc] = 0 of five points, in which the signs of the table make one product the sum of the other two; the hull, or a triangle, cut into triangles, where the parts add up to at most the cap of section 2 or to the triangle; and (b). Weighted AM–GM turns each of them into a linear inequality in the y_t. A table is excluded if a nonnegative integer combination of these inequalities and bounds is contradictory. All logarithms are rounded outwards.

**Why the list for 11 points is complete.** Take h hull vertices, h = 4 to 11, numbered counterclockwise. For an inner point record for every hull vertex i how many of the rays from i to i+1, i+2, ... come before the ray to the point; this says on which side of each chord the point lies. A starting case is a multiset of 11 - h such records, up to rotation and reflection of the hull. It fixes all signs of triples with at least two hull vertices and some of the others. From there the search takes a triple of unknown sign and follows both signs, until the table is complete or excluded; signs forced by the relations among four and five points are filled in. The checker does not take the starting cases on trust: it builds all consistent records itself and verifies that the cases in the stream, with their images under the 2h symmetries, make up all multisets. It also follows both signs at every split.

**Why gluing misses nothing.** Let X be the table of a peeled subset of n points and A, B, Q consecutive hull vertices of it. Deleting A or B gives peeled subsets again, so the tables X-A and X-B are in the list for n-1 points, renumbered and perhaps reflected. They share C = X-A-B. Q is a hull vertex of C, and the rays from Q put the points of C in one definite order, which labels C in the same way in both tables. For every table of the list, every hull vertex A, every other hull vertex Q and both orientations the program looks up all tables of the list that contain the same labelled C. Such a pair leaves no sign open: a triple that misses A or B is read off one of the two tables, and a triple that contains both is positive, because AB is a hull edge. A candidate is dropped only if a three-term relation is violated or the table left after deleting some hull vertex, brought to its least form over all rotations and reflections, is not in the list for n-1 points. For a peeled subset neither happens. Deletions of inner points are not looked at, because they need not be peeled.

| points | tables after gluing | excluded | left |
|---:|---:|---:|---:|
| 11 | direct enumeration, 109,119,052 nodes | | 851,393 |
| 12 | 4,482,924 | 2,409,341 | 2,073,583 |
| 13 | 3,376,930 | 2,327,216 | 1,049,714 |
| 14 | 182,666 | 171,388 | 11,278 |

So every competitor has one of 11,278 sign tables, up to reflection. They are listed in `data/list14.txt.gz`. This step does not decide them; the square itself has to be used.

## 4. The square

**Normal position.** By a reflection of the square we may assume that the competitor has one of the listed tables itself. A parallelogram of least area around its points exists: the points contain a triangle of doubled area at least m, so the parallelograms of area at most 1 around them have heights bounded from below and sides bounded from above. Its area is at most 1, because the square contains the points. An orientation-preserving affine map takes it to the unit square and multiplies every |D| by the same factor, at least 1. So we get a competitor with the same table for which the unit square itself is a least-area enclosing parallelogram.

Look at the pair of vertical sides. The shear (x, y) -> (x + t (y - y0), y) has determinant 1 and keeps the horizontal sides, so the width in x cannot fall for small t of either sign; hence the intervals of y covered by the contacts on the left and on the right side meet. If both are single points, they have the same height y0. Then shear until a third point reaches one of the two sides. This happens at a finite t, because some point has another height; until then the width is 1, all heights stay, and the square is still a least-area parallelogram. So one of the two vertical sides now contains a whole hull edge. Do the same for the horizontal pair with a shear (x, y) -> (x, y + t (x - x0)). It does not change x, so the hull edge on the vertical side stays there and the two intervals on the vertical sides keep their lengths; and since the square is still of least area, these intervals meet again. After both shears choose in each pair a side whose interval is at least as long as the opposite one. Such a side contains a hull edge, and its interval contains an end of the opposite one; the points at these ends are the contacts r and s below. After a rotation by a multiple of 90 degrees the two chosen sides are the left and the bottom one. (This is section 3.2 of Chappell's *Heilbronn configurations in squares and triangles*, one of the papers in the same deposit.)

So there are hull edges ab on x = 0 and cd on y = 0 and hull vertices r on x = 1 and s on y = 1 with

    y_b <= y_r <= y_a,   x_c <= x_s <= x_d,   and counterclockwise order a, b <= c, d <= r <= s <= a.

Here <= in the order allows two of the points to coincide. For fixed a there are C(h+1,3) choices of d <= r <= s; 2h - 3 of them have r = a or d = s and are impossible. The program treats the remaining h (C(h+1,3) - 2h + 3) placements, some of which are impossible as well. Along the hull x does not fall from b to r and does not rise from r to a, and y does not fall from d to s and does not rise from s to c.

**Boxes.** For each table and each placement the search keeps a box: for every point integer bounds, in units of 2^-20, on x, y and 2 - x - y. It shrinks the box by the order relations above, by |D| >= m (times the entry in (d) if points lie inside the triangle), by products (the length of the edge ab times the distance x_v - x_u of two points is a sum of two determinants, likewise for cd), and by combinations of tangent inequalities; when nothing moves, it splits the box. A branch ends when a determinant or a product is too small on the whole box, when a combination of inequalities contradicts itself, when the bounds of a point leave nothing, or when the box lies in a neighbourhood of the arrangement (section 5). The last exit is open only for the sign table of the arrangement.

| hull | tables | placements | nodes | ends: triangle | product | combination | empty | neighbourhood |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 5 | 780 | 16,162 | 6,435 | 179 | 1,575 | 282 | 0 |
| 7 | 176 | 55,440 | 1,256,336 | 476,428 | 9,524 | 142,728 | 27,208 | 0 |
| 8 | 1,503 | 853,704 | 11,533,798 | 4,722,698 | 101,855 | 998,030 | 370,946 | 222 |
| 9 | 4,357 | 4,117,365 | 55,749,615 | 23,678,286 | 560,666 | 3,972,240 | 1,722,298 | 0 |
| 10 | 4,434 | 6,562,320 | 85,345,690 | 38,935,864 | 1,395,374 | 3,212,673 | 2,410,094 | 0 |
| 11 | 803 | 1,775,433 | 21,942,519 | 10,450,585 | 498,597 | 298,484 | 611,310 | 0 |

In total 175,844,120 nodes. Every box outside the neighbourhoods is excluded.

## 5. Near the arrangement

**Lemma** (second-order test, Chappell, section 2.2 of the same paper). Let 14 points lie in the unit square, each coordinate within 1/128 of the arrangement of section 1, with all determinants at least m in absolute value. Then they are the arrangement.

*Proof.* Let v be the vector of the 28 displacements and r its largest entry in absolute value, r <= R = 1/128. For a least triangle i, taken with positive sign, the determinant changes by g_i + q_i, where g_i is linear in v with |g_i| <= 6r, and q_i is twice the signed area of a triangle with corners in a square of side 2r, so |q_i| <= 4r^2. Since 6R + 4R^2 < m, these triangles keep their signs, so s_i = g_i + q_i >= 0. For each of the eight contacts let g_i be the displacement away from the wall and q_i = 0; again s_i >= 0.

There are positive multipliers L_i for the 26 triangles and the 8 contacts, with sum 1 over the triangles, for which the sum of L_i g_i is exactly zero. They are the exact solution of a linear system of 29 equations: five multipliers are fixed as fractions, and `local_square.py` proves with a Krawczyk test that the system for the other 29 has one and only one solution in a cube of half-width 1e-40, and that it is positive. The intervals that enclose this solution and the coordinates, not approximate values, go into the next step. Let G be the matrix of the 34 forms g_i. The program proves by an interval LDL^T factorisation that

    -(1/2) sum L_i Hess(D_i) + 10 G^T diag(L) G - (1/60) I        (first sum over the triangles)

is positive definite. As v^T Hess(D_i) v = 2 q_i, this gives |v|^2/60 <= - sum L_i q_i + 10 sum L_i g_i^2. Now the sum of L_i q_i equals the sum of L_i s_i, and g_i^2 = s_i (s_i - 2 q_i) + q_i^2 <= (6r + 12 r^2) s_i + q_i^2. Only triangles have q_i different from 0, and their multipliers add up to 1, so

    |v|^2/60 <= (10 (6r + 12 r^2) - 1) sum L_i s_i + 160 r^4.

The first bracket is negative for r <= R. If v is not 0, then 160 r^4 <= 160 R^2 |v|^2 < |v|^2/60, a contradiction. QED

`check/windows.py` produces the images of this cube under the eight symmetries of the square, in every labelling that gives the same sign table; the bounds are rounded inwards.

**Equality in the original square.** By sections 2 to 5 the normalised competitor is the arrangement, whose least determinant is exactly m. The factor of the affine map was therefore 1, and the original points are L p_i + c with |det L| = 1, where p_i are the points of the arrangement (moved, if necessary, by a symmetry of the square). They lie in the unit square [0,1]^2, so for each row (x, y) of L the values of x p + y q over the points (p, q) of the arrangement differ by at most 1. The contacts on opposite walls give differences of at least |x| + (1 - 2s)|y| and |y| + (1 - 2a)|x|, and both 1 - 2s = 0.6262... and 1 - 2a = 0.8447... exceed 1/2. If x y is not 0, the larger of the two exceeds the length of (x, y), because (p + q/2)^2 > p^2 + q^2 for p >= q > 0; if x y = 0, one of them is at least that length. So each row has length at most 1, with equality only along the axes, while |det L| = 1 needs two orthogonal rows of length 1. Hence L permutes the axes up to signs. The arrangement touches all four walls, so each coordinate of L p_i takes both ends of [0,1] or of [-1,0], and c is determined. The map is a symmetry of the square.

## 6. Independent checking

No statement above rests on trusting the search programs. What has to be trusted is the list of checking programs in the README, the compiler and the machine.

* The enumeration and the exclusion of whole tables are checked by `check/verify_stream.cpp`, the gluing is done by `check/glue_again.cpp`; both were written for our notes on 15 and 16 points in a disk. The checker generates the starting cases itself, follows every split, propagates signs, verifies every identity and recomputes every combination with logarithms in units of 2^-40. It accepted all 11,066 parts for 11 points (109,119,052 nodes, 45,743,155 certificates, 26,934,672,068 rows) and every certificate for 12 to 14 points. The gluing program compares whole tables.
* The search for section 4 writes every step that moved a bound. `check/verify_placements.cpp` reads this stream. It shares no code with the search, generates the placements and the order relations itself, repeats each step on its own integer boxes, and accepts an end only if it can confirm it. It accepted 175,844,120 nodes with 156,218,889,147 recorded steps.
* Damaged proofs are refused (608 of 608 streams of the enumeration, 432 of 432 at the level of whole tables, 448 of 448 of section 4; `tests/logs`). This tests the checkers against damage, it does not replace reading them.
* The arrangement itself, its 102 peeled subsets down to 11 points and 363 sign tables met on random walks among feasible configurations of 11 and 12 points are present in the lists.
* The package was replayed from nothing on 25 December 2026, about 110 core-hours. The boxes of section 4 were shared between two machines, and `replay.sh` added up the results. (The driver that deals out this work was changed once during the run; the search and the checkers were not.) The final list is the same, byte for byte, as in an earlier run with Chappell's gluing program, and the counts of section 4 for hulls with 6 to 9 vertices are those of an earlier run of the same programs.

All programs in `check/` and `last/` come from us, so a misreading of the problem shared by all of them would go unnoticed; that is what an outside reader should look for first. The computation is the proof together with these programs. It has not been formalised in a proof assistant and has had no human referee.

## 7. Credits

Arrangement: Mark Beyleveld. Exact coordinates, method, search programs, normal position and the second-order lemma: Rhys Chappell (who acknowledges Astra 6.3 and OpenAI Codex), building on work of Ethan Hendren. This case: the bounds for 14 points, the inequalities of the square at every level, both proof streams, the checkers, the gluing program, the enclosure of the multipliers. The work was done with Claude Opus 5.6.
