# check2: a second program, written separately from the proof text

This directory holds a second program that replays a search file and certifies the
bound c <= T + sqrt(2) Q + tail of ../../NOTE.md section 6. It was written from
the proof text alone (../../NOTE.md, the note of the parent folder: sections 1 to 6 for the
mathematics; section 7 was used only for the comparison value of the lower bound of pi, see
below). No other program or file of the project was read.

## Files

- `check2.cpp`  the replay: reads and validates the search file, evaluates recursion (3) with
  directed (upward) rounding, prints upper bounds of W(t_i) and F(t_i).
- `nodes2.py`   exact rational node constants (Python `fractions`).
- `bound2.py`   exact rational final sum: trapezoid value T, Q, tail, final bound.
- `n24.log`     complete output of the test on the parent search (N = 24).
- `n48.log`, `bound2_48.txt`  output of the run on this folder's search (N = 48).

## Build and run

    g++ -O3 -march=native -fopenmp -o check2 check2.cpp
    python3 nodes2.py N S 128 > consts.txt              # N = 24, S = 12  or  N = 48, S = 6
    OMP_NUM_THREADS=4 check2 SEARCHFILE consts.txt I0 I1 > out.log   # nodes I0..I1
    python3 bound2.py out.log [more logs ...]           # needs all nodes 1..128

or `sh run.sh check2` in the folder above.

Compile options: `-DBATCH=8|16|24|32` (nodes per pass, default 16, a multiple of 8). The AVX-512
IFMA kernel is used when the compiler targets it (`-march=native` on this machine); otherwise a
scalar kernel with the identical integer semantics is used (`-mno-avx512ifma`). Both were run on
nodes 24..39 at N = 24 and print identical integers.

N, S, XN and MOVES are read from the header of the search file; H = S N, M = H^2. The program
refuses XN > 2N or MOVES outside 3..8 (the window [-1,2] x [-9,9] of section 1 needs X < 2 and
at most 8 moves).

## Validation of the search file

- Header `SEARCH v1 N n S s XN x MOVES m` (exact tokens).
- `F1 m1 ...`: m1 = |R_1|, every code i*H + j decodes to a cell of R_1, no repetition.
- `L 2 2 c d n ...`: c, d >= 0, c^2 + d^2 < N^2, at most one list per label, entries in R_2(c,d),
  no repetition, n = |R_2(c,d)|. Every label c^2 + d^2 < N^2 with R_2(c,d) non-empty must have a
  list (a label with empty R_2 may have an empty list or none).
- `L 3 MOVES c d n ...`: 0 <= c < XN, 0 <= d < N, one list per label, a permutation of K(c);
  all XN*N lists must be present.
- Any other line is rejected. Tested by hand on corrupted copies (duplicate cell, missing list,
  cell outside K(c), short F1, short L 2 2 list, wrong move range, bad label): all rejected; a
  copy with two cells of one list swapped is accepted.

## Design

States. For each label (a,b) (0 <= a < XN, 0 <= b < N) the states (a,b,c,d) with (c,d) in K(a)
form a contiguous block, indexed by the position of (c,d) in K(a) sorted by code. V_m is an
array (states x BATCH nodes) of 64-bit integers, node index fastest. Two such arrays are kept
(V_{m+1} and V_m). V_3 uses the same layout (only states with (a,b) a first-move label and
(c,d) in R_2(a,b) are filled). V_2 has one entry per label, W one per node.

Loop order (moves m = MOVES .. 3). Parallel (OpenMP, dynamic) over the label (c,d) of p_{m-1}.
For that (c,d) the block V_{m+1}(c,d,.,.) (|K(c)| x BATCH values, 105 KB at N = 24, 443 KB at
N = 48) stays in L2 while all states (a,b,c,d) are processed: a over K-neighbours of c, b over
0..N-1. For each state:
- rc = rank of (c,d) in the list of move m-1 from (a,b) (pi_2(a,b) for m = 3, else pi_O(a,b));
  ranks are stored per list in a table indexed i*(2N+1) + r with +infinity for r >= N, so the
  two F2 lookups (i, d+j) and (i, d+j+1) are one 32-bit load.
- pass 1 (branch free): scan pi_O(c,d), keep the cells with j >= N - b - d (F1) and both ranks
  > rc (F2), and write for the k-th kept cell its exponent n = S^2 k + f and its V_{m+1} slot.
- pass 2: accumulate P[n] * V_{m+1} exactly over the row for all BATCH nodes (four 512-bit IFMA
  instructions per row cell for 16 nodes, two independent accumulator sets).
- V_m = min(1, P[S^2 n_row] + omd * sum), rounded up once.
Then V_2 from the move-2 rows (areas with the move-2 barrier) and W from the fine first row
(areas with barrier U_l, chord L_{l+i+2}, rise 128 j, exponent k + f).

Probe areas, formula (2). The barrier a_l depends on the state only through (a, c, d,
E = min(b+d, N)). For a barrier, all f(i,j) with i < N are computed exactly by
min(2b, (x + b - A)_+) = (x - (A-b))_+ - (x - (A+b))_+ (valid since b >= 0): G(x) =
sum_l min(...) is a sum of signed ramps with integer breakpoints p = A_l -+ b_l. Each breakpoint
goes to the bucket of the first j with x_j = 128 S j > p (exact integer bucket table), the sign
count and the signed breakpoint sum are packed in one int64 (count * 2^40 + sum), and prefix
sums give G(x_j) = x_j C_j - D_j exactly for all j at cost O(H + N) per column i. f =
floor(G/128). f is checked <= 2M. The program self-tests this method against the direct sum of
formula (2) on 3000 random barriers (72000 values at N = 24, 0 mismatches; also 480000 values
in a longer test). Move-1 and move-2 areas use the direct sum. Within a group (c,d) the tables
are cached by the full barrier array (hash plus full comparison, so reuse is exact): at N = 24,
485568 (a,E) uses need only 73037 distinct tables per level; at N = 48 the counts (computed from
the geometry alone) are 7.6 million uses and 1.03 million distinct tables per level.

Rounding scheme (one approach: integer fixed point, upward rounding, no floating point in the
certified path). A value v in [0,1] is an integer >= v 2^51 (51 fractional bits so that 1.0 =
2^51 fits the 52-bit IFMA multiplier). Row sums are exact: each product P[n] V (< 2^102) is split
into its low 52 bits and its bits >= 52 (exactly what vpmadd52luq/vpmadd52huq add), the two parts
are summed in 64-bit lanes (no overflow since rows have at most 4096 cells, checked), and the
exact sum (units 2^-102) is multiplied by omd and rounded up once per state. omd = 1 - e^{-t
delta} is kept at 126 bits in that final product (at 51 bits its rounding would cost about 3e-11
in W through the 64841 terms of the fine row). The fine row and move-2 rows are summed exactly in
unsigned __int128. The only floating point is a first guess for the integer square roots of
L_l, U_l (then corrected by exact integer checks) and printed display values.

Power tables. P[n] >= q^n 2^51 for q = e^{-t/M}, n = 0 .. max(S^2 maxK, |R_1|) + 2M + 1, built
by repeated multiplication at 126 bits with upward rounding (256-bit products), then rounded up to
51 bits. So every exponential e^{-t (k delta + f/M)} = q^{S^2 k + f} (coarse) or q^{k + f} (fine)
is a single table entry.

Node constants (nodes2.py, exact rationals). t_i = i^2/1024, i = 1..128.
- e^{-t/M} and e^{-t S^2/M}: alternating Taylor partial sums bracket the value (x < 1), stopped
  when the term is below 2^-160; output ceil(2^126 qhi) and ceil(2^126 (1 - lo)).
- e^{-pi t/2} <= 1 / sum_{k <= K} (PI_LO t/2)^k / k! with PI_LO = 314159265358979323846/10^20 <
  pi; output ceil(2^126 * that).
F_i = ceil(E W^2) with W^2 rounded up, at 51 bits.

Final sum (bound2.py, exact rationals). T = h (1/2 + sum F_i), h = 1/32. A = pi/2 + 2 (MOVES (rho
+ 2) + rho) with PI_HI > pi and rho = max(largest coarse row / N^2, |R_1| / M); the mixture degree
in r^2 is J = 2 MOVES (16). Q <= e^{-z} (1 + 2z)^J / (1 - e^{-3z} 4^J) with z = PI_LO^2 / (h^2 A) <=
z_1 (e^{-z} bounded by an upper bound of e^{-1} raised to floor(z)). tail <= h e^{-PI_LO (129
h)^2/2} / (1 - e^{-PI_LO h^2 259/2}). sqrt(2) <= 1.41422. All roundings are upward.

## Points where the proof text left a choice, and what was done

1. rho. Section 6 defines rho as the largest row area. The largest row after F1/F2 has 824
   coarse cells at N = 24 (F2 always removes the cell (c, 0) of K(c) for a state with label (c,d),
   since its rank equals rc), so rho = 824/576. Section 9 quotes 825 (= max |K(c)|). Either value
   is valid; it only changes Q, which is below 1e-33.
2. Row-entry count. Section 9 quotes 1,634,338,164 row entries; this is exactly the sum over moves
   3..8 found here. Move 2 adds 185,286 and the fine row 64,841.
3. Lower bound of pi. Section 7 uses 3141592653/10^9. nodes2.py uses a 20-digit lower bound. This
   lowers T by 4.83e-11. With the section 7 value (bound2.py --pi-lo, which recomputes F from the
   printed W exactly), T = 0.659502672685287, against T = 0.659502672685 in section 9 of ../../NOTE.md.
4. Tail. The tail is bounded by its first term times a geometric factor, 7.8e-13; section 9
   quotes 4.9e-12 (a cruder majorant). This lowers the final bound by about 4.1e-12.
5. MOVES general. For MOVES other than 8 the program uses degree J = 2 MOVES and A = pi/2 +
   2 (MOVES (rho + 2) + rho), the same derivation as section 6.
6. Labels with R_2(c,d) empty: the file gives `L 2 2 c d 0`; an absent list is also accepted.
   For such labels formula (3) with n = 0 gives V_2 = 1.
7. Values above 1. An upper bound that rounds above 1 is replaced by 1 (a failure probability is
   at most 1; this is also the bound V_m <= 1 of section 6).

## N = 24 result (search24.txt, sha256 be68d1fb...e7ae7, the file of section 8 of ../../NOTE.md)

From n24.log (2 threads, machine shared with another 4-thread job):

    W(r = 0.75) <= 0.954132323016289   W(r = 1) <= 0.850372278474816   W(r = 1.25) <= 0.654794229645229
    rho = 103/72, A <= 59.3208, z_1 >= 170.37
    T    <= 0.659502672637035
    Q    <= 5.2e-34
    tail <= 7.82e-13
    c    <= 0.659502672637817  ->  c <= 0.659502672638 (12 digits)  ->  c <= 0.6595027

With the pi bound of section 7 for comparison: T = 0.659502672685287 (section 9: 0.659502672685).
Wall time of the replay: 86 s for all 128 nodes (8 batches of 16) with 2 threads (90 to 100 s in earlier runs);
peak memory about 0.3 GB.

## N = 48 result

The mesh-48 search of this folder (search.txt, sha256 a06d7fa3...97430). Run on a second machine, 4 cores,
nodes 1..128 in one process, 2838 s (47 minutes). The node values are in ../logs/check2_n48_nodes.txt (the NODE lines and the
summary lines of the run). bound2.py on them, with the line `INPUT N 48 S 6 H 288 M 82944 XN 96 MOVES 8` added
at the top, gives (../logs/check2_n48_bound.txt):

    bound2.py: N 48 MOVES 8 SCALE 51, nodes 1..128
      W(r = 0.75000) <= 0.951987832457679
      W(r = 1.00000) <= 0.840632276488350
      W(r = 1.25000) <= 0.632427319227624
    rho = 577/384 ~ 1.502605
    A  <= 60.617672
    z_1 >= 166.724895
    T  <= 0.657355568236562
    Q  <= 1.979e-32
    tail <= 7.815e-13
    c  <= T + sqrt(2) Q + tail <= 0.657355568237343
    c  <= 0.657355568238   (12 digits, rounded up)
    c  <= 0.6573556   (7 digits, rounded up)

Row entries over moves 3..8: 117,048,770,931, the same count as the first program. Largest row after F1/F2:
3462 coarse cells (the first program uses the largest list, 3463; either value is valid).
