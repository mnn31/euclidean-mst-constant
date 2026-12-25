# upper2: c <= 0.6573556 for the planar Euclidean MST constant

Computer-assisted, not peer reviewed. The proof is the one in ../NOTE.md. This folder runs it on a finer mesh
(N = 48 instead of 24). NOTE.md explains what changes and why the proof still applies.

## Files

- `NOTE.md`: what changed, why it is valid, and the results of both programs.
- `search.txt.gz`: the search file (76 MB uncompressed; the SHA-256 of the unpacked `search.txt` is in
  `search.txt.sha256`).
- `gen.cpp`: builds the search file (floating point; the orders it picks are free choices).
- `replay_m.cpp`: the first program. It is ../replay.cpp with the loops of moves 3 to 8 swapped and an
  exact probe-area table, and gives the same output.
- `nodes.py`: exact node constants, the same file as ../nodes.py.
- `bound_m.py`: the final sum, ../bound.py with the mesh N and the fine grid H as arguments.
- `merge.py`: joins the node batches of the first program.
- `check2/`: a second program, written separately from the proof text, with its own README.
- `expected/`: outputs of the first program, one file per batch of 16 nodes (`replay_b0.txt` to `replay_b7.txt`),
  and its bound (`bound.txt`).
- `logs/`: logs of the first program's batches, the generator log, and the second program's node values and
  bound (`check2_n48_nodes.txt`, `check2_n48_bound.txt`) from its full run on a second machine.
- `run.sh`, `checksums.py`, `mksums.sh` (rebuilds SHA256SUMS), `SHA256SUMS` (all files of this folder; `sha256sum -c SHA256SUMS` passes as shipped).

## Rerun

Requirements: a C++ compiler with OpenMP (g++ or clang) and Python 3. Times are wall times on 4 cores.

    sh run.sh quick    # first program, 3 nodes, compared with expected/: roughly 10 minutes (estimated)
    sh run.sh full     # first program, 128 nodes in 8 batches of 16, then the bound: 37 to 44 minutes per batch, about 5.3 hours in all; about 6 GB
    sh run.sh check2   # second program, 128 nodes, then its bound: 47 minutes; about 4 GB
    sh run.sh gen      # rebuild the search file and compare its SHA-256: 14 minutes; about 1 GB

Every mode first checks the files against SHA256SUMS, unpacks the search file and checks it against
`search.txt.sha256`. `full` keeps finished batches in `out/`, so it can be
stopped and resumed.

`sh run.sh full` compares each batch with `expected/`. Its expected last lines:

    nodes 128 h 1/32 rho 1.503038 A 60.6255 z1 166.70
    T = 0.657355568284  Q <= 1.211e-31  tail <= 4.884e-12
    c <= 0.657355568289  (rounded up: 6573556/10^7)
    bound: identical to expected/bound.txt

Expected last lines of `sh run.sh check2`:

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
