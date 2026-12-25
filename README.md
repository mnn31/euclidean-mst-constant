# An upper bound for the planar Euclidean minimum spanning tree constant

Put n independent uniform random points in the unit square and connect them by a minimum spanning tree of length L_n. Then L_n / sqrt(n) converges to a constant c. This repository contains a proof, with its computation, that

**c <= 0.6595027**, and with a finer mesh (folder [`upper2/`](upper2/), 25 December 2026) **c <= 0.6573556.**

**Status.** Computer-assisted and not peer reviewed. No one other than the author has replayed it yet.

Author: Manan Gupta, 24 December 2026. Search and verification assisted with Claude (Anthropic).

| | bound |
|---|---|
| Gilbert (1965) | c <= 1/sqrt(2) = 0.7071... |
| Eriksson (22 December 2026, preprint) | 0.64205 < c < 0.66387 |
| this repository, first version | c <= 0.6595027 |
| this repository, finer mesh ([`upper2/`](upper2/)) | c <= 0.6573556 |
| simulation, not a proof | c is about 0.647 |

## The idea

Scale the picture so that two points are joined when their distance is at most 1, and ask how likely it is that a given point is the leftmost point of its cluster. The integral of this probability over all scales is exactly c. To bound it from above, search for a chain of points that starts at the given point and ends to its left. Each step looks only at regions that no earlier step has looked at, so the probabilities multiply. The better the search, the smaller the bound.

The method is Eriksson's. New here:
- The chain may pass through points further to the right, and it has eight steps on each side instead of five.
- The search remembers exactly which cells the previous step has looked at, so it can use regions that were ruled out before.
- A sharper estimate of the part of each probe that is still unseen.

The search is one fixed list of cell orders (`search.txt.gz`). How it was found does not matter: the programs replay it with every rounding upward.

## Check it

    sh run.sh quick              # 3 of the 128 radii, about 2 minutes
    sh checker2/run.sh quick     # the same 3 radii with a separately written program
    sh run.sh full               # everything, 4 minutes on 4 cores (15 to 20 on one)
    sh checker2/run.sh full

You need a C++ compiler and Python 3. `NOTE.md` has the full proof, the list of what is taken from Eriksson's paper, and the open checks.

## Finer mesh (25 Dec 2026)

The folder [`upper2/`](upper2/) runs the same proof with the search on a mesh twice as fine and gives **c <= 0.6573556**. Nothing in the proof changes. Two separately written programs cover all 128 radii and agree to 5e-14 in the search probability at each of them. See [`upper2/README.md`](upper2/README.md).

## References

- L. Eriksson, *Two-sided bounds for the planar Euclidean minimum spanning tree constant*, 22 December 2026, [ARR-2026-136SKJ4K1M8V7AMG](https://airr.science/papers/ARR-2026-136SKJ4K1M8V7AMG/).
- E. N. Gilbert, *Random minimal trees*, J. SIAM 13 (1965), 376 to 387.

## Lower bound (24 Dec 2026)

The folder [`lower/`](lower/) contains a computer-assisted proof of **c >= 0.6433831** (first version c >= 0.6427576), with two separately written programs for the short-range part, the certified C_3 and C_4 tail terms, and an independent replay of Eriksson's 0.64205 lower bound. Not peer reviewed. See [`lower/README.md`](lower/README.md).
