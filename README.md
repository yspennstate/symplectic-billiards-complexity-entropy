# Exponential complexity of a polygonal symplectic billiard and positive entropy in the stadium

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25107982.svg)](https://doi.org/10.5281/zenodo.25107982)

Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem)

Archived on Zenodo: https://doi.org/10.5281/zenodo.25107982

## Abstract

We give two explicit examples of chaotic behaviour in planar symplectic billiards. The first is a strictly convex hexagon with integer vertices whose number of edge words of length $n$, taken over the regular orbits, is at least $2^{\lfloor(n-2)/22\rfloor}$. Two affine return maps on one rectangle of phase space form a horseshoe, and an exact rational computation verifies the inclusions. The second is the stadium formed by two unit half-discs joined by straight sides of length $20$. It has a compact invariant set of collision states on which the billiard map has topological entropy at least $(\log 2)/5$. The orbits in this set move between the two circular caps and never touch the straight sides. The construction uses only two arcs of the caps, so it also works in a convex table with smooth boundary of positive curvature that contains these arcs.

## Files

- `symplectic-billiards-complexity-entropy.tex`, `symplectic-billiards-complexity-entropy.pdf`: the paper.
- `check_billiards.py`: Python 3, standard library only. For the hexagon it checks, in exact rational arithmetic, convexity, both return words from the four corners of each rectangle collision by collision (each collision found by intersecting the line with every edge), the margins, the inclusions, the identity g′h′ = 1 and the first index where the two words differ. For the stadium it computes in floating point the orbits of several periodic codes and compares every collision with the billiard map computed directly; this part is an illustration and is not used in the proofs.
- `CHECK.log`: the output of `python3 check_billiards.py`.
