# 132 points without an exact cover by unit disks

[![verify](https://github.com/BIOSxDELIRIUM/exact-cover-unit-disks/actions/workflows/verify.yml/badge.svg)](https://github.com/BIOSxDELIRIUM/exact-cover-unit-disks/actions/workflows/verify.yml)

A follow-up to Shuya Bundo and Takuto Nakai, *Improved Bounds for Two Unit Disk Covering Problems*, [arXiv:2612.13642v1](https://arxiv.org/abs/2612.13642v1).

BIOS × Delirium Research Lab, December 2026.

An exact cover of a finite point set is a family of open unit disks such that every point lies in exactly one of them. The disks may overlap. Let σ̂ be the largest n such that every set of n points in the plane has an exact cover. Bundo and Nakai prove 18 ≤ σ̂ ≤ 137 with a set of 138 points.

**Result.** The 132 points in `points.txt` have no exact cover by open unit disks. Hence **σ̂ ≤ 131**.

![the point set](points.svg)

## The set

The points lie on a lattice with spacing a = √(2/85) in one direction and a/2 in the other. The value a = √(2/85) is the threshold that Bundo and Nakai found for the square lattice. Their set uses the square lattice only. We let the points sit at half steps as well and keep the disk radius on the same threshold. The set is symmetric about its centre.

In `points.txt` the unit of length is a/2: one step in x is a, one step in y is a/2. The first line of the file holds E F G Rn Rd: the squared length of (x, y) is E x² + 2F xy + G y², and the disk radius satisfies r² = Rn/Rd in the same unit.

## Check it

```
python3 verify_cover.py points.txt
```

needs Python and NumPy and takes a few minutes. The program goes through all centres where a circle of radius r passes through two of the points, decides with integers which points lie inside, on or outside the circle, and lists every set of points that one open disk can cut out: 15,683 sets here. Then an exhaustive search shows that no choice of these sets covers every point exactly once. For the set of 138 points in the paper the same program finds 15,031 sets and no exact cover, as published. For that set with one point removed it finds an exact cover.

The set was found by another program, `search.cpp`, written separately, which also reports that no exact cover exists.

## Why half steps

On the 10 × 17 array of the paper, 138 is the exact minimum: **no set of fewer than 138 points of that array lacks an exact cover.** So a better set has to leave the array.

A set X has no exact cover exactly when X meets the error set of every family of disks, that is, the points covered never or more than once. `array_10x17_certificate.txt` lists 811 error sets, each with the disks that produce it. The smallest set that meets all of them has 138 points.

```
python3 verify_array.py array_10x17_certificate.txt
```

checks the disks with integers and solves the integer program with HiGHS (needs SciPy).

The search uses the same idea. It keeps a list of error sets, finds a small set of points that meets all of them, asks for an exact cover of this set, and adds the error set of that cover to the list, together with its mirror images. It stops when there is no exact cover.

We do not claim that 132 is minimal. We searched arXiv, Zenodo, GitHub and the web on 22 December 2026 and found no earlier improvement of 137.

## How it was made

The search programs, the proofs and the texts were written with the help of AI models (Claude, and as critics GPT and DeepSeek models). The checks above do not depend on them. If you find an error, please open an issue.
