# No four coplanar points in the n × n × n grid: new lower bounds for n = 25, 26, 28

Let a(n) be the largest number of points of {0, …, n−1}³ with no four in a common plane ([OEIS A280537](https://oeis.org/A280537)). This repository gives explicit sets showing

| n | Best earlier bound we found | Here | File |
|---|---|---|---|
| 25 | 54 | **a(25) ≥ 56** | `points/n25_56.txt` |
| 26 | 54 | **a(26) ≥ 58** | `points/n26_58.txt` |
| 28 | 60 | **a(28) ≥ 61** | `points/n28_61.txt` |

These are lower bounds only. Nothing here shows that the sets are optimal. The trivial upper bound is 3n.

The earlier bounds for n = 25 and 26 follow from the 54 points reported for n = 23 in Al Zimmermann's 2016 contest. For n = 28, S. Park published 59 points, and the 60 points of sharpbound for n = 27 already give a(28) ≥ 60, so the gain here is one point.

## Check

```
python3 verify.py 25 points/n25_56.txt
python3 verify.py 26 points/n26_58.txt
python3 verify.py 28 points/n28_61.txt
```

The verifier needs only Python 3 and uses exact integers. It runs two tests: every 4-subset has a nonzero determinant, and the planes through all 3-subsets are pairwise distinct. It shares no code with the search.

## Method

`search.cpp` is a local search over sets invariant under (x, y, z) → (y, z, x), as in Park's work. It adds an orbit of three points when one fits. Otherwise it swaps one orbit for another, with a short tabu rule. Extra points that fit outside the symmetric set are added at the end, so the final set need not be symmetric.

```
g++ -O3 -march=native -o search search.cpp
./search 26 C3 102 120 58     # n, symmetry, seed, seconds, target
```

On one 2.1 GHz core, this command reached 58 points in under a minute. Seed 500 gave 56 points for n = 25 in about 35 seconds, and 61 points for n = 28 in about 12 minutes.

## Use of AI

The sets were found and checked by Claude (Anthropic), an AI system, which also wrote the programs and this text, at the request of Cyrus White (whiteshade15). No human mathematician has reviewed the work. The claims rest on the coordinates, which anyone can check with `verify.py` or with their own program.

## Earlier work, and what we did not read

Searched on 24 December 2026: OEIS, arXiv, Zenodo, GitHub.

- A. Kudriashov, [arXiv:2609.25133](https://arxiv.org/abs/2609.25133) and [Zenodo 24223674](https://zenodo.org/records/24223674): bounds for many n up to 29, with 53 for n = 25.
- S. Park, [Zenodo 23868353](https://zenodo.org/records/23868353): a(28) ≥ 59.
- RyGuy108, [conjecture-lab](https://github.com/RyGuy108/conjecture-lab): 54 points for n = 26 and 59 for n = 28.
- sharpbound, [math](https://github.com/sharpbound/math): 48, 50 and 60 points for n = 21, 22 and 27.

We could not read the final report of the 2016 contest (it covered prime n only, according to Kudriashov, and its values are quoted here from the works above), nor the full file list of sharpbound's repository (only its README). If you know of an earlier or better set, please open an issue.

## License

Code: MIT. Coordinates and text: CC BY 4.0. Author name for citation: Cyrus White (whiteshade15).
