[![Competition](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499) [![Rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/jehan771/setcover-blitz-1225c/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499) [![Reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/jehan771/setcover-blitz-1225c/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

# Set Cover Blitz — exact branch-and-bound with beam + LNS upper bounds

Exact minimum set cover for batches of instances (U ≤ 40, M ≤ 64), in pure
Python (standard library only). Reads the single `/input/<id>.in` file and
writes `/output/<id>.out` when run by the grader; falls back to
stdin/stdout locally. One integer per instance: the minimum number of
subsets covering `{0..U-1}`, or `-1` if some element is in no subset.

## Algorithm

Subsets are bitmasks in Python ints. Per instance:

- **Reductions**: empty/duplicate subsets dropped; a subset contained in a
  larger one is dropped; implied elements (every subset covering `a` also
  covers `b`, so covering `a` covers `b`) are removed from the universe
  when some element has degree ≤ 3.
- **Upper bound**: two greedy variants (max gain; max gain with a
  hard-element tie-break), a width-8 beam search for a cover smaller than
  the greedy bound, and a large-neighbourhood step (remove 3 subsets of
  the greedy cover, exactly re-cover what they alone covered with 2).
- **Lower bound**: the number of largest subsets whose sizes sum to the
  universe size, and a conflict packing (elements pairwise sharing no
  subset each need a distinct subset).
- **Exact search**: iterative deepening on the cover size from the lower
  bound upward. The decision DFS branches on the uncovered element with
  the fewest covering subsets, tries only gain-maximal (non-dominated)
  candidate gain-masks ordered by gain plus a static hard-element score,
  and prunes with the conflict-packing bound, a minimum-gain filter, a
  failed-state memo (`rem -> largest k proven impossible`), and — once
  the search passes 5000 nodes — a top-k gains bound. The `k = 1` case is
  decided by intersecting per-element candidate bitmasks.

Everything is deterministic: no randomness, no wall-clock decisions.

## Local benchmarks

Measured on the public examples (in-process solve time per batch,
this machine; all outputs match the reference files):

| batch | instances | v1 (plain IDA* + packing) | final |
|---|---|---|---|
| ex2-edges | 40 | 2185 ms | 99 ms |
| p1-practice | 62 | 4375 ms | 276 ms |
| p2-large | 49 | 5074 ms | 255 ms |

Correctness: sample (`2`, `-1`), all four public examples byte-identical
to the references and identical across repeated runs, and 4000 random
instances with U ≤ 16 checked against brute force with 0 mismatches.
Synthetic planted instances (20 each): U=40/M=64 at density 0.1/0.2/0.3
median 5.4/5.6/1.6 ms per instance; U=30/M=48 density 0.2 median 1.0 ms.
