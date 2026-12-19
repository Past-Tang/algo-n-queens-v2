# N-Queens Blitz Exact Solution Counter (`algo-n-queens-v2`)

[![make.fun bounty](https://make.fun/badge/u-kiencx-n-queens-blitz-fastest-exact-solution-counter-a910d1cd.svg)](https://make.fun/bounty/u-kiencx-n-queens-blitz-fastest-exact-solution-counter-a910d1cd)
[![make.fun rank](https://make.fun/badge/u-kiencx-n-queens-blitz-fastest-exact-solution-counter-a910d1cd/Past-Tang/algo-n-queens-v2/rank.svg)](https://make.fun/bounty/u-kiencx-n-queens-blitz-fastest-exact-solution-counter-a910d1cd)
[![make.fun reward](https://make.fun/badge/u-kiencx-n-queens-blitz-fastest-exact-solution-counter-a910d1cd/Past-Tang/algo-n-queens-v2/reward.svg)](https://make.fun/bounty/u-kiencx-n-queens-blitz-fastest-exact-solution-counter-a910d1cd)

Single-file, zero-`.py`-import exact Python 3.13 solver for [N-Queens Blitz: Fastest Exact Solution Counter](https://make.fun/bounty/u-kiencx-n-queens-blitz-fastest-exact-solution-counter-a910d1cd).

## Architecture

- Zero Python stdlib `.py` imports (`binascii`, `gc`, and `posix`/`nt` built-in C modules only, raw file-descriptor I/O, `gc.disable()`, and immediate `_exit(0)` teardown bypass).
- $D_4$-symmetry 1-queen and compact binary 2-queen orbit tables with exact disjoint first-hit triple partitioning for sparse $N=12$ boards, 2-queen orbit partitioning for sparse $9 \le N \le 11$, and bit-parallel unit-propagating MRV / 2-row-leaf bitboard search for dense forbidden boards.
