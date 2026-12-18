# Futoshiki Plane SWAR

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/karmilanerila/futoshiki-plane-swar-v2/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/karmilanerila/futoshiki-plane-swar-v2/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Fast Futoshiki solver for the [make.fun Futoshiki Blitz bounty](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989).

`main.py` (Python 3.13, standard library only) reads a batch of Futoshiki
puzzles from `/input/<id>.in` and writes the solved grids to
`/output/<id>.out`. It keeps one candidate bitmask plane per value and
propagates singleton peers, inequality arc consistency, and row/column
hidden singles with SWAR big-int operations, then branches MRV.
