# Futoshiki Blitz: Fastest Inequality Grid Solver

A fast Python solver for batches of Futoshiki puzzles, built for the
[Futoshiki Blitz](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
bounty on make.fun. It keeps each cell's candidate values as a bitmask,
propagates row/column singletons and inequality bounds through empty cells
with a work queue, applies hidden singles, and branches on the cell with the
fewest candidates left.

![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)
![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/shincanx/futoshiki-1318a/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/shincanx/futoshiki-1318a/reward.svg)
