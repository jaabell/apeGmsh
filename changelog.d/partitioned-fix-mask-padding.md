### Fixed

- A partitioned deck (`ops.tcl(..., per_rank=True)` or monolithic) writes every `fix` at the node's full ndf. `fix_from_model()` masks stop at the highest restrained DOF, so `bc(dofs=[1, 0, 0])` was emitted per rank as `fix N 1`, which OpenSees refuses on an ndf-3 node, and the side rollers were lost. The serial writer padded the mask; the per-rank writers, the staged per-rank writer and the ghost-node replays now pad it the same way.
