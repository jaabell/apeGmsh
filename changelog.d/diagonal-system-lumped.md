### Explicit runs: `-lumped` on the diagonal systems

`ops.system.Diagonal(lumped=True)` and `ops.system.MPIDiagonal(lumped=True)` emit
`system Diagonal -lumped` / `system MPIDiagonal -lumped`, which assemble the row sum
of each element matrix instead of its diagonal. Without the flag a consistent-mass
element keeps only `M_ii`: an 8-node `stdBrick` keeps 8/27 of its mass and a
`FourNodeTetrahedron` 1/4, so waves travel too fast and nothing fails. An explicit
integrator over those elements with an unlumped diagonal system now raises
`OpenSeesDiagonalMassWarning`; `TenNodeTetrahedron` warns either way, because its
corner row sums are negative. The default stays `lumped=False`, so existing decks
emit unchanged.
