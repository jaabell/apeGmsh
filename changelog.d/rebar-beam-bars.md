### ADDED — `g.rebar` `element="beam"` bars auto-emit as `dispBeamColumn` (dowel action, B1b)

An embedded straight bar along a global axis with `element="beam"` now emits
under `g.rebar.place(..., emit_elements=True, beam_G=G)`. Each bar becomes a
chain of `dispBeamColumn` on its own 6-dof nodes, which resists sliding across
a crack by bending. Each distinct bar section gets a circular fiber section of
the bar's uniaxial steel (`patch circ`, 8×2 fibers) with an elastic torsion
`-GJ = G·π·db⁴/32`, and a 3-point `Lobatto` rule. Each bar axis gets one
`geomTransf Linear`. `apeSees(fem)` declares one fix per bar
(`opensees/fix/rebar_twist.<pg>`) that holds the twist about the bar axis,
which the translation-only `LadrunoEmbeddedRebar` tie leaves free. The tie is
unchanged; 6-dof bar nodes need a ladruño build from `303eaf008`. The
model declares `ops.model(ndm=3, ndf=6)`, because the transform and element
parsers read the builder's ndf; solid nodes keep their inferred `-ndf 3`, and
a 3-dof envelope is refused before anything is written. Truss bars in the same deck (hoops, ties)
are written `-ndf 3`, like the solid nodes, so they don't take the envelope's 6.

`place` refuses a conformal beam bar and a missing `beam_G`, and `apeSees(fem)`
refuses a straight beam bar off the global axes. A partitioned emit refuses
beam bars. `GJ` is not written to the neutral H5, so a beam record read back
from a file refuses to emit. Truss bars emit the same deck as before.
