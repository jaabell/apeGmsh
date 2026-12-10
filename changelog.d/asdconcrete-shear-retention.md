### ADDED — `ASDConcrete3D(shear_retention=(beta0, eps0))` emits `-shearRetention`

`ASDConcrete3D` takes an optional `shear_retention=(beta0, eps0)`. When set,
the Tcl and openseespy emitters append `-shearRetention $beta0 $eps0`, which
restores a fraction `beta0 / (1 + opening/eps0)` of the shear lost on the
committed crack plane. It is a jaabell/OpenSees `ladruño` flag from
`0bdcb0e95`. `beta0` must be in `[0, 1]` and `eps0` must be positive, or
the constructor raises `ValueError`. The default `None` emits the same line
as before.
