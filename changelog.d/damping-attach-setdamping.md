### Fixed

- `ops.damping.<type>(on=...)` (and `s.damping.<type>`) refuses a group whose elements cannot take a damping object, the tetrahedra among them. OpenSees attached the object as a no-op with only a warning, so the model ran undamped. `ops.damping.rayleigh` still applies to them.
