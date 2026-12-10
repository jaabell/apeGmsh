"""``ASDConcrete3D(shear_retention=(beta0, eps0))``: ``-shearRetention``.

The fork flag (jaabell/OpenSees ``ladruño`` from 0bdcb0e95) restores a
fraction ``beta0 / (1 + opening/eps0)`` of the shear lost on the committed
crack plane. ``None`` must emit the line it emitted before the keyword.
"""
from __future__ import annotations

import pytest

from apeGmsh.opensees.emitter.py import PyEmitter
from apeGmsh.opensees.emitter.tcl import TclEmitter
from apeGmsh.opensees.material.nd import ASDConcrete3D

_FC = dict(E=30_000.0, v=0.2, fc=30.0)


@pytest.mark.parametrize("emitter_cls", [TclEmitter, PyEmitter])
def test_emits_the_flag_last(emitter_cls: type) -> None:
    em = emitter_cls()
    ASDConcrete3D.from_fc(**_FC)._emit(em, tag=1)
    base = em.lines()[-1]
    em = emitter_cls()
    ASDConcrete3D(**{**_fields(ASDConcrete3D.from_fc(**_FC)),
                     "shear_retention": (0.3, 0.002)})._emit(em, tag=1)
    line = em.lines()[-1]
    if emitter_cls is TclEmitter:
        assert line == f"{base} -shearRetention 0.3 0.002"
    else:
        assert line == f"{base[:-1]}, '-shearRetention', 0.3, 0.002)"


@pytest.mark.parametrize("emitter_cls", [TclEmitter, PyEmitter])
def test_default_emits_no_flag(emitter_cls: type) -> None:
    em = emitter_cls()
    ASDConcrete3D.from_fc(**_FC)._emit(em, tag=1)
    assert "shearRetention" not in em.lines()[-1]


@pytest.mark.parametrize("bad", [
    (-0.1, 0.002), (1.1, 0.002), (0.3, 0.0), (0.3, -1.0), (0.3,),
])
def test_validation(bad: tuple[float, ...]) -> None:
    with pytest.raises(ValueError, match="shear_retention"):
        ASDConcrete3D(**{**_fields(ASDConcrete3D.from_fc(**_FC)),
                         "shear_retention": bad})


@pytest.mark.parametrize("ok", [(0.0, 1e-4), (1.0, 1e-4)])
def test_bounds_inclusive(ok: tuple[float, float]) -> None:
    m = ASDConcrete3D(**{**_fields(ASDConcrete3D.from_fc(**_FC)),
                         "shear_retention": ok})
    assert m.shear_retention == ok


def _fields(m: ASDConcrete3D) -> dict[str, object]:
    import dataclasses
    return {f.name: getattr(m, f.name) for f in dataclasses.fields(m)
            if f.init}
