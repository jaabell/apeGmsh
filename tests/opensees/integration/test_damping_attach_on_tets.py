"""A region damping attach refuses element classes without setDamping.

``ops.damping.<type>(on=pg)`` emits ``region $tag -ele ... -damp $tag``.
OpenSees attaches the object to each element through
``Element::setDamping``; the tetrahedra (FourNodeTetrahedron,
TenNodeTetrahedron, BezierTet10) do not override it at ladruño
``303eaf008``, so the attach is a no-op with only a warning and the
model runs undamped. The bridge marks the classes that do implement it
with a ``damp`` field, and the attach now refuses the rest.
"""
from __future__ import annotations

import pytest

from apeGmsh import apeGmsh
from apeGmsh.opensees import apeSees
from apeGmsh.opensees._internal.build.errors import BridgeError
from apeGmsh.opensees.emitter.recording import RecordingEmitter


@pytest.fixture(scope="module")
def box_fem():
    with apeGmsh(verbose=False, _artifacts=False) as g:
        g.model.geometry.add_box(0, 0, 0, 1, 1, 1, label="b")
        g.physical.add_volume("b", name="B")
        g.mesh.sizing.set_global_size(0.5)
        g.mesh.generation.generate(dim=3)
        return g.mesh.queries.get_fem_data(dim=3)


def _tets(fem) -> apeSees:
    ops = apeSees(fem)
    ops.model(ndm=3, ndf=3)
    mat = ops.nDMaterial.ElasticIsotropic(E=30e9, nu=0.2, rho=2400.0)
    ops.element.FourNodeTetrahedron(pg="B", material=mat)
    return ops


def test_uniform_damping_on_tets_is_refused(box_fem):
    ops = _tets(box_fem)
    ops.damping.uniform(ratio=0.02, freq_lower=1.0, freq_upper=10.0, on="B")
    with pytest.raises(BridgeError, match="FourNodeTetrahedron on 'B'.*setDamping"):
        ops.build().emit(RecordingEmitter())


def test_stage_uniform_damping_on_tets_is_refused(box_fem):
    ops = _tets(box_fem)
    with ops.stage(name="shake") as s:
        s.damping.uniform(ratio=0.02, freq_lower=1.0, freq_upper=10.0, on="B")
        s.analysis(
            algorithm=ops.algorithm.Linear(),
            integrator=ops.integrator.LoadControl(dlam=0.1),
            constraints=ops.constraints.Plain(),
            numberer=ops.numberer.RCM(),
            system=ops.system.UmfPack(),
            analysis=ops.analysis.Static(),
        )
        s.run(n_increments=1)
    with pytest.raises(BridgeError, match="FourNodeTetrahedron"):
        ops.build().emit(RecordingEmitter())


def test_rayleigh_on_tets_still_emits(box_fem):
    ops = _tets(box_fem)
    ops.damping.rayleigh(alpha_m=0.1, beta_k=0.001, on="B")
    ops.build().emit(RecordingEmitter())
