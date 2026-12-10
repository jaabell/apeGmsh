"""B1b — ``g.rebar`` ``element="beam"`` bars auto-emit as ``dispBeamColumn``
(ADR 0067 P5.2, dowel action).

The model declares ``ops.model(ndm=3, ndf=6)``, the builder the bars'
frame parsers need; solid nodes keep their inferred ``-ndf 3``. An
embedded straight bar along a global axis becomes a chain of
``dispBeamColumn`` on its own 6-dof nodes: a circular fiber section of the
bar steel with ``-GJ = beam_G·π·d⁴/32``, a 3-point ``Lobatto`` rule, one
``geomTransf Linear`` per bar axis, and a declared fix of the twist about
the bar axis at one node. The ``LadrunoEmbeddedRebar`` tie is unchanged
(translations only, ladruño from 303eaf008). Needs a live gmsh session.
"""
from __future__ import annotations

import math
import re

import pytest

from apeGmsh import apeGmsh
from apeGmsh._kernel.defs.rebar import Cage
from apeGmsh.opensees import apeSees
from apeGmsh.opensees._internal.build.errors import BridgeError

_DB = 0.0254
_G = 77.0e9


def _bars(g, *, element="beam", horizontal=(0.05, 0.25, 1.0)):
    vol = g.model.geometry.add_box(0, 0, 0, 0.5, 0.5, 2.0)
    g.physical.add_volume([vol], name="Concrete")
    x0, y0, z0 = horizontal
    return (
        g.rebar.bar([(0.15, 0.15, 0.1), (0.15, 0.15, 1.9)], db=_DB,
                    material="rebar", element=element, name="V"),
        g.rebar.bar([(x0, y0, z0), (0.45, 0.25, 1.0)], db=_DB,
                    material="rebar", element=element, name="H"),
    )


def _fem(g, bars, **place_kw):
    g.rebar.place(Cage(bars=bars), into="Concrete", coupling="embedded",
                  perfect=1.0e12, emit_elements=True, **place_kw)
    g.mesh.sizing.set_global_size(0.25)
    g.mesh.generation.generate(dim=3)
    return g.mesh.queries.get_fem_data(dim=3)


def _bridge(fem, *, ndf=6):
    ops = apeSees(fem)
    ops.model(ndm=3, ndf=ndf)
    ops.nDMaterial.ElasticIsotropic(E=30e9, nu=0.2, name="conc")
    ops.element.FourNodeTetrahedron(pg="Concrete", material="conc")
    ops.uniaxialMaterial.Steel02(fy=420e6, E=200e9, b=0.01, name="rebar")
    return ops


def _lines(txt, head):
    return [ln.strip() for ln in txt.splitlines()
            if ln.strip().startswith(head)]


@pytest.fixture(scope="module")
def beam_model(tmp_path_factory):
    tmp = tmp_path_factory.mktemp("rebar_beam")
    with apeGmsh(model_name="rebar_emit_beam_ok") as g:
        fem = _fem(g, _bars(g), beam_G=_G)
        ops = _bridge(fem)
        tcl, py = tmp / "beam.tcl", tmp / "beam.py"
        ops.tcl(str(tcl))
        ops.py(str(py))
        yield fem, tcl.read_text(), py.read_text()


def test_records_carry_gj(beam_model):
    fem, _, _ = beam_model
    recs = fem.elements.rebar_elements
    assert [r.element for r in recs] == ["beam", "beam"]
    gj = _G * math.pi * _DB ** 4 / 32.0
    assert all(r.GJ == pytest.approx(gj) for r in recs)


def test_bar_nodes_are_6dof_and_host_nodes_stay_3dof(beam_model):
    """Under the ndf-6 envelope the bar nodes take it (no flag) and every
    other node is written with its inferred ``-ndf 3``."""
    fem, tcl, _ = beam_model
    bar_nodes = {n for r in fem.elements.rebar_elements
                 for cell in r.connectivity for n in cell}
    nodes = _lines(tcl, "node ")
    three = {int(ln.split()[1]) for ln in nodes if ln.endswith("-ndf 3")}
    all_ids = {int(ln.split()[1]) for ln in nodes}
    assert all_ids - three == bar_nodes


def test_truss_bar_nodes_beside_beam_bars_stay_3dof(tmp_path):
    """A truss bar in a deck with beam bars sits under the ndf-6 envelope;
    its nodes must still be written ``-ndf 3`` (CorotTruss, like a brick
    node), or their rotations have no stiffness and the system is singular
    (RW2 hoops, Slurm 14463)."""
    with apeGmsh(model_name="rebar_emit_beam_mixed") as g:
        vol = g.model.geometry.add_box(0, 0, 0, 0.5, 0.5, 2.0)
        g.physical.add_volume([vol], name="Concrete")
        bars = (
            g.rebar.bar([(0.15, 0.15, 0.1), (0.15, 0.15, 1.9)], db=_DB,
                        material="rebar", element="beam", name="V"),
            g.rebar.bar([(0.05, 0.25, 1.0), (0.45, 0.25, 1.0)], db=_DB,
                        material="rebar", element="truss", name="H"),
        )
        fem = _fem(g, bars, beam_G=_G)
        path = tmp_path / "mixed.tcl"
        _bridge(fem).tcl(str(path))
        txt = path.read_text()
    by_pg = {r.pg: r for r in fem.elements.rebar_elements}
    beam = {n for c in by_pg["rebar0.V"].connectivity for n in c}
    truss = {n for c in by_pg["rebar0.H"].connectivity for n in c}
    nodes = {int(ln.split()[1]): ln for ln in _lines(txt, "node ")}
    assert all(nodes[n].endswith("-ndf 3") for n in truss)
    assert not any("-ndf" in nodes[n] for n in beam)


def test_three_dof_envelope_refused(tmp_path):
    """The bars' geomTransf and dispBeamColumn parse only under a 6-dof
    builder, so an ``ops.model(ndm=3, ndf=3)`` deck is refused up front."""
    with apeGmsh(model_name="rebar_emit_beam_ndf3") as g:
        fem = _fem(g, _bars(g), beam_G=_G)
        with pytest.raises(BridgeError, match="ndf=6"):
            _bridge(fem, ndf=3).tcl(str(tmp_path / "ndf3.tcl"))


def test_one_fiber_section_rule_and_transform_per_axis(beam_model):
    _, tcl, _ = beam_model
    sec = _lines(tcl, "section Fiber")
    assert len(sec) == 1
    gj = float(sec[0].split()[4])
    assert gj == pytest.approx(_G * math.pi * _DB ** 4 / 32.0)
    patch = _lines(tcl, "patch circ")
    assert len(patch) == 1
    assert [float(x) for x in patch[0].split()[3:]] == pytest.approx(
        [8, 2, 0.0, 0.0, 0.0, _DB / 2, 0.0, 360.0])
    assert len(_lines(tcl, "beamIntegration Lobatto")) == 1
    assert _lines(tcl, "beamIntegration Lobatto")[0].split()[-1] == "3"
    vecs = sorted(tuple(float(x) for x in ln.split()[3:])
                  for ln in _lines(tcl, "geomTransf Linear"))
    # Z bar → global X; X bar → global Z.
    assert vecs == [(0.0, 0.0, 1.0), (1.0, 0.0, 0.0)]


def test_one_disp_beam_column_per_cell_and_no_truss(beam_model):
    fem, tcl, py = beam_model
    n_cells = sum(len(r.connectivity) for r in fem.elements.rebar_elements)
    assert len(_lines(tcl, "element dispBeamColumn")) == n_cells
    assert "CorotTruss" not in tcl
    assert py.count("'dispBeamColumn'") == n_cells
    # the embedded ties are still there, one per bar node
    assert _lines(tcl, "element LadrunoEmbeddedRebar")


def test_twist_fixed_once_per_bar_about_its_axis(beam_model):
    fem, tcl, _ = beam_model
    fixes = {int(ln.split()[1]): ln.split()[2:]
             for ln in _lines(tcl, "fix ")}
    by_pg = {r.pg: r for r in fem.elements.rebar_elements}
    v = [n for n in fixes if any(n in c for c in by_pg["rebar0.V"].connectivity)]
    h = [n for n in fixes if any(n in c for c in by_pg["rebar0.H"].connectivity)]
    assert len(v) == 1 and fixes[v[0]] == ["0", "0", "0", "0", "0", "1"]
    assert len(h) == 1 and fixes[h[0]] == ["0", "0", "0", "1", "0", "0"]


def test_beam_needs_beam_g():
    with apeGmsh(model_name="rebar_emit_beam_nog") as g:
        bars = _bars(g)
        with pytest.raises(ValueError, match="beam_G"):
            g.rebar.place(Cage(bars=bars), into="Concrete",
                          coupling="embedded", perfect=1.0e12,
                          emit_elements=True)


def test_skewed_straight_beam_bar_refused():
    with apeGmsh(model_name="rebar_emit_beam_skew") as g:
        fem = _fem(g, _bars(g, horizontal=(0.05, 0.05, 0.5)), beam_G=_G)
        with pytest.raises(BridgeError, match="global axis"):
            apeSees(fem)


def test_truss_bars_unchanged(tmp_path):
    """Truss bars keep the CorotTruss path: no 6-dof node, section,
    transform or fix appears."""
    with apeGmsh(model_name="rebar_emit_beam_truss") as g:
        fem = _fem(g, _bars(g, element="truss"))
        path = tmp_path / "truss.tcl"
        _bridge(fem, ndf=3).tcl(str(path))
        txt = path.read_text()
    assert "-ndf 6" not in txt
    assert not re.search(r"^(section|geomTransf|fix) ", txt, re.M)
    assert _lines(txt, "element CorotTruss")


def test_beam_record_read_back_from_h5_refuses_to_emit(tmp_path):
    """The neutral H5 does not carry ``GJ``: a beam record read back from
    a file refuses to emit instead of writing ``-GJ 0``."""
    from apeGmsh.mesh.FEMData import FEMData

    with apeGmsh(model_name="rebar_emit_beam_h5") as g:
        fem = _fem(g, _bars(g), beam_G=_G)
        path = tmp_path / "fem.h5"
        fem.to_h5(str(path))
    back = FEMData.from_h5(str(path))
    assert [r.GJ for r in back.elements.rebar_elements] == [0.0, 0.0]
    with pytest.raises(BridgeError, match="GJ"):
        _bridge(back).tcl(str(tmp_path / "back.tcl"))
