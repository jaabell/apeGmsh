"""A partitioned deck pads every ``fix`` mask to the node's ndf.

``fix_from_model()`` folds each node's restrained DOFs into a mask only
as long as its highest restrained DOF, so ``bc(dofs=[1, 0, 0])`` becomes
``(1,)``. OpenSees refuses a ``fix`` shorter than the node's ndf
(``SP_Constraint.cpp:74``), so every writer must pad the mask with
``fit_fix_mask``. The serial writer did; the per-rank writer and the
ghost replay sent the short mask, and a 16-part CFRD deck lost its
3542 side rollers (``fix 1234 1`` on an ndf-3 node).

Oracle: a partitioned box with rollers on every axis emits only full
3-value ``fix`` lines, and the set of fixed (node, mask) pairs equals
the serial deck's.
"""
from __future__ import annotations

import re
from pathlib import Path

import gmsh
import pytest

from apeGmsh import apeGmsh
from apeGmsh.opensees import apeSees

_FIX = re.compile(r"^\s*fix\s+(\d+)((?:\s+-?\d+)+)\s*$")


def _box_fem(partitions: int):
    with apeGmsh(verbose=False, _artifacts=False) as g:
        g.model.geometry.add_box(0, 0, 0, 1, 1, 1, label="b")
        g.physical.add_volume("b", name="B")
        g.model.sync()
        faces = {}
        for dim, tag in gmsh.model.getBoundary([(3, 1)], oriented=False):
            x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(2, abs(tag))
            if x1 - x0 < 1e-4 and x0 < 0.5:
                faces["X0"] = abs(tag)
            elif y1 - y0 < 1e-4 and y0 < 0.5:
                faces["Y0"] = abs(tag)
            elif z1 - z0 < 1e-4 and z0 < 0.5:
                faces["Z0"] = abs(tag)
        for name, tag in faces.items():
            g.physical.add(2, [tag], name=name)
        # Rollers on each axis: masks (1,), (0, 1) and (0, 0, 1) before
        # padding; an edge node shared by two faces folds to (1, 1) etc.
        g.constraints.bc("X0", dofs=[1, 0, 0])
        g.constraints.bc("Y0", dofs=[0, 1, 0])
        g.constraints.bc("Z0", dofs=[0, 0, 1])
        g.mesh.sizing.set_global_size(0.34)
        g.mesh.generation.generate(dim=3)
        if partitions > 1:
            g.mesh.partitioning.partition(partitions)
        return g.mesh.queries.get_fem_data(dim=3)


def _fixes(path: Path, *, per_rank: bool) -> set[tuple[int, tuple[int, ...]]]:
    texts = [path.read_text(encoding="utf-8")]
    if per_rank:
        texts += [p.read_text(encoding="utf-8")
                  for p in sorted((path.parent / "ranks").glob("rank*.tcl"))]
    out: set[tuple[int, tuple[int, ...]]] = set()
    for text in texts:
        for line in text.splitlines():
            m = _FIX.match(line)
            if m:
                out.add((int(m.group(1)),
                         tuple(int(v) for v in m.group(2).split())))
    return out


def _emit(fem, path: Path, *, per_rank: bool = False) -> None:
    ops = apeSees(fem)
    ops.model(ndm=3, ndf=3)
    mat = ops.nDMaterial.ElasticIsotropic(E=30e9, nu=0.2, rho=2400.0)
    ops.element.FourNodeTetrahedron(pg="B", material=mat)
    ops.fix_from_model()
    path.parent.mkdir(parents=True, exist_ok=True)
    ops.tcl(str(path), per_rank=per_rank)


@pytest.mark.parametrize("per_rank", [False, True])
def test_partitioned_fix_lines_carry_full_ndf(tmp_path, per_rank):
    serial = tmp_path / "serial" / "main.tcl"
    _emit(_box_fem(1), serial)
    flat = _fixes(serial, per_rank=False)
    assert flat and all(len(mask) == 3 for _, mask in flat)
    assert {m for _, m in flat} >= {(1, 0, 0), (0, 1, 0), (0, 0, 1)}

    part = tmp_path / "part" / "main.tcl"
    _emit(_box_fem(2), part, per_rank=per_rank)
    parted = _fixes(part, per_rank=per_rank)
    short = sorted((n, m) for n, m in parted if len(m) != 3)
    assert not short, f"short fix masks in the partitioned deck: {short[:5]}"
    assert parted == flat
