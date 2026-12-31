# Copyright (C) CERN
# SPDX-License-Identifier: Apache-2.0

"""The space inside a part: the bore of a pipe as a solid of its own.

A converted pipe is its wall. Whatever surrounds the pipe also fills its bore, so a beam pipe placed
in air has air inside. This module finds the cavities of a solid that open through holes in planar
faces and returns each as a closed solid, to be placed next to the wall with a material of its own.

How: a hole in a planar face is an inner wire of that face. The faces on the far side of that wire
are the cavity's wall; they are collected across shared edges until every way out ends at another
such wire. Each wire is then closed with a face on the surface of the face it was cut from, and the
caps and the cavity's wall are sewn into a shell.

Limits: a cavity that opens through a curved face (a side port on a tube) is not found, and nothing
is subtracted for other parts that sit inside the cavity.
"""

import math

from OCC.Core.Bnd import Bnd_Box
from OCC.Core.BRep import BRep_Tool
from OCC.Core.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCC.Core.BRepBndLib import brepbndlib
from OCC.Core.BRepClass import BRepClass_FaceClassifier
from OCC.Core.BRepClass3d import BRepClass3d_SolidClassifier
from OCC.Core.gp import gp_Pnt, gp_Vec
from OCC.Core.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing
from OCC.Core.BRepCheck import BRepCheck_Analyzer
from OCC.Core.BRepGProp import brepgprop
from OCC.Core.BRepTools import breptools
from OCC.Core.GeomAbs import GeomAbs_Plane
from OCC.Core.GProp import GProp_GProps
from OCC.Core.ShapeFix import ShapeFix_Solid
from OCC.Core.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_OUT, TopAbs_REVERSED, TopAbs_SHELL, TopAbs_WIRE
from OCC.Core.TopExp import TopExp_Explorer, topexp
from OCC.Core.TopoDS import topods
from OCC.Core.TopTools import TopTools_IndexedDataMapOfShapeListOfShape


def volume(shape):
    """The volume of a solid, in the cube of the shape's own length unit."""
    props = GProp_GProps()
    brepgprop.VolumeProperties(shape, props)
    return props.Mass()


def _children(shape, kind):
    found = []
    explorer = TopExp_Explorer(shape, kind)
    while explorer.More():
        found.append(explorer.Current())
        explorer.Next()
    return found


def _is_planar(face):
    return BRepAdaptor_Surface(topods.Face(face)).GetType() == GeomAbs_Plane


def _hole_wires(face):
    """The inner wires of a planar face; a curved face has no well-defined outer wire, so none are returned."""
    face = topods.Face(face)
    if not _is_planar(face):
        return []
    outer = breptools.OuterWire(face)
    return [wire for wire in _children(face, TopAbs_WIRE) if not wire.IsSame(outer)]


def _faces_by_edge(shape):
    mapping = TopTools_IndexedDataMapOfShapeListOfShape()
    topexp.MapShapesAndAncestors(shape, TopAbs_EDGE, TopAbs_FACE, mapping)
    return mapping


def _neighbours(mapping, edge, face):
    """The faces sharing \\a edge with \\a face."""
    if not mapping.Contains(edge):
        return []
    return [other for other in mapping.FindFromKey(edge) if not other.IsSame(face)]


def _key(shape):
    return shape.__hash__()


def _cap(face, wire):
    """A face on the surface of \a face that fills its hole \a wire."""
    maker = BRepBuilderAPI_MakeFace(BRep_Tool.Surface(topods.Face(face)), topods.Wire(wire), True)
    return maker.Face() if maker.IsDone() else None


def _outward_normal(face):
    """The normal of a planar face, pointing out of the solid it bounds."""
    face = topods.Face(face)
    direction = BRepAdaptor_Surface(face).Plane().Axis().Direction()
    return direction.Reversed() if face.Orientation() == TopAbs_REVERSED else direction


def _is_hole(shape, face, wire):
    """Whether an inner wire of a planar face is the rim of a hole, and not the foot of something standing on the face.

    Just inside the wire and just below the face there is nothing if it is a hole, and material if it is a foot.
    The point is taken next to the wire: further in, the foot of a pipe has the pipe's own bore below it.
    """
    cap = _cap(face, wire)
    if cap is None:
        return False
    box = Bnd_Box()
    brepbndlib.Add(wire, box)
    step = 1.e-3 * math.sqrt(box.SquareExtent())
    normal = _outward_normal(face)
    for edge in _children(wire, TopAbs_EDGE):
        curve = BRepAdaptor_Curve(topods.Edge(edge))
        point = gp_Pnt()
        tangent = gp_Vec()
        curve.D1(0.5 * (curve.FirstParameter() + curve.LastParameter()), point, tangent)
        if tangent.Magnitude() < 1.e-12:
            continue
        sideways = gp_Vec(normal).Crossed(tangent).Normalized()
        for sign in (1., -1.):
            inside_cap = point.Translated(sideways.Multiplied(sign * step))
            if BRepClass_FaceClassifier(cap, inside_cap, 1.e-7).State() != TopAbs_IN:
                continue
            below = inside_cap.Translated(gp_Vec(normal).Multiplied(-step))
            return BRepClass3d_SolidClassifier(shape, below, 1.e-7).State() == TopAbs_OUT
    return False


def cavities(shape):
    """The cavities of \a shape as (wall faces, opening (face, wire) pairs), one entry per cavity.

    The rim of a hole in a planar face separates what is on its two sides: it is never crossed, and whoever
    arrives at it closes it with a cap. A cavity with a step in it therefore comes out as two cavities that
    share a cap, which is the same space.
    """
    mapping = _faces_by_edge(shape)
    hole_edges = {}  # edge hash -> [(edge, face, wire)] for every edge on the rim of a hole
    for face in _children(shape, TopAbs_FACE):
        for wire in _hole_wires(face):
            if _is_hole(shape, face, wire):
                for edge in _children(wire, TopAbs_EDGE):
                    hole_edges.setdefault(_key(edge), []).append((edge, face, wire))

    def rims_at(edge):
        return [(face, wire) for known, face, wire in hole_edges.get(_key(edge), []) if known.IsSame(edge)]

    seen = []  # wall faces already assigned to a cavity

    def is_seen(face):
        return any(face.IsSame(other) for other in seen)

    found = []
    for entries in list(hole_edges.values()):
        for edge, start_face, start_wire in entries:
            for first in _neighbours(mapping, edge, start_face):
                if is_seen(first):
                    continue
                wall, openings, queue = [], [], [first]
                seen.append(first)
                while queue:
                    face = queue.pop()
                    wall.append(face)
                    for face_edge in _children(face, TopAbs_EDGE):
                        rims = rims_at(face_edge)
                        if rims:
                            for owner, wire in rims:
                                if not any(wire.IsSame(known) for _, known in openings):
                                    openings.append((owner, wire))
                            continue
                        for other in _neighbours(mapping, face_edge, face):
                            if not is_seen(other):
                                seen.append(other)
                                queue.append(other)
                found.append((wall, openings))
    return found


def _closed_solid(faces):
    """The solid bounded by \\a faces, or None if they do not close."""
    sewing = BRepBuilderAPI_Sewing(1.e-6)
    for face in faces:
        sewing.Add(face)
    sewing.Perform()
    shells = _children(sewing.SewedShape(), TopAbs_SHELL)
    if len(shells) != 1:
        return None
    maker = BRepBuilderAPI_MakeSolid(topods.Shell(shells[0]))
    if not maker.IsDone():
        return None
    fixer = ShapeFix_Solid(maker.Solid())
    fixer.Perform()
    solid = fixer.Solid()
    if volume(solid) < 0.:
        solid = solid.Reversed()
    return solid if BRepCheck_Analyzer(solid).IsValid() and volume(solid) > 0. else None


def interior_solids(shape, keep_fraction=0.05):
    """The cavities of \\a shape as solids, largest first.

    Cavities smaller than \\a keep_fraction of the largest are left out: next to the bore of a pipe
    the bolt holes of its flanges are cavities too, and those belong to the surroundings.
    """
    solids = []
    for wall, openings in cavities(shape):
        caps = [_cap(face, wire) for face, wire in openings]
        if any(cap is None for cap in caps):
            continue
        solid = _closed_solid(wall + caps)
        if solid is not None:
            solids.append(solid)
    solids.sort(key=volume, reverse=True)
    if not solids:
        return []
    largest = volume(solids[0])
    return [solid for solid in solids if volume(solid) >= keep_fraction * largest]
