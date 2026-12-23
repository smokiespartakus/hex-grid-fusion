"""Hex Grid - Fusion add-in.

Cuts a grid of hexagon holes through the walls you select. Works on flat and
cylindrical faces. A solid margin is kept along every edge of a face, and
hexagons that would cross into the margin are trimmed to it.

The outline and solid maths live in hexcore.py. This file reads faces from
Fusion, measures the wall behind them, and cuts the result.
"""

import importlib
import json
import math
import os
import traceback

import adsk.core
import adsk.fusion

from . import hexcore
importlib.reload(hexcore)      # pick up edits on Stop / Run

CMD_ID = 'HexGrid_CutHexGridCmd'
CMD_NAME = 'Hex Grid'
CMD_DESC = 'Cut a grid of hexagon holes through the selected walls.'
PANEL_ID = 'SolidModifyPanel'

OVER = 0.001           # cutters stick out 0.01 mm so the cut is clean
STROKE_TOL = 0.002     # curved outlines are followed to within 0.02 mm
MAX_HOLES = 3000

_app = None
_ui = None
_handlers = []

# Last-used settings, so the dialog reopens with what you used before (cm).
_last = {'size': 1.0, 'rib': 0.2, 'margin': 0.5, 'preview': True}


def _version():
    """Version from the manifest, so it is defined in one place."""
    try:
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                            'HexGrid.manifest')
        with open(path, encoding='utf-8') as f:
            return json.load(f).get('version', '?')
    except Exception:
        return '?'


# --------------------------------------------------------------------------
# Small vector helpers on plain tuples
# --------------------------------------------------------------------------

def _add(a, b, s=1.0):
    return (a[0] + b[0] * s, a[1] + b[1] * s, a[2] + b[2] * s)


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def _norm(a):
    n = math.sqrt(_dot(a, a))
    return (a[0] / n, a[1] / n, a[2] / n)


def _pt(a):
    return adsk.core.Point3D.create(a[0], a[1], a[2])


def _vec(a):
    return adsk.core.Vector3D.create(a[0], a[1], a[2])


def _tup(p):
    return (p.x, p.y, p.z)


# --------------------------------------------------------------------------
# Reading faces
# --------------------------------------------------------------------------

class _Patch:
    """Selected faces of one body that lie on the same plane or cylinder.
    They are treated as one wall, so the grid runs across the edges between
    them."""

    def __init__(self, body, face):
        self.body = body
        self.faces = [face]
        geo = face.geometry
        self.round = (geo.surfaceType ==
                      adsk.core.SurfaceTypes.CylinderSurfaceType)

        # Find which way is out of the material.
        p = _tup(face.pointOnFace)
        if self.round:
            self.origin = _tup(geo.origin)
            self.axis = _norm(_tup(geo.axis))
            self.radius = geo.radius
            d = _add(p, self.origin, -1.0)
            n = _norm(_add(d, self.axis, -_dot(d, self.axis)))
        else:
            self.origin = _tup(geo.origin)
            n = _norm(_tup(geo.normal))
        inside = adsk.fusion.PointContainment.PointInsidePointContainment
        self.sign = -1.0 if body.pointContainment(
            _pt(_add(p, n, 0.001))) == inside else 1.0
        if not self.round:
            self.n = (n[0] * self.sign, n[1] * self.sign, n[2] * self.sign)

    def same_wall(self, other):
        if self.body != other.body or self.round != other.round:
            return False
        off = _add(other.origin, self.origin, -1.0)
        if not self.round:
            return (_dot(self.n, other.n) > 1 - 1e-9 and
                    abs(_dot(off, self.n)) < 1e-4)
        off = _add(off, self.axis, -_dot(off, self.axis))
        return (self.sign == other.sign and
                abs(_dot(self.axis, other.axis)) > 1 - 1e-9 and
                abs(self.radius - other.radius) < 1e-4 and
                math.sqrt(_dot(off, off)) < 1e-4)


def _collect(sel):
    """Group the selected faces into patches, in their own component's
    coordinates."""
    patches, seen = [], []
    for i in range(sel.selectionCount):
        face = adsk.fusion.BRepFace.cast(sel.selection(i).entity)
        if not face:
            continue
        if face.assemblyContext:
            face = face.nativeObject
        body = face.body
        if any(f.tempId == face.tempId and f.body == body for f in seen):
            continue           # same face picked through two occurrences
        seen.append(face)
        new = _Patch(body, face)
        for p in patches:
            if p.same_wall(new):
                p.faces.append(face)
                break
        else:
            patches.append(new)
    return patches


def _outline(patch):
    """Outline of the patch as closed 3D loops, plus the direction of its
    longest straight edge (or None). Edges used twice are not outline: they
    lie between two selected faces, or are the seam of a cylinder."""
    uses = {}
    for face in patch.faces:
        for loop in face.loops:
            for co in loop.coEdges:
                edge = co.edge
                uses.setdefault(edge.tempId, [edge, 0])[1] += 1

    lines, longest, along = [], 0.0, None
    for edge, n in uses.values():
        if n != 1:
            continue
        ev = edge.evaluator
        ok, t0, t1 = ev.getParameterExtents()
        ok2, pts = ev.getStrokes(t0, t1, STROKE_TOL) if ok else (False, [])
        if not ok or not ok2:
            raise hexcore.HexError('An edge of the face could not be read.')
        pts = [_tup(p) for p in pts]
        lines.append(pts)
        if edge.geometry.curveType == \
                adsk.core.Curve3DTypes.Line3DCurveType:
            ln = math.dist(pts[0], pts[-1])
            if ln > longest:
                longest, along = ln, _norm(_add(pts[-1], pts[0], -1.0))
    return hexcore.chain_loops(lines), along


def _perpendicular(n, along):
    """In-plane 'up' for the grid: the component's Z on upright faces, else
    square to the longest straight edge."""
    z = (0.0, 0.0, 1.0)
    if abs(_dot(n, z)) < 0.9:
        return _norm(_add(z, n, -_dot(z, n)))
    if along:
        return _norm(_cross(n, along))
    y = (0.0, 1.0, 0.0)
    return _norm(_add(y, n, -_dot(y, n)))


def _ray(patch, point, direction):
    """Distance through the material from a point on the wall, and the face
    where the ray leaves the body. (None, None) if nothing is hit."""
    skip = 0.001
    start = _add(point, direction, skip)
    hits = adsk.core.ObjectCollection.create()
    found = patch.body.parentComponent.findBRepUsingRay(
        _pt(start), _vec(direction),
        adsk.fusion.BRepEntityTypes.BRepFaceEntityType, -1, False, hits)
    best, face = None, None
    for i in range(found.count):
        f = adsk.fusion.BRepFace.cast(found.item(i))
        if not f or f.body != patch.body:
            continue
        d = _dot(_add(_tup(hits.item(i)), start, -1.0), direction)
        if d > 1e-5 and (best is None or d < best):
            best, face = d, f
    return (None, None) if best is None else (best + skip, face)


def _patch_solids(patch, size, rib, margin):
    """Cutter solids for one patch, as point rings (see hexcore)."""
    loops, along = _outline(patch)

    if patch.round:
        o, axis, r = patch.origin, patch.axis, patch.radius
        x = _norm(_cross(axis, (1.0, 0.0, 0.0) if abs(axis[0]) < 0.9
                         else (0.0, 1.0, 0.0)))
        y = _cross(axis, x)

        def flat(p):
            d = _add(p, o, -1.0)
            return math.atan2(_dot(d, y), _dot(d, x)), _dot(d, axis)
        wall = hexcore.Wall([hexcore.unroll([flat(p) for p in lp], r)
                             for lp in loops], 2 * math.pi * r)

        def locate(q):
            c, s = math.cos(q[0] / r), math.sin(q[0] / r)
            out = _add((x[0] * c, x[1] * c, x[2] * c), y, s)
            into = tuple(-patch.sign * k for k in out)
            return _add(_add(o, out, r), axis, q[1]), into
    else:
        o, n = patch.origin, patch.n
        v = _perpendicular(n, along)
        u = _cross(v, n)
        wall = hexcore.Wall([([(_dot(_add(p, o, -1.0), u),
                                _dot(_add(p, o, -1.0), v)) for p in lp], 0.0)
                             for lp in loops])
        into_flat = (-n[0], -n[1], -n[2])

        def locate(q):
            return _add(_add(o, u, q[0]), v, q[1]), into_flat

    if hexcore.count_estimate(wall, size, rib) > 2 * MAX_HOLES:
        raise hexcore.HexError('That is too many holes. Use larger hexagons.')
    holes = hexcore.hex_holes(wall, size, rib, margin)
    if not holes:
        raise hexcore.HexError('No room for holes inside the margin.')

    # Measure the wall behind every hole. If the back is not parallel to the
    # front, measure at the hole's corners too, so the cut always goes through.
    samples = []
    for h in holes:
        d, back = _ray(patch, *locate(h.inner))
        got = [] if d is None else [d]
        if back and not _parallel(patch, back):
            for q in h.rings[0]:
                dq = _ray(patch, *locate(q))[0]
                if dq is not None:
                    got.append(dq)
        samples.append(got)
    firsts = [g[0] for g in samples if g]
    if not firsts:
        raise hexcore.HexError('The wall thickness could not be measured.')
    typical = hexcore.typical_thickness(firsts)

    solids = []
    for h, got in zip(holes, samples):
        depth = hexcore.pick_depth(got, typical)
        if patch.round:
            lo, hi = (r - depth, r) if patch.sign > 0 else (r, r + depth)
            if lo < 0.05 * r:
                raise hexcore.HexError('The cylinder is solid. It needs to be '
                                       'hollow to have a wall to cut.')
            solids.append(hexcore.round_solid(h, (o, x, y, axis), r, lo, hi,
                                              OVER))
        else:
            solids.append(hexcore.flat_solid(h, (o, u, v, n), depth, OVER))
    return solids


def _parallel(patch, back):
    geo = back.geometry
    if patch.round:
        if geo.surfaceType != adsk.core.SurfaceTypes.CylinderSurfaceType:
            return False
        off = _add(_tup(geo.origin), patch.origin, -1.0)
        off = _add(off, patch.axis, -_dot(off, patch.axis))
        return (abs(_dot(_norm(_tup(geo.axis)), patch.axis)) > 1 - 1e-9 and
                math.sqrt(_dot(off, off)) < 1e-4)
    return (geo.surfaceType == adsk.core.SurfaceTypes.PlaneSurfaceType and
            abs(_dot(_norm(_tup(geo.normal)), patch.n)) > 1 - 1e-9)


# --------------------------------------------------------------------------
# Building and cutting
# --------------------------------------------------------------------------

def _make_body(low, high):
    """Temporary B-Rep body from matching rings of points."""
    bd = adsk.fusion.BRepBodyDefinition.create()
    pts = (low, high)
    verts, edges = {}, {}
    for a in (0, 1):
        for r, ring in enumerate(pts[a]):
            for i, p in enumerate(ring):
                verts[(a, r, i)] = bd.createVertexDefinition(_pt(p))

    def co_edge(s, t):
        """Edge between two corners, and whether it runs the other way."""
        if (t, s) in edges:
            return edges[(t, s)], True
        if (s, t) not in edges:
            line = adsk.core.Line3D.create(
                _pt(pts[s[0]][s[1]][s[2]]), _pt(pts[t[0]][t[1]][t[2]]))
            edges[(s, t)] = bd.createEdgeDefinitionByCurve(
                verts[s], verts[t], line)
        return edges[(s, t)], False

    shell = bd.lumpDefinitions.add().shellDefinitions.add()
    for loops, normal in hexcore.solid_faces(low, high):
        a, r, i = loops[0][0]
        plane = adsk.core.Plane.create(_pt(pts[a][r][i]), _vec(normal))
        face = shell.faceDefinitions.add(plane, False)
        for loop in loops:
            co = face.loopDefinitions.add().bRepCoEdgeDefinitions
            for k in range(len(loop)):
                co.add(*co_edge(loop[k - 1], loop[k]))
    body = bd.createBody()
    if not body:
        raise RuntimeError('Fusion could not build a cutter: {}'.format(
            '; '.join(bd.outcomeInfo or [])))
    return body


def _cut(design, body, solids):
    """Cut the solids out of a body, as one timeline group."""
    comp = body.parentComponent
    temps = [_make_body(low, high) for low, high in solids]
    tools = adsk.core.ObjectCollection.create()
    base = None
    if design.designType == adsk.fusion.DesignTypes.ParametricDesignType:
        base = comp.features.baseFeatures.add()
        base.name = 'Hex Grid cutters'
        base.startEdit()
        try:
            for t in temps:
                comp.bRepBodies.add(t, base)
        finally:
            base.finishEdit()
        for i in range(base.bodies.count):
            tools.add(base.bodies.item(i))
    else:
        for t in temps:
            tools.add(comp.bRepBodies.add(t))

    ci = comp.features.combineFeatures.createInput(body, tools)
    ci.operation = adsk.fusion.FeatureOperations.CutFeatureOperation
    ci.isKeepToolBodies = False
    cut = comp.features.combineFeatures.add(ci)
    if base:
        if not cut:
            raise RuntimeError('Fusion could not cut the holes.')
        group = design.timeline.timelineGroups.add(
            base.timelineObject.index, cut.timelineObject.index)
        if group:
            group.name = CMD_NAME


def _apply(inputs):
    """Run the command. Returns (number of holes, messages)."""
    design = adsk.fusion.Design.cast(_app.activeProduct)
    if not design:
        return 0, ['Open a design first.']
    size = inputs.itemById('size').value
    rib = inputs.itemById('rib').value
    margin = inputs.itemById('margin').value
    _last.update(size=size, rib=rib, margin=margin,
                 preview=inputs.itemById('preview').value)

    # Work everything out before cutting: a cut invalidates the faces.
    jobs, messages, total = [], [], 0
    for patch in _collect(inputs.itemById('faces')):
        try:
            solids = _patch_solids(patch, size, rib, margin)
        except hexcore.HexError as e:
            text = 'Skipped a face of {}: {}'.format(patch.body.name, e)
            if text not in messages:
                messages.append(text)
            continue
        total += len(solids)
        for job in jobs:
            if job[0] == patch.body:
                job[1].extend(solids)
                break
        else:
            jobs.append((patch.body, solids))
    if total > MAX_HOLES:
        return 0, ['{} holes is too many (the limit is {}). Use larger '
                   'hexagons or fewer faces.'.format(total, MAX_HOLES)]
    for body, solids in jobs:
        _cut(design, body, solids)
    return total, messages


# --------------------------------------------------------------------------
# Command handlers
# --------------------------------------------------------------------------

class CommandCreatedHandler(adsk.core.CommandCreatedEventHandler):
    def notify(self, args):
        try:
            cmd = args.command
            inputs = cmd.commandInputs

            ver = inputs.addTextBoxCommandInput(
                'version', 'Version', 'v' + _version(), 1, True)
            ver.isFullWidth = False

            faces = inputs.addSelectionInput(
                'faces', 'Walls', 'Flat or cylindrical faces to cut')
            faces.addSelectionFilter('PlanarFaces')
            faces.addSelectionFilter('CylindricalFaces')
            faces.setSelectionLimits(1, 0)

            size = inputs.addValueInput(
                'size', 'Hexagon size', 'mm',
                adsk.core.ValueInput.createByReal(_last['size']))
            size.tooltip = 'Width of each hexagon between two flat sides.'
            rib = inputs.addValueInput(
                'rib', 'Rib width', 'mm',
                adsk.core.ValueInput.createByReal(_last['rib']))
            rib.tooltip = 'Material left between neighbouring hexagons.'
            margin = inputs.addValueInput(
                'margin', 'Edge margin', 'mm',
                adsk.core.ValueInput.createByReal(_last['margin']))
            margin.tooltip = (
                'Solid border along every edge of the selected face, '
                'including around existing holes. Make it larger than the '
                'wall thickness, or the holes run into the neighbouring '
                'wall.')
            prev = inputs.addBoolValueInput('preview', 'Preview', True, '',
                                            _last['preview'])
            prev.tooltip = ('Show the result while you change settings. Turn '
                            'it off if many small holes make this slow.')
            inputs.addTextBoxCommandInput('info', 'Result', '-', 3, True)

            for cls, event in ((ExecuteHandler, cmd.execute),
                               (PreviewHandler, cmd.executePreview),
                               (ValidateHandler, cmd.validateInputs)):
                h = cls()
                event.add(h)
                _handlers.append(h)
        except Exception:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()))


class ExecuteHandler(adsk.core.CommandEventHandler):
    def notify(self, args):
        try:
            count, messages = _apply(args.command.commandInputs)
            if not count:
                args.executeFailed = True
                args.executeFailedMessage = '\n'.join(
                    messages or ['No holes could be cut.'])
            elif messages:
                _ui.messageBox('\n'.join(messages), CMD_NAME)
        except Exception:
            args.executeFailed = True
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()))


class PreviewHandler(adsk.core.CommandEventHandler):
    def notify(self, args):
        inputs = args.command.commandInputs
        info = inputs.itemById('info')
        args.isValidResult = False
        if not inputs.itemById('preview').value:
            info.text = 'Preview is off'
            return
        try:
            count, messages = _apply(inputs)
            info.text = '\n'.join(['{} holes'.format(count)] + messages)
            # A clean preview is kept as the result. Otherwise OK runs the
            # full command again, which reports what went wrong.
            args.isValidResult = count > 0 and not messages
        except Exception as e:
            info.text = 'Preview failed: {}'.format(e)


class ValidateHandler(adsk.core.ValidateInputsEventHandler):
    def notify(self, args):
        try:
            inputs = args.inputs
            ok = inputs.itemById('faces').selectionCount > 0
            for vid, least in (('size', 0.05), ('rib', 0.01),
                               ('margin', 0.01)):
                v = inputs.itemById(vid)
                ok = ok and v.isValidExpression and v.value >= least - 1e-9
            args.areInputsValid = ok
        except Exception:
            args.areInputsValid = False


# --------------------------------------------------------------------------
# Add-in entry points
# --------------------------------------------------------------------------

def _remove_command():
    panel = _ui.allToolbarPanels.itemById(PANEL_ID)
    if panel:
        ctrl = panel.controls.itemById(CMD_ID)
        if ctrl:
            ctrl.deleteMe()
    cmd_def = _ui.commandDefinitions.itemById(CMD_ID)
    if cmd_def:
        cmd_def.deleteMe()


def run(context):
    global _app, _ui
    try:
        _app = adsk.core.Application.get()
        _ui = _app.userInterface
        _remove_command()

        res = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           'resources')
        cmd_def = _ui.commandDefinitions.addButtonDefinition(
            CMD_ID, CMD_NAME, '{} (v{})'.format(CMD_DESC, _version()), res)
        on_created = CommandCreatedHandler()
        cmd_def.commandCreated.add(on_created)
        _handlers.append(on_created)

        panel = _ui.allToolbarPanels.itemById(PANEL_ID)
        if panel:
            panel.controls.addCommand(cmd_def)
    except Exception:
        if _ui:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()))


def stop(context):
    try:
        _remove_command()
        _handlers.clear()
    except Exception:
        if _ui:
            _ui.messageBox('Failed:\n{}'.format(traceback.format_exc()))
