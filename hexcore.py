"""Geometry for Hex Grid, in plain Python with no Fusion dependency.

A wall is described by its outline in flat (u, v) coordinates. For a flat
face these are ordinary in-plane coordinates; for a cylinder the surface is
unrolled, with u running around it and v along the axis. Everything is in cm.

A hexagon near an edge is trimmed by subtracting "keepouts": convex polygons
that together cover the strip of width `margin` along the outline. Working
only with convex pieces keeps the clipping simple and robust.
"""

import math

TOL = 1e-6                 # points closer than this are the same point
MIN_WIDTH = 0.01           # drop trimmed openings narrower than about 0.1 mm
MITRE = math.radians(20)   # outline corners shallower than this are mitred


class HexError(Exception):
    """A problem to show to the user."""


# --------------------------------------------------------------------------
# Polygon helpers (lists of (u, v), counter-clockwise when solid)
# --------------------------------------------------------------------------

def area(poly):
    x0, y0 = poly[0]
    s = 0.0
    for i in range(1, len(poly) - 1):
        (x1, y1), (x2, y2) = poly[i], poly[i + 1]
        s += (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0)
    return s / 2.0


def _perimeter(poly):
    return sum(math.dist(poly[i - 1], poly[i]) for i in range(len(poly)))


def _centroid(poly):
    """Average of the corners; always inside a convex polygon."""
    return (sum(p[0] for p in poly) / len(poly),
            sum(p[1] for p in poly) / len(poly))


def _bbox(poly):
    us, vs = [p[0] for p in poly], [p[1] for p in poly]
    return min(us), min(vs), max(us), max(vs)


def _side(a, b, p):
    """Signed distance of p from the line a-b, positive on the left."""
    dx, dy = b[0] - a[0], b[1] - a[1]
    return (dx * (p[1] - a[1]) - dy * (p[0] - a[0])) / math.hypot(dx, dy)


def _seg_dist(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    t = ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / (dx * dx + dy * dy)
    t = min(1.0, max(0.0, t))
    return math.hypot(p[0] - a[0] - t * dx, p[1] - a[1] - t * dy)


def _split(poly, a, b):
    """Cut a convex polygon by the line a-b. Returns (left, right) parts."""
    d = [_side(a, b, p) for p in poly]
    d = [0.0 if abs(x) < 1e-9 else x for x in d]
    left, right = [], []
    for i, p in enumerate(poly):
        q, dp, dq = poly[i - 1], d[i], d[i - 1]
        if dp * dq < 0:
            t = dq / (dq - dp)
            x = (q[0] + (p[0] - q[0]) * t, q[1] + (p[1] - q[1]) * t)
            left.append(x)
            right.append(x)
        if dp >= 0:
            left.append(p)
        if dp <= 0:
            right.append(p)
    return left, right


def _solid(poly):
    """False for empty or paper-thin polygons."""
    return len(poly) >= 3 and area(poly) > 1e-7 * _perimeter(poly)


def _subtract(poly, cut):
    """Convex polygon minus convex polygon, as a list of convex pieces."""
    rest, out = poly, []
    for i in range(len(cut)):
        a, b = cut[i - 1], cut[i]
        if math.dist(a, b) < 1e-9:
            continue
        rest, outside = _split(rest, a, b)
        if _solid(outside):
            out.append(outside)
        if not _solid(rest):
            return [poly]          # they do not overlap
    return out


def _contains(poly, p):
    hit = False
    for i in range(len(poly)):
        a, b = poly[i - 1], poly[i]
        if (a[1] > p[1]) != (b[1] > p[1]):
            if p[0] < a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]):
                hit = not hit
    return hit


def _simplify(pts, shift=0.0, tol=1e-5):
    """Remove points that lie on the line between their neighbours, and
    repeated points. `shift` is how far u advances once round the loop."""
    pts = list(pts)
    least = 1 if shift else 3
    changed = True
    while changed and len(pts) > least:
        changed = False
        i = 0
        while i < len(pts) and len(pts) > least:
            n = len(pts)
            a, p, b = pts[i - 1], pts[i], pts[(i + 1) % n]
            if i == 0:
                a = (a[0] - shift, a[1])
            if i == n - 1:
                b = (b[0] + shift, b[1])
            if math.dist(a, p) < tol or (
                    math.dist(a, b) > tol and _seg_dist(p, a, b) < tol):
                del pts[i]
                changed = True
            else:
                i += 1
    return pts


def _merge(pieces):
    """Join touching convex pieces into outlines: shared edges run in
    opposite directions, so they cancel and only the outside is left."""
    verts = []

    def vid(p):
        for i, q in enumerate(verts):
            if abs(p[0] - q[0]) < TOL and abs(p[1] - q[1]) < TOL:
                return i
        verts.append(p)
        return len(verts) - 1

    rings = [[vid(p) for p in piece] for piece in pieces]
    edges = {}
    for ring in rings:
        for i in range(len(ring)):
            a, b = ring[i - 1], ring[i]
            if a == b:
                continue
            pa, pb = verts[a], verts[b]
            on = [(math.dist(pa, verts[k]), k) for k in range(len(verts))
                  if k not in (a, b)
                  and _seg_dist(verts[k], pa, pb) < 2 * TOL]
            chain = [a] + [k for _, k in sorted(on)] + [b]
            for s, t in zip(chain, chain[1:]):
                if edges.get((t, s)):
                    edges[(t, s)] -= 1
                else:
                    edges[(s, t)] = edges.get((s, t), 0) + 1

    out = {}
    for (s, t), n in edges.items():
        out.setdefault(s, []).extend([t] * n)

    def heading(s, t):
        return math.atan2(verts[t][1] - verts[s][1], verts[t][0] - verts[s][0])

    loops = []
    while any(out.values()):
        start = next(s for s, ts in out.items() if ts)
        prev, cur, loop = None, start, []
        while True:
            options = out.get(cur)
            if not options:
                raise HexError('A trimmed hexagon could not be closed. Try a '
                               'slightly different size or margin.')
            if prev is None or len(options) == 1:
                nxt = options[0]
            else:                  # where outlines touch, keep them separate
                back = heading(cur, prev)
                nxt = min(options, key=lambda t: (back - heading(cur, t))
                          % (2 * math.pi) or 2 * math.pi)
            options.remove(nxt)
            loop.append(verts[cur])
            prev, cur = cur, nxt
            if cur == start:
                break
        loops.append(loop)
    return loops


# --------------------------------------------------------------------------
# Wall outline
# --------------------------------------------------------------------------

def chain_loops(polylines, tol=1e-3):
    """Join 3D edge polylines end to end into closed loops of points."""
    left = [list(p) for p in polylines if len(p) > 1]
    loops = []
    while left:
        loop = left.pop()
        while len(loop) < 3 or math.dist(loop[0], loop[-1]) > tol:
            best = min(((math.dist(loop[-1], p[e]), i, e)
                        for i, p in enumerate(left) for e in (0, -1)),
                       default=None)
            if best is None or best[0] > tol:
                raise HexError('A face outline is not closed.')
            nxt = left.pop(best[1])
            loop += (nxt if best[2] == 0 else nxt[::-1])[1:]
        loops.append(loop[:-1])
    return loops


def unroll(loop, radius):
    """Unroll a loop of (angle, z) into (u, v). Returns (points, shift),
    where shift is +/- the circumference if the loop goes round the
    cylinder, else 0."""
    out, a = [], loop[0][0]
    prev = a
    for ang, z in loop + [loop[0]]:
        a += (ang - prev + math.pi) % (2 * math.pi) - math.pi
        prev = ang
        out.append((a * radius, z))
    turns = round((out[-1][0] - out[0][0]) / (2 * math.pi * radius))
    return out[:-1], turns * 2 * math.pi * radius


class Wall:
    """The outline of a wall in (u, v), with the material on the left of
    every segment.

    loops : list of (points, shift), as returned by unroll()
    period: circumference for a cylinder, None for a flat wall
    """

    def __init__(self, loops, period=None):
        self.period = period
        self.closed = any(shift for _, shift in loops)
        loops = [(_simplify(pts, shift), shift) for pts, shift in loops]

        if period:
            # Loops can come out whole turns apart; bring them together.
            def width(lp):
                box = _bbox(lp[0])
                return box[2] - box[0]
            u0 = 0.0 if self.closed else _bbox(max(loops, key=width)[0])[0]
            moved = []
            for pts, shift in loops:
                k = math.floor((_bbox(pts)[0] - u0) / period + 1e-9)
                moved.append(([(u - k * period, v) for u, v in pts], shift))
            loops = moved
        every = [p for pts, _ in loops for p in pts]
        self.box = _bbox(every)
        if self.closed:
            self.box = (0.0, self.box[1], period, self.box[3])

        self.loops = loops
        self.segs = self._all_segs()
        self.loops = [self._oriented(pts, shift) for pts, shift in loops]
        self.segs = self._all_segs()

    def _copies(self):
        return [k * self.period for k in range(-2, 3)] if self.closed else [0.0]

    def _near(self, box):
        """Drop far-away copies of the outline of a closed cylinder."""
        return not self.closed or (box[2] > -self.period and
                                   box[0] < 2 * self.period)

    def _all_segs(self):
        return [((a[0] + d, a[1]), (b[0] + d, b[1]))
                for pts, shift in self.loops
                for a, b in self._loop_segs(pts, shift)
                for d in self._copies()
                if self._near(_bbox([(a[0] + d, 0), (b[0] + d, 0)]))]

    @staticmethod
    def _loop_segs(pts, shift):
        nxt = pts[1:] + [(pts[0][0] + shift, pts[0][1])]
        return list(zip(pts, nxt))

    def _oriented(self, pts, shift):
        a, b = max(self._loop_segs(pts, shift), key=lambda s: math.dist(*s))
        ln = math.dist(a, b)
        mid = (a[0] + (b[0] - a[0]) * 0.4871, a[1] + (b[1] - a[1]) * 0.4871)
        left = (mid[0] - (b[1] - a[1]) / ln * 1e-4,
                mid[1] + (b[0] - a[0]) / ln * 1e-4)
        if self.inside(left):
            return pts, shift
        return pts[::-1], -shift

    def inside(self, p):
        # Count crossings straight up. This also works on a closed cylinder,
        # where the outline never closes in u.
        hit = False
        for a, b in self.segs:
            if (a[0] > p[0]) != (b[0] > p[0]):
                v = a[1] + (p[0] - a[0]) * (b[1] - a[1]) / (b[0] - a[0])
                if v > p[1]:
                    hit = not hit
        return hit

    def dist(self, p):
        return min(_seg_dist(p, a, b) for a, b in self.segs)

    def keepouts(self, margin):
        """Convex polygons covering everything within `margin` of the
        outline, on the material side. Each comes with its bounding box."""
        out = []
        for pts, shift in self.loops:
            segs = self._loop_segs(pts, shift)
            dirs = [math.atan2(b[1] - a[1], b[0] - a[0]) for a, b in segs]
            n = len(segs)
            # turn[i] is the turn at the start of segment i; negative turns
            # are corners that stick into the material.
            turn = [(dirs[i] - dirs[i - 1] + math.pi) % (2 * math.pi) - math.pi
                    for i in range(n)]
            polys = []

            def offset(p, ang, r):
                return (p[0] - math.sin(ang) * r, p[1] + math.cos(ang) * r)

            for i, (a, b) in enumerate(segs):
                t0, t1 = turn[i], turn[(i + 1) % n]
                d = dirs[i]
                pa, pb = offset(a, d, margin), offset(b, d, margin)
                if -MITRE <= t0 < 0:
                    pa = offset(a, d - t0 / 2, margin / math.cos(t0 / 2))
                if -MITRE <= t1 < 0:
                    pb = offset(b, d + t1 / 2, margin / math.cos(t1 / 2))
                polys.append([a, b, pb, pa])
                if t0 < -MITRE:
                    k = math.ceil(-t0 / MITRE)
                    step = -t0 / k
                    fan = [a, offset(a, d, margin)]
                    fan += [offset(a, d + step * (j + 0.5),
                                   margin / math.cos(step / 2))
                            for j in range(k)]
                    fan.append(offset(a, d - t0, margin))
                    polys.append(fan)
            for poly in polys:
                for d in self._copies():
                    c = [(u + d, v) for u, v in poly]
                    if self._near(_bbox(c)):
                        out.append((c, _bbox(c)))
        return out


# --------------------------------------------------------------------------
# Hexagon grid
# --------------------------------------------------------------------------

class Hole:
    """One opening. centre: hexagon centre; rings: outer outline (CCW)
    followed by any islands (CW); inner: a point inside the opening."""

    def __init__(self, centre, rings, inner, whole):
        self.centre = centre
        self.rings = rings
        self.inner = inner
        self.whole = whole


def _hexagon(c, size):
    r = size / math.sqrt(3)
    return [(c[0] + r * math.cos(math.radians(a)),
             c[1] + r * math.sin(math.radians(a)))
            for a in range(30, 390, 60)]


def _centres(wall, size, rib):
    pitch = size + rib
    row = pitch * math.sqrt(3) / 2
    u0, v0, u1, v1 = wall.box
    cv = (v0 + v1) / 2
    rows = math.ceil((v1 - v0) / 2 / row) + 1
    if wall.closed:
        # Whole number of hexagons round the cylinder, so the grid meets up.
        n = math.floor(wall.period / pitch + 1e-9)
        if n < 3:
            raise HexError('The hexagons are too large for this cylinder.')
        pitch = wall.period / n
        for j in range(-rows, rows + 1):
            for i in range(n):
                yield ((i + (0.5 if j % 2 else 0)) * pitch, cv + j * row)
    else:
        cu = (u0 + u1) / 2
        cols = math.ceil((u1 - u0) / 2 / pitch) + 1
        for j in range(-rows, rows + 1):
            for i in range(-cols, cols + 1):
                yield (cu + (i + (0.5 if j % 2 else 0)) * pitch, cv + j * row)


def count_estimate(wall, size, rib):
    """Quick upper estimate, to refuse absurd grids before computing them."""
    u0, v0, u1, v1 = wall.box
    return (u1 - u0) * (v1 - v0) / ((size + rib) ** 2 * math.sqrt(3) / 2)


def hex_holes(wall, size, rib, margin):
    """All openings for a wall. size is measured across flats, rib is the
    material left between neighbouring hexagons."""
    reach = size / math.sqrt(3)
    keepouts = wall.keepouts(margin)
    holes = []
    for c in _centres(wall, size, rib):
        d = wall.dist(c)
        inside = wall.inside(c)
        if d >= reach and not inside:
            continue
        hexa = _hexagon(c, size)
        if d >= margin + reach:
            holes.append(Hole(c, [hexa], c, True))
            continue

        box = _bbox(hexa)
        pieces = [hexa]
        for cut, cb in keepouts:
            if cb[0] < box[2] and cb[2] > box[0] and \
                    cb[1] < box[3] and cb[3] > box[1]:
                pieces = [q for p in pieces for q in _subtract(p, cut)]
                if not pieces:
                    break
        pieces = [p for p in pieces if wall.inside(_centroid(p))]
        if not pieces:
            continue
        loops = [_simplify(lp) for lp in _merge(pieces)]
        loops = [lp for lp in loops if _solid(lp) or _solid(lp[::-1])]
        islands = [lp for lp in loops if area(lp) < 0]
        for lp in loops:
            if area(lp) <= 0 or 2 * area(lp) / _perimeter(lp) < MIN_WIDTH:
                continue
            own = [i for i in islands if _contains(lp, _centroid(i))]
            mine = [p for p in pieces if _contains(lp, _centroid(p))]
            inner = _centroid(max(mine, key=area)) if mine else _centroid(lp)
            holes.append(Hole(c, [lp] + own, inner, False))
    return holes


def typical_thickness(samples):
    """Median, so a few rays that run into a shelf or a corner do not count."""
    s = sorted(samples)
    return s[(len(s) - 1) // 2]


def pick_depth(samples, typical):
    """Deepest sample that still looks like the wall itself."""
    near = [s for s in samples if s <= 1.5 * typical]
    return max(near) if near else typical


# --------------------------------------------------------------------------
# Solids: each is (low rings, high rings), matching lists of 3D points
# --------------------------------------------------------------------------

def _combine(o, *terms):
    return tuple(o[k] + sum(s * d[k] for s, d in terms) for k in range(3))


def flat_solid(hole, frame, depth, over):
    """Straight prism. frame is (origin, u, v, n) with n out of the wall."""
    o, u, v, n = frame

    def ring_at(h):
        return [[_combine(o, (p[0], u), (p[1], v), (h, n)) for p in ring]
                for ring in hole.rings]
    return ring_at(-depth - over), ring_at(over)


def round_solid(hole, frame, radius, lo, hi, over):
    """Tapered prism through a cylinder wall between radius lo and hi. All
    its sides point at one spot on the axis, which keeps them flat and keeps
    the ribs from vanishing on the inside. frame is (origin, x, y, axis);
    radius is the one the outline was unrolled at."""
    o, x, y, axis = frame
    a0, z0 = hole.centre[0] / radius, hole.centre[1]
    rings = [_densify(r, radius, z0) for r in hole.rings]
    widest = max(abs(p[0] / radius - a0) for r in rings for p in r)
    if widest > 1.0:
        raise HexError('The hexagons are too large for this cylinder.')
    out = (math.cos(a0), math.sin(a0))
    side = (-out[1], out[0])

    def ring_at(d):
        res = []
        for ring in rings:
            pts = []
            for u, v in ring:
                t = u / radius - a0
                s = d * math.tan(t)
                h = z0 + (v - z0) * d / (hi * math.cos(t))
                pts.append(_combine(o, (d * out[0] + s * side[0], x),
                                    (d * out[1] + s * side[1], y), (h, axis)))
            res.append(pts)
        return res
    return ring_at(lo * math.cos(widest) - over), ring_at(hi + over)


def _densify(ring, radius, z0, tol=0.005):
    """Split edges that would bow by more than tol when wrapped."""
    out = []
    for i, b in enumerate(ring):
        a = ring[i - 1]
        span = abs(b[0] - a[0]) / radius
        lift = max(abs(a[1] - z0), abs(b[1] - z0))
        k = max(1, math.ceil(span * math.sqrt(lift / 8 / tol)))
        out += [(a[0] + (b[0] - a[0]) * j / k, a[1] + (b[1] - a[1]) * j / k)
                for j in range(1, k + 1)]
    return out


def solid_faces(low, high):
    """Faces of a solid as (loops, normal). Loops hold (level, ring, index)
    keys and run counter-clockwise seen from outside."""
    def normal(pts):
        n = [0.0, 0.0, 0.0]
        for i in range(len(pts)):
            a, b = pts[i - 1], pts[i]
            for k in range(3):
                n[k] += (a[(k + 1) % 3] - b[(k + 1) % 3]) * \
                        (a[(k + 2) % 3] + b[(k + 2) % 3])
        ln = math.sqrt(sum(c * c for c in n))
        return tuple(c / ln for c in n)

    top = [[(1, r, i) for i in range(len(ring))]
           for r, ring in enumerate(high)]
    bottom = [[(0, r, i) for i in reversed(range(len(ring)))]
              for r, ring in enumerate(low)]
    faces = [(top, normal(high[0])), (bottom, normal(low[0][::-1]))]
    for r, ring in enumerate(low):
        n = len(ring)
        for i in range(n):
            j = (i + 1) % n
            faces.append(([[(0, r, i), (0, r, j), (1, r, j), (1, r, i)]],
                          normal([low[r][i], low[r][j],
                                  high[r][j], high[r][i]])))
    return faces
