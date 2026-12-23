"""Run with:  python tests/test_hexcore.py   (no Fusion needed)"""
import math
import os
import random
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import hexcore as hc


def circle(cu, cv, r, n=72):
    return [(cu + r * math.cos(2 * math.pi * i / n),
             cv + r * math.sin(2 * math.pi * i / n)) for i in range(n)]


def rect(w, h):
    return [(0, 0), (w, 0), (w, h), (0, h)]


def in_hole(h, p):
    return hc._contains(h.rings[0], p) and \
        not any(hc._contains(r, p) for r in h.rings[1:])


class Base(unittest.TestCase):
    def check_cover(self, wall, holes, size, rib, margin, n=4000):
        """Random points must be open exactly when they are in a hexagon and
        at least `margin` from the outline."""
        rnd = random.Random(1)
        centres = list(hc._centres(wall, size, rib))
        u0, v0, u1, v1 = wall.box
        opened = 0
        for _ in range(n):
            p = (rnd.uniform(u0, u1), rnd.uniform(v0, v1))
            shifts = (-wall.period, 0, wall.period) if wall.closed else (0,)
            depth = max(min(hc._side(x[i - 1], x[i], p) for i in range(6))
                        for x in (hc._hexagon((c[0] + s, c[1]), size)
                                  for c in centres for s in shifts
                                  if math.dist((c[0] + s, c[1]), p) < size)
                        ) if any(math.dist((c[0] + s, c[1]), p) < size
                                 for c in centres for s in shifts) else -1
            d = wall.dist(p) if wall.inside(p) else -1
            # skip the undecided band: curve approximation, dropped slivers
            if abs(depth) < 0.03 or abs(d - margin) < 0.03:
                continue
            want = depth > 0 and d > margin
            got = any(in_hole(h, (p[0] - s, p[1]))
                      for h in holes for s in shifts)
            self.assertEqual(want, got, (p, depth, d))
            opened += want
        self.assertGreater(opened, 50)
        for h in holes:
            for r in h.rings:
                for q in r:
                    self.assertGreaterEqual(wall.dist(q), margin - 1e-5)
                    self.assertTrue(wall.inside(q))
            self.assertTrue(in_hole(h, h.inner))

    def check_solid(self, low, high):
        faces = hc.solid_faces(low, high)
        lev = (low, high)
        edges = {}
        vol = 0.0
        for loops, n in faces:
            pts = [[lev[a][r][i] for a, r, i in lp] for lp in loops]
            o = pts[0][0]
            for lp in pts:
                for p in lp:
                    off = sum((p[k] - o[k]) * n[k] for k in range(3))
                    self.assertLess(abs(off), 1e-7)
                for i in range(1, len(lp) - 1):
                    a, b, c = lp[0], lp[i], lp[i + 1]
                    vol += (a[0] * (b[1] * c[2] - b[2] * c[1])
                            - a[1] * (b[0] * c[2] - b[2] * c[0])
                            + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6
            for lp in loops:
                for i in range(len(lp)):
                    e = (lp[i - 1], lp[i])
                    self.assertNotIn(e, edges)
                    edges[e] = 1
        for a, b in edges:
            self.assertIn((b, a), edges)
        self.assertGreater(vol, 0)
        return vol


class Flat(Base):
    def run_wall(self, loops, size=1.0, rib=0.2, margin=0.5):
        wall = hc.Wall([(lp, 0.0) for lp in loops])
        holes = hc.hex_holes(wall, size, rib, margin)
        self.check_cover(wall, holes, size, rib, margin)
        frame = ((1, 2, 3), (1, 0, 0), (0, 0, 1), (0, -1, 0))
        for h in holes:
            vol = self.check_solid(*hc.flat_solid(h, frame, 0.3, 0.001))
            self.assertAlmostEqual(
                vol, sum(hc.area(r) for r in h.rings) * 0.302, places=6)
        return holes

    def test_rectangle(self):
        holes = self.run_wall([rect(10, 6)])
        self.assertTrue(any(h.whole for h in holes))
        self.assertTrue(any(not h.whole for h in holes))

    def test_either_winding(self):
        a = self.run_wall([rect(10, 6)])
        b = self.run_wall([rect(10, 6)[::-1]])
        self.assertEqual(len(a), len(b))

    def test_window_and_screw_hole(self):
        self.run_wall([rect(12, 8), [(3, 3), (6, 3), (6, 5), (3, 5)],
                       circle(9, 4, 0.2)])

    def test_l_shape(self):
        self.run_wall([[(0, 0), (10, 0), (10, 4), (4, 4), (4, 9), (0, 9)]])

    def test_round_plate(self):
        self.run_wall([circle(0, 0, 5)])

    def test_slanted_outline(self):
        self.run_wall([[(0, 0), (11, 1), (7, 8), (1, 6)]], size=0.7)

    def test_screw_hole_inside_one_hexagon(self):
        holes = self.run_wall([rect(12, 12), circle(6, 6, 0.2)],
                              size=4, rib=0.3, margin=0.4)
        self.assertTrue(any(len(h.rings) == 2 for h in holes))

    def test_random_sizes(self):
        rnd = random.Random(7)
        for _ in range(25):
            self.run_wall([rect(10, 6), circle(rnd.uniform(3, 7), 3, 0.6, 40)],
                          rnd.uniform(0.5, 2.5), rnd.uniform(0.05, 0.4),
                          rnd.uniform(0.1, 0.9))

    def test_no_room(self):
        wall = hc.Wall([(rect(10, 1), 0.0)])
        self.assertEqual(hc.hex_holes(wall, 1, 0.2, 0.5), [])


class Round(Base):
    def ring(self, r, z, n=60):
        return [(2 * math.pi * i / n - math.pi, z) for i in range(n)]

    def solids(self, holes, r, lo, hi, tilt_tol=0.02):
        frame = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
        for h in holes:
            low, high = hc.round_solid(h, frame, r, lo, hi, 0.001)
            self.check_solid(low, high)
            # passes completely through the wall
            for p in low[0]:
                self.assertLess(math.hypot(p[0], p[1]), lo)
            for p in high[0]:
                self.assertGreater(math.hypot(p[0], p[1]), hi)

    def test_full_tube(self):
        r = 3.0
        loops = [hc.unroll(self.ring(r, z), r) for z in (0, 8)]
        wall = hc.Wall(loops, 2 * math.pi * r)
        self.assertTrue(wall.closed)
        holes = hc.hex_holes(wall, 1, 0.2, 0.5)
        self.check_cover(wall, holes, 1, 0.2, 0.5)
        self.solids(holes, r, 2.8, 3.0)      # outside face picked
        self.solids(holes, r, 3.0, 3.2)      # inside face picked
        # neighbours in a row never get closer than the rib
        row = sorted(h.centre[0] for h in holes
                     if h.whole and abs(h.centre[1] - 4) < 1e-9)
        gaps = [b - a for a, b in zip(row, row[1:])]
        gaps.append(row[0] + wall.period - row[-1])
        self.assertGreaterEqual(min(gaps), 1.2 - 1e-9)
        self.assertLess(max(gaps) - min(gaps), 1e-9)

    def test_tube_with_side_hole(self):
        r = 3.0
        for a0 in (0.0, 3.1, -1.7):
            side = [(math.remainder(a0 + u / r, 2 * math.pi), v)
                    for u, v in circle(0, 4, 0.8)]
            loops = [hc.unroll(lp, r)
                     for lp in (self.ring(r, 0), self.ring(r, 8), side)]
            wall = hc.Wall(loops, 2 * math.pi * r)
            holes = hc.hex_holes(wall, 1, 0.2, 0.4)
            self.check_cover(wall, holes, 1, 0.2, 0.4)

    def test_partial_cylinder_across_the_seam(self):
        r = 4.0
        arc = [2.4 + 1.6 * i / 20 for i in range(21)]
        pts = [(math.remainder(a, 2 * math.pi), 0) for a in arc] + \
              [(math.remainder(a, 2 * math.pi), 6) for a in reversed(arc)]
        side = [(math.remainder(3.2 + u / r, 2 * math.pi), v)
                for u, v in circle(0, 3, 0.4)]
        wall = hc.Wall([hc.unroll(pts, r), hc.unroll(side, r)],
                       2 * math.pi * r)
        self.assertFalse(wall.closed)
        holes = hc.hex_holes(wall, 0.8, 0.2, 0.4)
        self.check_cover(wall, holes, 0.8, 0.2, 0.4)
        self.solids(holes, r, 3.7, 4.0)

    def test_too_large(self):
        loops = [hc.unroll(self.ring(1, z), 1.0) for z in (0, 8)]
        wall = hc.Wall(loops, 2 * math.pi)
        with self.assertRaises(hc.HexError):
            hc.hex_holes(wall, 3, 0.2, 0.5)


class Helpers(unittest.TestCase):
    def test_chain(self):
        e = [[(0, 0, 0), (1, 0, 0)], [(1, 1, 0), (1, 0, 0)],
             [(1, 1, 0), (0, 1, 0), (0, 0, 0)]]
        loops = hc.chain_loops(e + [[(5, 0, 0), (6, 0, 0), (6, 1, 0),
                                     (5, 0, 0)]])
        self.assertEqual(sorted(map(len, loops)), [3, 4])
        with self.assertRaises(hc.HexError):
            hc.chain_loops(e[:2])

    def test_depth(self):
        t = hc.typical_thickness([0.2, 0.2, 5.0, 0.2, 9.0])
        self.assertEqual(t, 0.2)
        self.assertEqual(hc.pick_depth([5.0], t), 0.2)
        self.assertEqual(hc.pick_depth([0.2, 0.25], t), 0.25)


if __name__ == '__main__':
    unittest.main()
