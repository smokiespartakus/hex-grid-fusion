# Hex Grid for Fusion

**DISLAIMER: Pure AI slop**

A Fusion add-in that cuts a grid of hexagon holes through the walls you select. Every edge of a face keeps a solid margin, and hexagons that don't fit whole are trimmed to the margin.

## Installation

1. In Fusion, open **Utilities → Add-Ins** (or press **Shift+S**).
2. Click **+** and choose **Script or add-in from device**.
3. Select the `HexGrid` folder, the one that contains `HexGrid.py`.
4. Select **HexGrid** in the list and click **Run**.

The command appears under **Solid → Modify → Hex Grid**.

## Settings

| Setting | Default | Description |
|---|---|---|
| Walls | | Flat or cylindrical faces to cut. Select one side of each wall only. |
| Hexagon size | 10 mm | Width of each hexagon between two flat sides. |
| Rib width | 2 mm | Material left between neighbouring hexagons. |
| Edge margin | 5 mm | Solid border along every edge of the face, including around existing holes. Make it larger than the wall thickness, or holes run into the neighbouring wall. |
| Preview | On | Turn it off if many small holes make the dialog slow. |

## Good to know

- Each hole goes through one wall. The thickness is measured behind the face, so the far side of a box is not touched.
- Where a rib or shelf meets the back of the wall, the hole stops at the usual wall thickness.
- Selected faces that lie on the same plane or cylinder get one continuous grid.
- Around a full cylinder, ribs may be slightly wider than you asked for, so that the grid meets up. Holes in curved walls taper a little toward the inside.
- Trimmed openings narrower than about 0.1 mm are left out, and one run can cut at most 3000 holes.
- In a parametric design the result is a timeline group with a base feature (the cutters) and a Combine cut. It doesn't follow later changes to the wall. To change it, delete the group and run the command again.

## Tests

`python tests/test_hexcore.py` checks the geometry without Fusion.
