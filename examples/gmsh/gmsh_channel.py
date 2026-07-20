import math

import gmsh

# Z-shaped tube rotated 45 degrees counterclockwise, extruded in y
#
# Boundaries
# 1 - inlet
# 2 - outlet
# 3 - left wall
# 4 - right wall
# 5 - back   (y = 0)
# 6 - front  (y = depth)
#
# Domains
# 1 - domain
#

def offset_intersection(point, direction_before, direction_after, distance):
    """Intersect two lines offset by distance to the left of their directions."""
    x, z = point
    ux1, uz1 = direction_before
    ux2, uz2 = direction_after
    x1 = x - distance * uz1
    z1 = z + distance * ux1
    x2 = x - distance * uz2
    z2 = z + distance * ux2
    cross = ux1 * uz2 - uz1 * ux2
    t = ((x2 - x1) * uz2 - (z2 - z1) * ux2) / cross
    return x1 + t * ux1, z1 + t * uz1


# initialize gmsh
gmsh.initialize()
gmsh.model.add("gmsh_channel")

# geometry and mesh parameters
tube_width = 0.2
segment_length = 0.5
depth = 0.2
mesh_size = 0.02
diagonal = segment_length / math.sqrt(2.0)

# The unrotated centerline is a Z. After a 45-degree counterclockwise
# rotation in the xz plane, its first and last sections rise diagonally
# and its middle section points straight down in z.
centerline = [
    (0.0, 0.0),
    (diagonal, diagonal),
    (diagonal, diagonal - segment_length),
    (2.0 * diagonal, 2.0 * diagonal - segment_length),
]

directions = []
for start, end in zip(centerline[:-1], centerline[1:]):
    dx = end[0] - start[0]
    dz = end[1] - start[1]
    length = math.hypot(dx, dz)
    directions.append((dx / length, dz / length))

half_width = tube_width / 2.0
left = [
    (
        centerline[0][0] - half_width * directions[0][1],
        centerline[0][1] + half_width * directions[0][0],
    )
]
right = [
    (
        centerline[0][0] + half_width * directions[0][1],
        centerline[0][1] - half_width * directions[0][0],
    )
]

for i in range(1, len(centerline) - 1):
    left.append(
        offset_intersection(
            centerline[i], directions[i - 1], directions[i], half_width
        )
    )
    right.append(
        offset_intersection(
            centerline[i], directions[i - 1], directions[i], -half_width
        )
    )

left.append(
    (
        centerline[-1][0] - half_width * directions[-1][1],
        centerline[-1][1] + half_width * directions[-1][0],
    )
)
right.append(
    (
        centerline[-1][0] + half_width * directions[-1][1],
        centerline[-1][1] - half_width * directions[-1][0],
    )
)

# create the tube cross-section on the xz plane (y = 0)
perimeter = left + list(reversed(right))
points = [
    gmsh.model.geo.addPoint(x, 0.0, z, mesh_size)
    for x, z in perimeter
]
curves = [
    gmsh.model.geo.addLine(points[i], points[(i + 1) % len(points)])
    for i in range(len(points))
]

loop = gmsh.model.geo.addCurveLoop(curves)
surface = gmsh.model.geo.addPlaneSurface([loop])

# extrude in +y to form the 3D tube
# out[0] = front surface, out[1] = volume, out[2:] = lateral faces (curve order)
out = gmsh.model.geo.extrude([(2, surface)], 0.0, depth, 0.0)
front = out[0][1]
volume = out[1][1]
sides = [out[2 + i][1] for i in range(len(curves))]

# synchronize
gmsh.model.geo.synchronize()

# add physical groups
# FEChem will use physical groups to number regions and boundaries
# for a single domain, the FEChem indices are the gmsh indices minus 1
gmsh.model.addPhysicalGroup(2, [sides[-1]], 1)  # inlet
gmsh.model.addPhysicalGroup(2, [sides[3]], 2)  # outlet
gmsh.model.addPhysicalGroup(2, sides[:3], 3)  # left wall
gmsh.model.addPhysicalGroup(2, sides[4:7], 4)  # right wall
gmsh.model.addPhysicalGroup(2, [surface], 5)  # back  (y = 0)
gmsh.model.addPhysicalGroup(2, [front], 6)  # front (y = depth)
gmsh.model.addPhysicalGroup(3, [volume], 1)  # domain

# generate mesh
gmsh.model.mesh.generate(3)
gmsh.write("gmsh_channel.msh")
gmsh.finalize()
