import gmsh

# Square extruded in y, with smaller tet elements near walls
#
# Boundaries
# 1 - left   (-x)
# 2 - right  (+x)
# 3 - back   (-y)
# 4 - front  (+y)
# 5 - bottom (-z)
# 6 - top    (+z)
#
# Domains
# 1 - domain
#

# initialize gmsh
gmsh.initialize()
gmsh.model.add("gmsh_lid")

# mesh parameters
depth = 0.2
size_wall = 0.03  # size of elements near walls
size_center = 0.06  # size of elements in the center
ref_start = 0.04  # distance from wall to start refining
ref_end = 0.25  # distance from wall to end refining

# create points on the xz plane (y = 0); old in-plane y is now z
p1 = gmsh.model.geo.addPoint(0.0, 0.0, 0.0, size_center, 1)
p2 = gmsh.model.geo.addPoint(1.0, 0.0, 0.0, size_center, 2)
p3 = gmsh.model.geo.addPoint(1.0, 0.0, 1.0, size_center, 3)
p4 = gmsh.model.geo.addPoint(0.0, 0.0, 1.0, size_center, 4)

# create curves
c1 = gmsh.model.geo.addLine(p4, p1, 1)  # left   - 1
c2 = gmsh.model.geo.addLine(p2, p3, 2)  # right  - 2
c3 = gmsh.model.geo.addLine(p1, p2, 3)  # bottom - 3
c4 = gmsh.model.geo.addLine(p3, p4, 4)  # top    - 4

# create loop
l1 = gmsh.model.geo.addCurveLoop([c1, c3, c2, c4], 1)

# create surface
s1 = gmsh.model.geo.addPlaneSurface([l1], 1)

# extrude in +y
# out[0] = front surface, out[1] = volume, out[2:] = lateral faces (curve order)
out = gmsh.model.geo.extrude([(2, s1)], 0.0, depth, 0.0)
front = out[0][1]
volume = out[1][1]
sides = [out[2 + i][1] for i in range(4)]  # left, bottom, right, top

# synchronize
gmsh.model.geo.synchronize()

# add physical groups
# FEChem will use physical groups to number regions and boundaries
# for a single domain, the FEChem indices are the gmsh indices minus 1
gmsh.model.addPhysicalGroup(2, [sides[0]], 1)  # left   - 1
gmsh.model.addPhysicalGroup(2, [sides[2]], 2)  # right  - 2
gmsh.model.addPhysicalGroup(2, [s1], 3)  # back   - 3
gmsh.model.addPhysicalGroup(2, [front], 4)  # front  - 4
gmsh.model.addPhysicalGroup(2, [sides[1]], 5)  # bottom - 5
gmsh.model.addPhysicalGroup(2, [sides[3]], 6)  # top    - 6
gmsh.model.addPhysicalGroup(3, [volume], 1)  # domain - 1

# wall-refined mesh-size field
# prescribe element size from distance to the cavity walls:
#   distance <= ref_start  -> size_wall
#   distance >= ref_end    -> size_center
#   in between             -> smooth transition

# distance from each mesh location to the six boundary surfaces
distance_field = gmsh.model.mesh.field.add("Distance")
gmsh.model.mesh.field.setNumbers(
    distance_field, "SurfacesList", [sides[0], sides[2], s1, front, sides[1], sides[3]]
)
gmsh.model.mesh.field.setNumber(distance_field, "Sampling", 200)  # boundary sample points

# map distance field to target element size
threshold_field = gmsh.model.mesh.field.add("Threshold")
gmsh.model.mesh.field.setNumber(threshold_field, "InField", distance_field)
gmsh.model.mesh.field.setNumber(threshold_field, "SizeMin", size_wall)
gmsh.model.mesh.field.setNumber(threshold_field, "SizeMax", size_center)
gmsh.model.mesh.field.setNumber(threshold_field, "DistMin", ref_start)
gmsh.model.mesh.field.setNumber(threshold_field, "DistMax", ref_end)
gmsh.model.mesh.field.setAsBackgroundMesh(threshold_field)

# let the background field control sizing, not point/curve defaults
gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)

# generate mesh
gmsh.model.mesh.generate(3)
gmsh.write("gmsh_lid.msh")
gmsh.finalize()
