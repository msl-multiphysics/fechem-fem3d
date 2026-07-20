import gmsh

# Cube with uniformly sized tet elements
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
gmsh.model.add("gmsh_uniform")

# create points
size = 0.05
p1 = gmsh.model.geo.addPoint(0.0, 0.0, 0.0, size, 1)
p2 = gmsh.model.geo.addPoint(1.0, 0.0, 0.0, size, 2)
p3 = gmsh.model.geo.addPoint(1.0, 1.0, 0.0, size, 3)
p4 = gmsh.model.geo.addPoint(0.0, 1.0, 0.0, size, 4)
p5 = gmsh.model.geo.addPoint(0.0, 0.0, 1.0, size, 5)
p6 = gmsh.model.geo.addPoint(1.0, 0.0, 1.0, size, 6)
p7 = gmsh.model.geo.addPoint(1.0, 1.0, 1.0, size, 7)
p8 = gmsh.model.geo.addPoint(0.0, 1.0, 1.0, size, 8)

# create curves
# bottom (z = 0)
c1 = gmsh.model.geo.addLine(p1, p2, 1)   # back
c2 = gmsh.model.geo.addLine(p2, p3, 2)   # right
c3 = gmsh.model.geo.addLine(p3, p4, 3)   # front
c4 = gmsh.model.geo.addLine(p4, p1, 4)   # left
# top (z = 1)
c5 = gmsh.model.geo.addLine(p5, p6, 5)   # back
c6 = gmsh.model.geo.addLine(p6, p7, 6)   # right
c7 = gmsh.model.geo.addLine(p7, p8, 7)   # front
c8 = gmsh.model.geo.addLine(p8, p5, 8)   # left
# vertical
c9 = gmsh.model.geo.addLine(p1, p5, 9)   # back-left
c10 = gmsh.model.geo.addLine(p2, p6, 10) # back-right
c11 = gmsh.model.geo.addLine(p3, p7, 11) # front-right
c12 = gmsh.model.geo.addLine(p4, p8, 12) # front-left

# create loops (outward normals)
l1 = gmsh.model.geo.addCurveLoop([-c4, c12, c8, -c9], 1)       # left   (-x)
l2 = gmsh.model.geo.addCurveLoop([c2, c11, -c6, -c10], 2)      # right  (+x)
l3 = gmsh.model.geo.addCurveLoop([c1, c10, -c5, -c9], 3)       # back   (-y)
l4 = gmsh.model.geo.addCurveLoop([-c3, c11, c7, -c12], 4)      # front  (+y)
l5 = gmsh.model.geo.addCurveLoop([-c4, -c3, -c2, -c1], 5)      # bottom (-z)
l6 = gmsh.model.geo.addCurveLoop([c5, c6, c7, c8], 6)          # top    (+z)

# create surfaces
s1 = gmsh.model.geo.addPlaneSurface([l1], 1)  # left
s2 = gmsh.model.geo.addPlaneSurface([l2], 2)  # right
s3 = gmsh.model.geo.addPlaneSurface([l3], 3)  # back
s4 = gmsh.model.geo.addPlaneSurface([l4], 4)  # front
s5 = gmsh.model.geo.addPlaneSurface([l5], 5)  # bottom
s6 = gmsh.model.geo.addPlaneSurface([l6], 6)  # top

# create volume
sl1 = gmsh.model.geo.addSurfaceLoop([s1, s2, s3, s4, s5, s6], 1)
v1 = gmsh.model.geo.addVolume([sl1], 1)

# synchronize
gmsh.model.geo.synchronize()

# add physical groups
# FEChem will use physical groups to number regions and boundaries
# for a single domain, the FEChem indices are the gmsh indices minus 1
gmsh.model.addPhysicalGroup(2, [s1], 1)  # left   - 1
gmsh.model.addPhysicalGroup(2, [s2], 2)  # right  - 2
gmsh.model.addPhysicalGroup(2, [s3], 3)  # back   - 3
gmsh.model.addPhysicalGroup(2, [s4], 4)  # front  - 4
gmsh.model.addPhysicalGroup(2, [s5], 5)  # bottom - 5
gmsh.model.addPhysicalGroup(2, [s6], 6)  # top    - 6
gmsh.model.addPhysicalGroup(3, [v1], 1)  # domain - 1

# generate mesh
gmsh.model.mesh.generate(3)
gmsh.write("gmsh_uniform.msh")
gmsh.finalize()
