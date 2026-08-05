from fechem_mesh3d import Mesh3D

# Cube with uniformly sized tet elements
#
# Boundaries
# 0 - left   (-x)
# 1 - right  (+x)
# 2 - front  (-y)
# 3 - back   (+y)
# 4 - bottom (-z)
# 5 - top    (+z)
#
# Domains
# 0 - domain
#
# FEChem uses 0-based indexing; Gmsh uses 1-based indexing
# The Gmsh physical tags are the FEChem indices plus 1
#

# define geometry
mesh = Mesh3D("gmsh_uniform")
box = mesh.add_box(0, 0, 0, 1, 1, 1)  # arguments: x_min, y_min, z_min, x_max, y_max, z_max
mesh.finalize_geometry()  # call at the end of geometry definition

# apply sizes
mesh.set_size(box, 0.075)  # arguments: volume, mesh size
mesh.finalize_size()  # call at the end of size definition

# show mesh with domain, boundary, and interface indices
# this will show the automatically generated indices
mesh.show_mesh()  # call to show mesh with indices

# manually relabel and/or join indices
# arguments: new index, list of (old) indices to join
mesh.group_bnd(0, [0])  # left   (-x)
mesh.group_bnd(1, [1])  # right  (+x)
mesh.group_bnd(2, [2])  # front  (-y)
mesh.group_bnd(3, [3])  # back   (+y)
mesh.group_bnd(4, [4])  # bottom (-z)
mesh.group_bnd(5, [5])  # top    (+z)
mesh.update_group()  # call to update the ids

# show updated indices
mesh.show_mesh()

# export mesh
mesh.export_mesh("gmsh_uniform.msh")  # arguments: file name
