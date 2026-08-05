from fechem_mesh3d import Mesh3D

# Cube with lower-front-left and upper-back-right corner cuboids
#
# Boundaries and Interfaces
# 0 - lower-front-left outer (left + front + bottom)
# 1 - middle outer (bottom + front + right)
# 2 - upper-back-right outer (right + back + top)
# 3 - middle outer (top + back + left)
# 4 - lower-front-left interface
# 5 - upper-back-right interface
#
# Domains
# 0 - middle
# 1 - lower-front-left
# 2 - upper-back-right
#
# FEChem uses 0-based indexing; Gmsh uses 1-based indexing
# The Gmsh physical tags are the FEChem indices plus 1
#

# define geometry
# box2 and box3 overlap with box1; box1 will be automatically cut into three regions
mesh = Mesh3D("gmsh_threereg")
box1 = mesh.add_box(0.00, 0.00, 0.00, 1.00, 1.00, 1.00)  # arguments: x_min, y_min, z_min, x_max, y_max, z_max
box2 = mesh.add_box(0.00, 0.00, 0.00, 0.75, 0.25, 0.25)  # arguments: x_min, y_min, z_min, x_max, y_max, z_max
box3 = mesh.add_box(0.25, 0.75, 0.75, 1.00, 1.00, 1.00)  # arguments: x_min, y_min, z_min, x_max, y_max, z_max
mesh.finalize_geometry()  # call at the end of geometry definition

# apply sizes
mesh.set_size(box1, 0.075)  # arguments: volume, mesh size
mesh.set_size(box2, 0.075)  # arguments: volume, mesh size
mesh.set_size(box3, 0.075)  # arguments: volume, mesh size
mesh.finalize_size()  # call at the end of size definition

# show mesh with domain, boundary, and interface indices
# this will show the automatically generated indices
mesh.show_mesh()  # call to show mesh with indices

# manually relabel and/or join indices
# arguments: new index, list of (old) indices to join
mesh.group_dom(0, [2])  # middle
mesh.group_dom(1, [0])  # lower-front-left
mesh.group_dom(2, [1])  # upper-back-right
mesh.group_bnd(0, [0, 1, 2])  # lower-front-left outer (left + front + bottom)
mesh.group_bnd(1, [10, 7, 6])  # middle outer (bottom + front + right)
mesh.group_bnd(2, [3, 4, 5])  # upper-back-right outer (right + back + top)
mesh.group_bnd(3, [8, 9, 11])  # middle outer (top + back + left)
mesh.group_itf(4, [12, 13, 14])  # lower-front-left interface
mesh.group_itf(5, [15, 16, 17])  # upper-back-right interface
mesh.update_group()  # call to update the ids

# show updated indices
mesh.show_mesh()

# export mesh
mesh.export_mesh("gmsh_threereg.msh")  # arguments: file name
