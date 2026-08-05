from fechem_mesh3d import Mesh3D

# Channel with bump surrounded by solid regions, extruded in y.
#
# Boundaries and Interfaces
# 0 - inlet
# 1 - outlet
# 2 - bottom solid
# 3 - top solid
# 4 - bottom solid-channel interface
# 5 - top solid-channel interface
# 6 - channel front (y = 0)
# 7 - channel back  (y = depth)
#
# Domains
# 0 - channel
# 1 - bottom solid
# 2 - top solid
#
# FEChem uses 0-based indexing; Gmsh uses 1-based indexing
# The Gmsh physical tags are the FEChem indices plus 1
#

# define geometry
mesh = Mesh3D("gmsh_heater")
reg1 = mesh.add_extruded_polygon(  # channel; arguments: (x, z) coords, axis, c_min, c_max
    [
        (0.00, 0.00),
        (1.50, 0.00),
        (1.50, 0.50),
        (2.00, 0.50),
        (2.00, 0.00),
        (3.50, 0.00),
        (3.50, 0.50),
        (2.50, 0.50),
        (2.50, 1.00),
        (1.00, 1.00),
        (1.00, 0.50),
        (0.00, 0.50),
    ],
    1,  # extrude along y
    0.0,
    0.5,
)
reg2 = mesh.add_extruded_polygon(  # bottom
    [
        (0.00, 0.00),
        (1.50, 0.00),
        (1.50, 0.50),
        (2.00, 0.50),
        (2.00, 0.00),
        (3.50, 0.00),
        (3.50, -0.50),
        (0.00, -0.50),
    ],
    1,
    0.0,
    0.5,
)
reg3 = mesh.add_extruded_polygon(  # top
    [
        (0.00, 0.50),
        (1.00, 0.50),
        (1.00, 1.00),
        (2.50, 1.00),
        (2.50, 0.50),
        (3.50, 0.50),
        (3.50, 1.50),
        (0.00, 1.50),
    ],
    1,
    0.0,
    0.5,
)
mesh.finalize_geometry()  # call at the end of geometry definition

# apply sizes
mesh.set_size(reg1, 0.075)  # arguments: volume, mesh size
mesh.set_size(reg2, 0.15)  # arguments: volume, mesh size
mesh.set_size(reg3, 0.15)
mesh.finalize_size()  # call at the end of size definition

# show mesh with domain, boundary, and interface indices
# this will show the automatically generated indices
mesh.show_mesh()  # call to show mesh with indices

# manually relabel and/or join indices
# arguments: new index, list of (old) indices to join
mesh.group_bnd(0, [1])  # inlet
mesh.group_bnd(1, [0])  # outlet
mesh.group_bnd(2, [6, 5, 4, 7, 8])  # bottom solid
mesh.group_bnd(3, [11, 10, 9, 12, 13])  # top solid
mesh.group_itf(4, [14, 15, 16, 17, 18])  # bottom solid-channel interface
mesh.group_itf(5, [23, 22, 21, 20, 19])  # top solid-channel interface
mesh.group_bnd(6, [2])  # channel front (y = 0)
mesh.group_bnd(7, [3])  # channel back  (y = depth)
mesh.update_group()  # call to update the ids

# show updated indices
mesh.show_mesh()

# export mesh
mesh.export_mesh("gmsh_heater.msh")  # arguments: file name
