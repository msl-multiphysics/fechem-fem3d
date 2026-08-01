from fechem_mesh3d import Mesh3D

# Z-shaped tube rotated 45 degrees counterclockwise, extruded in y
#
# Boundaries
# 0 - inlet
# 1 - outlet
# 2 - left wall
# 3 - right wall
# 4 - front  (y = 0)
# 5 - back   (y = depth)
#
# Domains
# 0 - domain
#
# FEChem uses 0-based indexing; Gmsh uses 1-based indexing
# The Gmsh physical tags are the FEChem indices plus 1
#

# define geometry
mesh = Mesh3D("gmsh_channel")
reg1 = mesh.add_extruded_polygon(  # arguments: (x, z) coords, axis, c_min, c_max
    [
        (-0.07071067811865477, 0.07071067811865477),   # left @ inlet
        (0.4535533905932737, 0.5949747468305833),      # left bend 1
        (0.4535533905932737, 0.09497474683058327),     # left bend 2
        (0.6363961030678927, 0.2778174593052022),      # left @ outlet
        (0.7778174593052022, 0.1363961030678927),      # right @ outlet
        (0.2535533905932738, -0.3878679656440358),     # right bend 2
        (0.2535533905932738, 0.1121320343559642),      # right bend 1
        (0.07071067811865477, -0.07071067811865477),   # right @ inlet
    ],
    1,  # extrude along y
    0.0,
    0.2,
)
mesh.finalize_geometry()  # call at the end of geometry definition

# apply sizes
mesh.set_size(reg1, 0.02)  # arguments: volume, mesh size
mesh.finalize_size()  # call at the end of size definition

# show mesh with domain, boundary, and interface indices
# this will show the automatically generated indices
mesh.show_mesh()  # call to show mesh with indices

# manually relabel and/or join indices
# arguments: new index, list of (old) indices to join
mesh.group_bnd(0, [8])  # inlet
mesh.group_bnd(1, [4])  # outlet
mesh.group_bnd(2, [1, 2, 3])  # left wall
mesh.group_bnd(3, [7, 6, 5])  # right wall
mesh.group_bnd(4, [0])  # front  (y = 0)
mesh.group_bnd(5, [9])  # back   (y = depth)
mesh.update_group()  # call to update the ids

# show updated indices
mesh.show_mesh()

# export mesh
mesh.export_mesh("gmsh_channel.msh")  # arguments: file name
