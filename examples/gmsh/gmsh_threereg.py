import gmsh

# Cube with lower-front-left and upper-back-right corner cuboids
#
# Boundaries and Interfaces
# 1 - lower-front-left outer (left + front + bottom)
# 2 - middle outer (bottom + front + right)
# 3 - upper-back-right outer (right + back + top)
# 4 - middle outer (top + back + left)
# 5 - lower-front-left interface
# 6 - upper-back-right interface
#
# Domains
# 1 - middle
# 2 - lower-front-left
# 3 - upper-back-right
#

# initialize gmsh
gmsh.initialize()
gmsh.model.add("gmsh_threereg")

# create boxes
# main cube (1 x 1 x 1), lower-front-left (0.75 x 0.25 x 0.25),
# upper-back-right (0.75 x 0.25 x 0.25)
size = 0.05
gmsh.model.occ.addBox(0.00, 0.00, 0.00, 1.00, 1.00, 1.00, 1)
gmsh.model.occ.addBox(0.00, 0.00, 0.00, 0.75, 0.25, 0.25, 2)
gmsh.model.occ.addBox(0.25, 0.75, 0.75, 0.75, 0.25, 0.25, 3)

# fragment to create conformal interfaces
_, out_map = gmsh.model.occ.fragment([(3, 1)], [(3, 2), (3, 3)])
gmsh.model.occ.synchronize()

# identify volumes from fragment map
# out_map[0] = pieces of main; out_map[1] = lower-front-left; out_map[2] = upper-back-right
v_lfl = out_map[1][0][1]
v_ubr = out_map[2][0][1]
v_mid = [tag for (_, tag) in out_map[0] if tag != v_lfl and tag != v_ubr][0]

# surface tags on each volume boundary
def surf_tags(vtag):
    return set(tag for (_, tag) in gmsh.model.getBoundary([(3, vtag)], False, False, False))

s_mid = surf_tags(v_mid)
s_lfl = surf_tags(v_lfl)
s_ubr = surf_tags(v_ubr)

# interfaces are shared; outer faces belong to one volume only
s_iface_lfl = s_mid & s_lfl
s_iface_ubr = s_mid & s_ubr
s_outer_lfl = s_lfl - s_iface_lfl
s_outer_ubr = s_ubr - s_iface_ubr
s_outer_mid = s_mid - s_iface_lfl - s_iface_ubr

# classify middle outer faces by which cube face they lie on
# group 2: bottom + front + right; group 4: top + back + left
s_mid_2 = []
s_mid_4 = []
for stag in s_outer_mid:
    xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(2, stag)
    cx = 0.5 * (xmin + xmax)
    cy = 0.5 * (ymin + ymax)
    cz = 0.5 * (zmin + zmax)
    if abs(cz) < 1e-8 or abs(cy) < 1e-8 or abs(cx - 1.0) < 1e-8:
        s_mid_2.append(stag)   # bottom (-z), front (-y), right (+x)
    elif abs(cz - 1.0) < 1e-8 or abs(cy - 1.0) < 1e-8 or abs(cx) < 1e-8:
        s_mid_4.append(stag)   # top (+z), back (+y), left (-x)
    else:
        raise RuntimeError(f"unclassified middle outer surface {stag} at ({cx}, {cy}, {cz})")

# mesh size
gmsh.model.mesh.setSize(gmsh.model.getEntities(0), size)

# add physical groups
# FEChem will use physical groups to number regions and boundaries
# for a single domain, the FEChem indices are the gmsh indices minus 1
gmsh.model.addPhysicalGroup(2, list(s_outer_lfl), 1)  # lower-front-left outer     - 1
gmsh.model.addPhysicalGroup(2, s_mid_2, 2)             # middle outer              - 2
gmsh.model.addPhysicalGroup(2, list(s_outer_ubr), 3)  # upper-back-right outer   - 3
gmsh.model.addPhysicalGroup(2, s_mid_4, 4)             # middle outer              - 4
gmsh.model.addPhysicalGroup(2, list(s_iface_lfl), 5)  # lower-front-left interface - 5
gmsh.model.addPhysicalGroup(2, list(s_iface_ubr), 6)  # upper-back-right interface - 6
gmsh.model.addPhysicalGroup(3, [v_mid], 1)             # middle                    - 1
gmsh.model.addPhysicalGroup(3, [v_lfl], 2)             # lower-front-left           - 2
gmsh.model.addPhysicalGroup(3, [v_ubr], 3)             # upper-back-right         - 3

# generate mesh
gmsh.model.mesh.generate(3)
gmsh.write("gmsh_threereg.msh")
gmsh.finalize()
