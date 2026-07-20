import gmsh

# Cube with lower-back-left and upper-front-right corner cuboids
#
# Boundaries and Interfaces
# 1 - lower-back-left outer (left + back + bottom)
# 2 - middle outer (bottom + back + right)
# 3 - upper-front-right outer (right + front + top)
# 4 - middle outer (top + front + left)
# 5 - lower-back-left interface
# 6 - upper-front-right interface
#
# Domains
# 1 - middle
# 2 - lower-back-left
# 3 - upper-front-right
#

# initialize gmsh
gmsh.initialize()
gmsh.model.add("gmsh_threereg")

# create boxes
# main cube (1 x 1 x 1), lower-back-left (0.75 x 0.25 x 0.25),
# upper-front-right (0.75 x 0.25 x 0.25)
size = 0.05
gmsh.model.occ.addBox(0.00, 0.00, 0.00, 1.00, 1.00, 1.00, 1)
gmsh.model.occ.addBox(0.00, 0.00, 0.00, 0.75, 0.25, 0.25, 2)
gmsh.model.occ.addBox(0.25, 0.75, 0.75, 0.75, 0.25, 0.25, 3)

# fragment to create conformal interfaces
_, out_map = gmsh.model.occ.fragment([(3, 1)], [(3, 2), (3, 3)])
gmsh.model.occ.synchronize()

# identify volumes from fragment map
# out_map[0] = pieces of main; out_map[1] = lower-back-left; out_map[2] = upper-front-right
v_lbl = out_map[1][0][1]
v_ufr = out_map[2][0][1]
v_mid = [tag for (_, tag) in out_map[0] if tag != v_lbl and tag != v_ufr][0]

# surface tags on each volume boundary
def surf_tags(vtag):
    return set(tag for (_, tag) in gmsh.model.getBoundary([(3, vtag)], False, False, False))

s_mid = surf_tags(v_mid)
s_lbl = surf_tags(v_lbl)
s_ufr = surf_tags(v_ufr)

# interfaces are shared; outer faces belong to one volume only
s_iface_lbl = s_mid & s_lbl
s_iface_ufr = s_mid & s_ufr
s_outer_lbl = s_lbl - s_iface_lbl
s_outer_ufr = s_ufr - s_iface_ufr
s_outer_mid = s_mid - s_iface_lbl - s_iface_ufr

# classify middle outer faces by which cube face they lie on
# group 2: bottom + back + right; group 4: top + front + left
s_mid_2 = []
s_mid_4 = []
for stag in s_outer_mid:
    xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(2, stag)
    cx = 0.5 * (xmin + xmax)
    cy = 0.5 * (ymin + ymax)
    cz = 0.5 * (zmin + zmax)
    if abs(cz) < 1e-8 or abs(cy) < 1e-8 or abs(cx - 1.0) < 1e-8:
        s_mid_2.append(stag)   # bottom (-z), back (-y), right (+x)
    elif abs(cz - 1.0) < 1e-8 or abs(cy - 1.0) < 1e-8 or abs(cx) < 1e-8:
        s_mid_4.append(stag)   # top (+z), front (+y), left (-x)
    else:
        raise RuntimeError(f"unclassified middle outer surface {stag} at ({cx}, {cy}, {cz})")

# mesh size
gmsh.model.mesh.setSize(gmsh.model.getEntities(0), size)

# add physical groups
# FEChem will use physical groups to number regions and boundaries
# for a single domain, the FEChem indices are the gmsh indices minus 1
gmsh.model.addPhysicalGroup(2, list(s_outer_lbl), 1)  # lower-back-left outer     - 1
gmsh.model.addPhysicalGroup(2, s_mid_2, 2)             # middle outer              - 2
gmsh.model.addPhysicalGroup(2, list(s_outer_ufr), 3)  # upper-front-right outer   - 3
gmsh.model.addPhysicalGroup(2, s_mid_4, 4)             # middle outer              - 4
gmsh.model.addPhysicalGroup(2, list(s_iface_lbl), 5)  # lower-back-left interface - 5
gmsh.model.addPhysicalGroup(2, list(s_iface_ufr), 6)  # upper-front-right interface - 6
gmsh.model.addPhysicalGroup(3, [v_mid], 1)             # middle                    - 1
gmsh.model.addPhysicalGroup(3, [v_lbl], 2)             # lower-back-left           - 2
gmsh.model.addPhysicalGroup(3, [v_ufr], 3)             # upper-front-right         - 3

# generate mesh
gmsh.model.mesh.generate(3)
gmsh.write("gmsh_threereg.msh")
gmsh.finalize()
