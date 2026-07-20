use crate::base::error::FEChemError;
use crate::base::geom_dom::Domain;
use crate::base::mesh::Mesh;
use std::collections::{HashMap, HashSet};

#[derive(Default)]
pub struct Boundary {
    // ids
    pub bnd_id: usize,
    pub dom_id: usize, // domain this boundary is attached to

    // node data
    pub num_node: usize,
    pub node_x: Vec<f64>,
    pub node_y: Vec<f64>,
    pub node_z: Vec<f64>,

    // element data
    pub num_elem: usize,               // number of 2d surface elements
    pub elem_type: Vec<usize>,         // type of element (13 - P1 tri; 14 - P1 quad)
    pub elem_node: Vec<usize>,         // number of nodes (3 - P1 tri; 4 - P1 quad)
    pub elem_node_id: Vec<Vec<usize>>, // node ids of elements

    // boundary-mesh mapping
    pub node_bnd_mesh_id: Vec<usize>,
    pub node_mesh_bnd_id: HashMap<usize, usize>,
    pub elem_bnd_mesh_id: Vec<usize>,
    pub elem_mesh_bnd_id: HashMap<usize, usize>,

    // boundary-domain mapping
    pub node_bnd_dom_id: Vec<usize>,
    pub node_dom_bnd_id: HashMap<usize, usize>,
    pub elem_bnd_dom_id: Vec<usize>, // parent domain element for each boundary element
}

impl Boundary {
    pub fn new(bnd_id: usize, mesh: &Mesh, dom: &Domain, reg_id: usize) -> Result<Boundary, FEChemError> {
        // error handling
        if reg_id >= mesh.num_reg2d {
            return Err(FEChemError::InvalidReg2dId {
                caller: "Boundary::new".to_string(),
                reg_id,
                num_reg2d: mesh.num_reg2d,
            });
        }

        // initialize boundary
        let mut bnd = Boundary::default();
        bnd.bnd_id = bnd_id;
        bnd.dom_id = dom.dom_id;

        // step 1: build boundary-mesh mappings

        // create boundary-mesh element mapping
        bnd.elem_bnd_mesh_id = mesh.reg2d_elem_id[reg_id].clone();
        for (elem_bid, &elem_mid) in bnd.elem_bnd_mesh_id.iter().enumerate() {
            bnd.elem_mesh_bnd_id.insert(elem_mid, elem_bid);
        }

        // build list of global node ids
        let mut node_set = HashSet::new();
        for &elem_mid in bnd.elem_bnd_mesh_id.iter() {
            for &node_mid in &mesh.elm2d_node_id[elem_mid] {
                node_set.insert(node_mid);
            }
        }

        // create global-local node mapping
        bnd.node_bnd_mesh_id = node_set.into_iter().collect::<Vec<usize>>();
        for (node_bid, &node_mid) in bnd.node_bnd_mesh_id.iter().enumerate() {
            bnd.node_mesh_bnd_id.insert(node_mid, node_bid);
        }

        // step 2: get data from mesh

        // get node coordinates
        for &node_mid in bnd.node_bnd_mesh_id.iter() {
            bnd.node_x.push(mesh.node_x[node_mid]);
            bnd.node_y.push(mesh.node_y[node_mid]);
            bnd.node_z.push(mesh.node_z[node_mid]);
        }
        bnd.num_node = bnd.node_bnd_mesh_id.len();

        // get element data
        for &elem_mid in bnd.elem_bnd_mesh_id.iter() {
            // element type - copy from mesh
            bnd.elem_type.push(mesh.elm2d_type[elem_mid]);
            bnd.elem_node.push(mesh.elm2d_node[elem_mid]);

            // node ids - orient to match parent domain element face traversal
            let mesh_nid = &mesh.elm2d_node_id[elem_mid];
            let mut domain_node_ids = Vec::with_capacity(mesh_nid.len());
            for &node_mid in mesh_nid.iter() {
                domain_node_ids.push(dom.node_mesh_dom_id[&node_mid]);
            }
            let (dom_eid, ordered_dom_nids) = find_domain_face(dom, &domain_node_ids)?;
            let mut ordered_bnd_nids = Vec::with_capacity(ordered_dom_nids.len());
            for &dom_nid in ordered_dom_nids.iter() {
                let mesh_nid = dom.node_dom_mesh_id[dom_nid];
                ordered_bnd_nids.push(bnd.node_mesh_bnd_id[&mesh_nid]);
            }
            bnd.elem_node_id.push(ordered_bnd_nids);
            bnd.elem_bnd_dom_id.push(dom_eid);
        }
        bnd.num_elem = bnd.elem_bnd_mesh_id.len();

        // step 3: build boundary-domain mappings

        // iterate through boundary nodes
        for (node_bid, &node_mid) in bnd.node_bnd_mesh_id.iter().enumerate() {
            let node_did = dom.node_mesh_dom_id[&node_mid];
            bnd.node_bnd_dom_id.push(node_did);
            bnd.node_dom_bnd_id.insert(node_did, node_bid);
        }

        // result
        Ok(bnd)
    }
}

/// Gmsh Tet4 face table (outward normals for positive-volume tets).
const TET4_FACES: [[usize; 3]; 4] = [
    [0, 2, 1],
    [0, 1, 3],
    [0, 3, 2],
    [1, 2, 3],
];

/// Gmsh Hex8 face table (outward normals for positive-volume hexes).
const HEX8_FACES: [[usize; 4]; 6] = [
    [0, 3, 2, 1],
    [0, 1, 5, 4],
    [0, 4, 7, 3],
    [1, 2, 6, 5],
    [2, 3, 7, 6],
    [4, 5, 6, 7],
];

/// Find a domain element face matching `domain_node_ids`.
/// Returns the parent element id and node ids in face CCW (outward) order.
fn find_domain_face(dom: &Domain, domain_node_ids: &[usize]) -> Result<(usize, Vec<usize>), FEChemError> {
    let face_set: HashSet<usize> = domain_node_ids.iter().copied().collect();

    for (eid, elem) in dom.elem_node_id.iter().enumerate() {
        match dom.elem_type[eid] {
            104 => {
                for face in TET4_FACES.iter() {
                    let ordered: Vec<usize> = face.iter().map(|&li| elem[li]).collect();
                    let ordered_set: HashSet<usize> = ordered.iter().copied().collect();
                    if ordered_set == face_set {
                        return Ok((eid, ordered));
                    }
                }
            }
            108 => {
                for face in HEX8_FACES.iter() {
                    let ordered: Vec<usize> = face.iter().map(|&li| elem[li]).collect();
                    let ordered_set: HashSet<usize> = ordered.iter().copied().collect();
                    if ordered_set == face_set {
                        return Ok((eid, ordered));
                    }
                }
            }
            _ => {}
        }
    }

    Err(FEChemError::BoundaryFaceNotFound {
        nodes: domain_node_ids.to_vec(),
    })
}
