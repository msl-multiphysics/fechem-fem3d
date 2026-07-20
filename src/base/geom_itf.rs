use crate::base::error::FEChemError;
use crate::base::geom_dom::Domain;
use crate::base::mesh::Mesh;
use std::collections::{HashMap, HashSet};

#[derive(Default)]
pub struct Interface {
    // ids
    pub itf_id: usize,
    pub dom1_id: usize, // domains that interface connects
    pub dom2_id: usize, // domains that interface connects

    // node data
    pub num_node: usize,
    pub node_x: Vec<f64>,
    pub node_y: Vec<f64>,
    pub node_z: Vec<f64>,

    // element data
    // elem_node*_id[eid] is arranged in face CCW order for each domain
    pub num_elem: usize,                // number of 2d surface elements
    pub elem_type: Vec<usize>,         // type of element (13 - P1 tri; 14 - P1 quad)
    pub elem_node: Vec<usize>,         // number of nodes (3 - P1 tri; 4 - P1 quad)
    pub elem_node1_id: Vec<Vec<usize>>, // node ids of elements for domain 1
    pub elem_node2_id: Vec<Vec<usize>>, // node ids of elements for domain 2

    // interface-mesh mapping
    pub node_itf_mesh_id: Vec<usize>,
    pub node_mesh_itf_id: HashMap<usize, usize>,
    pub elem_itf_mesh_id: Vec<usize>,
    pub elem_mesh_itf_id: HashMap<usize, usize>,

    // interface-domain mapping
    pub node_itf_dom1_id: Vec<usize>,
    pub node_itf_dom2_id: Vec<usize>,
    pub node_dom1_itf_id: HashMap<usize, usize>,
    pub node_dom2_itf_id: HashMap<usize, usize>,
    pub elem_itf_dom1_id: Vec<usize>,
    pub elem_itf_dom2_id: Vec<usize>,
}

impl Interface {
    pub fn new(itf_id: usize, mesh: &Mesh, dom1: &Domain, dom2: &Domain, reg_id: usize) -> Result<Interface, FEChemError> {
        // error handling
        if reg_id >= mesh.num_reg2d {
            return Err(FEChemError::InvalidReg2dId {
                caller: "Interface::new".to_string(),
                reg_id,
                num_reg2d: mesh.num_reg2d,
            });
        }

        // initialize interface
        let mut itf = Interface::default();
        itf.itf_id = itf_id;
        itf.dom1_id = dom1.dom_id;
        itf.dom2_id = dom2.dom_id;

        // step 1: build interface-mesh mappings

        // create interface-mesh element mapping
        itf.elem_itf_mesh_id = mesh.reg2d_elem_id[reg_id].clone();
        for (elem_iid, &elem_mid) in itf.elem_itf_mesh_id.iter().enumerate() {
            itf.elem_mesh_itf_id.insert(elem_mid, elem_iid);
        }

        // build list of global node ids
        let mut node_set = HashSet::new();
        for &elem_mid in itf.elem_itf_mesh_id.iter() {
            for &node_mid in &mesh.elm2d_node_id[elem_mid] {
                node_set.insert(node_mid);
            }
        }

        // create global-local node mapping
        itf.node_itf_mesh_id = node_set.into_iter().collect::<Vec<usize>>();
        for (node_iid, &node_mid) in itf.node_itf_mesh_id.iter().enumerate() {
            itf.node_mesh_itf_id.insert(node_mid, node_iid);
        }

        // step 2: get data from mesh

        // get node coordinates
        for &node_mid in itf.node_itf_mesh_id.iter() {
            itf.node_x.push(mesh.node_x[node_mid]);
            itf.node_y.push(mesh.node_y[node_mid]);
            itf.node_z.push(mesh.node_z[node_mid]);
        }
        itf.num_node = itf.node_itf_mesh_id.len();

        // get element data
        for &elem_mid in itf.elem_itf_mesh_id.iter() {
            // element type - copy from mesh
            itf.elem_type.push(mesh.elm2d_type[elem_mid]);
            itf.elem_node.push(mesh.elm2d_node[elem_mid]);

            // node ids - orient to match parent domain element face traversal
            let mesh_nid = &mesh.elm2d_node_id[elem_mid];

            let mut domain1_node_ids = Vec::with_capacity(mesh_nid.len());
            for &node_mid in mesh_nid.iter() {
                domain1_node_ids.push(dom1.node_mesh_dom_id[&node_mid]);
            }
            let (dom1_eid, ordered_dom1_nids) = find_domain_face(dom1, &domain1_node_ids)?;
            let mut ordered_itf1_nids = Vec::with_capacity(ordered_dom1_nids.len());
            for &dom_nid in ordered_dom1_nids.iter() {
                let mesh_nid = dom1.node_dom_mesh_id[dom_nid];
                ordered_itf1_nids.push(itf.node_mesh_itf_id[&mesh_nid]);
            }
            itf.elem_node1_id.push(ordered_itf1_nids);

            let mut domain2_node_ids = Vec::with_capacity(mesh_nid.len());
            for &node_mid in mesh_nid.iter() {
                domain2_node_ids.push(dom2.node_mesh_dom_id[&node_mid]);
            }
            let (dom2_eid, ordered_dom2_nids) = find_domain_face(dom2, &domain2_node_ids)?;
            let mut ordered_itf2_nids = Vec::with_capacity(ordered_dom2_nids.len());
            for &dom_nid in ordered_dom2_nids.iter() {
                let mesh_nid = dom2.node_dom_mesh_id[dom_nid];
                ordered_itf2_nids.push(itf.node_mesh_itf_id[&mesh_nid]);
            }
            itf.elem_node2_id.push(ordered_itf2_nids);

            itf.elem_itf_dom1_id.push(dom1_eid);
            itf.elem_itf_dom2_id.push(dom2_eid);
        }
        itf.num_elem = itf.elem_itf_mesh_id.len();

        // step 3: build interface-domain mappings

        // iterate through interface nodes
        for (node_iid, &node_mid) in itf.node_itf_mesh_id.iter().enumerate() {
            let node_d1id = dom1.node_mesh_dom_id[&node_mid];
            itf.node_itf_dom1_id.push(node_d1id);
            itf.node_dom1_itf_id.insert(node_d1id, node_iid);

            let node_d2id = dom2.node_mesh_dom_id[&node_mid];
            itf.node_itf_dom2_id.push(node_d2id);
            itf.node_dom2_itf_id.insert(node_d2id, node_iid);
        }

        // result
        Ok(itf)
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
