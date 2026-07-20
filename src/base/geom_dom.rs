use crate::base::error::FEChemError;
use crate::base::mesh::Mesh;
use std::collections::{HashMap, HashSet};

#[derive(Default)]
pub struct Domain {
    // ids
    pub dom_id: usize,

    // node data
    pub num_node: usize,
    pub node_x: Vec<f64>,
    pub node_y: Vec<f64>,
    pub node_z: Vec<f64>,

    // element data
    pub num_elem: usize,               // number of 3d elements
    pub elem_type: Vec<usize>,         // type of element (104 - P1 tet; 108 - P1 hex)
    pub elem_node: Vec<usize>,         // number of nodes (4 - P1 tet; 8 - P1 hex)
    pub elem_node_id: Vec<Vec<usize>>, // node ids of elements

    // domain-mesh mapping
    pub node_dom_mesh_id: Vec<usize>,
    pub node_mesh_dom_id: HashMap<usize, usize>,
    pub elem_dom_mesh_id: Vec<usize>,
    pub elem_mesh_dom_id: HashMap<usize, usize>,
}

impl Domain {
    pub fn new(dom_id: usize, mesh: &Mesh, reg_id: usize) -> Result<Domain, FEChemError> {
        // error handling
        if reg_id >= mesh.num_reg3d {
            return Err(FEChemError::InvalidReg3dId {
                caller: "Domain::new".to_string(),
                reg_id,
                num_reg3d: mesh.num_reg3d,
            });
        }

        // initialize domain
        let mut dom = Domain::default();
        dom.dom_id = dom_id;

        // step 1: build domain-mesh mappings

        // create domain-mesh element mapping
        dom.elem_dom_mesh_id = mesh.reg3d_elem_id[reg_id].clone();
        for (elem_did, &elem_mid) in dom.elem_dom_mesh_id.iter().enumerate() {
            dom.elem_mesh_dom_id.insert(elem_mid, elem_did);
        }

        // build list of mesh node ids
        let mut node_set = HashSet::new();
        for &elem_mid in dom.elem_dom_mesh_id.iter() {
            for &node_mid in &mesh.elm3d_node_id[elem_mid] {
                node_set.insert(node_mid);
            }
        }

        // create domain-mesh node mapping
        dom.node_dom_mesh_id = node_set.into_iter().collect::<Vec<usize>>();
        for (node_did, &node_mid) in dom.node_dom_mesh_id.iter().enumerate() {
            dom.node_mesh_dom_id.insert(node_mid, node_did);
        }

        // step 2: get data from mesh

        // get node coordinates
        for &node_mid in dom.node_dom_mesh_id.iter() {
            dom.node_x.push(mesh.node_x[node_mid]);
            dom.node_y.push(mesh.node_y[node_mid]);
            dom.node_z.push(mesh.node_z[node_mid]);
        }
        dom.num_node = dom.node_dom_mesh_id.len();

        // get element data
        for &elem_mid in dom.elem_dom_mesh_id.iter() {
            // element type - copy from mesh
            dom.elem_type.push(mesh.elm3d_type[elem_mid]);
            dom.elem_node.push(mesh.elm3d_node[elem_mid]);

            // node ids - convert from global to local
            let mut node_id = Vec::with_capacity(mesh.elm3d_node[elem_mid]);
            for (_, &node_mid) in mesh.elm3d_node_id[elem_mid].iter().enumerate() {
                node_id.push(dom.node_mesh_dom_id[&node_mid]);
            }
            dom.elem_node_id.push(node_id);
        }
        dom.num_elem = dom.elem_dom_mesh_id.len();

        // result
        Ok(dom)
    }

    /// Build a face lookup map for matching boundary/interface faces to parent elements.
    /// Key is sorted domain node ids; value is (element id, face nodes in outward CCW order).
    /// Interior faces shared by two elements keep the last insertion (unused by surface matching).
    pub fn build_face_map(&self) -> DomainFaceMap {
        let mut face_map = DomainFaceMap::with_capacity(self.num_elem * 4);
        for (eid, elem) in self.elem_node_id.iter().enumerate() {
            match self.elem_type[eid] {
                104 => {
                    for face in TET4_FACES.iter() {
                        let ordered: Vec<usize> = face.iter().map(|&li| elem[li]).collect();
                        face_map.insert(face_key(&ordered), (eid, ordered));
                    }
                }
                108 => {
                    for face in HEX8_FACES.iter() {
                        let ordered: Vec<usize> = face.iter().map(|&li| elem[li]).collect();
                        face_map.insert(face_key(&ordered), (eid, ordered));
                    }
                }
                _ => {}
            }
        }
        face_map
    }

    /// Look up a domain face by unordered node ids.
    /// Returns the parent element id and node ids in face CCW (outward) order.
    pub fn find_face(face_map: &DomainFaceMap, domain_node_ids: &[usize]) -> Result<(usize, Vec<usize>), FEChemError> {
        match face_map.get(&face_key(domain_node_ids)) {
            Some((eid, ordered)) => Ok((*eid, ordered.clone())),
            None => Err(FEChemError::BoundaryFaceNotFound {
                nodes: domain_node_ids.to_vec(),
            }),
        }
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

/// Sorted node ids used as an unordered face key.
fn face_key(nodes: &[usize]) -> Vec<usize> {
    let mut key = nodes.to_vec();
    key.sort_unstable();
    key
}

/// Map from unordered face nodes -> (domain element id, ordered outward face nodes).
pub type DomainFaceMap = HashMap<Vec<usize>, (usize, Vec<usize>)>;
