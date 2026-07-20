use crate::base::error::FEChemError;
use crate::base::read_gmsh::read_gmsh_mesh;

#[derive(Default)]
pub struct Mesh {
    // node data
    pub num_node: usize,
    pub node_x: Vec<f64>,
    pub node_y: Vec<f64>,
    pub node_z: Vec<f64>,

    // 3d element data (volume)
    pub num_elm3d: usize,               // number of 3d elements
    pub num_reg3d: usize,               // number of 3d regions
    pub elm3d_type: Vec<usize>,         // type of element (104 - P1 tet; 108 - P1 hex)
    pub elm3d_node: Vec<usize>,         // number of nodes (4 - P1 tet; 8 - P1 hex)
    pub elm3d_node_id: Vec<Vec<usize>>, // node ids of elements
    pub reg3d_elem_id: Vec<Vec<usize>>, // reg3d_elem_id[reg_id] -> list of element ids belonging to region

    // 2d element data (boundary surfaces)
    pub num_elm2d: usize,               // number of 2d elements
    pub num_reg2d: usize,               // number of 2d regions
    pub elm2d_type: Vec<usize>,         // type of element (13 - P1 tri; 14 - P1 quad)
    pub elm2d_node: Vec<usize>,         // number of nodes (3 - P1 tri; 4 - P1 quad)
    pub elm2d_node_id: Vec<Vec<usize>>, // node ids of elements
    pub reg2d_elem_id: Vec<Vec<usize>>, // reg2d_elem_id[reg_id] -> list of element ids belonging to region
}

impl Mesh {
    pub fn new(file_path: String) -> Result<Mesh, FEChemError> {
        read_gmsh_mesh(&file_path)
    }

    pub fn new_from_bounds(
        x_min: f64, y_min: f64, z_min: f64,
        x_max: f64, y_max: f64, z_max: f64,
        num_elm_x: usize, num_elm_y: usize, num_elm_z: usize,
    ) -> Result<Mesh, FEChemError> {
        // error handling
        if x_min >= x_max {
            return Err(FEChemError::InvalidBoundsX {
                caller: "Mesh::new_from_bounds".to_string(),
                x_min,
                x_max,
            });
        }
        if y_min >= y_max {
            return Err(FEChemError::InvalidBoundsY {
                caller: "Mesh::new_from_bounds".to_string(),
                y_min,
                y_max,
            });
        }
        if z_min >= z_max {
            return Err(FEChemError::InvalidBoundsZ {
                caller: "Mesh::new_from_bounds".to_string(),
                z_min,
                z_max,
            });
        }
        if num_elm_x < 2 {
            return Err(FEChemError::InvalidNodeCountX {
                caller: "Mesh::new_from_bounds".to_string(),
                x_num: num_elm_x,
            });
        }
        if num_elm_y < 2 {
            return Err(FEChemError::InvalidNodeCountY {
                caller: "Mesh::new_from_bounds".to_string(),
                y_num: num_elm_y,
            });
        }
        if num_elm_z < 2 {
            return Err(FEChemError::InvalidNodeCountZ {
                caller: "Mesh::new_from_bounds".to_string(),
                z_num: num_elm_z,
            });
        }

        // initialize Mesh
        let mut mesh = Mesh::default();

        // compute discretization
        let dx = (x_max - x_min) / (num_elm_x as f64);
        let dy = (y_max - y_min) / (num_elm_y as f64);
        let dz = (z_max - z_min) / (num_elm_z as f64);
        let nx = num_elm_x + 1; // nodes along x
        let ny = num_elm_y + 1; // nodes along y
        let nz = num_elm_z + 1; // nodes along z
        let stride_i = 1;
        let stride_j = nx;
        let stride_k = nx * ny;

        // node id helper
        let nid = |i: usize, j: usize, k: usize| -> usize {
            i * stride_i + j * stride_j + k * stride_k
        };

        // create nodes
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let x = x_min + i as f64 * dx;
                    let y = y_min + j as f64 * dy;
                    let z = z_min + k as f64 * dz;
                    mesh.node_x.push(x);
                    mesh.node_y.push(y);
                    mesh.node_z.push(z);
                }
            }
        }
        mesh.num_node = nx * ny * nz;

        // create 3d hex elements (Gmsh order: bottom 0,1,2,3 CCW then top 4,5,6,7)
        for k in 0..num_elm_z {
            for j in 0..num_elm_y {
                for i in 0..num_elm_x {
                    let n0 = nid(i, j, k);
                    let n1 = nid(i + 1, j, k);
                    let n2 = nid(i + 1, j + 1, k);
                    let n3 = nid(i, j + 1, k);
                    let n4 = nid(i, j, k + 1);
                    let n5 = nid(i + 1, j, k + 1);
                    let n6 = nid(i + 1, j + 1, k + 1);
                    let n7 = nid(i, j + 1, k + 1);
                    mesh.elm3d_type.push(108); // P1 hex
                    mesh.elm3d_node.push(8); // hex8
                    mesh.elm3d_node_id.push(vec![n0, n1, n2, n3, n4, n5, n6, n7]);
                }
            }
        }
        mesh.num_elm3d = num_elm_x * num_elm_y * num_elm_z;
        mesh.num_reg3d = 1; // region 0 = volume
        mesh.reg3d_elem_id.push((0..mesh.num_elm3d).collect());

        // create 2d boundary elements (quad4)
        // region order: 0=x-, 1=x+, 2=y-, 3=y+, 4=z-, 5=z+
        // face node order gives outward normal (right-hand rule)

        // x- face (outward -x): local hex face 0,4,7,3
        let mut face_start = 0usize;
        for k in 0..num_elm_z {
            for j in 0..num_elm_y {
                let n0 = nid(0, j, k);
                let n1 = nid(0, j, k + 1);
                let n2 = nid(0, j + 1, k + 1);
                let n3 = nid(0, j + 1, k);
                mesh.elm2d_type.push(14); // P1 quad
                mesh.elm2d_node.push(4); // quad4
                mesh.elm2d_node_id.push(vec![n0, n1, n2, n3]);
            }
        }
        let num_xm = num_elm_y * num_elm_z;
        mesh.reg2d_elem_id.push((face_start..face_start + num_xm).collect());
        face_start += num_xm;

        // x+ face (outward +x): local hex face 1,2,6,5
        for k in 0..num_elm_z {
            for j in 0..num_elm_y {
                let n0 = nid(num_elm_x, j, k);
                let n1 = nid(num_elm_x, j + 1, k);
                let n2 = nid(num_elm_x, j + 1, k + 1);
                let n3 = nid(num_elm_x, j, k + 1);
                mesh.elm2d_type.push(14);
                mesh.elm2d_node.push(4);
                mesh.elm2d_node_id.push(vec![n0, n1, n2, n3]);
            }
        }
        let num_xp = num_elm_y * num_elm_z;
        mesh.reg2d_elem_id.push((face_start..face_start + num_xp).collect());
        face_start += num_xp;

        // y- face (outward -y): local hex face 0,1,5,4
        for k in 0..num_elm_z {
            for i in 0..num_elm_x {
                let n0 = nid(i, 0, k);
                let n1 = nid(i + 1, 0, k);
                let n2 = nid(i + 1, 0, k + 1);
                let n3 = nid(i, 0, k + 1);
                mesh.elm2d_type.push(14);
                mesh.elm2d_node.push(4);
                mesh.elm2d_node_id.push(vec![n0, n1, n2, n3]);
            }
        }
        let num_ym = num_elm_x * num_elm_z;
        mesh.reg2d_elem_id.push((face_start..face_start + num_ym).collect());
        face_start += num_ym;

        // y+ face (outward +y): local hex face 3,7,6,2
        for k in 0..num_elm_z {
            for i in 0..num_elm_x {
                let n0 = nid(i, num_elm_y, k);
                let n1 = nid(i, num_elm_y, k + 1);
                let n2 = nid(i + 1, num_elm_y, k + 1);
                let n3 = nid(i + 1, num_elm_y, k);
                mesh.elm2d_type.push(14);
                mesh.elm2d_node.push(4);
                mesh.elm2d_node_id.push(vec![n0, n1, n2, n3]);
            }
        }
        let num_yp = num_elm_x * num_elm_z;
        mesh.reg2d_elem_id.push((face_start..face_start + num_yp).collect());
        face_start += num_yp;

        // z- face (outward -z): local hex face 0,3,2,1
        for j in 0..num_elm_y {
            for i in 0..num_elm_x {
                let n0 = nid(i, j, 0);
                let n1 = nid(i, j + 1, 0);
                let n2 = nid(i + 1, j + 1, 0);
                let n3 = nid(i + 1, j, 0);
                mesh.elm2d_type.push(14);
                mesh.elm2d_node.push(4);
                mesh.elm2d_node_id.push(vec![n0, n1, n2, n3]);
            }
        }
        let num_zm = num_elm_x * num_elm_y;
        mesh.reg2d_elem_id.push((face_start..face_start + num_zm).collect());
        face_start += num_zm;

        // z+ face (outward +z): local hex face 4,5,6,7
        for j in 0..num_elm_y {
            for i in 0..num_elm_x {
                let n0 = nid(i, j, num_elm_z);
                let n1 = nid(i + 1, j, num_elm_z);
                let n2 = nid(i + 1, j + 1, num_elm_z);
                let n3 = nid(i, j + 1, num_elm_z);
                mesh.elm2d_type.push(14);
                mesh.elm2d_node.push(4);
                mesh.elm2d_node_id.push(vec![n0, n1, n2, n3]);
            }
        }
        let num_zp = num_elm_x * num_elm_y;
        mesh.reg2d_elem_id.push((face_start..face_start + num_zp).collect());

        mesh.num_elm2d = face_start + num_zp;
        mesh.num_reg2d = 6;

        // result
        Ok(mesh)
    }
}
