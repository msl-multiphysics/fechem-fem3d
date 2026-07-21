use crate::base::error::FEChemError;
use crate::base::geom_bnd::Boundary;
use crate::shape::prelude::*;

#[derive(Default)]
pub struct IntegralBoundary {
    // ids
    pub itgbnd_id: usize,
    pub bnd_id: usize, // boundary this integral is attached to

    // indexing
    // e - element; q - quadrature point; v - node point

    // quadrature points
    pub num_quad: Vec<usize>, // [e] -> number of quadrature points per element
    pub quad_x: Vec<Vec<f64>>, // [e][q] -> x coordinates
    pub quad_y: Vec<Vec<f64>>, // [e][q] -> y coordinates
    pub quad_z: Vec<Vec<f64>>, // [e][q] -> z coordinates

    // shape functions
    pub quad_w: Vec<Vec<f64>>, // [e][q] -> quadrature weights
    pub quad_n: Vec<Vec<Vec<f64>>>, // [e][q][v] -> shape functions
    pub quad_gnx: Vec<Vec<Vec<f64>>>, // [e][q][v] -> gradient of shape function wrt x
    pub quad_gny: Vec<Vec<Vec<f64>>>, // [e][q][v] -> gradient of shape function wrt y
    pub quad_gnz: Vec<Vec<Vec<f64>>>, // [e][q][v] -> gradient of shape function wrt z

    // Jacobian matrix (completed 3x3: columns = ta, tb, outward n=ta×tb)

    pub jac_mat: Vec<Vec<[[f64; 3]; 3]>>, // [e][q][i][j] -> Jacobian matrix
    pub jac_inv: Vec<Vec<[[f64; 3]; 3]>>, // [e][q][i][j] -> inverse Jacobian matrix
    pub jac_met: Vec<Vec<[[f64; 3]; 3]>>, // [e][q][i][j] -> metric tensor
    pub jac_det: Vec<Vec<f64>>, // [e][q] -> surface measure ||ta × tb||
}

impl IntegralBoundary {
    pub fn new(itgbnd_id: usize, bnd: &Boundary) -> Result<IntegralBoundary, FEChemError> {
        // create struct
        let mut itgbnd = IntegralBoundary::default();
        itgbnd.itgbnd_id = itgbnd_id;
        itgbnd.bnd_id = bnd.bnd_id;

        // iterate through elements
        for eid in 0..bnd.num_elem {
            // get element-specific data
            let (num_quad, num_node, quad_w, quad_n, quad_gna, quad_gnb) = match bnd.elem_type[eid] {
                13 => {
                    let num_quad = Tri3.num_quad();
                    let num_node = Tri3.num_node();
                    let quad_w = Tri3.w();
                    let (quad_n, quad_gna, quad_gnb) = Tri3.n();
                    (num_quad, num_node, quad_w, quad_n, quad_gna, quad_gnb)
                }
                14 => {
                    let num_quad = Quad4.num_quad();
                    let num_node = Quad4.num_node();
                    let quad_w = Quad4.w();
                    let (quad_n, quad_gna, quad_gnb) = Quad4.n();
                    (num_quad, num_node, quad_w, quad_n, quad_gna, quad_gnb)
                }
                _ => {
                    return Err(FEChemError::InvalidElementType);
                }
            };

            // initialize per element storage
            let mut quad_x = vec![0.0; num_quad];
            let mut quad_y = vec![0.0; num_quad];
            let mut quad_z = vec![0.0; num_quad];
            let mut quad_gnx = vec![vec![0.0; num_node]; num_quad];
            let mut quad_gny = vec![vec![0.0; num_node]; num_quad];
            let mut quad_gnz = vec![vec![0.0; num_node]; num_quad];
            let mut jac_mat = vec![[[0.0; 3]; 3]; num_quad];
            let mut jac_inv = vec![[[0.0; 3]; 3]; num_quad];
            let mut jac_met = vec![[[0.0; 3]; 3]; num_quad];
            let mut jac_det = vec![0.0; num_quad];

            // get element nodes
            let node_id = &bnd.elem_node_id[eid];
            let mut node_x = vec![0.0; num_node];
            let mut node_y = vec![0.0; num_node];
            let mut node_z = vec![0.0; num_node];
            for i in 0..num_node {
                let nid = node_id[i];
                node_x[i] = bnd.node_x[nid];
                node_y[i] = bnd.node_y[nid];
                node_z[i] = bnd.node_z[nid];
            }

            // iterate through quadrature points
            for qid in 0..num_quad {
                // shape functions
                let n = &quad_n[qid];
                let dnda = &quad_gna[qid];
                let dndb = &quad_gnb[qid];

                // physical quadrature coordinates
                for i in 0..num_node {
                    quad_x[qid] += n[i] * node_x[i];
                    quad_y[qid] += n[i] * node_y[i];
                    quad_z[qid] += n[i] * node_z[i];
                }

                // J_surf = [dx/da  dx/db]
                //          [dy/da  dy/db]
                //          [dz/da  dz/db]
                let mut dxda = 0.0;
                let mut dxdb = 0.0;
                let mut dyda = 0.0;
                let mut dydb = 0.0;
                let mut dzda = 0.0;
                let mut dzdb = 0.0;
                for i in 0..num_node {
                    dxda += dnda[i] * node_x[i];
                    dxdb += dndb[i] * node_x[i];
                    dyda += dnda[i] * node_y[i];
                    dydb += dndb[i] * node_y[i];
                    dzda += dnda[i] * node_z[i];
                    dzdb += dndb[i] * node_z[i];
                }

                // outward n = ta × tb (faces are outward-ordered)
                let nx = dyda * dzdb - dzda * dydb;
                let ny = dzda * dxdb - dxda * dzdb;
                let nz = dxda * dydb - dyda * dxdb;
                let det = (nx * nx + ny * ny + nz * nz).sqrt();
                if det <= 0.0 {
                    return Err(FEChemError::InvalidJacobian);
                }
                jac_det[qid] = det;

                // complete to 3x3: columns = ta, tb, n
                // J = [dx/da  dx/db  nx]
                //     [dy/da  dy/db  ny]
                //     [dz/da  dz/db  nz]
                jac_mat[qid] = [[dxda, dxdb, nx], [dyda, dydb, ny], [dzda, dzdb, nz]];

                // det(J) = n · (ta × tb) = ||n||^2
                let det_mat = det * det;

                // J^{-1} analytic
                let inv = [
                    [
                        (dydb * nz - ny * dzdb) / det_mat,
                        (nx * dzdb - dxdb * nz) / det_mat,
                        (dxdb * ny - nx * dydb) / det_mat,
                    ],
                    [
                        (ny * dzda - dyda * nz) / det_mat,
                        (dxda * nz - nx * dzda) / det_mat,
                        (nx * dyda - dxda * ny) / det_mat,
                    ],
                    [
                        (dyda * dzdb - dydb * dzda) / det_mat,
                        (dxdb * dzda - dxda * dzdb) / det_mat,
                        (dxda * dydb - dxdb * dyda) / det_mat,
                    ],
                ];
                jac_inv[qid] = inv;

                // physical gradients (surface; dN/dc = 0)
                // [dN/dx]   [da/dx  db/dx  dc/dx] [dN/da]
                // [dN/dy] = [da/dy  db/dy  dc/dy] [dN/db]
                // [dN/dz]   [da/dz  db/dz  dc/dz] [  0  ]
                for i in 0..num_node {
                    quad_gnx[qid][i] = inv[0][0] * dnda[i] + inv[1][0] * dndb[i];
                    quad_gny[qid][i] = inv[0][1] * dnda[i] + inv[1][1] * dndb[i];
                    quad_gnz[qid][i] = inv[0][2] * dnda[i] + inv[1][2] * dndb[i];
                }

                // metric tensor
                // G = J^{-1} J^{-T}
                // G_ij = sum_k inv[i][k] * inv[j][k]
                let mut g = [[0.0; 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        for k in 0..3 {
                            g[i][j] += inv[i][k] * inv[j][k];
                        }
                    }
                }
                jac_met[qid] = g;
            }

            // store element data
            itgbnd.num_quad.push(num_quad);
            itgbnd.quad_x.push(quad_x);
            itgbnd.quad_y.push(quad_y);
            itgbnd.quad_z.push(quad_z);
            itgbnd.quad_w.push(quad_w);
            itgbnd.quad_n.push(quad_n);
            itgbnd.quad_gnx.push(quad_gnx);
            itgbnd.quad_gny.push(quad_gny);
            itgbnd.quad_gnz.push(quad_gnz);
            itgbnd.jac_mat.push(jac_mat);
            itgbnd.jac_inv.push(jac_inv);
            itgbnd.jac_met.push(jac_met);
            itgbnd.jac_det.push(jac_det);

        }

        // result
        Ok(itgbnd)
    }
}
