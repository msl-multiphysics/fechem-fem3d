use crate::base::error::FEChemError;
use crate::base::geom_itf::Interface;
use crate::shape::prelude::*;

#[derive(Default)]
pub struct IntegralInterface {
    // ids
    pub itgitf_id: usize,
    pub itf_id: usize, // interface this integral is attached to

    // indexing
    // e - element; q - quadrature point; v - node point

    // for domain 1
    pub quad1_x: Vec<Vec<f64>>,            // [e][q] -> x coordinates
    pub quad1_y: Vec<Vec<f64>>,            // [e][q] -> y coordinates
    pub quad1_z: Vec<Vec<f64>>,            // [e][q] -> z coordinates
    pub quad1_gnx: Vec<Vec<Vec<f64>>>,      // [e][q][v] -> gradient of shape function wrt x
    pub quad1_gny: Vec<Vec<Vec<f64>>>,      // [e][q][v] -> gradient of shape function wrt y
    pub quad1_gnz: Vec<Vec<Vec<f64>>>,      // [e][q][v] -> gradient of shape function wrt z
    pub jac1_mat: Vec<Vec<[[f64; 3]; 3]>>, // [e][q][i][j] -> Jacobian matrix
    pub jac1_inv: Vec<Vec<[[f64; 3]; 3]>>, // [e][q][i][j] -> inverse Jacobian matrix

    // for domain 2
    pub quad2_x: Vec<Vec<f64>>,            // [e][q] -> x coordinates
    pub quad2_y: Vec<Vec<f64>>,            // [e][q] -> y coordinates
    pub quad2_z: Vec<Vec<f64>>,            // [e][q] -> z coordinates
    pub quad2_gnx: Vec<Vec<Vec<f64>>>,      // [e][q][v] -> gradient of shape function wrt x
    pub quad2_gny: Vec<Vec<Vec<f64>>>,      // [e][q][v] -> gradient of shape function wrt y
    pub quad2_gnz: Vec<Vec<Vec<f64>>>,      // [e][q][v] -> gradient of shape function wrt z
    pub jac2_mat: Vec<Vec<[[f64; 3]; 3]>>, // [e][q][i][j] -> Jacobian matrix
    pub jac2_inv: Vec<Vec<[[f64; 3]; 3]>>, // [e][q][i][j] -> inverse Jacobian matrix

    // quadrature point data
    // e - element; q - quadrature point; v - node point
    pub num_quad: Vec<usize>, // [e] -> number of quadrature points per element
    pub quad_w: Vec<Vec<f64>>, // [e][q] -> quadrature weights
    pub quad_n: Vec<Vec<Vec<f64>>>, // [e][q][v] -> shape functions
    pub jac_met: Vec<Vec<[[f64; 3]; 3]>>, // [e][q][i][j] -> metric tensor
    pub jac_det: Vec<Vec<f64>>, // [e][q] -> surface measure ||ta × tb||

}

impl IntegralInterface {
    pub fn new(itgitf_id: usize, itf: &Interface) -> Result<IntegralInterface, FEChemError> {
        // create struct
        let mut itgitf = IntegralInterface::default();
        itgitf.itgitf_id = itgitf_id;
        itgitf.itf_id = itf.itf_id;

        // iterate through elements
        for eid in 0..itf.num_elem {
            // get element-specific data
            let (num_quad, num_node, quad_w, quad_n, quad_gna, quad_gnb) = match itf.elem_type[eid] {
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

            // compute for domain 1

            // initialize per element storage
            let mut quad1_x = vec![0.0; num_quad];
            let mut quad1_y = vec![0.0; num_quad];
            let mut quad1_z = vec![0.0; num_quad];
            let mut quad1_gnx = vec![vec![0.0; num_node]; num_quad];
            let mut quad1_gny = vec![vec![0.0; num_node]; num_quad];
            let mut quad1_gnz = vec![vec![0.0; num_node]; num_quad];
            let mut jac1_mat = vec![[[0.0; 3]; 3]; num_quad];
            let mut jac1_inv = vec![[[0.0; 3]; 3]; num_quad];
            let mut jac_met = vec![[[0.0; 3]; 3]; num_quad]; // permutation invariant
            let mut jac_det = vec![0.0; num_quad]; // permutation invariant

            // get element nodes
            let node_id = &itf.elem_node1_id[eid];
            let mut node_x = vec![0.0; num_node];
            let mut node_y = vec![0.0; num_node];
            let mut node_z = vec![0.0; num_node];
            for i in 0..num_node {
                let nid = node_id[i];
                node_x[i] = itf.node_x[nid];
                node_y[i] = itf.node_y[nid];
                node_z[i] = itf.node_z[nid];
            }

            // iterate through quadrature points
            for qid in 0..num_quad {
                // shape functions
                let n = &quad_n[qid];
                let dnda = &quad_gna[qid];
                let dndb = &quad_gnb[qid];

                // physical quadrature coordinates
                for i in 0..num_node {
                    quad1_x[qid] += n[i] * node_x[i];
                    quad1_y[qid] += n[i] * node_y[i];
                    quad1_z[qid] += n[i] * node_z[i];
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

                // n = ta × tb
                let nx = dyda * dzdb - dzda * dydb;
                let ny = dzda * dxdb - dxda * dzdb;
                let nz = dxda * dydb - dyda * dxdb;
                let det = (nx * nx + ny * ny + nz * nz).sqrt();
                if det <= 0.0 {
                    return Err(FEChemError::InvalidJacobian);
                }
                jac_det[qid] = det;

                // complete to 3x3: columns = ta, tb, n
                jac1_mat[qid] = [[dxda, dxdb, nx], [dyda, dydb, ny], [dzda, dzdb, nz]];

                // det(J) = ||n||^2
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
                jac1_inv[qid] = inv;

                // physical gradients (surface; dN/dc = 0)
                for i in 0..num_node {
                    quad1_gnx[qid][i] = inv[0][0] * dnda[i] + inv[1][0] * dndb[i];
                    quad1_gny[qid][i] = inv[0][1] * dnda[i] + inv[1][1] * dndb[i];
                    quad1_gnz[qid][i] = inv[0][2] * dnda[i] + inv[1][2] * dndb[i];
                }

                // metric tensor
                // G = J^{-1} J^{-T}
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
            itgitf.num_quad.push(num_quad);
            itgitf.quad1_x.push(quad1_x);
            itgitf.quad1_y.push(quad1_y);
            itgitf.quad1_z.push(quad1_z);
            itgitf.quad1_gnx.push(quad1_gnx);
            itgitf.quad1_gny.push(quad1_gny);
            itgitf.quad1_gnz.push(quad1_gnz);
            itgitf.jac1_mat.push(jac1_mat);
            itgitf.jac1_inv.push(jac1_inv);

            // compute for domain 2

            // initialize per element storage
            let mut quad2_x = vec![0.0; num_quad];
            let mut quad2_y = vec![0.0; num_quad];
            let mut quad2_z = vec![0.0; num_quad];
            let mut gradn2_x = vec![vec![0.0; num_node]; num_quad];
            let mut gradn2_y = vec![vec![0.0; num_node]; num_quad];
            let mut gradn2_z = vec![vec![0.0; num_node]; num_quad];
            let mut jac2_mat = vec![[[0.0; 3]; 3]; num_quad];
            let mut jac2_inv = vec![[[0.0; 3]; 3]; num_quad];

            // get element nodes
            let node_id = &itf.elem_node2_id[eid];
            let mut node_x = vec![0.0; num_node];
            let mut node_y = vec![0.0; num_node];
            let mut node_z = vec![0.0; num_node];
            for i in 0..num_node {
                let nid = node_id[i];
                node_x[i] = itf.node_x[nid];
                node_y[i] = itf.node_y[nid];
                node_z[i] = itf.node_z[nid];
            }

            // iterate through quadrature points
            for qid in 0..num_quad {
                // shape functions
                let n = &quad_n[qid];
                let dnda = &quad_gna[qid];
                let dndb = &quad_gnb[qid];

                // physical quadrature coordinates
                for i in 0..num_node {
                    quad2_x[qid] += n[i] * node_x[i];
                    quad2_y[qid] += n[i] * node_y[i];
                    quad2_z[qid] += n[i] * node_z[i];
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

                // n = ta × tb
                let nx = dyda * dzdb - dzda * dydb;
                let ny = dzda * dxdb - dxda * dzdb;
                let nz = dxda * dydb - dyda * dxdb;
                let det = (nx * nx + ny * ny + nz * nz).sqrt();
                if det <= 0.0 {
                    return Err(FEChemError::InvalidJacobian);
                }

                // complete to 3x3: columns = ta, tb, n
                jac2_mat[qid] = [[dxda, dxdb, nx], [dyda, dydb, ny], [dzda, dzdb, nz]];

                // det(J) = ||n||^2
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
                jac2_inv[qid] = inv;

                // physical gradients (surface; dN/dc = 0)
                for i in 0..num_node {
                    gradn2_x[qid][i] = inv[0][0] * dnda[i] + inv[1][0] * dndb[i];
                    gradn2_y[qid][i] = inv[0][1] * dnda[i] + inv[1][1] * dndb[i];
                    gradn2_z[qid][i] = inv[0][2] * dnda[i] + inv[1][2] * dndb[i];
                }
            }

            // store element data
            itgitf.quad2_x.push(quad2_x);
            itgitf.quad2_y.push(quad2_y);
            itgitf.quad2_z.push(quad2_z);
            itgitf.quad2_gnx.push(gradn2_x);
            itgitf.quad2_gny.push(gradn2_y);
            itgitf.quad2_gnz.push(gradn2_z);
            itgitf.jac2_mat.push(jac2_mat);
            itgitf.jac2_inv.push(jac2_inv);

            // store permutation invariant data
            itgitf.quad_w.push(quad_w);
            itgitf.quad_n.push(quad_n);
            itgitf.jac_met.push(jac_met);
            itgitf.jac_det.push(jac_det);

        }

        // result
        Ok(itgitf)
    }
}
