use crate::base::vars::Variables;
use crate::operator::oper_base::OperatorBase;
use faer::Col;
use faer::sparse::Triplet;

#[derive(Default)]
pub struct OpVecDomCrossRotate {
    // domain
    pub dom_id: usize,

    // scalars
    pub den_id: usize, // density
    pub unk_id: usize, // unknown vector (absolute velocity)

    // rotation (Omega = omega * e_z)
    pub omega: f64,
}

impl OpVecDomCrossRotate {
    pub fn new(dom_id: usize, den_id: usize, unk_id: usize, omega: f64) -> OpVecDomCrossRotate {
        // adds the rotational cross-product term to the momentum transport equation
        // d(den_i * v_i)/dt = -div(T_i) + f_i + f_Omega
        // f_Omega = -den * (Omega x v) = den * omega * (v_y, -v_x, 0)
        //
        // den - density (den_i)
        // unk - unknown vector (v_i)
        // omega - constant angular velocity about e_z

        // create struct
        let mut oper_rot = OpVecDomCrossRotate::default();
        oper_rot.dom_id = dom_id;
        oper_rot.den_id = den_id;
        oper_rot.unk_id = unk_id;
        oper_rot.omega = omega;

        // result
        oper_rot
    }
}

impl OperatorBase for OpVecDomCrossRotate {
    fn apply(&self, vars: &Variables, a_triplet: &mut Vec<Triplet<usize, usize, f64>>, _b_vec: &mut Col<f64>, t: f64, factor: f64) {
        // applies the weak form of the rotational cross-product term
        // +(f_Omega, w)_dom = +(den * omega * v_y, w_x)_dom + +(-den * omega * v_x, w_y)_dom
        //
        // let A (in Ax = b) be the RHS of the PDE and b in the LHS
        // add +(f_Omega, w)_dom to A (velocity-velocity coupling)

        // get objects
        let dom = &vars.dom[self.dom_id];
        let itgdom = &vars.itg_dom[self.dom_id];
        let den_scl = &vars.scl_dom[self.den_id];
        let unk_vec = &vars.vec_dom[self.unk_id];

        // iterate over elements
        for eid in 0..dom.num_elem {
            // step 1: assemble local matrix

            // initialize local matrices
            let num_node = dom.elem_node[eid];
            let mut axy_loc = vec![vec![0.0; num_node]; num_node]; // x momentum, y velocity
            let mut ayx_loc = vec![vec![0.0; num_node]; num_node]; // y momentum, x velocity

            // get quadrature point data
            let num_quad = itgdom.num_quad[eid];
            let quad_w = &itgdom.quad_w[eid];
            let quad_n = &itgdom.quad_n[eid];
            let jac_det = &itgdom.jac_det[eid];

            // assemble local matrix
            for qid in 0..num_quad {
                let den = den_scl.compute_quad(vars, eid, qid, t);
                let coeff = factor * quad_w[qid] * den * self.omega * jac_det[qid];
                for v in 0..num_node {
                    for j in 0..num_node {
                        let n_v_n_j = quad_n[qid][v] * quad_n[qid][j];
                        axy_loc[v][j] += coeff * n_v_n_j;   // +den*omega*v_y in x-mom
                        ayx_loc[v][j] += -coeff * n_v_n_j;  // -den*omega*v_x in y-mom
                    }
                }
            }

            // step 2: add to global matrix

            // iterate over local matrix entries
            let node_id = &dom.elem_node_id[eid];
            for v in 0..num_node {
                // skip if dirichlet BC
                let nid_v = node_id[v];
                if unk_vec.node_dir[nid_v] {
                    continue;
                }

                // add to global matrix
                for j in 0..num_node {
                    let nid_j = node_id[j];
                    self.add_a_vecdom(vars, a_triplet, self.unk_id, 0, nid_v, self.unk_id, 1, nid_j, axy_loc[v][j]);
                    self.add_a_vecdom(vars, a_triplet, self.unk_id, 1, nid_v, self.unk_id, 0, nid_j, ayx_loc[v][j]);
                }
            }
        }
    }
}
