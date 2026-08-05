use crate::base::vars::Variables;
use crate::operator::oper_base::OperatorBase;
use faer::Col;
use faer::sparse::Triplet;

#[derive(Default)]
pub struct OpVecDomTime {
    // domain
    pub dom_id: usize,

    // scalars
    pub den_id: usize, // density
    pub unk_id: usize, // unknown vector
}

impl OpVecDomTime {
    pub fn new(dom_id: usize, den_id: usize, unk_id: usize) -> OpVecDomTime {
        // adds the time derivative term to vector transport equations
        // den_i * dv_i/dt = -div(T_i) + f_i
        // 
        // den - density (den_i)
        // unk - unknown vector (v_i)
        // non-conservative form: rho * dv/dt rather than d(rho * v)/dt

        // create struct
        let mut oper_time = OpVecDomTime::default();
        oper_time.dom_id = dom_id;
        oper_time.den_id = den_id;
        oper_time.unk_id = unk_id;

        // result
        oper_time
    }

    pub fn apply_time(&self, vars: &Variables, a_triplet: &mut Vec<Triplet<usize, usize, f64>>, b_vec: &mut Col<f64>, t_next: f64, dt: f64, factor: f64) {
        // time derivative is discretized using backward Euler
        // rho * dv/dt = rho_next * (v_next - v_curr) / dt
        // 
        // apply the weak form of the time derivative term
        // (rho * dv/dt, w)_dom = (rho_next * v_next/dt, w)_dom - (rho_next * v_curr/dt, w)_dom
        // 
        // let A (in Ax = b) be the RHS of the PDE and b in the LHS
        // add (rho_next * v_next/dt, w)_dom to b -> add -(rho_next * v_next/dt, w)_dom to b
        // add -(rho_next * v_curr/dt, w)_dom to b
        // both terms use rho at the next time step so property variation does not
        // create a spurious source
        
        // get objects
        let dom = &vars.dom[self.dom_id];
        let itgdom = &vars.itg_dom[self.dom_id];
        let den_scl = &vars.scl_dom[self.den_id];
        let unk_vec = &vars.vec_dom[self.unk_id];

        // iterate over elements
        for eid in 0..dom.num_elem {
            // step 1: assemble local mass matrix

            // initialize local matrix
            let num_node = dom.elem_node[eid];
            let mut an_loc = vec![vec![0.0; num_node]; num_node];  // next time step
            let mut ac_loc = vec![vec![0.0; num_node]; num_node];  // current time step

            // get quadrature point data
            let num_quad = itgdom.num_quad[eid];
            let quad_w = &itgdom.quad_w[eid];
            let quad_n = &itgdom.quad_n[eid];
            let jac_det = &itgdom.jac_det[eid];

            // assemble local mass matrix
            for qid in 0..num_quad {
                // next time step density used for both next and previous contributions
                let den = den_scl.compute_quad(vars, eid, qid, t_next);
                let coeff = -factor * quad_w[qid] * den * jac_det[qid] / dt;

                // load entries
                for v in 0..num_node {
                    for j in 0..num_node {
                        an_loc[v][j] += coeff * quad_n[qid][v] * quad_n[qid][j];
                        ac_loc[v][j] += coeff * quad_n[qid][v] * quad_n[qid][j];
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
                let (row_vec, row_nid) = if unk_vec.node_cont[nid_v] {
                    (unk_vec.node_cont_vec[nid_v], unk_vec.node_cont_nid[nid_v])
                } else {
                    (self.unk_id, nid_v)
                };

                // add next time step
                for j in 0..num_node {
                    let nid_j = node_id[j];
                    self.add_a_vecdom(vars, a_triplet, row_vec, 0, row_nid, self.unk_id, 0, nid_j, an_loc[v][j]);
                    self.add_a_vecdom(vars, a_triplet, row_vec, 1, row_nid, self.unk_id, 1, nid_j, an_loc[v][j]);
                    self.add_a_vecdom(vars, a_triplet, row_vec, 2, row_nid, self.unk_id, 2, nid_j, an_loc[v][j]);
                }

                // add current time step
                let mut ac_sum_x = 0.0;
                let mut ac_sum_y = 0.0;
                let mut ac_sum_z = 0.0;
                for j in 0..num_node {
                    let nid_j = node_id[j];
                    ac_sum_x += ac_loc[v][j] * unk_vec.node_value_prev_x[nid_j];
                    ac_sum_y += ac_loc[v][j] * unk_vec.node_value_prev_y[nid_j];
                    ac_sum_z += ac_loc[v][j] * unk_vec.node_value_prev_z[nid_j];
                }
                self.add_b_vecdom(vars, b_vec, row_vec, 0, row_nid, ac_sum_x);
                self.add_b_vecdom(vars, b_vec, row_vec, 1, row_nid, ac_sum_y);
                self.add_b_vecdom(vars, b_vec, row_vec, 2, row_nid, ac_sum_z);
            }

        }
    }
}

impl OperatorBase for OpVecDomTime {
    fn apply(&self, _vars: &Variables, _a_triplet: &mut Vec<Triplet<usize, usize, f64>>, _b_vec: &mut Col<f64>, _t: f64, _factor: f64) {
        // do not use this. use apply_time instead
        panic!("Used apply for OperatorTime. Must use apply_time instead.");
    }
}
