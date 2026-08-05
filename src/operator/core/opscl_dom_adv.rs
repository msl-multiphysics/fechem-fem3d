use crate::base::vars::Variables;
use crate::operator::oper_base::OperatorBase;
use faer::Col;
use faer::sparse::Triplet;

#[derive(Default)]
pub struct OpSclDomAdvection {
    // domain
    pub dom_id: usize,

    // scalars
    pub wgt_id: usize, // weighting scalar
    pub vel_id: usize, // velocity vector
    pub unk_id: usize,  // unknown scalar
}

impl OpSclDomAdvection {
    pub fn new(dom_id: usize, wgt_id: usize, vel_id: usize, unk_id: usize) -> OpSclDomAdvection {
        // adds the advective term to scalar transport equations
        // m_i * dc_i/dt = -m_i * v . grad(c_i) - div(N_i^diff) + R_i
        // 
        // wgt - weighting scalar (m_i)
        // vel - velocity vector (v)
        // unk - unknown scalar (c_i)
        // non-conservative / convective form

        // create struct
        let mut oper_adv = OpSclDomAdvection::default();
        oper_adv.dom_id = dom_id;
        oper_adv.wgt_id = wgt_id;
        oper_adv.vel_id = vel_id;
        oper_adv.unk_id = unk_id;

        // result
        oper_adv
    }
}

impl OperatorBase for OpSclDomAdvection {
    fn apply(&self, vars: &Variables, a_triplet: &mut Vec<Triplet<usize, usize, f64>>, _b_vec: &mut Col<f64>, t: f64, factor: f64) {
        // applies the weak form of the advective term
        // -(m * v . grad(c), w)_dom
        //
        // let A (in Ax = b) be the RHS of the PDE and b in the LHS
        // add -(m * v . grad(c), w)_dom to A
        // no boundary term; the convective form does not integrate by parts
        // v is lagged by 1 iteration
    
        // get objects
        let dom = &vars.dom[self.dom_id];
        let itgdom = &vars.itg_dom[self.dom_id];
        let wgt_scl = &vars.scl_dom[self.wgt_id];
        let vel_vec = &vars.vec_dom[self.vel_id];
        let unk_scl = &vars.scl_dom[self.unk_id];

        // iterate over elements
        for eid in 0..dom.num_elem {
            // step 1: assemble local matrix

            // initialize local matrix
            let num_node = dom.elem_node[eid];
            let mut a_loc = vec![vec![0.0; num_node]; num_node];

            // get quadrature point data
            let num_quad = itgdom.num_quad[eid];
            let quad_w = &itgdom.quad_w[eid];
            let quad_n = &itgdom.quad_n[eid];
            let quad_gnx = &itgdom.quad_gnx[eid];
            let quad_gny = &itgdom.quad_gny[eid];
            let quad_gnz = &itgdom.quad_gnz[eid];
            let jac_det = &itgdom.jac_det[eid];

            // assemble local matrix
            for qid in 0..num_quad {
                let wgt = wgt_scl.compute_quad(vars, eid, qid, t);
                let (vel_x, vel_y, vel_z) = vel_vec.compute_quad(vars, eid, qid, t);  // lag the velocity by 1 iteration
                let coeff = -factor * quad_w[qid] * wgt * jac_det[qid];
                for v in 0..num_node {
                    for j in 0..num_node {
                        a_loc[v][j] += coeff * (vel_x * quad_gnx[qid][j] + vel_y * quad_gny[qid][j] + vel_z * quad_gnz[qid][j]) * quad_n[qid][v];
                    }
                }
            }

            // step 2: add to global matrix

            // iterate over nodes in element
            let node_id = &dom.elem_node_id[eid];
            for v in 0..num_node {
                // skip if dirichlet BC
                let nid_v = node_id[v];
                if unk_scl.node_dir[nid_v] {
                    continue;
                }
                let (row_scl, row_nid) = if unk_scl.node_cont[nid_v] {
                    (unk_scl.node_cont_scl[nid_v], unk_scl.node_cont_nid[nid_v])
                } else {
                    (self.unk_id, nid_v)
                };
                
                // add to global matrix
                for j in 0..num_node {
                    let nid_j = node_id[j];
                    self.add_a_scldom(vars, a_triplet, row_scl, row_nid, self.unk_id, nid_j, a_loc[v][j]);
                }
            }

        }
    }
}
