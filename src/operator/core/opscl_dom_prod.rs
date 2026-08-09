use crate::base::vars::Variables;
use crate::operator::oper_base::OperatorBase;
use faer::Col;
use faer::sparse::Triplet;

#[derive(Default)]
pub struct OpSclDomProduction {
    // domain
    pub dom_id: usize,

    // scalars
    pub prd_id: usize, // production coefficient
    pub unk_id: usize, // unknown scalar
}

impl OpSclDomProduction {
    pub fn new(dom_id: usize, prd_id: usize, unk_id: usize) -> OpSclDomProduction {
        // adds the production term to scalar transport equations
        // m_i * dc_i/dt = -m_i * v . grad(c_i) - div(N_i^diff) + R_i
        // R_i += s_i * c_i
        // 
        // prd - production coefficient (s_i)
        // unk - unknown scalar (c_i)

        // create struct
        let mut oper_prd = OpSclDomProduction::default();
        oper_prd.dom_id = dom_id;
        oper_prd.prd_id = prd_id;
        oper_prd.unk_id = unk_id;

        // result
        oper_prd
    }
}

impl OperatorBase for OpSclDomProduction {
    fn apply(&self, vars: &Variables, a_triplet: &mut Vec<Triplet<usize, usize, f64>>, _b_vec: &mut Col<f64>, t: f64, factor: f64) {
        // applies the weak form of the production term
        // +(s * c, w)_dom
        //
        // let A (in Ax = b) be the RHS of the PDE and b in the LHS
        // add +(s * c, w)_dom to A
        
        // get objects
        let dom = &vars.dom[self.dom_id];
        let itgdom = &vars.itg_dom[self.dom_id];
        let prd_scl = &vars.scl_dom[self.prd_id];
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
            let jac_det = &itgdom.jac_det[eid];

            // assemble local matrix
            for qid in 0..num_quad {
                let prd = prd_scl.compute_quad(vars, eid, qid, t);
                let coeff = -factor * quad_w[qid] * prd * jac_det[qid];
                for v in 0..num_node {
                    for j in 0..num_node {
                        a_loc[v][j] += coeff * quad_n[qid][v] * quad_n[qid][j];
                    }
                }
            }

            // step 2: add to global matrix

            // iterate over local matrix entries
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
