use crate::base::cont_link::SclNodeLink;
use crate::base::vars::Variables;
use crate::operator::oper_base::OperatorBase;
use faer::Col;
use faer::sparse::Triplet;

#[derive(Default)]
pub struct OpSclItfContinuity {
    // continuity links
    pub links: Vec<SclNodeLink>,
}

impl OpSclItfContinuity {
    pub fn new(links: Vec<SclNodeLink>) -> OpSclItfContinuity {
        // applies strong continuity at shared interface nodes
        // u_slave = u_master
        // 
        // links - slave-master node pairs owned by the solver
        // replaces the slave PDE row with an equality constraint

        // create struct
        let mut oper_cont = OpSclItfContinuity::default();
        oper_cont.links = links;

        // result
        oper_cont
    }
}

impl OperatorBase for OpSclItfContinuity {
    fn apply(&self, vars: &Variables, a_triplet: &mut Vec<Triplet<usize, usize, f64>>, _b_vec: &mut Col<f64>, _t: f64, _factor: f64) {
        // impose continuity constraint
        // A[slave, slave]  += 1
        // A[slave, master] += -1
        // b[slave]         += 0

        // iterate over links
        for link in &self.links {
            self.add_a_scldom(vars, a_triplet, link.slave_id, link.slave_nid, link.slave_id, link.slave_nid, 1.0);
            self.add_a_scldom(vars, a_triplet, link.slave_id, link.slave_nid, link.master_id, link.master_nid, -1.0);
        }
    }
}
