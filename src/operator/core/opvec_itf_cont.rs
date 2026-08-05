use crate::base::cont_link::VecNodeLink;
use crate::base::vars::Variables;
use crate::base::vec_dom::VectorDomainType;
use crate::operator::oper_base::OperatorBase;
use faer::Col;
use faer::sparse::Triplet;

#[derive(Default)]
pub struct OpVecItfContinuity {
    // continuity links
    pub links: Vec<VecNodeLink>,
}

impl OpVecItfContinuity {
    pub fn new(links: Vec<VecNodeLink>) -> OpVecItfContinuity {
        // applies strong continuity at shared interface nodes
        // v_slave = v_master
        // 
        // links - slave-master node pairs owned by the solver
        // replaces the slave PDE row with an equality constraint
        // x, y, and z components are constrained independently

        // create struct
        let mut oper_cont = OpVecItfContinuity::default();
        oper_cont.links = links;

        // result
        oper_cont
    }
}

impl OperatorBase for OpVecItfContinuity {
    fn apply(&self, vars: &Variables, a_triplet: &mut Vec<Triplet<usize, usize, f64>>, _b_vec: &mut Col<f64>, _t: f64, _factor: f64) {
        // impose continuity constraint
        // A[slave, slave]  += 1
        // A[slave, master] += -1
        // b[slave]         += 0
        // index each domain with its own node count

        // iterate over links
        for link in &self.links {
            // get objects
            let slave = &vars.vec_dom[link.slave_id];
            let master = &vars.vec_dom[link.master_id];
            let slave_start = match slave.vec_type {
                VectorDomainType::Unknown { start } => start,
                _ => panic!("Expected unknown vector domain type."),
            };
            let master_start = match master.vec_type {
                VectorDomainType::Unknown { start } => start,
                _ => panic!("Expected unknown vector domain type."),
            };
            let n_slave = vars.dom[slave.dom_id].num_node;
            let n_master = vars.dom[master.dom_id].num_node;

            // impose continuity for x, y, and z components
            for comp in 0..3 {
                let row = link.slave_nid + slave_start + comp * n_slave;
                let col_slave = link.slave_nid + slave_start + comp * n_slave;
                let col_master = link.master_nid + master_start + comp * n_master;
                a_triplet.push(Triplet::new(row, col_slave, 1.0));
                a_triplet.push(Triplet::new(row, col_master, -1.0));
            }
        }
    }
}
