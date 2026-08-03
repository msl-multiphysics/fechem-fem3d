use crate::base::vars::Variables;
use crate::operator::oper_base::OperatorBase;
use faer::Col;
use faer::sparse::Triplet;

#[derive(Default)]
pub struct OpSclBndOutflow {
    // boundary
    pub bnd_id: usize,

    // scalars
    pub wgt_id: usize, // weighting scalar
    pub vel_id: usize, // velocity vector
    pub unk_id: usize, // unknown scalar
}

impl OpSclBndOutflow {
    pub fn new(bnd_id: usize, wgt_id: usize, vel_id: usize, unk_id: usize) -> OpSclBndOutflow {
        // marks an outflow boundary for scalar transport equations
        // m_i * dc_i/dt = -m_i * v . grad(c_i) - div(N_i^diff) + R_i
        //
        // wgt - weighting scalar (m_i)
        // vel - velocity vector (v)
        // unk - unknown scalar (c_i)
        // non-conservative advection has no integrated-by-parts outflow term,
        // so this operator assembles nothing; it exists to preserve the
        // add_hout_bnd API used by solvers and examples

        // create struct
        let mut oper_out = OpSclBndOutflow::default();
        oper_out.bnd_id = bnd_id;
        oper_out.wgt_id = wgt_id;
        oper_out.vel_id = vel_id;
        oper_out.unk_id = unk_id;

        // result
        oper_out
    }
}

impl OperatorBase for OpSclBndOutflow {
    fn apply(&self, _vars: &Variables, _a_triplet: &mut Vec<Triplet<usize, usize, f64>>, _b_vec: &mut Col<f64>, _t: f64, _factor: f64) {
        // non-conservative / convective advection does not produce a boundary
        // flux term from integration by parts, so no contribution is assembled
    }
}
