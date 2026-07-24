use crate::base::vars::Variables;
use crate::operator::oper_base::OperatorBase;
use faer::Col;
use faer::sparse::Triplet;

#[derive(Default)]
pub struct OpSclDomPspgSteadyRotate {
    // domain
    pub dom_id: usize,

    // scalars
    pub den_id: usize, // density
    pub visc_id: usize, // viscosity
    pub pres_id: usize, // pressure
    pub fce_id: usize, // body force
    pub unk_id: usize, // unknown scalar (pressure)

    // vectors
    pub vel_id: usize, // velocity (absolute)

    // rotation (Omega = omega * e_z about origin)
    pub omega: f64,
    pub origin_x: f64,
    pub origin_y: f64,
}

impl OpSclDomPspgSteadyRotate {
    pub fn new(dom_id: usize, den_id: usize, visc_id: usize, vel_id: usize, pres_id: usize, fce_id: usize, unk_id: usize, omega: f64, origin_x: f64, origin_y: f64) -> OpSclDomPspgSteadyRotate {
        // adds steady PSPG stabilization for absolute-velocity rotating-frame continuity
        // residual uses (v - u).grad(v) and Omega x v, with u = Omega x r
        //
        // den - density (rho)
        // visc - viscosity (mu)
        // vel - velocity (v, absolute)
        // pres - pressure (p)
        // fce - body force (f)
        // unk - unknown scalar (equation added to rows of this scalar; e.g., pressure)
        // omega, origin - constant angular velocity about e_z

        // create struct
        let mut oper_pspg = OpSclDomPspgSteadyRotate::default();
        oper_pspg.dom_id = dom_id;
        oper_pspg.den_id = den_id;
        oper_pspg.visc_id = visc_id;
        oper_pspg.vel_id = vel_id;
        oper_pspg.pres_id = pres_id;
        oper_pspg.fce_id = fce_id;
        oper_pspg.unk_id = unk_id;
        oper_pspg.omega = omega;
        oper_pspg.origin_x = origin_x;
        oper_pspg.origin_y = origin_y;

        // result
        oper_pspg
    }

    fn compute_tau(&self, den_val: f64, visc_val: f64, vel_x: f64, vel_y: f64, vel_z: f64, jac_met: &[[f64; 3]; 3]) -> f64 {
        // metric-based steady stabilization time scale (relative velocity)
        let g00 = jac_met[0][0];
        let g01 = jac_met[0][1];
        let g02 = jac_met[0][2];
        let g10 = jac_met[1][0];
        let g11 = jac_met[1][1];
        let g12 = jac_met[1][2];
        let g20 = jac_met[2][0];
        let g21 = jac_met[2][1];
        let g22 = jac_met[2][2];
        let adv = (vel_x * (g00 * vel_x + g01 * vel_y + g02 * vel_z)
            + vel_y * (g10 * vel_x + g11 * vel_y + g12 * vel_z)
            + vel_z * (g20 * vel_x + g21 * vel_y + g22 * vel_z)).max(0.0).sqrt();
        let diff = if den_val.abs() > 1e-30 {
            (visc_val / den_val).abs() * (g00 * g00 + g01 * g01 + g02 * g02 + g10 * g10 + g11 * g11 + g12 * g12 + g20 * g20 + g21 * g21 + g22 * g22).sqrt()
        } else {
            0.0
        };

        1.0 / (2.0 * adv + 4.0 * diff + 1e-30)
    }
}

impl OperatorBase for OpSclDomPspgSteadyRotate {
    fn apply(&self, vars: &Variables, a_triplet: &mut Vec<Triplet<usize, usize, f64>>, b_vec: &mut Col<f64>, t: f64, factor: f64) {
        // applies the weak form of the steady PSPG stabilization term (absolute rotating frame)
        // tau * (grad(w), rho * (v-u) . grad(v) + rho * (Omega x v) + grad(p) - div(tau_visc) - f)_dom
        // u = Omega x r
        //
        // let A (in Ax = b) be the RHS of the PDE and b in the LHS
        // add the PSPG stabilization contributions to A and b

        // get objects
        let dom = &vars.dom[self.dom_id];
        let itgdom = &vars.itg_dom[self.dom_id];
        let den_scl = &vars.scl_dom[self.den_id];
        let visc_scl = &vars.scl_dom[self.visc_id];
        let fce_vec = &vars.vec_dom[self.fce_id];
        let vel_vec = &vars.vec_dom[self.vel_id];
        let unk_scl = &vars.scl_dom[self.unk_id];

        // iterate over elements
        for eid in 0..dom.num_elem {
            // step 1: assemble local matrix and vector

            // initialize local matrices
            let num_node = dom.elem_node[eid];
            let mut ax_loc = vec![vec![0.0; num_node]; num_node];  // x-component of velocity
            let mut ay_loc = vec![vec![0.0; num_node]; num_node];  // y-component of velocity
            let mut az_loc = vec![vec![0.0; num_node]; num_node];  // z-component of velocity
            let mut ap_loc = vec![vec![0.0; num_node]; num_node];  // pressure
            let mut b_loc = vec![0.0; num_node];

            // get quadrature point data
            let num_quad = itgdom.num_quad[eid];
            let quad_w = &itgdom.quad_w[eid];
            let quad_n = &itgdom.quad_n[eid];
            let quad_gnx = &itgdom.quad_gnx[eid];
            let quad_gny = &itgdom.quad_gny[eid];
            let quad_gnz = &itgdom.quad_gnz[eid];
            let jac_det = &itgdom.jac_det[eid];
            let jac_met = &itgdom.jac_met[eid];
            let quad_x = &itgdom.quad_x[eid];
            let quad_y = &itgdom.quad_y[eid];

            // assemble local matrix and vector
            for qid in 0..num_quad {
                let den = den_scl.compute_quad(vars, eid, qid, t);
                let visc = visc_scl.compute_quad(vars, eid, qid, t);
                let [mu_x, mu_y, mu_z] = visc_scl.compute_quad_grad(vars, eid, qid, t);
                let (vel_x, vel_y, vel_z) = vel_vec.compute_quad(vars, eid, qid, t);  // lag the velocity by 1 iteration
                let u_x = -self.omega * (quad_y[qid] - self.origin_y);
                let u_y = self.omega * (quad_x[qid] - self.origin_x);
                let rel_x = vel_x - u_x;
                let rel_y = vel_y - u_y;
                let rel_z = vel_z;
                let (fce_x, fce_y, fce_z) = fce_vec.compute_quad(vars, eid, qid, t);
                let tau = self.compute_tau(den, visc, rel_x, rel_y, rel_z, &jac_met[qid]);
                let coeff = -factor * quad_w[qid] * tau * jac_det[qid];
                for v in 0..num_node {
                    let gnx_v = quad_gnx[qid][v];
                    let gny_v = quad_gny[qid][v];
                    let gnz_v = quad_gnz[qid][v];
                    for j in 0..num_node {
                        let gnx_j = quad_gnx[qid][j];
                        let gny_j = quad_gny[qid][j];
                        let gnz_j = quad_gnz[qid][j];
                        let n_j = quad_n[qid][j];
                        let rel_grad_j = rel_x * gnx_j + rel_y * gny_j + rel_z * gnz_j;

                        // advection and pressure residual contributions (relative velocity)
                        ax_loc[v][j] += coeff * gnx_v * den * rel_grad_j;
                        ay_loc[v][j] += coeff * gny_v * den * rel_grad_j;
                        az_loc[v][j] += coeff * gnz_v * den * rel_grad_j;
                        ap_loc[v][j] += coeff * (gnx_v * gnx_j + gny_v * gny_j + gnz_v * gnz_j);

                        // Omega x v residual: rho * omega * (-v_y, v_x, 0)
                        // (grad_x w)*R_x couples to v_y; (grad_y w)*R_y couples to v_x
                        ay_loc[v][j] += coeff * gnx_v * (-den * self.omega) * n_j;
                        ax_loc[v][j] += coeff * gny_v * (den * self.omega) * n_j;

                        // viscous residual: +div(tau_visc) on the PDE RHS
                        // -> add tau_pspg * (grad(w), div(tau_visc)) to A
                        let divx_vx = (4.0 / 3.0) * mu_x * gnx_j + mu_y * gny_j + mu_z * gnz_j;
                        let divy_vx = mu_x * gny_j - (2.0 / 3.0) * mu_y * gnx_j;
                        let divz_vx = mu_x * gnz_j - (2.0 / 3.0) * mu_z * gnx_j;
                        let divx_vy = mu_y * gnx_j - (2.0 / 3.0) * mu_x * gny_j;
                        let divy_vy = mu_x * gnx_j + (4.0 / 3.0) * mu_y * gny_j + mu_z * gnz_j;
                        let divz_vy = mu_y * gnz_j - (2.0 / 3.0) * mu_z * gny_j;
                        let divx_vz = mu_z * gnx_j - (2.0 / 3.0) * mu_x * gnz_j;
                        let divy_vz = mu_z * gny_j - (2.0 / 3.0) * mu_y * gnz_j;
                        let divz_vz = mu_x * gnx_j + mu_y * gny_j + (4.0 / 3.0) * mu_z * gnz_j;
                        ax_loc[v][j] += -coeff * (gnx_v * divx_vx + gny_v * divy_vx + gnz_v * divz_vx);
                        ay_loc[v][j] += -coeff * (gnx_v * divx_vy + gny_v * divy_vy + gnz_v * divz_vy);
                        az_loc[v][j] += -coeff * (gnx_v * divx_vz + gny_v * divy_vz + gnz_v * divz_vz);
                    }
                    b_loc[v] += coeff * (gnx_v * fce_x + gny_v * fce_y + gnz_v * fce_z);
                }
            }

            // step 2: add to global matrix and vector

            // iterate over local matrix entries
            let node_id = &dom.elem_node_id[eid];
            for v in 0..num_node {
                // skip if dirichlet BC
                let nid_v = node_id[v];
                if unk_scl.node_dir[nid_v] {
                    continue;
                }

                // add to global matrix and vector
                for j in 0..num_node {
                    let nid_j = node_id[j];
                    self.add_a_scldom_vecdom(vars, a_triplet, self.unk_id, nid_v, self.vel_id, 0, nid_j, ax_loc[v][j]);
                    self.add_a_scldom_vecdom(vars, a_triplet, self.unk_id, nid_v, self.vel_id, 1, nid_j, ay_loc[v][j]);
                    self.add_a_scldom_vecdom(vars, a_triplet, self.unk_id, nid_v, self.vel_id, 2, nid_j, az_loc[v][j]);
                    self.add_a_scldom(vars, a_triplet, self.unk_id, nid_v, self.pres_id, nid_j, ap_loc[v][j]);
                }
                self.add_b_scldom(vars, b_vec, self.unk_id, nid_v, b_loc[v]);
            }
        }
    }
}
