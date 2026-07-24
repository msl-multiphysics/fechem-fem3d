use crate::base::vars::Variables;
use crate::operator::oper_base::OperatorBase;
use faer::Col;
use faer::sparse::Triplet;

#[derive(Default)]
pub struct OpVecDomSupgSteadyRotate {
    // domain
    pub dom_id: usize,

    // scalars
    pub den_id: usize, // density
    pub visc_id: usize, // viscosity
    pub pres_id: usize, // pressure
    pub fce_id: usize, // body force

    // vectors
    pub unk_id: usize, // unknown vector
    pub drv_id: usize, // driving vector (absolute velocity)

    // rotation (Omega = omega * e_z about origin)
    pub omega: f64,
    pub origin_x: f64,
    pub origin_y: f64,
}

impl OpVecDomSupgSteadyRotate {
    pub fn new(dom_id: usize, den_id: usize, visc_id: usize, unk_id: usize, pres_id: usize, fce_id: usize, drv_id: usize, omega: f64, origin_x: f64, origin_y: f64) -> OpVecDomSupgSteadyRotate {
        // adds steady SUPG stabilization for absolute-velocity rotating-frame momentum
        // residual uses (v - u).grad(v) and Omega x v, with u = Omega x r
        //
        // den - density (den_i)
        // visc - viscosity (mu)
        // unk - unknown vector (v_i)
        // pres - pressure (p)
        // fce - body force (f)
        // drv - driving vector (v_j, absolute)
        // omega, origin - constant angular velocity about e_z

        // create struct
        let mut oper_supg = OpVecDomSupgSteadyRotate::default();
        oper_supg.dom_id = dom_id;
        oper_supg.den_id = den_id;
        oper_supg.visc_id = visc_id;
        oper_supg.unk_id = unk_id;
        oper_supg.pres_id = pres_id;
        oper_supg.fce_id = fce_id;
        oper_supg.drv_id = drv_id;
        oper_supg.omega = omega;
        oper_supg.origin_x = origin_x;
        oper_supg.origin_y = origin_y;

        // result
        oper_supg
    }

    fn compute_tau(&self, den_val: f64, visc_val: f64, drv_x: f64, drv_y: f64, drv_z: f64, jac_met: &[[f64; 3]; 3]) -> f64 {
        // metric-based steady SUPG time scale (relative velocity)
        let g00 = jac_met[0][0];
        let g01 = jac_met[0][1];
        let g02 = jac_met[0][2];
        let g10 = jac_met[1][0];
        let g11 = jac_met[1][1];
        let g12 = jac_met[1][2];
        let g20 = jac_met[2][0];
        let g21 = jac_met[2][1];
        let g22 = jac_met[2][2];
        let adv = (drv_x * (g00 * drv_x + g01 * drv_y + g02 * drv_z)
            + drv_y * (g10 * drv_x + g11 * drv_y + g12 * drv_z)
            + drv_z * (g20 * drv_x + g21 * drv_y + g22 * drv_z)).max(0.0).sqrt();
        let diff = if den_val.abs() > 1e-30 {
            (visc_val / den_val).abs() * (g00 * g00 + g01 * g01 + g02 * g02 + g10 * g10 + g11 * g11 + g12 * g12 + g20 * g20 + g21 * g21 + g22 * g22).sqrt()
        } else {
            0.0
        };

        1.0 / (2.0 * adv + 4.0 * diff + 1e-30)
    }
}

impl OperatorBase for OpVecDomSupgSteadyRotate {
    fn apply(&self, vars: &Variables, a_triplet: &mut Vec<Triplet<usize, usize, f64>>, b_vec: &mut Col<f64>, t: f64, factor: f64) {
        // applies the weak form of the steady SUPG stabilization term (absolute rotating frame)
        // tau * ((v-u) . grad(w), rho * (v-u) . grad(v) + rho * (Omega x v) + grad(p) - div(tau_visc) - f)_dom
        // u = Omega x r
        //
        // let A (in Ax = b) be the RHS of the PDE and b in the LHS
        // add the SUPG stabilization contributions to A and b

        // get objects
        let dom = &vars.dom[self.dom_id];
        let itgdom = &vars.itg_dom[self.dom_id];
        let den_scl = &vars.scl_dom[self.den_id];
        let visc_scl = &vars.scl_dom[self.visc_id];
        let fce_vec = &vars.vec_dom[self.fce_id];
        let unk_vec = &vars.vec_dom[self.unk_id];
        let drv_vec = &vars.vec_dom[self.drv_id];

        // iterate over elements
        for eid in 0..dom.num_elem {
            // step 1: assemble local matrix and vector

            // initialize local matrices
            let num_node = dom.elem_node[eid];
            let mut axx_loc = vec![vec![0.0; num_node]; num_node]; // x momentum, x velocity
            let mut axy_loc = vec![vec![0.0; num_node]; num_node]; // x momentum, y velocity
            let mut axz_loc = vec![vec![0.0; num_node]; num_node]; // x momentum, z velocity
            let mut ayx_loc = vec![vec![0.0; num_node]; num_node]; // y momentum, x velocity
            let mut ayy_loc = vec![vec![0.0; num_node]; num_node]; // y momentum, y velocity
            let mut ayz_loc = vec![vec![0.0; num_node]; num_node]; // y momentum, z velocity
            let mut azx_loc = vec![vec![0.0; num_node]; num_node]; // z momentum, x velocity
            let mut azy_loc = vec![vec![0.0; num_node]; num_node]; // z momentum, y velocity
            let mut azz_loc = vec![vec![0.0; num_node]; num_node]; // z momentum, z velocity
            let mut axp_loc = vec![vec![0.0; num_node]; num_node];  // pressure coupling in x momentum
            let mut ayp_loc = vec![vec![0.0; num_node]; num_node];  // pressure coupling in y momentum
            let mut azp_loc = vec![vec![0.0; num_node]; num_node];  // pressure coupling in z momentum
            let mut bx_loc = vec![0.0; num_node];
            let mut by_loc = vec![0.0; num_node];
            let mut bz_loc = vec![0.0; num_node];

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
                let (drv_x, drv_y, drv_z) = drv_vec.compute_quad(vars, eid, qid, t);  // lag the driving vector by 1 iteration
                let u_x = -self.omega * (quad_y[qid] - self.origin_y);
                let u_y = self.omega * (quad_x[qid] - self.origin_x);
                let rel_x = drv_x - u_x;
                let rel_y = drv_y - u_y;
                let rel_z = drv_z;
                let (fce_x, fce_y, fce_z) = fce_vec.compute_quad(vars, eid, qid, t);
                let tau = self.compute_tau(den, visc, rel_x, rel_y, rel_z, &jac_met[qid]);
                let coeff = -factor * quad_w[qid] * tau * jac_det[qid];
                for v in 0..num_node {
                    let rel_grad_v = rel_x * quad_gnx[qid][v] + rel_y * quad_gny[qid][v] + rel_z * quad_gnz[qid][v];
                    for j in 0..num_node {
                        let gnx_j = quad_gnx[qid][j];
                        let gny_j = quad_gny[qid][j];
                        let gnz_j = quad_gnz[qid][j];
                        let n_j = quad_n[qid][j];
                        let rel_grad_j = rel_x * gnx_j + rel_y * gny_j + rel_z * gnz_j;

                        // advection and pressure residual contributions (relative velocity)
                        axx_loc[v][j] += coeff * rel_grad_v * den * rel_grad_j;
                        ayy_loc[v][j] += coeff * rel_grad_v * den * rel_grad_j;
                        azz_loc[v][j] += coeff * rel_grad_v * den * rel_grad_j;
                        axp_loc[v][j] += coeff * rel_grad_v * gnx_j;
                        ayp_loc[v][j] += coeff * rel_grad_v * gny_j;
                        azp_loc[v][j] += coeff * rel_grad_v * gnz_j;

                        // Omega x v residual: rho * omega * (-v_y, v_x, 0)
                        axy_loc[v][j] += coeff * rel_grad_v * (-den * self.omega) * n_j;
                        ayx_loc[v][j] += coeff * rel_grad_v * (den * self.omega) * n_j;

                        // viscous residual: +div(tau_visc) on the PDE RHS
                        // -> add tau_supg * (v . grad(w), div(tau_visc)) to A
                        let divx_vx = (4.0 / 3.0) * mu_x * gnx_j + mu_y * gny_j + mu_z * gnz_j;
                        let divy_vx = mu_x * gny_j - (2.0 / 3.0) * mu_y * gnx_j;
                        let divz_vx = mu_x * gnz_j - (2.0 / 3.0) * mu_z * gnx_j;
                        let divx_vy = mu_y * gnx_j - (2.0 / 3.0) * mu_x * gny_j;
                        let divy_vy = mu_x * gnx_j + (4.0 / 3.0) * mu_y * gny_j + mu_z * gnz_j;
                        let divz_vy = mu_y * gnz_j - (2.0 / 3.0) * mu_z * gny_j;
                        let divx_vz = mu_z * gnx_j - (2.0 / 3.0) * mu_x * gnz_j;
                        let divy_vz = mu_z * gny_j - (2.0 / 3.0) * mu_y * gnz_j;
                        let divz_vz = mu_x * gnx_j + mu_y * gny_j + (4.0 / 3.0) * mu_z * gnz_j;
                        axx_loc[v][j] += -coeff * rel_grad_v * divx_vx;
                        axy_loc[v][j] += -coeff * rel_grad_v * divx_vy;
                        axz_loc[v][j] += -coeff * rel_grad_v * divx_vz;
                        ayx_loc[v][j] += -coeff * rel_grad_v * divy_vx;
                        ayy_loc[v][j] += -coeff * rel_grad_v * divy_vy;
                        ayz_loc[v][j] += -coeff * rel_grad_v * divy_vz;
                        azx_loc[v][j] += -coeff * rel_grad_v * divz_vx;
                        azy_loc[v][j] += -coeff * rel_grad_v * divz_vy;
                        azz_loc[v][j] += -coeff * rel_grad_v * divz_vz;
                    }
                    bx_loc[v] += coeff * rel_grad_v * fce_x;
                    by_loc[v] += coeff * rel_grad_v * fce_y;
                    bz_loc[v] += coeff * rel_grad_v * fce_z;
                }
            }

            // step 2: add to global matrix and vector

            // iterate over local matrix entries
            let node_id = &dom.elem_node_id[eid];
            for v in 0..num_node {
                // skip if dirichlet BC
                let nid_v = node_id[v];
                if unk_vec.node_dir[nid_v] {
                    continue;
                }

                // add to global matrix and vector
                for j in 0..num_node {
                    let nid_j = node_id[j];
                    self.add_a_vecdom(vars, a_triplet, self.unk_id, 0, nid_v, self.unk_id, 0, nid_j, axx_loc[v][j]);
                    self.add_a_vecdom(vars, a_triplet, self.unk_id, 0, nid_v, self.unk_id, 1, nid_j, axy_loc[v][j]);
                    self.add_a_vecdom(vars, a_triplet, self.unk_id, 0, nid_v, self.unk_id, 2, nid_j, axz_loc[v][j]);
                    self.add_a_vecdom(vars, a_triplet, self.unk_id, 1, nid_v, self.unk_id, 0, nid_j, ayx_loc[v][j]);
                    self.add_a_vecdom(vars, a_triplet, self.unk_id, 1, nid_v, self.unk_id, 1, nid_j, ayy_loc[v][j]);
                    self.add_a_vecdom(vars, a_triplet, self.unk_id, 1, nid_v, self.unk_id, 2, nid_j, ayz_loc[v][j]);
                    self.add_a_vecdom(vars, a_triplet, self.unk_id, 2, nid_v, self.unk_id, 0, nid_j, azx_loc[v][j]);
                    self.add_a_vecdom(vars, a_triplet, self.unk_id, 2, nid_v, self.unk_id, 1, nid_j, azy_loc[v][j]);
                    self.add_a_vecdom(vars, a_triplet, self.unk_id, 2, nid_v, self.unk_id, 2, nid_j, azz_loc[v][j]);
                    self.add_a_vecdom_scldom(vars, a_triplet, self.unk_id, 0, nid_v, self.pres_id, nid_j, axp_loc[v][j]);
                    self.add_a_vecdom_scldom(vars, a_triplet, self.unk_id, 1, nid_v, self.pres_id, nid_j, ayp_loc[v][j]);
                    self.add_a_vecdom_scldom(vars, a_triplet, self.unk_id, 2, nid_v, self.pres_id, nid_j, azp_loc[v][j]);
                }
                self.add_b_vecdom(vars, b_vec, self.unk_id, 0, nid_v, bx_loc[v]);
                self.add_b_vecdom(vars, b_vec, self.unk_id, 1, nid_v, by_loc[v]);
                self.add_b_vecdom(vars, b_vec, self.unk_id, 2, nid_v, bz_loc[v]);
            }
        }
    }
}
