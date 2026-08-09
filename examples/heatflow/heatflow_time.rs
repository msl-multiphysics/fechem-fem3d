use fechem_fem3d::*;
use std::fs::create_dir_all;

/// Steady Navier-Stokes flow, then transient heat with frozen velocity.
/// Run with: `cargo run --release --example heatflow_time`
///
/// Geometry:
/// Square domain in the xz plane with smaller tet elements near the walls and extruded in y.
///
/// Domains:
/// 0 - main domain (1.0 m x 0.2 m x 1.0 m)
///
/// Boundaries:
/// 0 - left boundary; -x (1.0 m x 0.2 m)
/// 1 - right boundary; +x (1.0 m x 0.2 m)
/// 2 - front boundary; -y (1.0 m x 1.0 m)
/// 3 - back boundary; +y (1.0 m x 1.0 m)
/// 4 - bottom boundary; -z (1.0 m x 0.2 m)
/// 5 - top boundary; +z (1.0 m x 0.2 m)
///
/// Momentum Transfer (steady)
///
/// Properties:
/// dom_0 - density (rho = 1000.0 kg m-3)
/// dom_0 - viscosity (mu = 0.001 Pa s)
/// dom_0 - body force (f = <0.0, 0.0, 0.0> N m-3)
///
/// Boundary conditions:
/// bnd_0 - no-slip (v = <0.0, 0.0, 0.0> m s-1)
/// bnd_1 - no-slip (v = <0.0, 0.0, 0.0> m s-1)
/// bnd_2 - no-slip (v = <0.0, 0.0, 0.0> m s-1)
/// bnd_3 - no-slip (v = <0.0, 0.0, 0.0> m s-1)
/// bnd_4 - no-slip (v = <0.0, 0.0, 0.0> m s-1)
/// bnd_5 - velocity (v = <4.0e-4, 0.0, 0.0> m s-1)
/// Zero reference pressure at arbitrary point
///
/// Heat Transfer (transient, frozen flow)
///
/// Properties:
/// dom_0 - volumetric heat capacity (rho * cp = 100.0 J m-3 K-1)
/// dom_0 - thermal conductivity (k = 0.1 W m-1 K-1)
/// dom_0 - heat source (Q = -100.0 W m-3)
///
/// Initial conditions:
/// dom_0 - temperature (T = 300.0 K)
///
/// Boundary conditions:
/// bnd_0 - temperature (T = 300 K)
/// bnd_1 - temperature (T = 300 K)
/// bnd_2 - temperature (T = 300 K)
/// bnd_3 - temperature (T = 300 K)
/// bnd_4 - temperature (T = 300 K)
/// bnd_5 - temperature (T = 400 K)
///
fn main() -> Result<(), FEChemError> {
    // output directory
    create_dir_all("examples/output_heatflow_time").unwrap();

    // mesh and variables
    let mut vars = Variables::new("examples/gmsh/gmsh_lid.msh".to_string())?;

    // geometry
    let dom = vars.add_dom(0)?;
    let bnd_l = vars.add_bnd(dom, 0)?;  // left
    let bnd_r = vars.add_bnd(dom, 1)?;  // right
    let bnd_f = vars.add_bnd(dom, 2)?;  // front
    let bnd_k = vars.add_bnd(dom, 3)?;  // back
    let bnd_b = vars.add_bnd(dom, 4)?;  // bottom
    let bnd_t = vars.add_bnd(dom, 5)?;  // top

    // momentum transfer

    // unknown domain vectors / scalars
    let vel = vars.add_vecdom_unk(dom, 0.0, 0.0, 0.0, "examples/output_heatflow_time/vel.vtu".to_string())?;
    let pres = vars.add_scldom_unk(dom, 0.0, "examples/output_heatflow_time/pres.vtu".to_string())?;

    // constant domain properties
    let den = vars.add_scldom_con(dom, 1000.0, "".to_string())?;
    let visc = vars.add_scldom_con(dom, 0.001, "".to_string())?;
    let fce = vars.add_vecdom_con(dom, 0.0, 0.0, 0.0, "".to_string())?;

    // constant boundary velocities
    let vel_l = vars.add_vecbnd_con(bnd_l, 0.0, 0.0, 0.0, "".to_string())?;
    let vel_r = vars.add_vecbnd_con(bnd_r, 0.0, 0.0, 0.0, "".to_string())?;
    let vel_f = vars.add_vecbnd_con(bnd_f, 0.0, 0.0, 0.0, "".to_string())?;
    let vel_k = vars.add_vecbnd_con(bnd_k, 0.0, 0.0, 0.0, "".to_string())?;
    let vel_b = vars.add_vecbnd_con(bnd_b, 0.0, 0.0, 0.0, "".to_string())?;
    let vel_t = vars.add_vecbnd_con(bnd_t, 4.0e-4, 0.0, 0.0, "".to_string())?;

    // steady-state momentum transfer solver
    let mut flow = SteadyFlow::new();
    flow.add_flow_dom(dom, vel, pres, den, visc, fce);
    flow.add_vel_bnd(bnd_l, vel_l);
    flow.add_vel_bnd(bnd_r, vel_r);
    flow.add_vel_bnd(bnd_f, vel_f);
    flow.add_vel_bnd(bnd_k, vel_k);
    flow.add_vel_bnd(bnd_b, vel_b);
    flow.add_vel_bnd(bnd_t, vel_t);
    flow.set_pres_ref(dom, 0, 0.0);

    let linsolve_flow = SolverLu::new(1)?;
    flow.solve(&mut vars, Box::new(linsolve_flow), 20, 1e-3, 1.0)?;

    // demote velocity and pressure to prescribed nodal fields
    // (required before the transient scalar solve so they are not treated as DOFs)
    vars.set_vecdom(vel)?;
    vars.set_scldom(pres)?;

    // heat transfer

    // unknown domain scalars
    let temp = vars.add_scldom_unk(dom, 300.0, "examples/output_heatflow_time/temp.vtu".to_string())?;

    // constant domain scalars
    let vlcp = vars.add_scldom_con(dom, 1000.0 * 0.1, "".to_string())?;
    let cond = vars.add_scldom_con(dom, 0.1, "".to_string())?;
    // heat production is multiplied by the temperature; heat source adds the source directly
    // use heat source by default; use heat production (or both) if heat source does not converge
    let hprd = vars.add_scldom_con(dom, 0.0, "".to_string())?;  // heat production (s * T; positive if source; negative if sink)
    let hsrc = vars.add_scldom_con(dom, -100.0, "".to_string())?;  // heat source (Q; positive if source; negative if sink)

    // constant boundary scalars
    let temp_l = vars.add_sclbnd_con(bnd_l, 300.0, "".to_string())?;
    let temp_r = vars.add_sclbnd_con(bnd_r, 300.0, "".to_string())?;
    let temp_f = vars.add_sclbnd_con(bnd_f, 300.0, "".to_string())?;
    let temp_k = vars.add_sclbnd_con(bnd_k, 300.0, "".to_string())?;
    let temp_b = vars.add_sclbnd_con(bnd_b, 300.0, "".to_string())?;
    let temp_t = vars.add_sclbnd_con(bnd_t, 400.0, "".to_string())?;

    // transient heat transfer with frozen velocity advection
    // set_flow_dom - register prescribed velocity for advection (not solved)
    let mut heat = TransientHeat::new();
    heat.add_heat_dom(dom, temp, vlcp, cond, hprd, hsrc);
    heat.set_flow_dom(dom, vel);
    heat.add_temp_bnd(bnd_l, temp_l);
    heat.add_temp_bnd(bnd_r, temp_r);
    heat.add_temp_bnd(bnd_f, temp_f);
    heat.add_temp_bnd(bnd_k, temp_k);
    heat.add_temp_bnd(bnd_b, temp_b);
    heat.add_temp_bnd(bnd_t, temp_t);

    // arguments: dt, num_ts, num_ts_write, max_iter, tol, damping_factor
    let linsolve_heat = SolverLu::new(1)?;
    heat.solve(&mut vars, Box::new(linsolve_heat), 0.1, 50, 5, 10, 1e-3, 1.0)?;

    Ok(())
}
