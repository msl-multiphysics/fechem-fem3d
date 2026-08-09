use fechem_fem3d::*;
use std::fs::create_dir_all;

/// Steady-state heat and momentum transfer with lid-driven cavity flow.
/// Run with: `cargo run --release --example heatflow_lid`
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
/// Heat Transfer
/// 
/// Properties:
/// dom_0 - density (rho = 1000.0 kg m-3)
/// dom_0 - heat capacity (cp = 0.1 J kg^-1 K^-1)
/// dom_0 - thermal conductivity (k = 0.1 W m-1 K-1)
/// dom_0 - heat source (Q = -100.0 W m-3)
/// 
/// Boundary conditions:
/// bnd_0 - temperature (T = 300 K)
/// bnd_1 - temperature (T = 300 K)
/// bnd_2 - temperature (T = 300 K)
/// bnd_3 - temperature (T = 300 K)
/// bnd_4 - temperature (T = 300 K)
/// bnd_5 - temperature (T = 400 K)
/// 
/// Momentum Transfer
/// 
/// Properties:
/// dom_0 - density (same as in heat transfer)
/// dom_0 - viscosity (mu = 0.001 Pa s)
/// dom_0 - body force (f = <0.0, 0.0, 0.0> N m-3)
///
/// Boundary conditions:
/// bnd_0 - no-slip (v = <0.0, 0.0, 0.0> m s-1)
/// bnd_1 - no-slip (v = <0.0, 0.0, 0.0> m s-1)
/// bnd_2 - no-slip (v = <0.0, 0.0, 0.0> m s-1)
/// bnd_3 - no-slip (v = <0.0, 0.0, 0.0> m s-1)
/// bnd_4 - no-slip (v = <0.0, 0.0, 0.0> m s-1)
/// bnd_5 - velocity (v = <0.01, 0.0, 0.0> m s-1)
/// Zero reference pressure at arbitrary point
///
fn main() -> Result<(), FEChemError> {
    // output directory
    create_dir_all("examples/output_heatflow_lid").unwrap();

    // mesh and variables
    // new - import mesh from gmsh file
    // arguments: input_file
    let mut vars = Variables::new("examples/gmsh/gmsh_lid.msh".to_string())?;

    // geometry
    // gmsh counts 2D and 3D physical groups from 1
    // subtract 1 to get FEChem domain and boundary indices
    let dom = vars.add_dom(0)?;
    let bnd_l = vars.add_bnd(dom, 0)?;  // left
    let bnd_r = vars.add_bnd(dom, 1)?;  // right
    let bnd_f = vars.add_bnd(dom, 2)?;  // front
    let bnd_k = vars.add_bnd(dom, 3)?;  // back
    let bnd_b = vars.add_bnd(dom, 4)?;  // bottom
    let bnd_t = vars.add_bnd(dom, 5)?;  // top

    // heat transfer

    // unknown domain scalars
    // arguments: domain, initial_value, output_file
    // initial_value - initial guess for steady-state problems; initial_value for transient problems
    // output_file - can be .csv or .vtu; if empty string, no file is written
    let temp = vars.add_scldom_unk(dom, 0.0, "examples/output_heatflow_lid/temp.vtu".to_string())?;

    // constant domain scalars
    // arguments: domain, value, output_file
    let vlcp = vars.add_scldom_con(dom, 1000.0 * 0.1, "".to_string())?;  // volumetric heat capacity (rho * cp)
    let cond = vars.add_scldom_con(dom, 0.1, "".to_string())?;  // thermal conductivity
    // heat production is multiplied by the temperature; heat source adds the source directly
    // use heat source by default; use heat production (or both) if heat source does not converge
    let hprd = vars.add_scldom_con(dom, 0.0, "".to_string())?;  // heat production (s * T; positive if source; negative if sink)
    let hsrc = vars.add_scldom_con(dom, -100.0, "".to_string())?;  // heat source (Q; positive if source; negative if sink)

    // constant boundary scalars
    // arguments: boundary, value, output_file
    let temp_l = vars.add_sclbnd_con(bnd_l, 300.0, "".to_string())?;  // temperature
    let temp_r = vars.add_sclbnd_con(bnd_r, 300.0, "".to_string())?;  // temperature
    let temp_f = vars.add_sclbnd_con(bnd_f, 300.0, "".to_string())?;  // temperature
    let temp_k = vars.add_sclbnd_con(bnd_k, 300.0, "".to_string())?;  // temperature
    let temp_b = vars.add_sclbnd_con(bnd_b, 300.0, "".to_string())?;  // temperature
    let temp_t = vars.add_sclbnd_con(bnd_t, 400.0, "".to_string())?;  // temperature

    // momentum transfer

    // unknown domain vectors
    // arguments: domain, initial_value_x, initial_value_y, initial_value_z, output_file
    // initial_value - initial guess for steady-state problems; initial_value for transient problems
    // output_file - can be .csv or .vtu; if empty string, no file is written
    let vel = vars.add_vecdom_unk(dom, 0.0, 0.0, 0.0, "examples/output_heatflow_lid/vel.vtu".to_string())?;

    // unknown domain scalars
    let pres = vars.add_scldom_unk(dom, 0.0, "examples/output_heatflow_lid/pres.vtu".to_string())?;

    // constant domain scalars
    let den = vars.add_scldom_con(dom, 1000.0, "".to_string())?;  // density
    let visc = vars.add_scldom_con(dom, 0.001, "".to_string())?;  // viscosity

    // constant domain vectors
    // arguments: domain, value_x, value_y, value_z, output_file
    let fce = vars.add_vecdom_con(dom, 0.0, 0.0, 0.0, "".to_string())?;  // body force (den * g; not acceleration g)

    // constant boundary vectors
    // arguments: boundary, value_x, value_y, value_z, output_file
    let vel_l = vars.add_vecbnd_con(bnd_l, 0.0, 0.0, 0.0, "".to_string())?;  // velocity
    let vel_r = vars.add_vecbnd_con(bnd_r, 0.0, 0.0, 0.0, "".to_string())?;  // velocity
    let vel_f = vars.add_vecbnd_con(bnd_f, 0.0, 0.0, 0.0, "".to_string())?;  // velocity
    let vel_k = vars.add_vecbnd_con(bnd_k, 0.0, 0.0, 0.0, "".to_string())?;  // velocity
    let vel_b = vars.add_vecbnd_con(bnd_b, 0.0, 0.0, 0.0, "".to_string())?;  // velocity
    let vel_t = vars.add_vecbnd_con(bnd_t, 0.01, 0.0, 0.0, "".to_string())?;  // velocity

    // steady-state heat-momentum transfer solver
    // add_heat_dom - register domain with heat transfer
    // add_temp_bnd - register boundary with temperature
    // add_flow_dom - register domain with momentum transfer
    // add_vel_bnd - register boundary with velocity
    // set_pres_ref - set reference pressure at a point
    let mut phys = SteadyHeatFlow::new();
    phys.add_heat_dom(dom, temp, vlcp, cond, hprd, hsrc);  // arguments: domain, T, rho*cp, k, s, Q
    phys.add_temp_bnd(bnd_l, temp_l);  // arguments: boundary, T
    phys.add_temp_bnd(bnd_r, temp_r);  // arguments: boundary, T
    phys.add_temp_bnd(bnd_f, temp_f);  // arguments: boundary, T
    phys.add_temp_bnd(bnd_k, temp_k);  // arguments: boundary, T
    phys.add_temp_bnd(bnd_b, temp_b);  // arguments: boundary, T
    phys.add_temp_bnd(bnd_t, temp_t);  // arguments: boundary, T
    phys.add_flow_dom(dom, vel, pres, den, visc, fce);  // arguments: domain, v, p, rho, mu, f
    phys.add_vel_bnd(bnd_l, vel_l);  // arguments: boundary, v
    phys.add_vel_bnd(bnd_r, vel_r);  // arguments: boundary, v
    phys.add_vel_bnd(bnd_f, vel_f);  // arguments: boundary, v
    phys.add_vel_bnd(bnd_k, vel_k);  // arguments: boundary, v
    phys.add_vel_bnd(bnd_b, vel_b);  // arguments: boundary, v
    phys.add_vel_bnd(bnd_t, vel_t);  // arguments: boundary, v
    phys.set_pres_ref(dom, 0, 0.0);  // arguments: domain, point_index, p

    // physics solver
    // arguments: max_iter, tol, damping_factor
    // damping_factor - between 0.0 and 1.0; lower for stability and higher for speed (if linear or nearly linear)
    // for multiphysics problems, use a tolerance small enough to converge the results
    let linsolve = SolverLu::new(1)?;
    phys.solve(&mut vars, Box::new(linsolve), 50, 1e-5, 0.5)?;

    Ok(())
}
