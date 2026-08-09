use fechem_fem3d::*;
use std::fs::create_dir_all;

/// Steady-state heat equation.
/// Run with: `cargo run --release --example heat_gmsh`
///
/// Geometry:
/// Cubic domain with uniformly sized tet elements.
///
/// Domains:
/// 0 - main domain (1.0 m x 1.0 m x 1.0 m)
/// 
/// Boundaries:
/// 0 - left boundary; -x (1.0 m x 1.0 m)
/// 1 - right boundary; +x (1.0 m x 1.0 m)
/// 2 - front boundary; -y (1.0 m x 1.0 m)
/// 3 - back boundary; +y (1.0 m x 1.0 m)
/// 4 - bottom boundary; -z (1.0 m x 1.0 m)
/// 5 - top boundary; +z (1.0 m x 1.0 m)
///
/// Properties:
/// dom_0 - thermal conductivity (k = 1.0 W m-1 K-1)
/// dom_0 - heat source (Q = -500.0 W m-3)
///
/// Boundary conditions:
/// bnd_0 - outward flux (q = 50.0 W m-2)
/// bnd_1 - temperature (T = 300 K)
/// bnd_2 - inward flux (q = -50.0 W m-2)
/// bnd_3 - temperature (T = 300 K)
/// bnd_4 - no flux (q = 0.0 W m-2)
/// bnd_5 - temperature (T = 400 K)
///
fn main() -> Result<(), FEChemError> {
    // output directory
    create_dir_all("examples/output_heat_gmsh").unwrap();

    // mesh and variables
    // new - import mesh from gmsh file
    // arguments: input_file
    let mut vars = Variables::new("examples/gmsh/gmsh_uniform.msh".to_string())?;

    // geometry
    // gmsh counts 2D and 3D physical groups from 1
    // subtract 1 to get FEChem domain and boundary indices
    let dom = vars.add_dom(0)?;
    let bnd_l = vars.add_bnd(dom, 0)?;
    let bnd_r = vars.add_bnd(dom, 1)?;
    let bnd_f = vars.add_bnd(dom, 2)?;
    let bnd_k = vars.add_bnd(dom, 3)?;
    let bnd_b = vars.add_bnd(dom, 4)?;
    let bnd_t = vars.add_bnd(dom, 5)?;

    // unknown domain scalars
    // arguments: domain, initial_value, output_file
    // initial_value - initial guess for steady-state problems; initial_value for transient problems
    // output_file - can be .csv or .vtu; if empty string, no file is written
    let temp = vars.add_scldom_unk(dom, 0.0, "examples/output_heat_gmsh/temp.vtu".to_string())?;
    
    // constant domain scalars
    // arguments: domain, value, output_file
    let cond = vars.add_scldom_con(dom, 1.0, "".to_string())?;  // thermal conductivity
    // heat production is multiplied by the temperature; heat source adds the source directly
    // use heat source by default; use heat production (or both) if heat source does not converge
    let hprd = vars.add_scldom_con(dom, 0.0, "".to_string())?;  // heat production (s * T; positive if source; negative if sink)
    let hsrc = vars.add_scldom_con(dom, -500.0, "".to_string())?;  // heat source (Q; positive if source; negative if sink)

    // constant boundary scalars
    // arguments: boundary, value, output_file
    let hflx_l = vars.add_sclbnd_con(bnd_l, 50.0, "".to_string())?;  // heat flux (positive if outward; negative if inward)
    let temp_r = vars.add_sclbnd_con(bnd_r, 300.0, "".to_string())?;  // temperature
    let hflx_f = vars.add_sclbnd_con(bnd_f, -50.0, "".to_string())?;  // heat flux (positive if outward; negative if inward)
    let temp_k = vars.add_sclbnd_con(bnd_k, 300.0, "".to_string())?;  // temperature
    let hflx_b = vars.add_sclbnd_con(bnd_b, 0.0, "".to_string())?;  // heat flux
    let temp_t = vars.add_sclbnd_con(bnd_t, 400.0, "".to_string())?;  // temperature

    // steady-state heat transfer solver
    // add_heat_dom - register domain with heat transfer
    // add_hflx_bnd - register boundary with heat flux
    // add_temp_bnd - register boundary with temperature
    let mut phys = SteadyHeat::new();
    phys.add_heat_dom(dom, temp, cond, hprd, hsrc);  // arguments: domain, T, k, s, Q
    phys.add_hflx_bnd(bnd_l, hflx_l);  // arguments: boundary, q
    phys.add_temp_bnd(bnd_r, temp_r);  // arguments: boundary, T
    phys.add_hflx_bnd(bnd_f, hflx_f);  // arguments: boundary, q
    phys.add_temp_bnd(bnd_k, temp_k);  // arguments: boundary, T
    phys.add_hflx_bnd(bnd_b, hflx_b);  // arguments: boundary, q
    phys.add_temp_bnd(bnd_t, temp_t);  // arguments: boundary, T

    let linsolve = SolverLu::new(1)?;
    phys.solve(&mut vars, Box::new(linsolve), 10, 1e-3, 1.0)?;

    Ok(())
}
