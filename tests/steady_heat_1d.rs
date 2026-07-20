use fechem_fem3d::*;

/// 1D steady conduction through a slab: T(0)=300, T(1)=400, k=1, Q=0.
/// Analytical solution: T(x) = 300 + 100*x.
#[test]
fn steady_heat_1d_analytical() {
    let mut vars = Variables::new_from_bounds(0.0, 0.0, 0.0, 1.0, 0.1, 0.1, 10, 2, 2).unwrap();

    let dom = vars.add_dom(0).unwrap();
    let bnd_xm = vars.add_bnd(dom, 0).unwrap();
    let bnd_xp = vars.add_bnd(dom, 1).unwrap();

    let temp = vars.add_scldom_unk(dom, 0.0, "".to_string()).unwrap();
    let cond = vars.add_scldom_con(dom, 1.0, "".to_string()).unwrap();
    let hsrc = vars.add_scldom_con(dom, 0.0, "".to_string()).unwrap();

    let temp_xm = vars.add_sclbnd_con(bnd_xm, 300.0, "".to_string()).unwrap();
    let temp_xp = vars.add_sclbnd_con(bnd_xp, 400.0, "".to_string()).unwrap();

    let mut phys = SteadyHeat::new();
    phys.add_heat_dom(dom, temp, cond, hsrc);
    phys.add_temp_bnd(bnd_xm, temp_xm);
    phys.add_temp_bnd(bnd_xp, temp_xp);

    let linsolve = SolverLu::new(1).unwrap();
    phys.solve(&mut vars, Box::new(linsolve), 10, 1e-6, 1.0).unwrap();

    // check center node on x = 0.5 line (mid x index)
    let dom_ref = &vars.dom[dom];
    let scl = &vars.scl_dom[temp];
    let mut mid_nid = 0usize;
    let mut best = f64::MAX;
    for nid in 0..dom_ref.num_node {
        let dx = (dom_ref.node_x[nid] - 0.5).abs();
        if dx < best {
            best = dx;
            mid_nid = nid;
        }
    }
    let t_num = scl.node_value[mid_nid];
    let t_exact = 350.0;
    assert!((t_num - t_exact).abs() < 1e-2, "T at x≈0.5: got {t_num}, expected {t_exact}");
}
