use crate::base::error::FEChemError;
use crate::base::geom_bnd::Boundary;
use crate::base::geom_dom::Domain;
use crate::base::itg_bnd::IntegralBoundary;
use crate::base::itg_dom::IntegralDomain;
use crate::base::vars::Variables;
use crate::base::write_csv::write_vecdom_csv;
use crate::base::write_vtu::write_vecdom_vtu;
use faer::Col;

pub enum VectorDomainType {
    Constant {
        value_x: f64,
        value_y: f64,
        value_z: f64,
    },
    Function {
        func: Box<dyn Fn(f64, &[f64]) -> (f64, f64, f64) + Send + Sync>,  // function of unknown scalars only
        scldom_ids: Vec<usize>,
    },
    FunctionExtend {
        // t, [x, y, z], &[scl], &[[vec_x, vec_y, vec_z]], &[[scl_gx, scl_gy, scl_gz]], &[[vec_xgx, vec_xgy, vec_xgz], [vec_ygx, vec_ygy, vec_ygz], [vec_zgx, vec_zgy, vec_zgz]] -> (value_x, value_y, value_z)
        func: Box<dyn Fn(f64, [f64; 3], &[f64], &[[f64; 3]], &[[f64; 3]], &[[&[[f64; 3]]; 3]]) -> (f64, f64, f64) + Send + Sync>,
        scldom_ids: Vec<usize>,
        vecdom_ids: Vec<usize>,
    },
    Unknown {
        start: usize,
    },
    Prescribed, // nodal values fixed; not part of the global DOF system
}

impl Default for VectorDomainType {
    fn default() -> VectorDomainType {
        VectorDomainType::Constant { value_x: 0.0, value_y: 0.0, value_z: 0.0 }
    }
}

#[derive(Default)]
pub struct VectorDomain {
    // ids
    pub vecdom_id: usize,
    pub dom_id: usize, // domain this vector is attached to

    // values
    pub vec_type: VectorDomainType,
    pub node_dir: Vec<bool>,          // [nid] -> true if dirichlet BC is applied
    pub node_cont: Vec<bool>,         // [nid] -> true if continuity slave
    pub node_cont_vec: Vec<usize>,    // [nid] -> master vec_dom id (self if not slave)
    pub node_cont_nid: Vec<usize>,    // [nid] -> master local nid (self if not slave)
    pub node_value_x: Vec<f64>,       // [nid] -> x values at nodes
    pub node_value_y: Vec<f64>,       // [nid] -> y values at nodes
    pub node_value_z: Vec<f64>,       // [nid] -> z values at nodes
    pub node_value_prev_x: Vec<f64>,  // [nid] -> x values at previous time step
    pub node_value_prev_y: Vec<f64>,  // [nid] -> y values at previous time step
    pub node_value_prev_z: Vec<f64>,  // [nid] -> z values at previous time step

    // output file
    pub file_name: String, // path to file without extension
    pub file_type: String, // leave empty if no output
}

impl VectorDomain {
    fn init_cont(&mut self, num_node: usize) {
        self.node_cont = vec![false; num_node];
        self.node_cont_vec = vec![self.vecdom_id; num_node];
        self.node_cont_nid = (0..num_node).collect();
    }

    pub fn clear_cont(&mut self) {
        for nid in 0..self.node_cont.len() {
            self.node_cont[nid] = false;
            self.node_cont_vec[nid] = self.vecdom_id;
            self.node_cont_nid[nid] = nid;
        }
    }

    pub fn new_from_constant(vecdom_id: usize, dom: &Domain, value_const_x: f64, value_const_y: f64, value_const_z: f64, file_path: String) -> Result<VectorDomain, FEChemError> {
        // create struct
        let mut vecdom = VectorDomain::default();
        vecdom.vecdom_id = vecdom_id;
        vecdom.dom_id = dom.dom_id;

        // set values
        vecdom.vec_type = VectorDomainType::Constant { value_x: value_const_x, value_y: value_const_y, value_z: value_const_z };
        vecdom.node_dir = vec![false; dom.num_node];
        vecdom.init_cont(dom.num_node);
        vecdom.node_value_x = vec![value_const_x; dom.num_node];
        vecdom.node_value_y = vec![value_const_y; dom.num_node];
        vecdom.node_value_z = vec![value_const_z; dom.num_node];
        vecdom.node_value_prev_x = vec![value_const_x; dom.num_node];
        vecdom.node_value_prev_y = vec![value_const_y; dom.num_node];
        vecdom.node_value_prev_z = vec![value_const_z; dom.num_node];

        // set outputs if file path is not empty
        if file_path == "" {
            vecdom.file_name = String::new();
            vecdom.file_type = String::new();
        } else {
            let parts: Vec<&str> = file_path.split('.').collect();
            if parts.len() < 2 {
                return Err(FEChemError::InvalidOutputPath {
                    caller: "VectorDomain::new_from_constant".to_string(),
                    file_path,
                });
            }
            vecdom.file_name = parts[0..parts.len() - 1].join(".");
            vecdom.file_type = parts[parts.len() - 1].to_string();
        }

        // result
        Ok(vecdom)
    }

    pub fn new_from_function(vecdom_id: usize, dom: &Domain, value_func: Box<dyn Fn(f64, &[f64]) -> (f64, f64, f64) + Send + Sync>, scldom_ids: Vec<usize>, file_path: String) -> Result<VectorDomain, FEChemError> {
        // create struct
        let mut vecdom = VectorDomain::default();
        vecdom.vecdom_id = vecdom_id;
        vecdom.dom_id = dom.dom_id;

        // non-constant properties are evaluated at quadrature points
        // these will be updated only when writing
        vecdom.vec_type = VectorDomainType::Function {
            func: value_func,
            scldom_ids: scldom_ids,
        };
        vecdom.node_dir = vec![false; dom.num_node];
        vecdom.init_cont(dom.num_node);
        vecdom.node_value_x = vec![0.0; dom.num_node];
        vecdom.node_value_y = vec![0.0; dom.num_node];
        vecdom.node_value_z = vec![0.0; dom.num_node];
        vecdom.node_value_prev_x = vec![0.0; dom.num_node];
        vecdom.node_value_prev_y = vec![0.0; dom.num_node];
        vecdom.node_value_prev_z = vec![0.0; dom.num_node];

        // set outputs if file path is not empty
        if file_path == "" {
            vecdom.file_name = String::new();
            vecdom.file_type = String::new();
        } else {
            let parts: Vec<&str> = file_path.split('.').collect();
            if parts.len() < 2 {
                return Err(FEChemError::InvalidOutputPath {
                    caller: "VectorDomain::new_from_function".to_string(),
                    file_path,
                });
            }
            vecdom.file_name = parts[0..parts.len() - 1].join(".");
            vecdom.file_type = parts[parts.len() - 1].to_string();
        }

        // result
        Ok(vecdom)
    }

    pub fn new_from_funcext(vecdom_id: usize, dom: &Domain, value_func: Box<dyn Fn(f64, [f64; 3], &[f64], &[[f64; 3]], &[[f64; 3]], &[[&[[f64; 3]]; 3]]) -> (f64, f64, f64) + Send + Sync>, scldom_ids: Vec<usize>, vecdom_ids: Vec<usize>, file_path: String) -> Result<VectorDomain, FEChemError> {
        // create struct
        let mut vecdom = VectorDomain::default();
        vecdom.vecdom_id = vecdom_id;
        vecdom.dom_id = dom.dom_id;

        // non-constant properties are evaluated at quadrature points
        // these will be updated only when writing
        vecdom.vec_type = VectorDomainType::FunctionExtend {
            func: value_func,
            scldom_ids: scldom_ids,
            vecdom_ids: vecdom_ids,
        };
        vecdom.node_dir = vec![false; dom.num_node];
        vecdom.init_cont(dom.num_node);
        vecdom.node_value_x = vec![0.0; dom.num_node];
        vecdom.node_value_y = vec![0.0; dom.num_node];
        vecdom.node_value_z = vec![0.0; dom.num_node];
        vecdom.node_value_prev_x = vec![0.0; dom.num_node];
        vecdom.node_value_prev_y = vec![0.0; dom.num_node];
        vecdom.node_value_prev_z = vec![0.0; dom.num_node];

        // set outputs if file path is not empty
        if file_path == "" {
            vecdom.file_name = String::new();
            vecdom.file_type = String::new();
        } else {
            let parts: Vec<&str> = file_path.split('.').collect();
            if parts.len() < 2 {
                return Err(FEChemError::InvalidOutputPath {
                    caller: "VectorDomain::new_from_funcext".to_string(),
                    file_path,
                });
            }
            vecdom.file_name = parts[0..parts.len() - 1].join(".");
            vecdom.file_type = parts[parts.len() - 1].to_string();
        }

        // result
        Ok(vecdom)
    }

    pub fn new_from_unknown(vecdom_id: usize, dom: &Domain, value_init_x: f64, value_init_y: f64, value_init_z: f64, file_path: String) -> Result<VectorDomain, FEChemError> {
        // create struct
        let mut vecdom = VectorDomain::default();
        vecdom.vecdom_id = vecdom_id;
        vecdom.dom_id = dom.dom_id;

        // set values
        vecdom.vec_type = VectorDomainType::Unknown { start: 0 };
        vecdom.node_dir = vec![false; dom.num_node];
        vecdom.init_cont(dom.num_node);
        vecdom.node_value_x = vec![value_init_x; dom.num_node];
        vecdom.node_value_y = vec![value_init_y; dom.num_node];
        vecdom.node_value_z = vec![value_init_z; dom.num_node];
        vecdom.node_value_prev_x = vec![value_init_x; dom.num_node];
        vecdom.node_value_prev_y = vec![value_init_y; dom.num_node];
        vecdom.node_value_prev_z = vec![value_init_z; dom.num_node];

        // set outputs if file path is not empty
        if file_path == "" {
            vecdom.file_name = String::new();
            vecdom.file_type = String::new();
        } else {
            let parts: Vec<&str> = file_path.split('.').collect();
            if parts.len() < 2 {
                return Err(FEChemError::InvalidOutputPath {
                    caller: "VectorDomain::new_from_unknown".to_string(),
                    file_path,
                });
            }
            vecdom.file_name = parts[0..parts.len() - 1].join(".");
            vecdom.file_type = parts[parts.len() - 1].to_string();
        }

        // result
        Ok(vecdom)
    }

    pub fn write(&self, dom: &Domain, ts: usize) -> Result<(), FEChemError> {
        // TODO: update if function type

        // write depending on file type
        match self.file_type.as_str() {
            "csv" => write_vecdom_csv(&dom, &self, ts)?,
            "vtu" => write_vecdom_vtu(&dom, &self, ts)?,
            "" => (), // do nothing if file type is empty
            _ => {
                return Err(FEChemError::UnsupportedFileFormat {
                    caller: "VectorDomain::write".to_string(),
                    type_need: "csv or vtu".to_string(),
                    type_got: self.file_type.clone(),
                });
            }
        }

        // placeholder
        Ok(())
    }

    pub fn compute_quad(&self, vars: &Variables, eid: usize, qid: usize, t: f64) -> (f64, f64, f64) {
        // evaluate based on type
        match &self.vec_type {
            VectorDomainType::Constant { value_x, value_y, value_z } => {
                return (*value_x, *value_y, *value_z);
            }
            VectorDomainType::Unknown { .. } | VectorDomainType::Prescribed => {
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];
                return self.compute_quad_unknown_domain(dom, itgdom, eid, qid);
            }
            VectorDomainType::Function { func, scldom_ids } => {
                // get domain
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];

                // get scalar values
                let mut val = Vec::new();
                for &scldom_id in scldom_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    let val_sub = scldom_sub.compute_quad_unknown_domain(dom, itgdom, eid, qid);
                    val.push(val_sub);
                }

                // evaluate function
                return func(t, &val);
            }
            VectorDomainType::FunctionExtend { func, scldom_ids, vecdom_ids } => {
                // get domain
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];

                // quadrature point coordinates
                let xyz = [itgdom.quad_x[eid][qid], itgdom.quad_y[eid][qid], itgdom.quad_z[eid][qid]];

                // vector values and gradients
                let mut vec_val = Vec::new();
                let mut vec_grad_arr = Vec::new();
                let mut vec_grad_ref = Vec::new();
                for &vecdom_id in vecdom_ids {
                    let vecdom = &vars.vec_dom[vecdom_id];
                    let (vec_x, vec_y, vec_z) = vecdom.compute_quad_unknown_domain(dom, itgdom, eid, qid);
                    vec_val.push([vec_x, vec_y, vec_z]);
                    let grad = vecdom.compute_quad_grad_unknown_domain(dom, itgdom, eid, qid);
                    vec_grad_arr.push(grad);
                }
                for grad in &vec_grad_arr {
                    let grad_x: &[[f64; 3]] = std::slice::from_ref(&grad[0]);
                    let grad_y: &[[f64; 3]] = std::slice::from_ref(&grad[1]);
                    let grad_z: &[[f64; 3]] = std::slice::from_ref(&grad[2]);
                    vec_grad_ref.push([grad_x, grad_y, grad_z]);
                }

                // get scalar values and gradients
                let mut val = Vec::new();
                let mut scl_grad = Vec::new();
                for &scldom_id in scldom_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    let val_sub = scldom_sub.compute_quad_unknown_domain(dom, itgdom, eid, qid);
                    val.push(val_sub);
                    let grad_sub = scldom_sub.compute_quad_grad_unknown_domain(dom, itgdom, eid, qid);
                    scl_grad.push(grad_sub);
                }

                // evaluate function
                return func(t, xyz, &val, &vec_val, &scl_grad, &vec_grad_ref);
            }
        }
    }

    pub fn compute_quad_unknown_domain(&self, dom: &Domain, itgdom: &IntegralDomain, eid: usize, qid: usize) -> (f64, f64, f64) {
        let num_node = dom.elem_node[eid];
        let mut val_x = 0.0;
        let mut val_y = 0.0;
        let mut val_z = 0.0;
        for v in 0..num_node {
            let nid = dom.elem_node_id[eid][v];
            val_x += itgdom.quad_n[eid][qid][v] * self.node_value_x[nid];
            val_y += itgdom.quad_n[eid][qid][v] * self.node_value_y[nid];
            val_z += itgdom.quad_n[eid][qid][v] * self.node_value_z[nid];
        }
        return (val_x, val_y, val_z);
    }

    pub fn compute_quad_grad_unknown_domain(&self, dom: &Domain, itgdom: &IntegralDomain, eid: usize, qid: usize) -> [[f64; 3]; 3] {
        let num_node = dom.elem_node[eid];
        let mut grad_x = [0.0, 0.0, 0.0];
        let mut grad_y = [0.0, 0.0, 0.0];
        let mut grad_z = [0.0, 0.0, 0.0];
        for v in 0..num_node {
            let nid = dom.elem_node_id[eid][v];
            let gnx = itgdom.quad_gnx[eid][qid][v];
            let gny = itgdom.quad_gny[eid][qid][v];
            let gnz = itgdom.quad_gnz[eid][qid][v];
            grad_x[0] += gnx * self.node_value_x[nid];
            grad_x[1] += gny * self.node_value_x[nid];
            grad_x[2] += gnz * self.node_value_x[nid];
            grad_y[0] += gnx * self.node_value_y[nid];
            grad_y[1] += gny * self.node_value_y[nid];
            grad_y[2] += gnz * self.node_value_y[nid];
            grad_z[0] += gnx * self.node_value_z[nid];
            grad_z[1] += gny * self.node_value_z[nid];
            grad_z[2] += gnz * self.node_value_z[nid];
        }
        [grad_x, grad_y, grad_z]
    }

    pub fn compute_quad_grad(&self, vars: &Variables, eid: usize, qid: usize, t: f64) -> [[f64; 3]; 3] {
        // gradient of a vector property at a quadrature point
        // constants have zero gradient; unknowns use nodal interpolation;
        // functions use the P1 interpolant of nodal property values
        match &self.vec_type {
            VectorDomainType::Constant { .. } => {
                [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
            }
            VectorDomainType::Unknown { .. } | VectorDomainType::Prescribed => {
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];
                self.compute_quad_grad_unknown_domain(dom, itgdom, eid, qid)
            }
            VectorDomainType::Function { func, scldom_ids } => {
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];
                let num_node = dom.elem_node[eid];
                let mut grad_x = [0.0, 0.0, 0.0];
                let mut grad_y = [0.0, 0.0, 0.0];
                let mut grad_z = [0.0, 0.0, 0.0];
                for v in 0..num_node {
                    let nid = dom.elem_node_id[eid][v];
                    let mut val = Vec::new();
                    for &scldom_id in scldom_ids {
                        val.push(vars.scl_dom[scldom_id].node_value[nid]);
                    }
                    let (value_x, value_y, value_z) = func(t, &val);
                    let gnx = itgdom.quad_gnx[eid][qid][v];
                    let gny = itgdom.quad_gny[eid][qid][v];
                    let gnz = itgdom.quad_gnz[eid][qid][v];
                    grad_x[0] += gnx * value_x;
                    grad_x[1] += gny * value_x;
                    grad_x[2] += gnz * value_x;
                    grad_y[0] += gnx * value_y;
                    grad_y[1] += gny * value_y;
                    grad_y[2] += gnz * value_y;
                    grad_z[0] += gnx * value_z;
                    grad_z[1] += gny * value_z;
                    grad_z[2] += gnz * value_z;
                }
                [grad_x, grad_y, grad_z]
            }
            VectorDomainType::FunctionExtend { .. } => {
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];
                let num_node = dom.elem_node[eid];
                let mut grad_x = [0.0, 0.0, 0.0];
                let mut grad_y = [0.0, 0.0, 0.0];
                let mut grad_z = [0.0, 0.0, 0.0];
                for v in 0..num_node {
                    let nid = dom.elem_node_id[eid][v];
                    let (value_x, value_y, value_z) = self.compute_node(vars, nid, eid, qid, t);
                    let gnx = itgdom.quad_gnx[eid][qid][v];
                    let gny = itgdom.quad_gny[eid][qid][v];
                    let gnz = itgdom.quad_gnz[eid][qid][v];
                    grad_x[0] += gnx * value_x;
                    grad_x[1] += gny * value_x;
                    grad_x[2] += gnz * value_x;
                    grad_y[0] += gnx * value_y;
                    grad_y[1] += gny * value_y;
                    grad_y[2] += gnz * value_y;
                    grad_z[0] += gnx * value_z;
                    grad_z[1] += gny * value_z;
                    grad_z[2] += gnz * value_z;
                }
                [grad_x, grad_y, grad_z]
            }
        }
    }

    fn compute_node(&self, vars: &Variables, nid: usize, eid: usize, qid: usize, t: f64) -> (f64, f64, f64) {
        // evaluate vector at a mesh node (for reconstructing property gradients)
        match &self.vec_type {
            VectorDomainType::Constant { value_x, value_y, value_z } => {
                (*value_x, *value_y, *value_z)
            }
            VectorDomainType::Unknown { .. } | VectorDomainType::Prescribed => {
                (self.node_value_x[nid], self.node_value_y[nid], self.node_value_z[nid])
            }
            VectorDomainType::Function { func, scldom_ids } => {
                let mut val = Vec::new();
                for &scldom_id in scldom_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    val.push(scldom_sub.node_value[nid]);
                }
                func(t, &val)
            }
            VectorDomainType::FunctionExtend { func, scldom_ids, vecdom_ids } => {
                // get domain
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];
                let xyz = [dom.node_x[nid], dom.node_y[nid], dom.node_z[nid]];

                // vector values at the node; gradients are element-wise (P1)
                let mut vec_val = Vec::new();
                let mut vec_grad_arr = Vec::new();
                let mut vec_grad_ref = Vec::new();
                for &vecdom_id in vecdom_ids {
                    let vecdom = &vars.vec_dom[vecdom_id];
                    vec_val.push([vecdom.node_value_x[nid], vecdom.node_value_y[nid], vecdom.node_value_z[nid]]);
                    let grad = vecdom.compute_quad_grad_unknown_domain(dom, itgdom, eid, qid);
                    vec_grad_arr.push(grad);
                }
                for grad in &vec_grad_arr {
                    let grad_x: &[[f64; 3]] = std::slice::from_ref(&grad[0]);
                    let grad_y: &[[f64; 3]] = std::slice::from_ref(&grad[1]);
                    let grad_z: &[[f64; 3]] = std::slice::from_ref(&grad[2]);
                    vec_grad_ref.push([grad_x, grad_y, grad_z]);
                }

                // scalar values at the node; gradients are element-wise (P1)
                let mut val = Vec::new();
                let mut scl_grad = Vec::new();
                for &scldom_id in scldom_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    val.push(scldom_sub.node_value[nid]);
                    let grad_sub = scldom_sub.compute_quad_grad_unknown_domain(dom, itgdom, eid, qid);
                    scl_grad.push(grad_sub);
                }

                func(t, xyz, &val, &vec_val, &scl_grad, &vec_grad_ref)
            }
        }
    }

    pub fn compute_quad_unknown_boundary(&self, bnd: &Boundary, itgbnd: &IntegralBoundary, eid: usize, qid: usize) -> (f64, f64, f64) {
        let num_node = bnd.elem_node[eid];
        let mut val_x = 0.0;
        let mut val_y = 0.0;
        let mut val_z = 0.0;
        for v in 0..num_node {
            let nid_bnd = bnd.elem_node_id[eid][v];
            let nid_dom = bnd.node_bnd_dom_id[nid_bnd];
            val_x += itgbnd.quad_n[eid][qid][v] * self.node_value_x[nid_dom];
            val_y += itgbnd.quad_n[eid][qid][v] * self.node_value_y[nid_dom];
            val_z += itgbnd.quad_n[eid][qid][v] * self.node_value_z[nid_dom];
        }
        return (val_x, val_y, val_z);
    }

    pub fn compute_quad_prev(&self, vars: &Variables, eid: usize, qid: usize, t_prev: f64) -> (f64, f64, f64) {
        // evaluate based on type
        match &self.vec_type {
            VectorDomainType::Constant { value_x, value_y, value_z } => {
                return (*value_x, *value_y, *value_z);
            }
            VectorDomainType::Unknown { .. } | VectorDomainType::Prescribed => {
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];
                return self.compute_quad_unknown_domain_prev(dom, itgdom, eid, qid);
            }
            VectorDomainType::Function { func, scldom_ids } => {
                // get domain
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];

                // get scalar values
                let mut val = Vec::new();
                for &scldom_id in scldom_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    let val_sub = scldom_sub.compute_quad_unknown_domain_prev(dom, itgdom, eid, qid);
                    val.push(val_sub);
                }

                // evaluate function
                return func(t_prev, &val);
            }
            VectorDomainType::FunctionExtend { func, scldom_ids, vecdom_ids } => {
                // get domain
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];

                // quadrature point coordinates
                let xyz = [itgdom.quad_x[eid][qid], itgdom.quad_y[eid][qid], itgdom.quad_z[eid][qid]];

                // vector values and gradients
                let mut vec_val = Vec::new();
                let mut vec_grad_arr = Vec::new();
                let mut vec_grad_ref = Vec::new();
                for &vecdom_id in vecdom_ids {
                    let vecdom = &vars.vec_dom[vecdom_id];
                    let (vec_x, vec_y, vec_z) = vecdom.compute_quad_unknown_domain_prev(dom, itgdom, eid, qid);
                    vec_val.push([vec_x, vec_y, vec_z]);
                    let grad = vecdom.compute_quad_grad_unknown_domain_prev(dom, itgdom, eid, qid);
                    vec_grad_arr.push(grad);
                }
                for grad in &vec_grad_arr {
                    let grad_x: &[[f64; 3]] = std::slice::from_ref(&grad[0]);
                    let grad_y: &[[f64; 3]] = std::slice::from_ref(&grad[1]);
                    let grad_z: &[[f64; 3]] = std::slice::from_ref(&grad[2]);
                    vec_grad_ref.push([grad_x, grad_y, grad_z]);
                }

                // get scalar values and gradients
                let mut val = Vec::new();
                let mut scl_grad = Vec::new();
                for &scldom_id in scldom_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    let val_sub = scldom_sub.compute_quad_unknown_domain_prev(dom, itgdom, eid, qid);
                    val.push(val_sub);
                    let grad_sub = scldom_sub.compute_quad_grad_unknown_domain_prev(dom, itgdom, eid, qid);
                    scl_grad.push(grad_sub);
                }

                // evaluate function
                return func(t_prev, xyz, &val, &vec_val, &scl_grad, &vec_grad_ref);
            }
        }
    }

    pub fn compute_quad_unknown_domain_prev(&self, dom: &Domain, itgdom: &IntegralDomain, eid: usize, qid: usize) -> (f64, f64, f64) {
        let num_node = dom.elem_node[eid];
        let mut val_x = 0.0;
        let mut val_y = 0.0;
        let mut val_z = 0.0;
        for v in 0..num_node {
            let nid = dom.elem_node_id[eid][v];
            val_x += itgdom.quad_n[eid][qid][v] * self.node_value_prev_x[nid];
            val_y += itgdom.quad_n[eid][qid][v] * self.node_value_prev_y[nid];
            val_z += itgdom.quad_n[eid][qid][v] * self.node_value_prev_z[nid];
        }
        return (val_x, val_y, val_z);
    }

    pub fn compute_quad_grad_unknown_domain_prev(&self, dom: &Domain, itgdom: &IntegralDomain, eid: usize, qid: usize) -> [[f64; 3]; 3] {
        let num_node = dom.elem_node[eid];
        let mut grad_x = [0.0, 0.0, 0.0];
        let mut grad_y = [0.0, 0.0, 0.0];
        let mut grad_z = [0.0, 0.0, 0.0];
        for v in 0..num_node {
            let nid = dom.elem_node_id[eid][v];
            let gnx = itgdom.quad_gnx[eid][qid][v];
            let gny = itgdom.quad_gny[eid][qid][v];
            let gnz = itgdom.quad_gnz[eid][qid][v];
            grad_x[0] += gnx * self.node_value_prev_x[nid];
            grad_x[1] += gny * self.node_value_prev_x[nid];
            grad_x[2] += gnz * self.node_value_prev_x[nid];
            grad_y[0] += gnx * self.node_value_prev_y[nid];
            grad_y[1] += gny * self.node_value_prev_y[nid];
            grad_y[2] += gnz * self.node_value_prev_y[nid];
            grad_z[0] += gnx * self.node_value_prev_z[nid];
            grad_z[1] += gny * self.node_value_prev_z[nid];
            grad_z[2] += gnz * self.node_value_prev_z[nid];
        }
        [grad_x, grad_y, grad_z]
    }

    pub fn update_unknown(&mut self, dom: &Domain, x_vec: &Col<f64>) {
        // skip if not unknown type
        // DOF layout: x at start+nid, y at start+nid+num_node, z at start+nid+2*num_node
        match self.vec_type {
            VectorDomainType::Unknown { start } => {
                let num_node = dom.num_node;
                for nid in 0..num_node {
                    let xid_x = start + nid;
                    let xid_y = start + nid + num_node;
                    let xid_z = start + nid + 2 * num_node;
                    self.node_value_x[nid] = x_vec[xid_x];
                    self.node_value_y[nid] = x_vec[xid_y];
                    self.node_value_z[nid] = x_vec[xid_z];
                }
            }
            _ => {
                return;
            }
        }
    }

    pub fn update_prev(&mut self) {
        match self.vec_type {
            VectorDomainType::Unknown { .. } => {
                self.node_value_prev_x.copy_from_slice(&self.node_value_x);
                self.node_value_prev_y.copy_from_slice(&self.node_value_y);
                self.node_value_prev_z.copy_from_slice(&self.node_value_z);
            }
            _ => {
                return;
            }
        }
    }

}

// put outside of struct to avoid circular dependency
pub fn update_function_vecdom(vars: &mut Variables, vecdom_id: usize, t: f64) {
    // skip if not function type
    let vecdom = &vars.vec_dom[vecdom_id]; // immutable borrow
    match &vecdom.vec_type {
        VectorDomainType::Function { func, scldom_ids } => {
            // initialize value vector
            let dom = &vars.dom[vecdom.dom_id];
            let mut node_value_x = Vec::with_capacity(dom.num_node);
            let mut node_value_y = Vec::with_capacity(dom.num_node);
            let mut node_value_z = Vec::with_capacity(dom.num_node);

            // evaluate function on node points
            for nid in 0..dom.num_node {
                let mut val = Vec::new();
                for &scldom_id in scldom_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    let val_sub = scldom_sub.node_value[nid];
                    val.push(val_sub);
                }
                let (value_x, value_y, value_z) = func(t, &val);
                node_value_x.push(value_x);
                node_value_y.push(value_y);
                node_value_z.push(value_z);
            }

            // update node values
            let vecdom = &mut vars.vec_dom[vecdom_id]; // mutable borrow
            vecdom.node_value_x = node_value_x;
            vecdom.node_value_y = node_value_y;
            vecdom.node_value_z = node_value_z;
        }
        VectorDomainType::FunctionExtend { func, scldom_ids, vecdom_ids } => {
            // initialize value vector
            let dom = &vars.dom[vecdom.dom_id];
            let mut node_value_x = Vec::with_capacity(dom.num_node);
            let mut node_value_y = Vec::with_capacity(dom.num_node);
            let mut node_value_z = Vec::with_capacity(dom.num_node);

            // evaluate at nodes; gradients are zero (no element context for VTU / node dumps)
            for nid in 0..dom.num_node {
                let xyz = [dom.node_x[nid], dom.node_y[nid], dom.node_z[nid]];

                let mut val = Vec::new();
                let mut scl_grad = Vec::new();
                for &scldom_id in scldom_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    val.push(scldom_sub.node_value[nid]);
                    scl_grad.push([0.0, 0.0, 0.0]);
                }

                let mut vec_val = Vec::new();
                let mut vec_grad_arr = Vec::new();
                for &dep_vecdom_id in vecdom_ids {
                    let dep = &vars.vec_dom[dep_vecdom_id];
                    vec_val.push([dep.node_value_x[nid], dep.node_value_y[nid], dep.node_value_z[nid]]);
                    vec_grad_arr.push([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]);
                }
                let mut vec_grad_ref = Vec::new();
                for grad in &vec_grad_arr {
                    let grad_x: &[[f64; 3]] = std::slice::from_ref(&grad[0]);
                    let grad_y: &[[f64; 3]] = std::slice::from_ref(&grad[1]);
                    let grad_z: &[[f64; 3]] = std::slice::from_ref(&grad[2]);
                    vec_grad_ref.push([grad_x, grad_y, grad_z]);
                }

                let (value_x, value_y, value_z) = func(t, xyz, &val, &vec_val, &scl_grad, &vec_grad_ref);
                node_value_x.push(value_x);
                node_value_y.push(value_y);
                node_value_z.push(value_z);
            }

            // update node values
            let vecdom = &mut vars.vec_dom[vecdom_id]; // mutable borrow
            vecdom.node_value_x = node_value_x;
            vecdom.node_value_y = node_value_y;
            vecdom.node_value_z = node_value_z;
        }
        _ => {
            return;
        }
    }
}
