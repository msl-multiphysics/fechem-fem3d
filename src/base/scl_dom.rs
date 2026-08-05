use crate::base::error::FEChemError;
use crate::base::geom_bnd::Boundary;
use crate::base::geom_dom::Domain;
use crate::base::geom_itf::Interface;
use crate::base::itg_bnd::IntegralBoundary;
use crate::base::itg_dom::IntegralDomain;
use crate::base::itg_itf::IntegralInterface;
use crate::base::vars::Variables;
use crate::base::write_csv::write_scldom_csv;
use crate::base::write_vtu::write_scldom_vtu;
use faer::Col;

pub enum ScalarDomainType {
    Constant {
        value: f64,
    },
    Function {
        // t, &[scl] -> value
        func: Box<dyn Fn(f64, &[f64]) -> f64 + Send + Sync>,  
        scldom_ids: Vec<usize>,
    },
    FunctionExtend {
        // t, [x, y, z], &[scl], &[[vec_x, vec_y, vec_z]], &[[scl_gx, scl_gy, scl_gz]],
        // &[[vec_xgx, vec_xgy, vec_xgz], [vec_ygx, vec_ygy, vec_ygz], [vec_zgx, vec_zgy, vec_zgz]] -> value
        func: Box<dyn Fn(f64, [f64; 3], &[f64], &[[f64; 3]], &[[f64; 3]], &[[&[[f64; 3]]; 3]]) -> f64 + Send + Sync>,  
        scldom_ids: Vec<usize>,
        vecdom_ids: Vec<usize>,
    },
    Unknown {
        start: usize,
    },
    Prescribed, // nodal values fixed; not part of the global DOF system
}

impl Default for ScalarDomainType {
    fn default() -> ScalarDomainType {
        ScalarDomainType::Constant { value: 0.0 }
    }
}

#[derive(Default)]
pub struct ScalarDomain {
    // ids
    pub scldom_id: usize,
    pub dom_id: usize, // domain this scalar is attached to

    // values
    pub scl_type: ScalarDomainType,
    pub node_dir: Vec<bool>,        // [nid] -> true if dirichlet BC is applied
    pub node_cont: Vec<bool>,       // [nid] -> true if continuity slave
    pub node_cont_scl: Vec<usize>,  // [nid] -> master scl_dom id (self if not slave)
    pub node_cont_nid: Vec<usize>,  // [nid] -> master local nid (self if not slave)
    pub node_value: Vec<f64>,       // [nid] -> values at nodes
    pub node_value_prev: Vec<f64>,  // [nid] -> values at previous time step

    // output file
    pub file_name: String, // path to file without extension
    pub file_type: String, // leave empty if no output
}

impl ScalarDomain {
    fn init_cont(&mut self, num_node: usize) {
        self.node_cont = vec![false; num_node];
        self.node_cont_scl = vec![self.scldom_id; num_node];
        self.node_cont_nid = (0..num_node).collect();
    }

    pub fn clear_cont(&mut self) {
        for nid in 0..self.node_cont.len() {
            self.node_cont[nid] = false;
            self.node_cont_scl[nid] = self.scldom_id;
            self.node_cont_nid[nid] = nid;
        }
    }

    pub fn new_from_constant(scldom_id: usize, dom: &Domain, value_const: f64, file_path: String) -> Result<ScalarDomain, FEChemError> {
        // create struct
        let mut scldom = ScalarDomain::default();
        scldom.scldom_id = scldom_id;
        scldom.dom_id = dom.dom_id;

        // set values
        scldom.scl_type = ScalarDomainType::Constant { value: value_const };
        scldom.node_dir = vec![false; dom.num_node];
        scldom.init_cont(dom.num_node);
        scldom.node_value = vec![value_const; dom.num_node];
        scldom.node_value_prev = vec![value_const; dom.num_node];
        
        // set outputs if file path is not empty
        if file_path == "" {
            scldom.file_name = String::new();
            scldom.file_type = String::new();
        } else {
            let parts: Vec<&str> = file_path.split('.').collect();
            if parts.len() < 2 {
                return Err(FEChemError::InvalidOutputPath {
                    caller: "ScalarDomain::new_from_constant".to_string(),
                    file_path,
                });
            }
            scldom.file_name = parts[0..parts.len() - 1].join(".");
            scldom.file_type = parts[parts.len() - 1].to_string();
        }

        // result
        Ok(scldom)
    }

    pub fn new_from_function(scldom_id: usize, dom: &Domain, value_func: Box<dyn Fn(f64, &[f64]) -> f64 + Send + Sync>, scldom_ids: Vec<usize>, file_path: String) -> Result<ScalarDomain, FEChemError> {
        // create struct
        let mut scldom = ScalarDomain::default();
        scldom.scldom_id = scldom_id;
        scldom.dom_id = dom.dom_id;

        // non-constant properties are evaluated at quadrature points
        // these will be updated only when writing
        scldom.scl_type = ScalarDomainType::Function {
            func: value_func,
            scldom_ids: scldom_ids,
        };
        scldom.node_dir = vec![false; dom.num_node];
        scldom.init_cont(dom.num_node);
        scldom.node_value = vec![0.0; dom.num_node];
        scldom.node_value_prev = vec![0.0; dom.num_node];

        // set outputs if file path is not empty
        if file_path == "" {
            scldom.file_name = String::new();
            scldom.file_type = String::new();
        } else {
            let parts: Vec<&str> = file_path.split('.').collect();
            if parts.len() < 2 {
                return Err(FEChemError::InvalidOutputPath {
                    caller: "ScalarDomain::new_from_function".to_string(),
                    file_path,
                });
            }
            scldom.file_name = parts[0..parts.len() - 1].join(".");
            scldom.file_type = parts[parts.len() - 1].to_string();
        }

        // result
        Ok(scldom)
    }

    pub fn new_from_funcext(scldom_id: usize, dom: &Domain, value_func: Box<dyn Fn(f64, [f64; 3], &[f64], &[[f64; 3]], &[[f64; 3]], &[[&[[f64; 3]]; 3]]) -> f64 + Send + Sync>, scldom_ids: Vec<usize>, vecdom_ids: Vec<usize>, file_path: String) -> Result<ScalarDomain, FEChemError> {
        // create struct
        let mut scldom = ScalarDomain::default();
        scldom.scldom_id = scldom_id;
        scldom.dom_id = dom.dom_id;

        // non-constant properties are evaluated at quadrature points
        // these will be updated only when writing
        scldom.scl_type = ScalarDomainType::FunctionExtend {
            func: value_func,
            scldom_ids: scldom_ids,
            vecdom_ids: vecdom_ids,
        };
        scldom.node_dir = vec![false; dom.num_node];
        scldom.init_cont(dom.num_node);
        scldom.node_value = vec![0.0; dom.num_node];
        scldom.node_value_prev = vec![0.0; dom.num_node];

        // set outputs if file path is not empty
        if file_path == "" {
            scldom.file_name = String::new();
            scldom.file_type = String::new();
        } else {
            let parts: Vec<&str> = file_path.split('.').collect();
            if parts.len() < 2 {
                return Err(FEChemError::InvalidOutputPath {
                    caller: "ScalarDomain::new_from_funcext".to_string(),
                    file_path,
                });
            }
            scldom.file_name = parts[0..parts.len() - 1].join(".");
            scldom.file_type = parts[parts.len() - 1].to_string();
        }

        // result
        Ok(scldom)
    }

    pub fn new_from_unknown(scldom_id: usize, dom: &Domain, value_init: f64, file_path: String) -> Result<ScalarDomain, FEChemError> {
        // create struct
        let mut scldom = ScalarDomain::default();
        scldom.scldom_id = scldom_id;
        scldom.dom_id = dom.dom_id;

        // set values
        scldom.scl_type = ScalarDomainType::Unknown { start: 0 };
        scldom.node_dir = vec![false; dom.num_node];
        scldom.init_cont(dom.num_node);
        scldom.node_value = vec![value_init; dom.num_node];
        scldom.node_value_prev = vec![value_init; dom.num_node];

        // set outputs if file path is not empty
        if file_path == "" {
            scldom.file_name = String::new();
            scldom.file_type = String::new();
        } else {
            let parts: Vec<&str> = file_path.split('.').collect();
            if parts.len() < 2 {
                return Err(FEChemError::InvalidOutputPath {
                    caller: "ScalarDomain::new_from_unknown".to_string(),
                    file_path,
                });
            }
            scldom.file_name = parts[0..parts.len() - 1].join(".");
            scldom.file_type = parts[parts.len() - 1].to_string();
        }

        // result
        Ok(scldom)
    }

    pub fn write(&self, dom: &Domain, ts: usize) -> Result<(), FEChemError> {
        // TODO: update if function type

        // write depending on file type
        match self.file_type.as_str() {
            "csv" => write_scldom_csv(&dom, &self, ts)?,
            "vtu" => write_scldom_vtu(&dom, &self, ts)?,
            "" => (), // do nothing if file type is empty
            _ => {
                return Err(FEChemError::UnsupportedFileFormat {
                    caller: "ScalarDomain::write".to_string(),
                    type_need: "csv or vtu".to_string(),
                    type_got: self.file_type.clone(),
                });
            }
        }

        // placeholder
        Ok(())
    }

    pub fn compute_quad(&self, vars: &Variables, eid: usize, qid: usize, t: f64) -> f64 {
        // evaluate based on type
        match &self.scl_type {
            ScalarDomainType::Constant { value } => {
                return *value;
            }
            ScalarDomainType::Unknown { .. } | ScalarDomainType::Prescribed => {
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];
                return self.compute_quad_unknown_domain(dom, itgdom, eid, qid);
            }
            ScalarDomainType::Function { func, scldom_ids } => {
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
            ScalarDomainType::FunctionExtend { func, scldom_ids, vecdom_ids } => {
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

    pub fn compute_quad_unknown_domain(&self, dom: &Domain, itgdom: &IntegralDomain, eid: usize, qid: usize) -> f64 {
        let num_node = dom.elem_node[eid];
        let mut value_quad = 0.0;
        for v in 0..num_node {
            let nid = dom.elem_node_id[eid][v];
            let value_node = self.node_value[nid];
            value_quad += itgdom.quad_n[eid][qid][v] * value_node;
        }
        return value_quad;
    }

    pub fn compute_quad_grad_unknown_domain(&self, dom: &Domain, itgdom: &IntegralDomain, eid: usize, qid: usize) -> [f64; 3] {
        let num_node = dom.elem_node[eid];
        let mut grad_x = 0.0;
        let mut grad_y = 0.0;
        let mut grad_z = 0.0;
        for v in 0..num_node {
            let nid = dom.elem_node_id[eid][v];
            let value_node = self.node_value[nid];
            grad_x += itgdom.quad_gnx[eid][qid][v] * value_node;
            grad_y += itgdom.quad_gny[eid][qid][v] * value_node;
            grad_z += itgdom.quad_gnz[eid][qid][v] * value_node;
        }
        [grad_x, grad_y, grad_z]
    }

    pub fn compute_quad_grad(&self, vars: &Variables, eid: usize, qid: usize, t: f64) -> [f64; 3] {
        // gradient of a scalar property at a quadrature point
        // constants have zero gradient; unknowns use nodal interpolation;
        // functions use the P1 interpolant of nodal property values
        match &self.scl_type {
            ScalarDomainType::Constant { .. } => {
                [0.0, 0.0, 0.0]
            }
            ScalarDomainType::Unknown { .. } | ScalarDomainType::Prescribed => {
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];
                self.compute_quad_grad_unknown_domain(dom, itgdom, eid, qid)
            }
            ScalarDomainType::Function { .. } | ScalarDomainType::FunctionExtend { .. } => {
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];
                let num_node = dom.elem_node[eid];
                let mut grad_x = 0.0;
                let mut grad_y = 0.0;
                let mut grad_z = 0.0;
                for v in 0..num_node {
                    let nid = dom.elem_node_id[eid][v];
                    let value_node = self.compute_node(vars, nid, eid, qid, t);
                    grad_x += itgdom.quad_gnx[eid][qid][v] * value_node;
                    grad_y += itgdom.quad_gny[eid][qid][v] * value_node;
                    grad_z += itgdom.quad_gnz[eid][qid][v] * value_node;
                }
                [grad_x, grad_y, grad_z]
            }
        }
    }

    fn compute_node(&self, vars: &Variables, nid: usize, eid: usize, qid: usize, t: f64) -> f64 {
        // evaluate scalar at a mesh node (for reconstructing property gradients)
        match &self.scl_type {
            ScalarDomainType::Constant { value } => {
                *value
            }
            ScalarDomainType::Unknown { .. } | ScalarDomainType::Prescribed => {
                self.node_value[nid]
            }
            ScalarDomainType::Function { func, scldom_ids } => {
                let mut val = Vec::new();
                for &scldom_id in scldom_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    val.push(scldom_sub.node_value[nid]);
                }
                func(t, &val)
            }
            ScalarDomainType::FunctionExtend { func, scldom_ids, vecdom_ids } => {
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

    pub fn compute_quad_unknown_boundary(&self, bnd: &Boundary, itgbnd: &IntegralBoundary, eid: usize, qid: usize) -> f64 {
        let num_node = bnd.elem_node[eid];
        let mut value_quad = 0.0;
        for v in 0..num_node {
            let nid_bnd = bnd.elem_node_id[eid][v];
            let nid_dom = bnd.node_bnd_dom_id[nid_bnd];
            let value_node = self.node_value[nid_dom];
            value_quad += itgbnd.quad_n[eid][qid][v] * value_node;
        }
        return value_quad;
    }

    pub fn compute_quad_unknown_interface(&self, itf: &Interface, itgitf: &IntegralInterface, side: usize, eid: usize, qid: usize) -> f64 {
        // side = 1: domain 1; side = 2: domain 2
        // use elem_node1_id for shape-function ordering on both sides
        let num_node = itf.elem_node[eid];
        let mut value_quad = 0.0;
        for v in 0..num_node {
            let nid_itf = itf.elem_node1_id[eid][v];
            let nid_dom = if side == 1 {
                itf.node_itf_dom1_id[nid_itf]
            } else {
                itf.node_itf_dom2_id[nid_itf]
            };
            let value_node = self.node_value[nid_dom];
            value_quad += itgitf.quad_n[eid][qid][v] * value_node;
        }
        return value_quad;
    }

    pub fn compute_quad_prev(&self, vars: &Variables, eid: usize, qid: usize, t_prev: f64) -> f64 {
        // evaluate based on type
        match &self.scl_type {
            ScalarDomainType::Constant { value } => {
                return *value;
            }
            ScalarDomainType::Unknown { .. } | ScalarDomainType::Prescribed => {
                let dom = &vars.dom[self.dom_id];
                let itgdom = &vars.itg_dom[self.dom_id];
                return self.compute_quad_unknown_domain_prev(dom, itgdom, eid, qid);
            }
            ScalarDomainType::Function { func, scldom_ids } => {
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
            ScalarDomainType::FunctionExtend { func, scldom_ids, vecdom_ids } => {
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

    pub fn compute_quad_unknown_domain_prev(&self, dom: &Domain, itgdom: &IntegralDomain, eid: usize, qid: usize) -> f64 {
        let num_node = dom.elem_node[eid];
        let mut value_quad = 0.0;
        for v in 0..num_node {
            let nid = dom.elem_node_id[eid][v];
            let value_node = self.node_value_prev[nid];
            value_quad += itgdom.quad_n[eid][qid][v] * value_node;
        }
        return value_quad;
    }

    pub fn compute_quad_grad_unknown_domain_prev(&self, dom: &Domain, itgdom: &IntegralDomain, eid: usize, qid: usize) -> [f64; 3] {
        let num_node = dom.elem_node[eid];
        let mut grad_x = 0.0;
        let mut grad_y = 0.0;
        let mut grad_z = 0.0;
        for v in 0..num_node {
            let nid = dom.elem_node_id[eid][v];
            let value_node = self.node_value_prev[nid];
            grad_x += itgdom.quad_gnx[eid][qid][v] * value_node;
            grad_y += itgdom.quad_gny[eid][qid][v] * value_node;
            grad_z += itgdom.quad_gnz[eid][qid][v] * value_node;
        }
        [grad_x, grad_y, grad_z]
    }

    pub fn update_unknown(&mut self, dom: &Domain, x_vec: &Col<f64>) {
        // skip if not unknown type
        match self.scl_type {
            ScalarDomainType::Unknown { start } => {
                let num_node = dom.num_node;
                for nid in 0..num_node {
                    let xid = start + nid;
                    let value = x_vec[xid];
                    self.node_value[nid] = value;
                }
            }
            _ => {
                return;
            }
        }
    }

    pub fn update_prev(&mut self) {
        match self.scl_type {
            ScalarDomainType::Unknown { .. } => {
                self.node_value_prev.copy_from_slice(&self.node_value);
            }
            _ => {
                return;
            }
        }
    }

}

// put outside of struct to avoid circular dependency
pub fn update_function_scldom(vars: &mut Variables, scldom_id: usize, t: f64) {
    // skip if not function type
    let scldom = &vars.scl_dom[scldom_id]; // immutable borrow
    match &scldom.scl_type {
        ScalarDomainType::Function { func, scldom_ids } => {
            // initialize value vector
            let dom = &vars.dom[scldom.dom_id];
            let mut node_value = Vec::with_capacity(dom.num_node);

            // evaluate function on node points
            for nid in 0..dom.num_node {
                let mut val = Vec::new();
                for &scldom_id in scldom_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    let val_sub = scldom_sub.node_value[nid];
                    val.push(val_sub);
                }
                let value = func(t, &val);
                node_value.push(value);
            }

            // update node values
            let scldom = &mut vars.scl_dom[scldom_id]; // mutable borrow
            scldom.node_value = node_value;
        }
        ScalarDomainType::FunctionExtend { func, scldom_ids, vecdom_ids } => {
            // initialize value vector
            let dom = &vars.dom[scldom.dom_id];
            let mut node_value = Vec::with_capacity(dom.num_node);

            // evaluate at nodes; gradients are zero (no element context for VTU / node dumps)
            for nid in 0..dom.num_node {
                let xyz = [dom.node_x[nid], dom.node_y[nid], dom.node_z[nid]];

                let mut val = Vec::new();
                let mut scl_grad = Vec::new();
                for &dep_scldom_id in scldom_ids {
                    let scldom_sub = &vars.scl_dom[dep_scldom_id];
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

                let value = func(t, xyz, &val, &vec_val, &scl_grad, &vec_grad_ref);
                node_value.push(value);
            }

            // update node values
            let scldom = &mut vars.scl_dom[scldom_id]; // mutable borrow
            scldom.node_value = node_value;
        }
        _ => {
            return;
        }
    }
}
