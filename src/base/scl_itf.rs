use crate::base::error::FEChemError;
use crate::base::geom_itf::Interface;
use crate::base::vars::Variables;
use faer::Col;

pub enum ScalarInterfaceType {
    Constant { value: f64 },
    Function {
        // t, &[scl_dom1], &[scl_dom2] -> value
        func: Box<dyn Fn(f64, &[f64], &[f64]) -> f64 + Send + Sync>,
        scldom1_ids: Vec<usize>,
        scldom2_ids: Vec<usize>,
    },
    Unknown { start: usize },
}

impl Default for ScalarInterfaceType {
    fn default() -> ScalarInterfaceType {
        ScalarInterfaceType::Constant { value: 0.0 }
    }
}

#[derive(Default)]
pub struct ScalarInterface {
    // ids
    pub sclitf_id: usize,
    pub itf_id: usize, // interface this scalar is attached to

    // values
    pub scl_type: ScalarInterfaceType,
    pub node_dir: Vec<bool>,  // [nid] -> true if dirichlet BC is applied
    pub node_value: Vec<f64>, // [nid] -> values at nodes
    pub node_value_prev: Vec<f64>,  // [nid] -> values at previous time step

    // output file
    pub file_name: String, // path to file without extension
    pub file_type: String, // leave empty if no output
}

impl ScalarInterface {
    pub fn new_from_constant(sclitf_id: usize, itf: &Interface, value_const: f64, file_path: String) -> Result<ScalarInterface, FEChemError> {
        // create struct
        let mut sclitf = ScalarInterface::default();
        sclitf.sclitf_id = sclitf_id;
        sclitf.itf_id = itf.itf_id;

        // set values
        sclitf.scl_type = ScalarInterfaceType::Constant { value: value_const };
        sclitf.node_dir = vec![false; itf.num_node];
        sclitf.node_value = vec![value_const; itf.num_node];
        sclitf.node_value_prev = vec![value_const; itf.num_node];

        // set outputs if file path is not empty
        if file_path == "" {
            sclitf.file_name = String::new();
            sclitf.file_type = String::new();
        } else {
            let parts: Vec<&str> = file_path.split('.').collect();
            if parts.len() < 2 {
                return Err(FEChemError::InvalidOutputPath {
                    caller: "ScalarInterface::new_from_constant".to_string(),
                    file_path,
                });
            }
            sclitf.file_name = parts[0..parts.len() - 1].join(".");
            sclitf.file_type = parts[parts.len() - 1].to_string();
        }

        // result
        Ok(sclitf)
    }

    pub fn new_from_function(sclitf_id: usize, itf: &Interface, value_func: Box<dyn Fn(f64, &[f64], &[f64]) -> f64 + Send + Sync>, scldom1_ids: Vec<usize>, scldom2_ids: Vec<usize>, file_path: String) -> Result<ScalarInterface, FEChemError> {
        // create struct
        let mut sclitf = ScalarInterface::default();
        sclitf.sclitf_id = sclitf_id;
        sclitf.itf_id = itf.itf_id;

        // non-constant properties are evaluated at quadrature points
        // these will be updated only when writing
        sclitf.scl_type = ScalarInterfaceType::Function {
            func: value_func,
            scldom1_ids: scldom1_ids,
            scldom2_ids: scldom2_ids,
        };
        sclitf.node_dir = vec![false; itf.num_node];
        sclitf.node_value = vec![0.0; itf.num_node];
        sclitf.node_value_prev = vec![0.0; itf.num_node];

        // set outputs if file path is not empty
        if file_path == "" {
            sclitf.file_name = String::new();
            sclitf.file_type = String::new();
        } else {
            let parts: Vec<&str> = file_path.split('.').collect();
            if parts.len() < 2 {
                return Err(FEChemError::InvalidOutputPath {
                    caller: "ScalarInterface::new_from_function".to_string(),
                    file_path,
                });
            }
            sclitf.file_name = parts[0..parts.len() - 1].join(".");
            sclitf.file_type = parts[parts.len() - 1].to_string();
        }

        // result
        Ok(sclitf)
    }

    pub fn new_from_unknown(sclitf_id: usize, itf: &Interface, value_init: f64, file_path: String) -> Result<ScalarInterface, FEChemError> {
        // create struct
        let mut sclitf = ScalarInterface::default();
        sclitf.sclitf_id = sclitf_id;
        sclitf.itf_id = itf.itf_id;

        // set values
        sclitf.scl_type = ScalarInterfaceType::Unknown { start: 0 };
        sclitf.node_dir = vec![false; itf.num_node];
        sclitf.node_value = vec![value_init; itf.num_node];
        sclitf.node_value_prev = vec![value_init; itf.num_node];

        // set outputs if file path is not empty
        if file_path == "" {
            sclitf.file_name = String::new();
            sclitf.file_type = String::new();
        } else {
            let parts: Vec<&str> = file_path.split('.').collect();
            if parts.len() < 2 {
                return Err(FEChemError::InvalidOutputPath {
                    caller: "ScalarInterface::new_from_unknown".to_string(),
                    file_path,
                });
            }
            sclitf.file_name = parts[0..parts.len() - 1].join(".");
            sclitf.file_type = parts[parts.len() - 1].to_string();
        }

        // result
        Ok(sclitf)
    }

    // TODO: implement write

    pub fn compute_quad(&self, vars: &Variables, eid: usize, qid: usize, t: f64) -> f64 {
        // evaluate based on type
        match &self.scl_type {
            ScalarInterfaceType::Constant { value } => {
                return *value;
            }
            ScalarInterfaceType::Function { func, scldom1_ids, scldom2_ids } => {
                // get interface
                let itf = &vars.itf[self.itf_id];
                let itgitf = &vars.itg_itf[self.itf_id];

                // get scalar values on domain 1
                let mut val1 = Vec::new();
                for &scldom_id in scldom1_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    let val_sub = scldom_sub.compute_quad_unknown_interface(itf, itgitf, 1, eid, qid);
                    val1.push(val_sub);
                }

                // get scalar values on domain 2
                let mut val2 = Vec::new();
                for &scldom_id in scldom2_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    let val_sub = scldom_sub.compute_quad_unknown_interface(itf, itgitf, 2, eid, qid);
                    val2.push(val_sub);
                }

                // evaluate function
                return func(t, &val1, &val2);
            }
            ScalarInterfaceType::Unknown { .. } => {
                panic!("Expected constant or function scalar interface type.");
            }
        }
    }

    pub fn update_unknown(&mut self, itf: &Interface, x_vec: &Col<f64>) {
        match self.scl_type {
            ScalarInterfaceType::Unknown { start } => {
                for nid in 0..itf.num_node {
                    let xid = start + nid;
                    self.node_value[nid] = x_vec[xid];
                }
            }
            _ => {
                return;
            }
        }
    }

    pub fn update_prev(&mut self) {
        match self.scl_type {
            ScalarInterfaceType::Unknown { .. } => {
                self.node_value_prev.copy_from_slice(&self.node_value);
            }
            _ => {
                return;
            }
        }
    }
}

// put outside of struct to avoid circular dependency
pub fn update_function_sclitf(vars: &mut Variables, sclitf_id: usize, t: f64) {
    // skip if not function type
    let sclitf = &vars.scl_itf[sclitf_id]; // immutable borrow
    match &sclitf.scl_type {
        ScalarInterfaceType::Function { func, scldom1_ids, scldom2_ids } => {
            // initialize value vector
            let itf = &vars.itf[sclitf.itf_id];
            let mut node_value = Vec::with_capacity(itf.num_node);

            // evaluate function on node points
            for nid in 0..itf.num_node {
                let mut val1 = Vec::new();
                for &scldom_id in scldom1_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    let nid_dom = itf.node_itf_dom1_id[nid];
                    let val_sub = scldom_sub.node_value[nid_dom];
                    val1.push(val_sub);
                }
                let mut val2 = Vec::new();
                for &scldom_id in scldom2_ids {
                    let scldom_sub = &vars.scl_dom[scldom_id];
                    let nid_dom = itf.node_itf_dom2_id[nid];
                    let val_sub = scldom_sub.node_value[nid_dom];
                    val2.push(val_sub);
                }
                let value = func(t, &val1, &val2);
                node_value.push(value);
            }

            // update node values
            let sclitf = &mut vars.scl_itf[sclitf_id]; // mutable borrow
            sclitf.node_value = node_value;
        }
        _ => {
            return;
        }
    }
}
