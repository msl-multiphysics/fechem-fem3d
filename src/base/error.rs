use thiserror::Error;

#[derive(Debug, Error)]
#[non_exhaustive]
pub enum FEChemError {

    // file - general
    #[error("{caller}: File format is not supported. Needs {type_need}. Got {type_got}.")]
    UnsupportedFileFormat {
        caller: String,
        type_need: String,
        type_got: String,
    },
    #[error("{caller}: Could not write to file: {file_path}.")]
    FileWriteError {
        caller: String,
        file_path: String,
    },
    #[error("{caller}: Output file path must include an extension. Got file_path = {file_path}.")]
    InvalidOutputPath {
        caller: String,
        file_path: String,
    },

    // geometry - bounds
    #[error("{caller}: Minimum x bound must be less than maximum. Got x_min = {x_min}; x_max = {x_max}.")]
    InvalidBoundsX {
        caller: String,
        x_min: f64,
        x_max: f64,
    },
    #[error("{caller}: Minimum y bound must be less than maximum. Got y_min = {y_min}; y_max = {y_max}.")]
    InvalidBoundsY {
        caller: String,
        y_min: f64,
        y_max: f64,
    },
    #[error("{caller}: Minimum z bound must be less than maximum. Got z_min = {z_min}; z_max = {z_max}.")]
    InvalidBoundsZ {
        caller: String,
        z_min: f64,
        z_max: f64,
    },
    #[error("{caller}: Needs at least two elements along x. Got x_num = {x_num}.")]
    InvalidNodeCountX {
        caller: String,
        x_num: usize,
    },
    #[error("{caller}: Needs at least two elements along y. Got y_num = {y_num}.")]
    InvalidNodeCountY {
        caller: String,
        y_num: usize,
    },
    #[error("{caller}: Needs at least two elements along z. Got z_num = {z_num}.")]
    InvalidNodeCountZ {
        caller: String,
        z_num: usize,
    },

    // geometry - mesh
    #[error("{caller}: Failed to read mesh file '{file_path}': {source}.")]
    MeshFileRead {
        caller: String,
        file_path: String,
        #[source]
        source: std::io::Error,
    },
    #[error("{caller}: Invalid GMSH mesh: {message}")]
    InvalidGmsh {
        caller: String,
        message: String,
    },
    #[error("Invalid element type")]
    InvalidElementType,
    #[error("Invalid Jacobian determinant (non-positive)")]
    InvalidJacobian,
    // kept for compatibility; prefer BoundaryFaceNotFound for 3D surface matching
    #[error("Boundary edge with domain nodes {node0} and {node1} not found on any domain element")]
    BoundaryEdgeNotFound { node0: usize, node1: usize },
    #[error("Boundary face with domain nodes {nodes:?} not found on any domain element")]
    BoundaryFaceNotFound { nodes: Vec<usize> },
    #[error("{caller}: 3d region id out of range. Got reg_id = {reg_id}; num_reg3d = {num_reg3d}.")]
    InvalidReg3dId {
        caller: String,
        reg_id: usize,
        num_reg3d: usize,
    },
    #[error("{caller}: 2d region id out of range. Got reg_id = {reg_id}; num_reg2d = {num_reg2d}.")]
    InvalidReg2dId {
        caller: String,
        reg_id: usize,
        num_reg2d: usize,
    },
    #[error("{caller}: 1d region id out of range. Got reg_id = {reg_id}; num_reg1d = {num_reg1d}.")]
    InvalidReg1dId {
        caller: String,
        reg_id: usize,
        num_reg1d: usize,
    },

    // variables - ids
    #[error("{caller}: Domain id out of range. Got dom_id = {dom_id}; num_dom = {num_dom}.")]
    InvalidDomId {
        caller: String,
        dom_id: usize,
        num_dom: usize,
    },
    #[error("{caller}: Boundary id out of range. Got bnd_id = {bnd_id}; num_bnd = {num_bnd}.")]
    InvalidBndId {
        caller: String,
        bnd_id: usize,
        num_bnd: usize,
    },
    #[error("{caller}: Interface id out of range. Got itf_id = {itf_id}; num_itf = {num_itf}.")]
    InvalidItfId {
        caller: String,
        itf_id: usize,
        num_itf: usize,
    },
    #[error("{caller}: Scalar domain id out of range. Got scldom_id = {scldom_id}; num_scldom = {num_scldom}.")]
    InvalidSclDomId {
        caller: String,
        scldom_id: usize,
        num_scldom: usize,
    },
    #[error("{caller}: Vector domain id out of range. Got vecdom_id = {vecdom_id}; num_vecdom = {num_vecdom}.")]
    InvalidVecDomId {
        caller: String,
        vecdom_id: usize,
        num_vecdom: usize,
    },
    #[error("{caller}: Scalar domain must be unknown type. Got scldom_id = {scldom_id}.")]
    InvalidSclDomType {
        caller: String,
        scldom_id: usize,
    },
    #[error("{caller}: Vector domain must be unknown type. Got vecdom_id = {vecdom_id}.")]
    InvalidVecDomType {
        caller: String,
        vecdom_id: usize,
    },

    // physics solver - general
    #[error("{caller}: Need at least one iteration. Got max_iter = {max_iter}.")]
    InvalidMaxIter {
        caller: String,
        max_iter: usize,
    },
    #[error("{caller}: Tolerance must be greater than zero. Got tol = {tol}.")]
    InvalidTolerance {
        caller: String,
        tol: f64,
    },
    #[error("{caller}: Damping factor must be in range (0, 1]. Got damp = {damp}.")]
    InvalidDamping {
        caller: String,
        damp: f64,
    },
    #[error("{caller}: Failed to converge in {max_iter} iterations.")]
    FailedConvergence {
        caller: String,
        max_iter: usize,
    },

    // physics solver - transient
    #[error("{caller}: Time step size must be greater than zero. Got dt = {dt}.")]
    InvalidTimeStep {
        caller: String,
        dt: f64,
    },
    #[error("{caller}: Need at least one time step. Got num_ts = {num_ts}.")]
    InvalidNumTimeSteps {
        caller: String,
        num_ts: usize,
    },
    #[error("{caller}: Write frequency must be at least one. Got num_ts_write = {num_ts_write}.")]
    InvalidWriteFrequency {
        caller: String,
        num_ts_write: usize,
    },

    // matrix solver - general
    #[error("{caller}: Number of threads must be positive. Got num_thread = {num_thread}.")]
    InvalidThreadCount {
        caller: String,
        num_thread: usize,
    },
    #[error("{caller}: Could not solve matrix equation.")]
    FailedMatrixSolve {
        caller: String,
    },

}
