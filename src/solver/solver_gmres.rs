use crate::base::error::FEChemError;
use crate::solver::solver_base::SolverBase;
use faer::sparse::SparseColMat;
use faer::{Col, Par};
use faer_gmres::{JacobiPreconLinOp, restarted_gmres};
use std::num::NonZeroUsize;

pub struct SolverGmres {
    tol: f64,
    restart: usize,
    max_outer: usize,
}

impl SolverBase for SolverGmres {
    fn solve(&self, a_mat: &SparseColMat<usize, f64>, b_vec: &Col<f64>, x_init: &Col<f64>, _: usize) -> Col<f64> {
        let mut x_vec = x_init.clone();
        let jacobi = JacobiPreconLinOp::new(a_mat.as_ref());

        restarted_gmres(
            a_mat.as_ref(),
            b_vec.as_mat(),
            x_vec.as_mat_mut(),
            self.restart,
            self.max_outer,
            self.tol,
            Some(&jacobi),
        ).expect("Failed to solve matrix equation with GMRES.");

        x_vec
    }
}

impl SolverGmres {
    // default: Jacobi-preconditioned restarted GMRES
    // restart = Krylov subspace size per outer iteration (memory ~ O(n * restart))
    // max_outer = number of restart cycles
    pub fn new(num_thread: usize) -> Result<Self, FEChemError> {
        Self::new_with_options(num_thread, 1e-8, 50, 200)
    }

    pub fn new_with_options(num_thread: usize, tol: f64, restart: usize, max_outer: usize) -> Result<Self, FEChemError> {
        // error handling
        if num_thread == 0 {
            return Err(FEChemError::InvalidThreadCount {
                caller: "SolverGmres::with_options".to_string(),
                num_thread,
            });
        }
        if tol <= 0.0 {
            return Err(FEChemError::InvalidTolerance {
                caller: "SolverGmres::with_options".to_string(),
                tol,
            });
        }
        if restart == 0 {
            return Err(FEChemError::InvalidMaxIter {
                caller: "SolverGmres::with_options".to_string(),
                max_iter: restart,
            });
        }
        if max_outer == 0 {
            return Err(FEChemError::InvalidMaxIter {
                caller: "SolverGmres::with_options".to_string(),
                max_iter: max_outer,
            });
        }

        // set number of threads
        faer::set_global_parallelism(Par::Rayon(NonZeroUsize::new(num_thread).expect("Number of threads must be positive")));

        // return
        Ok(SolverGmres {
            tol,
            restart,
            max_outer,
        })
    }
}
