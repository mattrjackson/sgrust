use crate::dynamic::{algorithms::refinement::RefinementFunctor, storage::PointIterator};

///
/// A function that computes a scalar error estimate at a single grid point
/// for isotropic refinement and coarsening.
///
/// # Arguments
/// - `alpha`: Surplus coefficients at the grid point (`&[f64]`, length `num_outputs`).
/// - `values`: Function values at the grid point (`&[f64]`, length `num_outputs`).
///
/// # Returns
/// Scalar error estimate for the grid point (`f64`).
///
pub type UserRefinementFunction = dyn Fn(&[f64], &[f64]) -> f64 + Send + Sync;

///
/// A function that computes per-dimension error estimates at a single grid point
/// for anisotropic refinement.
///
/// # Arguments
/// - `alpha`: Surplus coefficients at the grid point (`&[f64]`, length `num_outputs`).
/// - `values`: Function values at the grid point (`&[f64]`, length `num_outputs`).
///
/// # Returns
/// Per-dimension error estimates for the grid point (`Vec<f64>`, length `num_inputs`).
///
pub type UserPerDimensionRefinementFunction = dyn Fn(&[f64], &[f64]) -> Vec<f64> + Send + Sync;
pub struct UserDefinedRefinement<'a>
{
    pub fun_eval: &'a UserRefinementFunction,
    pub fun_eval_per_dimension: Option<&'a UserPerDimensionRefinementFunction>,
    pub num_inputs: usize,
    pub num_outputs: usize,
}

impl<'a> UserDefinedRefinement<'a>
{
    pub fn new(fun_eval: &'a UserRefinementFunction, num_inputs: usize, num_outputs: usize) -> Self
    {
        Self {
            fun_eval,
            fun_eval_per_dimension: None,
            num_inputs,
            num_outputs,
        }
    }

    pub fn with_per_dimension(mut self, fun_eval_per_dimension: &'a UserPerDimensionRefinementFunction) -> Self
    {
        self.fun_eval_per_dimension = Some(fun_eval_per_dimension);
        self
    }
}

impl RefinementFunctor for UserDefinedRefinement<'_>
{
    fn eval(&self, _points: PointIterator, alpha: &[f64], values: &[f64]) -> Vec<f64> {
        
        alpha.chunks_exact(self.num_outputs()).zip(values.chunks_exact(self.num_outputs())).map(|(alpha_i, values_i)|
        {
            (self.fun_eval)(alpha_i, values_i)
        }).collect()    
    }

    fn eval_per_dimension(&self, points: PointIterator, alpha: &[f64], values: &[f64]) -> Vec<Vec<f64>> {
        if let Some(fun_per_dim) = self.fun_eval_per_dimension {
            return alpha
                .chunks_exact(self.num_outputs())
                .zip(values.chunks_exact(self.num_outputs()))
                .map(|(alpha_i, values_i)| (fun_per_dim)(alpha_i, values_i))
                .collect();
        }

        let num_dims = self.num_inputs();
        let num_outputs = self.num_outputs();
        let storage = points.storage;

        storage
            .nodes()
            .zip(alpha.chunks_exact(num_outputs).zip(values.chunks_exact(num_outputs)))
            .map(|(point, (alpha_i, values_i))| {
                let error = (self.fun_eval)(alpha_i, values_i);
                let max_level = point.level_max() as f64;
                let min_level = point.level_min() as f64;
                let level_range = (max_level - min_level).max(1.0);

                (0..num_dims)
                    .map(|d| {
                        let level_factor = 1.0 + (point.level[d] as f64 - min_level) / level_range;
                        error * level_factor
                    })
                    .collect()
            })
            .collect()
    }
    
    fn num_outputs(&self) -> usize {
        self.num_outputs
    }
    
    fn num_inputs(&self) -> usize {
        self.num_inputs
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dynamic::{
        algorithms::refinement::{RefinementMode, RefinementOptions},
        grids::linear_grid::LinearGrid,
        refinement::surplus::SurplusRefinement,
    };

    #[test]
    fn default_eval_per_dimension_matches_surplus_refinement_heuristic() {
        let mut grid = LinearGrid::new(2, 1);
        grid.sparse_grid_with_boundaries(&[3, 2]).expect("grid creation failed");
        grid.update_values(&|p| vec![(p[0] * 4.0).sin() + 0.1 * p[1]]);

        let user_refinement = UserDefinedRefinement::new(&|alpha, _| alpha[0].abs(), 2, 1);
        let expected = SurplusRefinement(2, 1).eval_per_dimension(
            grid.storage().points(),
            grid.alpha(),
            grid.values(),
        );
        let actual = user_refinement.eval_per_dimension(
            grid.storage().points(),
            grid.alpha(),
            grid.values(),
        );

        assert_eq!(actual, expected);
    }

    #[test]
    fn custom_per_dimension_callback_drives_anisotropic_refinement() {
        let mut grid = LinearGrid::new(2, 1);
        grid.full_grid_with_boundaries(2).expect("grid creation failed");
        grid.update_values(&|p| vec![p[0] * p[0] + p[1]]);

        let initial_max_l0 = grid.storage().nodes().map(|n| n.level[0]).max().unwrap();
        let initial_max_l1 = grid.storage().nodes().map(|n| n.level[1]).max().unwrap();

        let functor = UserDefinedRefinement::new(&|alpha, _| alpha[0].abs(), 2, 1)
            .with_per_dimension(&|_, _| vec![1.0, 0.0]);

        let mut options = RefinementOptions::new(0.5);
        options.refinement_mode = RefinementMode::Anisotropic;

        grid.refine(&functor, &|p| vec![p[0] * p[0] + p[1]], options, 2)
            .expect("anisotropic refinement failed");

        let final_max_l0 = grid.storage().nodes().map(|n| n.level[0]).max().unwrap();
        let final_max_l1 = grid.storage().nodes().map(|n| n.level[1]).max().unwrap();

        assert!(final_max_l0 > initial_max_l0, "dim 0 should be refined");
        assert_eq!(final_max_l1, initial_max_l1, "dim 1 should not be refined");
    }
}