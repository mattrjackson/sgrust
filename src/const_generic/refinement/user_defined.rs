use crate::const_generic::{algorithms::refinement::RefinementFunctor, storage::PointIterator};

///
/// A function that computes a scalar error estimate at a single grid point
/// for isotropic refinement and coarsening.
///
/// # Arguments
/// - `point`: Real-space coordinates of the grid point (`&[f64; D]`).
/// - `alpha`: Surplus coefficients at the grid point (`&[f64; DIM_OUT]`).
/// - `values`: Function values at the grid point (`&[f64; DIM_OUT]`).
///
/// # Returns
/// Scalar error estimate for the grid point (`f64`).
///
pub type UserRefinementFunction<const D: usize, const DIM_OUT: usize> = dyn Fn(&[f64; D], &[f64; DIM_OUT], &[f64; DIM_OUT]) -> f64 + Send + Sync;

///
/// A function that computes per-dimension error estimates at a single grid point
/// for anisotropic refinement.
///
/// # Arguments
/// - `point`: Real-space coordinates of the grid point (`&[f64; D]`).
/// - `alpha`: Surplus coefficients at the grid point (`&[f64; DIM_OUT]`).
/// - `values`: Function values at the grid point (`&[f64; DIM_OUT]`).
///
/// # Returns
/// Per-dimension error estimates for the grid point (`[f64; D]`).
///
pub type UserPerDimensionRefinementFunction<const D: usize, const DIM_OUT: usize> = dyn Fn(&[f64; D], &[f64; DIM_OUT], &[f64; DIM_OUT]) -> [f64; D] + Send + Sync;
pub struct UserDefinedRefinement<'a, const D: usize, const DIM_OUT: usize>
{
    pub fun_eval: &'a UserRefinementFunction<D, DIM_OUT>,
    pub fun_eval_per_dimension: Option<&'a UserPerDimensionRefinementFunction<D, DIM_OUT>>,
}

impl<'a, const D: usize, const DIM_OUT: usize> UserDefinedRefinement<'a, D, DIM_OUT>
{
    pub fn new(fun_eval: &'a UserRefinementFunction<D, DIM_OUT>) -> Self
    {
        Self {
            fun_eval,
            fun_eval_per_dimension: None,
        }
    }

    pub fn with_per_dimension(mut self, fun_eval_per_dimension: &'a UserPerDimensionRefinementFunction<D, DIM_OUT>) -> Self
    {
        self.fun_eval_per_dimension = Some(fun_eval_per_dimension);
        self
    }
}

impl<const D: usize, const DIM_OUT: usize> RefinementFunctor<D, DIM_OUT> for UserDefinedRefinement<'_, D, DIM_OUT>
{
    fn eval(&self, points: PointIterator<D>, alpha: &[[f64; DIM_OUT]], values: &[[f64; DIM_OUT]]) -> Vec<f64> {
        points
            .zip(alpha.iter().zip(values.iter()))
            .map(|(point, (alpha_i, values_i))| {
                (self.fun_eval)(&point, alpha_i, values_i)
            })
            .collect()
    }

    fn eval_per_dimension(&self, points: PointIterator<D>, alpha: &[[f64; DIM_OUT]], values: &[[f64; DIM_OUT]]) -> Vec<Vec<f64>> {
        if let Some(fun_per_dim) = self.fun_eval_per_dimension {
            return points
                .zip(alpha.iter().zip(values.iter()))
                .map(|(point, (alpha_i, values_i))| (fun_per_dim)(&point, alpha_i, values_i).to_vec())
                .collect();
        }

        let grid_points = points.data;
        points
            .zip(grid_points.iter())
            .zip(alpha.iter().zip(values.iter()))
            .map(|((coord, grid_point), (alpha_i, values_i))| {
                let error = (self.fun_eval)(&coord, alpha_i, values_i);
                let max_level = grid_point.level_max() as f64;
                let min_level = grid_point.level_min() as f64;
                let level_range = (max_level - min_level).max(1.0);

                (0..D)
                    .map(|d| {
                        let level_factor = 1.0 + (grid_point.level[d] as f64 - min_level) / level_range;
                        error * level_factor
                    })
                    .collect()
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::const_generic::{
        algorithms::refinement::{RefinementMode, RefinementOptions},
        grids::linear_grid::LinearGrid,
        refinement::surplus::SurplusRefinement,
    };

    #[test]
    fn default_eval_per_dimension_matches_surplus_refinement_heuristic() {
        let mut grid = LinearGrid::<2, 1>::new();
        grid.sparse_grid_with_boundaries([3, 2]).expect("grid creation failed");
        grid.update_values(&|p| [(p[0] * 4.0).sin() + 0.1 * p[1]]);

        let user_refinement = UserDefinedRefinement::new(&|_, alpha, _| alpha[0].abs());
        let expected = SurplusRefinement::<2, 1>.eval_per_dimension(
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
        let mut grid = LinearGrid::<2, 1>::new();
        grid.full_grid_with_boundaries(2).expect("grid creation failed");
        grid.update_values(&|p| [p[0] * p[0] + p[1]]);

        let initial_max_l0 = grid.storage().nodes().iter().map(|n| n.level[0]).max().unwrap();
        let initial_max_l1 = grid.storage().nodes().iter().map(|n| n.level[1]).max().unwrap();

        let functor = UserDefinedRefinement::new(&|_, alpha, _| alpha[0].abs())
            .with_per_dimension(&|_, _, _| [1.0, 0.0]);

        let mut options = RefinementOptions::new(0.5);
        options.refinement_mode = RefinementMode::Anisotropic;

        grid.refine(&functor, &|p| [p[0] * p[0] + p[1]], options, 2)
            .expect("anisotropic refinement failed");

        let final_max_l0 = grid.storage().nodes().iter().map(|n| n.level[0]).max().unwrap();
        let final_max_l1 = grid.storage().nodes().iter().map(|n| n.level[1]).max().unwrap();

        assert!(final_max_l0 > initial_max_l0, "dim 0 should be refined");
        assert_eq!(final_max_l1, initial_max_l1, "dim 1 should not be refined");
    }
}