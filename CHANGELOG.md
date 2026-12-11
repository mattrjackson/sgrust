# Change log
<!-- Template:
## [version] — YYYY-MM-DD

### Security
### Added
### Changed
### Deprecated
### Removed
### Fixed
-->
# [0.8.8]

### Added
Added anisotropic refinement support to `UserDefinedRefinement` (both `const_generic` and `dynamic`) via `eval_per_dimension` and an optional `UserPerDimensionRefinementFunction` callback (`with_per_dimension`). When no custom per-dimension callback is supplied, `eval_per_dimension` falls back to the same level-weighting heuristic as `SurplusRefinement`.

# [0.8.7]

### Fixed
Fixed cached const-generic linear-grid interpolation when points have different child structure across dimensions, including asymmetrically refined boundary grids and unrefined full grids without boundaries. Recursive evaluation now uses the current point's leaf state across all dimensions instead of the leaf state of the last dimension visited. This also fixes immutable `f32`/`f64` evaluation and boundary traversal after recursive resets, without changing coefficients or adjacency storage.

# [0.8.6]

### Added
Added global adaptive refinement support for `CombinationSparseGrid`, including refinement proposals, applying externally evaluated candidate values, and the `refine_with` convenience method.

### Changed
Updated `CombinationSparseGrid` generation to track tensor index sets and rebuild combination weights from the index set, allowing incremental sparse/full grid generation to match a fresh rebuild.
Updated combination-grid interpolation to correctly transform bounding-box coordinates to unit coordinates.
Added automatic 1D interpolation fast paths for dynamic and const-generic `LinearGrid` implementations, bypassing the general recursive iterator traversal for one-dimensional grids.
Optimized 1D `LinearGrid` cases, which now rely on interpolating directly between coordinate-sorted nodal values, with O(1) interval lookup for uniform 1D grids and binary-search fallback for non-uniform refined grids. In a 4097-node 1D boundary-grid interpolation benchmark, the direct interval path reduced dynamic interpolation time from about 139 ns/call to 21 ns/call (6.76x faster than the old recursive path), while const-generic interpolation improved from about 45 ns/call to 14 ns/call (3.28x faster than the full recursive path).
Cleaned up `CombinationSparseGrid::integral_fast()` by passing the values slice directly to `ArrayView2::from_shape()`.
Cleaned up a combination-grid integration test by removing a redundant default struct update from `GenerationOptions`.
Other changed files are cleanup for clippy warnings.

### Removed
Removed the `kdtree` dependency from combination-grid node lookup. The combination grid construction instead uses a hash-map based node lookup using unit-coordinate keys.

# [0.8.5] — 2026-03-16

### Breaking
### Security
### Added
### Changed
### Deprecated
### Removed
Removed IndexMap dependency
### Fixed
Fixed bugs in coarsening function that led to inaccurate surplus evaluation, and inadvertent reordering of values.


# [0.8.4] — 2026-03-07

### Breaking
### Security
### Added
### Changed
Further improvement to SIMD support after profiling. 
### Deprecated
### Removed
### Fixed
Complete implementation of Float trait (added abs() and min())


# [0.8.3] — 2026-02-24

### Breaking
### Security
### Added
Added SIMD support
Updated rkyv and serde deserialize methods that ensure `update_adjacency_data` is run.
### Changed
### Deprecated
### Removed
### Fixed
Correct bug in `find_required_boundary_nodes` used by coarsening feature.

# [0.8.2] — 2026-02-07

### Breaking
### Security
### Added
### Changed
### Deprecated
### Removed
### Fixed
Fixed bug in `len()` function for `CombinationSparseGrid` when ndim=0 (now returns 0)

## [0.8.1] — 2026-01-30

### Breaking
### Security
### Added
### Changed
### Deprecated
### Removed
### Fixed
Fixed bug in adjacency iterators, corrected incorrect boundary handling in coarsening. Still investigating why u32::MAX rarely returned by `right_zero`.

## [0.8.0] — 2026-01-29

### Breaking
All serialization/deserialization methods have been modified. The hash is now stored instead of the adjacency data, and instead the adjacency data is constructed after deserializing, when using the `read` or `read_buffer` methods. This results in massive reduction in overhead associated with storing the adjacency data.
### Security
### Added
Added `interpolate_with_state` to allow (slightly) more efficient interpolation on dynamic linear grids.
Added level_one and right_zero indices tracking to adjacency data to speed up interpolation. Overhauled `AdjacenyData` to minimize memory footprint.
### Changed
Unified serialization methods.
Also, see breaking changes.  
### Deprecated
### Removed
### Fixed
Fixed interpolation bug for a level 0 grid with a single point.

## [0.7.0] — 2026-01-18

### Security
### Added
Added `write_buffer` method to serialize a grid to buffer.
Added point as an input to `UserRefinementFunction`, which permits advanced spatial refinement.
### Changed
The `save` methods are have been renamed to `write` to be consistent with the `read` methods.
Serialization methods (`read`, `read_buffer`, `write`, `write_buffer`) now takes a `SerializationFormat` enum as an argument. This can be used to write grids in a variety of formats, including JSON, rkyv, and bitcode.
### Deprecated
### Removed
### Fixed
Fixed interpolation bug for a level 0 grid with a single point.

## [0.6.0] — 2025-07-10

### Security
### Added
Created vector-based data structures for `LinearGrid`. This is generally (much) easier to integrate with other languages than the const generics. Note that the dynamic `LinearGrid` is quite a bit slower than the const generic version. Will be working on closing the performance gap, but as things currently stand, generally seeing a 30-50% performance hit from the dynamic `LinearGrid` compared to the const generic variant.
### Changed
The current const-generic based `LinearGrid` has been moved under the `const-generic` module. The combination grid has been moved under the `dynamic` module.
### Deprecated
### Removed
### Fixed

## [0.5.2] — 2025-06-17

### Security
### Added
### Changed
Added an additional parameter to the refinement function to pass in the grid points.
### Deprecated
### Removed
### Fixed


## [0.5.1] — 2025-06-15

### Security
### Added
### Changed
### Deprecated
### Removed
### Fixed
Removed debug section from `iterate_refinable_points` that prevented refinement above level 16.


## [0.5.0] — 2025-06-08

### Security
### Added
1. `RefinementMode` to allow switching between isotropic and anisotropic refinement. 
2. `RefinementOptions` to store refinement options. This includes the refinement threshold, the `RefinementMode`, and an optional parameter to specify the max level limits.
### Changed
The refinement function now takes a `RefinementOptions` input rather than a single floating point threshold.
### Deprecated
### Removed
### Fixed

## [0.4.6] — 2025-05-20

### Security
### Added
### Changed
Modified the refinement functor and removed the threshold method. We now pass in the threshold to the coarsen or refinement calls directly.
### Deprecated
### Removed
### Fixed
Corrected bug in `coarsen` function that on rare occasions could result in the zero index node being removed.

## [0.4.5] — 2025-05-18

### Security
### Added
### Changed
1. Upgraded to bincode 2.x. 
2. Minor performance improvements 
3. Modified refinement and coarsening functors to calculation values for all points in the refinement iteration, rather than individually. This can be significantly faster depending when calling the library outside of Rust.
### Deprecated
### Removed
### Fixed
Corrected bug in `coarsen` function that on rare occasions could result in the zero index node being removed.


## [0.4.4] — 2025-04-29

### Security
### Added
### Changed
### Deprecated
### Removed
### Fixed
Corrected bug in `coarsen` function that on rare occasions could result in the zero index node being removed.

## [0.4.3] — 2025-04-22

### Security
### Added
### Changed
### Deprecated
### Removed
Removed unneeded print statements that were used for debugging.
### Fixed


## [0.4.2] — 2025-02-08

### Security
### Added
### Changed
Modified the adjacency data to also store the left level zero, which can significantly speed up interpolation for smaller grids with boundaries.
### Deprecated
### Removed
### Fixed


## [0.4.1] — 2025-01-27

### Security
### Added
### Changed
Corrected a bug when deserializing grids.
### Deprecated
### Removed
### Fixed

## [0.4.0] — 2025-01-18

### Security
### Added
### Changed
Significant cleanup of data structures following 0.3.x enhancements. This introduces breaking changes with 0.3.x and ealier. Adjacency data is now serialized by default. 
### Deprecated
### Removed
### Fixed

## [0.3.3] — 2025-01-10

### Security
### Added
### Changed
Slightly improve performance for larger grids by removing needless allocations in boundary evalution. 
### Deprecated
### Removed
### Fixed

## [0.3.2] — 2024-12-25

### Security
### Added
Added a new test `check_grid_refinement_parallel` to ensure `update_values_parallel` works as intended.
### Changed
Fixed a bug in `update_values_parallel` that resulted in the newly computed values not being added to the grid. 
### Deprecated
### Removed
### Fixed


## [0.3.1] — 2024-12-25

### Security
### Added
### Changed
### Deprecated
### Removed
Removed asserts that are no longer needed (and were incorrect) in `AdjacencyGridIterator`. 
### Fixed

## [0.3.0] — 2024-12-25

### Security
### Added
### Changed
Reduced memory overhead of `AdjacencyGridIterator` further. This is a breaking change for serializing/deserializing a `LinearGrid`. Overall this is within 2% of the performance of the original methodology rather required 68 bytes of overhead * number of points * number of dimensions vs 20 bytes of overhead * number of points * number of dimensions.
### Deprecated
### Removed
### Fixed

## [0.2.2] — 2024-12-23

### Security
### Added
1. Created new methods, `update_refined_values` and `refine_iteration` to provide an alternate interface to iteratively call the refinement function and update the values.  
2. Created new methods `update_values` and `update_values_parallel` to provide an easier way to update the base grid values. 
### Changed
Reduced memory overhead of `AdjacencyGridIterator` by 2x. This also appears to improve performance by 10-20%. This is a breaking change for serializing/deserializing a `LinearGrid`.
### Deprecated
### Removed
### Fixed

## [0.2.1] — 2024-12-20

### Security
### Added
Created a new `refine_parallel` method for the `SparseGrid` trait. The results in values being filled for the refined nodes in parallel.
### Changed
`RefinementFunctor` must now implement Send + Sync.
### Deprecated
### Removed
Removed the useless sorting in the `refine` function. Presently we do not limit the number of nodes to refine in a given iteration.
### Fixed

## [0.2.0] — 2024-12-16

### Security
### Added
### Changed
Improved performance of `CombinationGrid` interpolation by ~40%. It is now on par with the performance of TASMANIAN.
### Deprecated
### Removed
### Fixed

## [0.1.1] — 2024-12-14

### Security
### Added
### Changed
### Deprecated
### Removed
Removed unused tests file.
### Fixed

## [0.1.0] — 2024-12-14

### Security
### Added
Initial commit of base capabilities
### Changed
### Deprecated
### Removed
### Fixed
