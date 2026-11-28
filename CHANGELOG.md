# Changelog

Notable changes to ToMATo are recorded here.

## Unreleased

- Use union-find for cluster merges and keep the live peak at multiway saddles.
- Scan upper neighbors without allocating filtered lists and defer creation of
  merge records. Large floating-point inputs use packed density keys with
  exact ordering when prefixes collide.
- Reuse the radius-query buffer and build proximity-graph adjacency lists in
  bulk. Large low-dimensional Float64 radius graphs can use a dual-tree
  search with fallback to the point queries near the radius cutoff.
- Count and fill the adjacency lists in two passes over a bounded spatial
  grid for large two- and three-dimensional radius graphs.
- Compute a radius graph and Euclidean k-nearest-neighbor densities together
  with `proximity_graph_and_density`, reusing the radius neighbors.
- Run prominence merges on the original basins and skip the union pass
  when the cutoff is too small to merge any peaks.
- Prepare basin contacts once for repeated prominence cuts. Return compact
  point labels or reuse a caller-owned label vector for repeated queries.
- Prepare repeated cuts directly from a point cloud with compact radius
  adjacency on eligible grids. Cache native code for common two- and
  three-dimensional Float64 workflows.

- Prepare the package for its first General registry release.
- Add complete dependency compatibility bounds, an MIT license, and Aqua
  quality checks.

## 0.2.0

- Add k-nearest-neighbor density estimation and proximity-graph construction.
- Provide the ToMATo clustering implementation used by the JuliaTDA ecosystem.
