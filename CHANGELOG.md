# Changelog

All notable changes in this performance-optimized fork of [popgenmethods/SINGER](https://github.com/popgenmethods/SINGER) are documented below.

Every optimization was benchmarked and verified **bit-for-bit identical (`BYTE-EXACT`)** against the upstream `0.1.9-beta` release across all output files (`_nodes_`, `_branches_`, `_recombs_`, `_muts_`) on a fixed-seed test suite (20 haplotypes, 500 kb, 1,060 segregating sites, `Ne=10000`, `mu=1.5e-8`, `r=1.0e-8`, `-n 20 -thin 10 -seed 42`).

---

## Performance Summary

| Version | Mean Wall-Clock Time | Speedup vs. Prebuilt `0.1.9-beta` | Speedup vs. Source Baseline (`-O3 -g`) | Output Equivalence |
| :--- | :---: | :---: | :---: | :---: |
| Upstream source baseline (`GCC 13.3 -O3 -g`) | `5.709 s` | — | `1.00×` | Reference |
| Prebuilt `0.1.9-beta` release (`GCC 12.4 -O3 -g`) | `5.200 s` | `1.00×` | `1.10×` | **BYTE-EXACT** |
| **Optimized build (all 20 samples written)** | **`2.763 s`** | **`1.88×`** | **`2.07×`** | **BYTE-EXACT** |
| **Optimized build (`-skip_burnin 19`)** | **`2.612 s`** | **`1.99×`** | **`2.19×`** | **BYTE-EXACT** (sample 19) |

---

## Detailed Changes

### Build & Compiler Flags
- **`SINGER/SINGER/beta_linux_compile.sh`**: Switched release compilation from `-O3 -g` to `-O3 -DNDEBUG -march=native -ffp-contract=off -flto=auto`.
  - `-DNDEBUG` removes millions of inner-loop `assert(...)` evaluations.
  - `-flto=auto` enables cross-translation-unit inlining.
  - `-march=native` enables local SIMD instructions while `-ffp-contract=off` disables FMA contraction to preserve exact IEEE-754 rounding and deterministic MCMC trajectories.

### Core C++ Engine Optimizations (All Bit-Exact)
1. **Eliminated `shared_ptr<Node>` atomic refcounting (`Node.hpp`, `Node.cpp`, `Branch.hpp`, `Tree.hpp`, `Tree.cpp`)**
   - Replaced `using Node_ptr = shared_ptr<Node>` with non-owning raw `Node*` backed by a pointer-stable `static std::deque<Node>` arena in `new_node(double)`.
   - Halved `Branch` size from 32 bytes to 16 bytes and removed >24M atomic reference-count operations per run.
2. **Inlined and streamlined `Branch` and `Node` comparisons (`Branch.hpp`, `Branch.cpp`, `Node.hpp`, `Interval.hpp`, `Interval.cpp`)**
   - Passed `Node_ptr` and `Branch` by const-reference in `compare_node`, `Interval`, and `Interval_info`.
   - Short-circuited `compare_node` and `Branch::operator<` on pointer equality and moved `Branch::operator<`, `==`, and `!=` inline into `Branch.hpp`.
3. **Flattened `Tree` storage (`Tree.hpp`, `Tree.cpp`)**
   - Replaced `Tree::children` (`unordered_map<Node_ptr, unordered_set<Node_ptr>>`, which triggered >9M hash-table rehashes) with a flat sorted vector `FlatChildrenMap` holding an inline `SmallChildren` (3-slot fixed array).
   - Replaced `Tree::parents` (`std::map<Node_ptr, Node_ptr, compare_node>`) with an L1-cache-resident sorted flat vector `FlatParentMap` preserving exact `compare_node` iteration order.
4. **Flattened HMM forward buffers & pooled `Interval` allocations (`approx_BSP.hpp/.cpp`, `TSP.hpp/.cpp`)**
   - Replaced `vector<vector<double>> forward_probs` (which allocated a new heap vector at every genomic bin) with a contiguous `fp_data` buffer + `fp_offsets` index and raw-pointer `alloc_fp_row`.
   - Replaced per-interval `new Interval` / `shared_ptr<Interval>` heap allocations (>730K per run) with `std::deque<Interval> interval_pool`.
   - Merged `approx_BSP::transfer_weights` and `transfer_intervals` into a single `transfer_map` (halving red-black tree lookups) and cached `is_full` / `is_non_point` flags.
   - Changed `TSP::get_state_space(int)` to return by reference instead of copying the interval vector on every traceback step.
5. **Fused HMM forward + null-emission passes & reused `Threader_smc` (`approx_BSP.hpp/.cpp`, `TSP.hpp/.cpp`, `Threader_smc.hpp/.cpp`, `Sampler.cpp`)**
   - Added `forward_and_null_emit(...)` to `approx_BSP` and `TSP` to fuse the forward transition and null emission on empty bins (~95% of bins), plus precomputed `one_minus_rp[i] = 1 - recomb_probs[i]`.
   - Added `reset()` to `approx_BSP`, `TSP`, and `Threader_smc`, reusing a single `Threader_smc` instance across all rethread moves in `Sampler::internal_sample()` to retain heap buffer capacity.
6. **Emission, coalescent, and mutation-lookup speedups (`Emission.hpp`, `Polar_emission.hpp/.cpp`, `Binary_emission.hpp/.cpp`, `approx_coalescent_calculator.hpp/.cpp`, `Node.hpp/.cpp`)**
   - Passed `const Branch &` and `const Node_ptr &` through all `Emission` virtual methods and eliminated `std::pow()` for 0/1 mutation counts.
   - Added `Polar_emission::mut_emit_vec` + `approx_BSP::mut_emit_vec` using a reused `std::vector<double>` (instead of per-bin `std::set<double>`) and hoisted `query_node->get_state(m)` outside the state loop.
   - Added `approx_coalescent_calculator::prob_and_median` to share `exp(-0.5 * (x - cut_time))` evaluations across probability and median calculations.
   - Cached `exp(cut_time) + exp(lower_bound)` and reused `stay_prob` across `TSP::psmc_cdf` and `TSP::compute_diagonals` / `compute_lower_diagonals` / `compute_upper_diagonals`.
   - Added a flat sorted `mut_vec` + integer cursor `mut_idx` to `Node::get_state()` to avoid `std::map` pointer chasing across >11M state queries.

### New CLI Option
- **`-skip_burnin <K>` (`main.cpp`, `Sampler.hpp/.cpp`, `singer_master`)**: Optional flag (default `0`) that skips writing `_nodes_`, `_branches_`, `_recombs_`, `_muts_` files and running `check_incompatibility()` / `count_flipping()` for the first `K` MCMC samples while keeping the RNG trajectory and post-burn-in outputs bit-for-bit identical.
