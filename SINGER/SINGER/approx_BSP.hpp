//
//  approx_BSP.hpp
//  SINGER
//
//  Created by Yun Deng on 8/15/23.
//

#ifndef approx_BSP_hpp
#define approx_BSP_hpp

#include <stdio.h>
#include <cstring>
#include <deque>
#include <fstream>
#include "Tree.hpp"
#include "Coalescent_calculator.hpp"
#include "approx_coalescent_calculator.hpp"
#include "Interval.hpp"
#include "Emission.hpp"
#include "Binary_emission.hpp"
#include "Polar_emission.hpp"

using ApproxIntervalPtr = Interval *;

class approx_BSP {
    
public:
    
    // basic setup
    double cut_time = 0.0;
    double cutoff = 0;
    double epsilon = 1e-30;
    shared_ptr<Emission> eh;
    set<double> check_points = {};
    
    // pruning parameters
    double rho_unit = 0;
    int grace_period = 0;
    double penalty = 1;
    
    // hmm running results
    vector<double> rhos = {};
    vector<double> recomb_sums = {}; // length: number of blocks - 1
    vector<double> weight_sums = {}; // length: number of blocks
    
    // hmm states
    int curr_index = 0;
    deque<Interval> interval_pool = {};
    map<int, vector<ApproxIntervalPtr>>  state_spaces = {{INT_MAX, {}}};
    vector<ApproxIntervalPtr> curr_intervals = {};
    vector<ApproxIntervalPtr> temp_intervals = {};
    map<int, vector<double>> times = {{INT_MAX, {}}};
    map<int, vector<double>> weights = {{INT_MAX, {}}};
    
    // coalescent computation
    shared_ptr<approx_coalescent_calculator> cc;
    
    // transfer at recombinations
    map<Interval_info, pair<vector<double>, vector<ApproxIntervalPtr>>> transfer_map = {};
    vector<double> query_states = {};
    
    // cache:
    double prev_rho = -1;
    double prev_theta = -1;
    Node_ptr prev_node = nullptr;
    
    // vector computation:
    int dim = 0;
    double recomb_sum = 0;
    double weight_sum = 0;
    vector<double> temp = {};
    vector<double> time_points = {};
    vector<double> raw_weights = {};
    vector<uint8_t> is_full = {};
    vector<double> recomb_probs = {};
    vector<double> one_minus_rp = {};
    vector<double> recomb_weights = {};
    vector<double> null_emit_probs = {};
    vector<double> mut_emit_probs = {};
    int sample_index = -1;
    vector<double> trace_back_probs = {};
    vector<double> fp_data = {};
    vector<size_t> fp_offsets = {};
    size_t fp_size = 0;

    inline double *alloc_fp_row(int d) {
        size_t off = fp_size;
        fp_offsets.push_back(off);
        fp_size = off + d;
        if (fp_size > fp_data.size()) {
            size_t new_cap = max(fp_size, fp_data.size() * 2);
            fp_data.resize(new_cap);
        }
        return fp_data.data() + off;
    }
    
    // states after pruning:
    bool states_change = false;
    set<Branch> valid_branches = {};
    
    approx_BSP();
    
    ~approx_BSP();
    
    void reserve_memory(int length);
    
    void reset();
    
    void start(set<Branch> &branches, double t);
    
    void start(Tree &tree, double t);
    
    void set_cutoff(double x);
    
    void set_emission(shared_ptr<Emission> e);
    
    void set_check_points(set<double> &p);
    
    void forward(double rho); // forward pass when there is no recombination (without emission). Also update recomb_sums and weight_sums.
    
    void forward_and_null_emit(double rho, double theta, const Node_ptr &query_node);
    
    void transfer(Recombination &r); // forward pass when there is a recombination (without emission), and add a transition object. Also update active intervals, recomb_sums and weight_sums.

    double get_recomb_prob(double rho, double t);
    
    void null_emit(double theta, const Node_ptr &query_node);
    
    void mut_emit(double theta, double bin_size, const set<double> &mut_set, const Node_ptr &query_node);
    
    void mut_emit_vec(double theta, double bin_size, const vector<double> &mut_vec, const Node_ptr &query_node);
    
    map<double, Branch> sample_joining_branches(int start_index, vector<double> &coordinates);
    
    void set_dimensions();
    
    void compute_recomb_probs(double rho);
    
    void compute_recomb_weights(double rho);
    
    void compute_null_emit_prob(double theta, const Node_ptr &query_node);
    
    void compute_mut_emit_probs(double theta, double bin_size, const set<double> &mut_set, const Node_ptr &query_node);
    
    void transfer_helper(const Interval_info &next_interval, ApproxIntervalPtr prev_interval, double w);
    
    void transfer_helper(const Interval_info &next_interval);
    
    void add_new_branches(Recombination &r);
    
    void compute_interval_info();
    
    void sanity_check(Recombination &r);
    
    void generate_intervals(Recombination &r);
    
    double get_overwrite_prob(Recombination &r, double lb, double ub);
    
    void process_interval(Recombination &r, int i);
    
    void process_source_interval(Recombination &r, int i);
    
    void process_target_interval(Recombination &r, int i);
    
    void process_other_interval(Recombination &r, int i);
    
    double random();
    
    int get_prev_breakpoint(int x);
    
    vector<ApproxIntervalPtr> &get_state_space(int x);
    
    vector<double> &get_time_points(int x);
    
    vector<double> &get_raw_weights(int x);
    
    int get_interval_index(ApproxIntervalPtr interval, vector<ApproxIntervalPtr> &intervals);
    
    void simplify(map<double, Branch> &joining_branches);
    
    ApproxIntervalPtr sample_curr_interval(int x);
    
    ApproxIntervalPtr sample_prev_interval(int x);
    
    ApproxIntervalPtr sample_source_interval(ApproxIntervalPtr interval, int x);
    
    int trace_back_helper(ApproxIntervalPtr interval, int x);
    
    double avg_num_states();
    
};

#endif /* approx_BSP_hpp */
