//
//  TSP.hpp
//  SINGER
//
//  Created by Yun Deng on 9/25/23.
//

#ifndef TSP_hpp
#define TSP_hpp

#include <stdio.h>
#include <cstring>
#include <deque>
#include "random_utils.hpp"
#include "Interval.hpp"
#include "Emission.hpp"

class TSP {
    
public:
    
    double cut_time = 0;
    double lower_bound = 0;
    double exp_cut_plus_lb = 2.0;
    inline void set_lower_bound(double lb) {
        lower_bound = lb;
        exp_cut_plus_lb = exp(cut_time) + exp(lower_bound);
    }
    double gap = 0;
    int min_num = 1;
    double epsilon = 1e-7;
    set<double> check_points = {};
    shared_ptr<Emission> eh;
    static int counter;
    
    TSP();
    
    ~TSP();
    
    void set_gap(double q);
    
    void set_emission(shared_ptr<Emission> e);
    
    void set_check_points(set<double> &p);
    
    void reserve_memory(int length);
    
    void reset();
    
    void start(Branch &branch, double t);
    
    void set_interval_constraint(Recombination &r);
    
    void set_point_constraint(Recombination &r);
    
    Interval *search_point_interval(Recombination &r);
    
    void transfer(Recombination &r, Branch &prev_branch, Branch &next_branch);
    
    void recombine(Branch &prev_branch, Branch &next_branch);
    
    void forward(double rho);
    
    void forward_and_null_emit(double rho, double theta, const Node_ptr &query_node);
    
    void null_emit(double theta, const Node_ptr &query_node);
    
    void mut_emit(double theta, double bin_size, const set<double> &mut_set, const Node_ptr &query_node);
    
    map<double, Node_ptr > sample_joining_nodes(int start_index, vector<double> &coordinates);
    
// private:

    int curr_index = 0;
    Branch curr_branch = Branch();
    deque<Interval> interval_pool = {};
    vector<Interval *> curr_intervals = {};
    vector<uint8_t> is_non_point = {};
    map<int, vector<Interval *>>  state_spaces = {{INT_MAX, {}}};
    map<Interval *, Interval *> source_interval = {};
    
    vector<double> rhos = {}; // length: number of blocks - 1
    vector<double> thetas = {}; // length: number of blocks
    
    vector<double> lower_sums = {};
    vector<double> upper_sums = {};
    vector<double> diagonals = {};
    vector<double> bases = {};
    vector<double> factors = {};
    vector<double> lower_diagonals = {};
    vector<double> upper_diagonals = {};
    
    double prev_rho = -1;
    double prev_theta = -1;
    Node_ptr prev_node = nullptr;
    
    int dim = 0;
    vector<double> temp = {};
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
    vector<double> emissions = vector<double>(4);
    
    double recomb_cdf(double s, double t);
    
    double recomb_prob(double s, double t1, double t2);
    
    double non_recomb_prob(double rho, double s);
    
    double standard_recomb_cdf(double rho, double s, double t);
    
    double psmc_cdf(double rho, double s, double t);
    
    double psmc_cdf_gt(double rho, double s, double t, double exp_neg_rho_ls);
    
    double psmc_prob(double rho, double s, double t1, double t2);
    
    double get_exp_quantile(double p);
    
    vector<double> generate_grid(double lb, double ub);
    
    double random();
    
    double get_prop(double lb1, double ub1, double lb2, double ub2);
    
    void set_dimensions();
    
    void compute_null_emit_probs(double theta, const Node_ptr &query_node);
    
    void compute_mut_emit_probs(double theta, double bin_size, const set<double> &mut_set, const Node_ptr &query_node);
    
    void compute_diagonals(double rho);
    
    void compute_lower_diagonals(double rho);
    
    void compute_upper_diagonals(double rho);
    
    void compute_lower_sums();
    
    void compute_upper_sums();
    
    void compute_factors();
    
    void compute_emissions(const set<double> &mut_set, const Branch &branch, const Node_ptr &node);
    
    void compute_trace_back_probs(double rho, Interval *interval, vector<Interval *> &intervals);
    
    void sanity_check(Recombination &r);
    
    void transfer_intervals(Recombination &r, Branch &prev_branch, Branch &next_branch);
    
    void generate_intervals(Branch &next_branch, double lb, double ub);
    
    vector<Interval *> &get_state_space(int x);
    
    int get_interval_index(Interval *interval, vector<Interval *> &intervals);
    
    int get_prev_breakpoint(int x);
    
    Interval *sample_curr_interval(int x);
    
    Interval *sample_prev_interval(Interval *interval, int x);
    
    Interval *sample_source_interval(Interval *interval, int x);
    
    Interval *sample_recomb_interval(Interval *interval, int x);
    
    int trace_back_helper(Interval *interval, int x);
    
    double sample_time(double lb, double ub);
    
    double exp_median(double lb, double ub);
    
    Node_ptr sample_joining_node(Interval *interval);
};


#endif /* TSP_hpp */
