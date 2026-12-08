//
//  approx_BSP.cpp
//  SINGER
//
//  Created by Yun Deng on 8/15/23.
//

#include "approx_BSP.hpp"

approx_BSP::approx_BSP() {}

approx_BSP::~approx_BSP() {
    vector<double>().swap(fp_data);
    vector<size_t>().swap(fp_offsets);
    map<int, vector<ApproxIntervalPtr>>().swap(state_spaces);
    map<int, vector<double>>().swap(times);
    map<int, vector<double>>().swap(weights);
}

void approx_BSP::reserve_memory(int length) {
    fp_offsets.reserve(length + 1);
    if (fp_data.size() < (size_t)length * 32) {
        fp_data.resize((size_t)length * 32);
    }
    fp_size = 0;
    rhos.reserve(length);
    recomb_sums.reserve(length);
    weight_sums.reserve(length);
}

void approx_BSP::reset() {
    cut_time = 0.0;
    curr_index = 0;
    prev_rho = -1;
    prev_theta = -1;
    prev_node = nullptr;
    dim = 0;
    recomb_sum = 0;
    weight_sum = 0;
    sample_index = -1;
    states_change = false;
    fp_size = 0;
    fp_offsets.clear();
    rhos.clear();
    recomb_sums.clear();
    weight_sums.clear();
    curr_intervals.clear();
    temp_intervals.clear();
    temp.clear();
    interval_pool.clear();
    transfer_map.clear();
    valid_branches.clear();
    check_points.clear();
    state_spaces.clear();
    state_spaces[INT_MAX] = {};
    times.clear();
    times[INT_MAX] = {};
    weights.clear();
    weights[INT_MAX] = {};
    cc.reset();
}

void approx_BSP::start(set<Branch> &branches, double t) {
    cut_time = t;
    curr_index = 0;
    for (Branch b : branches) {
        if (b.upper_node->time > cut_time) {
            valid_branches.insert(b);
        }
    }
    double lb = 0;
    double ub = 0;
    double p = 0;
    ApproxIntervalPtr new_interval = nullptr;
    cc = make_shared<approx_coalescent_calculator>(cut_time);
    cc->start(valid_branches);
    for (const Branch &b : branches) {
        if (b.upper_node->time > cut_time) {
            lb = max(b.lower_node->time, cut_time);
            ub = b.upper_node->time;
            p = cc->prob(lb, ub);
            interval_pool.emplace_back(b, lb, ub, curr_index);
            new_interval = &interval_pool.back();
            new_interval->source_pos = curr_index;
            curr_intervals.push_back(new_interval);
            temp.push_back(p);
        }
    }
    cutoff = min(0.01, cutoff/curr_intervals.size()); // adjust cutoff based on number of states;
    {
        double *row = alloc_fp_row((int)temp.size());
        memcpy(row, temp.data(), temp.size() * sizeof(double));
    }
    weight_sums.push_back(0.0);
    set_dimensions();
    compute_interval_info();
    state_spaces[curr_index] = curr_intervals;
    temp.clear();
}

void approx_BSP::start(Tree &tree, double t) {
    cut_time = t;
    curr_index = 0;
    for (auto &x : tree.parents) {
        if (x.second->time > cut_time) {
            valid_branches.insert(Branch(x.first, x.second));
        }
    }
    double lb = 0;
    double ub = 0;
    double p = 0;
    ApproxIntervalPtr new_interval = nullptr;
    cc = make_shared<approx_coalescent_calculator>(cut_time);
    cc->start(valid_branches);
    for (auto &x : tree.parents) {
        if (x.second->time > cut_time) {
            lb = max(x.first->time, cut_time);
            ub = x.second->time;
            p = cc->prob(lb, ub);
            interval_pool.emplace_back(Branch(x.first, x.second), lb, ub, curr_index);
            new_interval = &interval_pool.back();
            new_interval->source_pos = curr_index;
            curr_intervals.push_back(new_interval);
            temp.push_back(p);
        }
    }
    cutoff = min(0.01, cutoff/curr_intervals.size()); // adjust cutoff based on number of states;
    {
        double *row = alloc_fp_row((int)temp.size());
        memcpy(row, temp.data(), temp.size() * sizeof(double));
    }
    weight_sums.push_back(0.0);
    set_dimensions();
    compute_interval_info();
    state_spaces[curr_index] = curr_intervals;
    temp.clear();
}

void approx_BSP::set_cutoff(double x) {
    cutoff = x;
}

void approx_BSP::set_emission(shared_ptr<Emission> e) {
    eh = e;
}

void approx_BSP::set_check_points(set<double> &p) {
    check_points = p;
}

void approx_BSP::forward(double rho) {
    rhos.push_back(rho);
    if (rho != prev_rho) {
        compute_recomb_probs(rho);
        compute_recomb_weights(rho);
        prev_rho = rho;
    }
    curr_index += 1;
    size_t prev_off = fp_offsets[curr_index - 1];
    double *cur_p = alloc_fp_row(dim);
    const double *prev_p = fp_data.data() + prev_off;
    const double *rp = recomb_probs.data();
    const double *omrp = one_minus_rp.data();
    const double *rw = recomb_weights.data();
    double rsum = 0.0;
    for (int i = 0; i < dim; i++) {
        rsum += rp[i] * prev_p[i];
    }
    recomb_sum = rsum;
    for (int i = 0; i < dim; i++) {
        cur_p[i] = prev_p[i]*omrp[i] + rsum*rw[i];
    }
    recomb_sums.push_back(recomb_sum);
    weight_sums.push_back(weight_sum);
}

void approx_BSP::forward_and_null_emit(double rho, double theta, const Node_ptr &query_node) {
    rhos.push_back(rho);
    if (rho != prev_rho) {
        compute_recomb_probs(rho);
        compute_recomb_weights(rho);
        prev_rho = rho;
    }
    if (theta != prev_theta or query_node != prev_node) {
        compute_null_emit_prob(theta, query_node);
        prev_theta = theta;
        prev_node = query_node;
    }
    curr_index += 1;
    size_t prev_off = fp_offsets[curr_index - 1];
    double *cur_p = alloc_fp_row(dim);
    const double *prev_p = fp_data.data() + prev_off;
    const double *rp = recomb_probs.data();
    const double *omrp = one_minus_rp.data();
    const double *rw = recomb_weights.data();
    const double *nep = null_emit_probs.data();
    double rsum = 0.0;
    for (int i = 0; i < dim; i++) {
        rsum += rp[i] * prev_p[i];
    }
    recomb_sum = rsum;
    double ws = 0.0;
    for (int i = 0; i < dim; i++) {
        double v = prev_p[i]*omrp[i] + rsum*rw[i];
        if (v > 0) {
            v = max(epsilon, v*nep[i]);
            ws += v;
        }
        cur_p[i] = v;
    }
    assert(ws > 0);
    for (int i = 0; i < dim; i++) {
        cur_p[i] /= ws;
    }
    recomb_sums.push_back(recomb_sum);
    weight_sums.push_back(weight_sum);
}

void approx_BSP::transfer(Recombination &r) {
    rhos.push_back(0);
    prev_rho = -1;
    prev_theta = -1;
    recomb_sums.push_back(0);
    weight_sums.push_back(0);
    sanity_check(r);
    curr_index += 1;
    transfer_map.clear();
    temp.clear();
    temp_intervals.clear();
    for (int i = 0; i < curr_intervals.size(); i++) {
        process_interval(r, i);
    }
    add_new_branches(r);
    generate_intervals(r);
    set_dimensions();
    cc->update(r);
    compute_interval_info();
    state_spaces[curr_index] = curr_intervals;
}

double approx_BSP::get_recomb_prob(double rho, double t) {
    double p = rho*(t - cut_time)*exp(-rho*(t - cut_time));
    return p;
}

void approx_BSP::null_emit(double theta, const Node_ptr &query_node) {
    compute_null_emit_prob(theta, query_node);
    prev_theta = theta;
    prev_node = query_node;
    double ws = 0;
    double *curr_probs = fp_data.data() + fp_offsets[curr_index];
    const double *nep = null_emit_probs.data();
    for (int i = 0; i < dim; i++) {
        if (curr_probs[i] > 0) {
            curr_probs[i] = max(epsilon, curr_probs[i]*nep[i]);
            ws += curr_probs[i];
        }
    }
    assert(ws > 0);
    for (int i = 0; i < dim; i++) {
        curr_probs[i] /= ws;
    }
}

void approx_BSP::mut_emit(double theta, double bin_size, const set<double> &mut_set, const Node_ptr &query_node) {
    compute_mut_emit_probs(theta, bin_size, mut_set, query_node);
    double ws = 0;
    double *curr_probs = fp_data.data() + fp_offsets[curr_index];
    const double *mep = mut_emit_probs.data();
    for (int i = 0; i < dim; i++) {
        if (curr_probs[i] > 0) {
            curr_probs[i] = max(epsilon, curr_probs[i]*mep[i]);
            ws += curr_probs[i];
        }
    }
    assert(ws > 0);
    for (int i = 0; i < dim; i++) {
        curr_probs[i] /= ws;
    }
}

void approx_BSP::mut_emit_vec(double theta, double bin_size, const vector<double> &mut_vec, const Node_ptr &query_node) {
    Polar_emission *pe = static_cast<Polar_emission *>(eh.get());
    query_states.resize(mut_vec.size());
    for (size_t k = 0; k < mut_vec.size(); k++) {
        query_states[k] = query_node->get_state(mut_vec[k]);
    }
    double ws = 0;
    double *curr_probs = fp_data.data() + fp_offsets[curr_index];
    for (int i = 0; i < dim; i++) {
        double mep = pe->mut_emit_vec(curr_intervals[i]->branch, time_points[i], theta, bin_size, mut_vec, query_states, query_node);
        if (curr_probs[i] > 0) {
            curr_probs[i] = max(epsilon, curr_probs[i]*mep);
            ws += curr_probs[i];
        }
    }
    assert(ws > 0);
    for (int i = 0; i < dim; i++) {
        curr_probs[i] /= ws;
    }
}

map<double, Branch> approx_BSP::sample_joining_branches(int start_index, vector<double> &coordinates) {
    prev_rho = -1;
    map<double, Branch> joining_branches = {};
    int x = curr_index;
    int y = 0;
    double pos = coordinates[x + start_index + 1];
    ApproxIntervalPtr interval = sample_curr_interval(x);
    Branch b = interval->branch;
    joining_branches[pos] = b;
    while (x >= 0) {
        vector<ApproxIntervalPtr> &intervals = get_state_space(x);
        assert(intervals[sample_index] == interval);
        x = trace_back_helper(interval, x);
        b = interval->branch;
        pos = coordinates[x + start_index];
        joining_branches[pos] = b;
        y = get_prev_breakpoint(x);
        if (x == 0) {
            break;
        } else if (x == y) {
            x -= 1;
            interval = sample_source_interval(interval, x);
            b = interval->branch;
        } else {
            x -= 1;
            interval = sample_prev_interval(x);
            b = interval->branch;
        }
    }
    simplify(joining_branches);
    return joining_branches;
}

void approx_BSP::set_dimensions() {
    dim = (int) curr_intervals.size();
    time_points.assign(dim, 0);
    raw_weights.assign(dim, 0);
    is_full.assign(dim, 0);
    recomb_probs.assign(dim, 0);
    one_minus_rp.assign(dim, 1);
    recomb_weights.assign(dim, 0);
    null_emit_probs.assign(dim, 0);
    mut_emit_probs.assign(dim, 0);
}

void approx_BSP::compute_recomb_probs(double rho) {
    if (prev_rho == rho) {
        return;
    }
    double rb = 0;
    for (int i = 0; i < dim; i++) {
        rb = get_recomb_prob(rho, time_points[i]);
        recomb_probs[i] = rb;
        one_minus_rp[i] = 1 - rb;
    }
}

void approx_BSP::compute_recomb_weights(double rho) {
    if (prev_rho == rho) {
        return;
    }
    for (int i = 0; i < dim; i++) {
        if (is_full[i]) {
            recomb_weights[i] = recomb_probs[i]*raw_weights[i];
        }
    }
    weight_sum = accumulate(recomb_weights.begin(), recomb_weights.end(), 0.0);
    for (int i = 0; i < dim; i++) {
        recomb_weights[i] /= weight_sum;
    }
}

void approx_BSP::compute_null_emit_prob(double theta, const Node_ptr &query_node) {
    if (theta == prev_theta and query_node == prev_node) {
        return;
    }
    for (int i = 0; i < dim; i++) {
        null_emit_probs[i] = eh->null_emit(curr_intervals[i]->branch, time_points[i], theta, query_node);
    }
}

void approx_BSP::compute_mut_emit_probs(double theta, double bin_size, const set<double> &mut_set, const Node_ptr &query_node) {
    for (int i = 0; i < dim; i++) {
        mut_emit_probs[i] = eh->mut_emit(curr_intervals[i]->branch, time_points[i], theta, bin_size, mut_set, query_node);
    }
}

void approx_BSP::transfer_helper(const Interval_info &next_interval, ApproxIntervalPtr prev_interval, double w) {
    auto &entry = transfer_map[next_interval];
    entry.first.push_back(w);
    entry.second.push_back(prev_interval);
}

void approx_BSP::transfer_helper(const Interval_info &next_interval) {
    transfer_map[next_interval];
}

void approx_BSP::add_new_branches(Recombination &r) { // add recombined branch and merging branch, if legal
    Interval_info next_interval;
    double lb = 0;
    double ub = 0;
    if (r.merging_branch != Branch() and r.merging_branch.upper_node->time > cut_time) {
        lb = max(cut_time, r.merging_branch.lower_node->time);
        ub = r.merging_branch.upper_node->time;
        next_interval = Interval_info(r.merging_branch, lb, ub);
        transfer_helper(next_interval);
    }
    if (r.recombined_branch != Branch() and r.recombined_branch.upper_node->time > cut_time) {
        lb = max(cut_time, r.recombined_branch.lower_node->time);
        ub = r.recombined_branch.upper_node->time;
        next_interval = Interval_info(r.recombined_branch, lb, ub);
        transfer_helper(next_interval);
    }
}

/*
void approx_BSP::compute_interval_info() {
    double t;
    double p;
    for (int i = 0; i < curr_intervals.size(); i++) {
        Interval_ptr interval = curr_intervals[i];
        p = cc->prob(interval->lb, interval->ub);
        t = cc->find_median(interval->lb, interval->ub);
        interval->weight = p;
        interval->time = t;
        raw_weights[i] = p;
        time_points[i] = t;
    }
    times[curr_index] = time_points;
    weights[curr_index] = raw_weights;
}
 */

void approx_BSP::compute_interval_info() {
    for (int i = 0; i < curr_intervals.size(); i++) {
        ApproxIntervalPtr interval = curr_intervals[i];
        if (interval->start_pos == curr_index) {
            auto pt = cc->prob_and_median(interval->lb, interval->ub);
            interval->weight = pt.first;
            interval->time = pt.second;
            raw_weights[i] = pt.first;
            time_points[i] = pt.second;
        } else {
            raw_weights[i] = interval->weight;
            time_points[i] = interval->time;
        }
        is_full[i] = interval->full(cut_time) ? 1 : 0;
    }
    times[curr_index] = time_points;
    weights[curr_index] = raw_weights;
}

void approx_BSP::sanity_check(Recombination &r) {
    double *curr_probs = fp_data.data() + fp_offsets[curr_index];
    for (int i = 0; i < curr_intervals.size(); i++) {
        ApproxIntervalPtr interval = curr_intervals[i];
        if (interval->lb == interval->ub and interval->lb == r.inserted_node->time and interval->branch != r.target_branch) {
            curr_probs[i] = 0;
        }
        if (interval->lb == interval->ub and interval->lb == r.inserted_node->time and interval->branch == r.target_branch and interval->node != r.inserted_node) {
            curr_probs[i] = 0;
        }
    }
}

void approx_BSP::generate_intervals(Recombination &r) {
    double lb;
    double ub;
    double p;
    ApproxIntervalPtr new_interval = nullptr;
    for (auto &x : transfer_map) {
        const Interval_info &interval = x.first;
        auto &w_vec = x.second.first;
        auto &i_vec = x.second.second;
        const Branch &b = interval.branch;
        lb = interval.lb;
        ub = interval.ub;
        p = accumulate(w_vec.begin(), w_vec.end(), 0.0);
        assert(!isnan(p));
        if (lb == max(cut_time, b.lower_node->time)) { // full intervals
            interval_pool.emplace_back(b, lb, ub, curr_index);
            new_interval = &interval_pool.back();
            temp_intervals.push_back(new_interval);
            temp.push_back(p);
            if (w_vec.size() > 0) {
                new_interval->source_weights = move(w_vec);
                new_interval->source_intervals = move(i_vec);
            }
        } else if (p > cutoff) { // partial intervals
            interval_pool.emplace_back(b, lb, ub, curr_index);
            new_interval = &interval_pool.back();
            temp_intervals.push_back(new_interval);
            temp.push_back(p);
            if (w_vec.size() > 0) {
                new_interval->source_weights = move(w_vec);
                new_interval->source_intervals = move(i_vec);
            }
            if (lb == ub) { // Need to find out where the point mass is from
                if (b == r.merging_branch and lb == r.deleted_node->time) {
                    new_interval->node = r.deleted_node; // creation of a new point mass
                } else {
                    assert(new_interval->source_intervals.size() == 1);
                    new_interval->node = new_interval->source_intervals.front()->node;
                }
            }
            if (new_interval->lb < new_interval->ub) {
                assert(new_interval->node == nullptr);
            } else {
                assert(new_interval->node != nullptr);
            }
        }
    }
    {
        double *row = alloc_fp_row((int)temp.size());
        memcpy(row, temp.data(), temp.size() * sizeof(double));
    }
    curr_intervals = move(temp_intervals);
}

double approx_BSP::get_overwrite_prob(Recombination &r, double lb, double ub) {
    if (check_points.count(r.pos) > 0) {
        return 0.0;
    }
    double join_time = r.inserted_node->time;
    double p1 = cc->prob(lb, ub);
    double p2 = cc->prob(max(cut_time, r.start_time), join_time);
    if (p1 == 0 and p2 == 0) {
        return 1.0;
    }
    double overwrite_prob = p2/(p1 + p2);
    assert(!isnan(overwrite_prob));
    return overwrite_prob;
}

void approx_BSP::process_interval(Recombination &r, int i) {
    const Branch &prev_branch = curr_intervals[i]->branch;
    if (prev_branch == r.source_branch) {
        process_source_interval(r, i);
    } else if (prev_branch == r.target_branch) {
        process_target_interval(r, i);
    } else {
        process_other_interval(r, i);
    }
}

void approx_BSP::process_source_interval(Recombination &r, int i) {
    double w1, w2, lb, ub = 0;
    ApproxIntervalPtr prev_interval = curr_intervals[i];
    double p = fp_data[fp_offsets[curr_index - 1] + i];
    double point_time = r.source_branch.upper_node->time;
    double break_time = r.start_time;
    Branch next_branch;
    Interval_info next_interval;
    if (prev_interval->ub <= break_time) {
        lb = prev_interval->lb;
        ub = prev_interval->ub;
        next_branch = r.recombined_branch;
        next_interval = Interval_info(next_branch, lb, ub);
        transfer_helper(next_interval, prev_interval, p);
    } else if (prev_interval->lb >= break_time) {
        lb = point_time;
        ub = point_time;
        next_branch = r.merging_branch;
        next_interval = Interval_info(next_branch, lb, ub);
        transfer_helper(next_interval, prev_interval, p);
    } else {
        w1 = cc->prob(prev_interval->lb, break_time);
        w2 = cc->prob(break_time, prev_interval->ub);
        if (w1 == 0 and w2 == 0) {
            w1 = 1;
            w2 = 0;
        } else {
            w1 = w1/(w1 + w2);
            w2 = 1 - w1;
        }
        lb = prev_interval->lb;
        ub = break_time;
        next_branch = r.recombined_branch;
        next_interval = Interval_info(next_branch, lb, ub);
        transfer_helper(next_interval, prev_interval, w1*p);
        lb = point_time;
        ub = point_time;
        next_branch = r.merging_branch;
        next_interval = Interval_info(next_branch, lb, ub);
        transfer_helper(next_interval, prev_interval, w2*p);
    }
}

void approx_BSP::process_target_interval(Recombination &r, int i) {
    double w0, w1, w2, lb, ub = 0;
    ApproxIntervalPtr prev_interval = curr_intervals[i];
    double p = fp_data[fp_offsets[curr_index - 1] + i];
    double join_time = r.inserted_node->time;
    Branch next_branch;
    Interval_info next_interval;
    if (prev_interval->lb == prev_interval->ub and prev_interval->lb == join_time) {
        lb = max(cut_time, r.start_time);
        ub = r.recombined_branch.upper_node->time;
        next_branch = r.recombined_branch;
        next_interval = Interval_info(next_branch, lb, ub);
        transfer_helper(next_interval, prev_interval, p);
    } else if (prev_interval->lb >= join_time) {
        lb = prev_interval->lb;
        ub = prev_interval->ub;
        next_branch = r.upper_transfer_branch;
        next_interval = Interval_info(next_branch, lb, ub);
        transfer_helper(next_interval, prev_interval, p);
    } else if (prev_interval->ub <= join_time) {
        lb = prev_interval->lb;
        ub = prev_interval->ub;
        next_branch = r.lower_transfer_branch;
        next_interval = Interval_info(next_branch, lb, ub);
        transfer_helper(next_interval, prev_interval, p);
    } else {
        w0 = get_overwrite_prob(r, prev_interval->lb, prev_interval->ub);
        w1 = cc->prob(prev_interval->lb, join_time);
        w2 = cc->prob(join_time, prev_interval->ub);
        if (w1 + w2 == 0) {
            w1 = 0;
            w2 = 0;
            w0 = 1.0;
        } else {
            w1 = w1/(w1 + w2);
            w2 = 1 - w1;
            w1 *= 1 - w0;
            w2 *= 1 - w0;
        }
        lb = prev_interval->lb;
        ub = join_time;
        next_branch = r.lower_transfer_branch;
        next_interval = Interval_info(next_branch, lb, ub);
        transfer_helper(next_interval, prev_interval, w1*p);
        lb = join_time;
        ub = prev_interval->ub;
        next_branch = r.upper_transfer_branch;
        next_interval = Interval_info(next_branch, lb, ub);
        transfer_helper(next_interval, prev_interval, w2*p);
        lb = max(r.start_time, cut_time);
        ub = r.recombined_branch.upper_node->time;;
        next_branch = r.recombined_branch;
        next_interval = Interval_info(next_branch, lb, ub);
        transfer_helper(next_interval, prev_interval, w0*p);
    }
}

void approx_BSP::process_other_interval(Recombination &r, int i) {
    double lb, ub = 0;
    ApproxIntervalPtr prev_interval = curr_intervals[i];
    double p = fp_data[fp_offsets[curr_index - 1] + i];
    if (prev_interval->branch != r.source_sister_branch and prev_interval->branch != r.source_parent_branch) {
        // in other words, not affected by recombination
        if (is_full[i]) {
            temp_intervals.push_back(prev_interval);
            temp.push_back(p);
        } else if (p > cutoff) {
            temp_intervals.push_back(prev_interval);
            temp.push_back(p);
        }
    } else if (p > cutoff) { // will not create a full branch, so we need to prune
        lb = prev_interval->lb;
        ub = prev_interval->ub;
        Branch &next_branch = r.merging_branch;
        Interval_info next_interval = Interval_info(next_branch, lb, ub);
        transfer_helper(next_interval, prev_interval, p);
    }
}

double approx_BSP::random() {
    double p = uniform_random();
    return p;
}

int approx_BSP::get_prev_breakpoint(int x) {
    auto state_it = state_spaces.upper_bound(x);
    state_it--;
    return state_it->first;
}

vector<ApproxIntervalPtr> &approx_BSP::get_state_space(int x) {
    auto state_it = state_spaces.upper_bound(x);
    state_it--;
    return state_it->second;
}

vector<double> &approx_BSP::get_time_points(int x) {
    auto time_it = times.upper_bound(x);
    time_it--;
    return time_it->second;
}

vector<double> &approx_BSP::get_raw_weights(int x) {
    auto weight_it = weights.upper_bound(x);
    weight_it--;
    return weight_it->second;
}

int approx_BSP::get_interval_index(ApproxIntervalPtr interval, vector<ApproxIntervalPtr> &intervals) {
    auto it = find(intervals.begin(), intervals.end(), interval);
    int index = (int) distance(intervals.begin(), it);
    return index;
}
 
void approx_BSP::simplify(map<double, Branch> &joining_branches) {
    map<double, Branch> simplified_joining_branches = {};
    Branch curr_branch = joining_branches.begin()->second;
    simplified_joining_branches[joining_branches.begin()->first] = curr_branch;
    for (auto x : joining_branches) {
        if (x.second != curr_branch) {
            simplified_joining_branches.insert(x);
            curr_branch = x.second;
        }
    }
    simplified_joining_branches[joining_branches.rbegin()->first] = joining_branches.rbegin()->second;
    joining_branches = simplified_joining_branches;
}

ApproxIntervalPtr approx_BSP::sample_curr_interval(int x) {
    vector<ApproxIntervalPtr> &intervals = get_state_space(x);
    const double *row = fp_data.data() + fp_offsets[x];
    double ws = accumulate(row, row + intervals.size(), 0.0);
    double q = random();
    double w = ws*q;
    for (int i = 0; i < intervals.size(); i++) {
        w -= row[i];
        if (w <= 0) {
            sample_index = i;
            return intervals[i];
        }
    }
    cerr << "approx_BSP sample_curr_interval failed" << endl;
    exit(1);
}

ApproxIntervalPtr approx_BSP::sample_prev_interval(int x) {
    vector<ApproxIntervalPtr> &intervals = get_state_space(x);
    vector<double> &prev_times = get_time_points(x);
    const double *row = fp_data.data() + fp_offsets[x];
    double rho = rhos[x];
    double ws = recomb_sums[x];
    double q = random();
    double w = ws*q;
    double rb = 0;
    for (int i = 0; i < intervals.size(); i++) {
        rb = get_recomb_prob(rho, prev_times[i]);
        w -= rb*row[i];
        if (w <= 0) {
            sample_index = i;
            return intervals[i];
        }
    }
    cerr << "approx_BSP sample_prev_interval failed" << endl;
    exit(1);
}

ApproxIntervalPtr approx_BSP::sample_source_interval(ApproxIntervalPtr interval, int x) {
    vector<ApproxIntervalPtr> &intervals = interval->source_intervals;
    vector<double> &weights = interval->source_weights;
    vector<ApproxIntervalPtr> &prev_intervals = get_state_space(x);
    if (x == interval->start_pos - 1) {
        double q = random();
        double ws = accumulate(weights.begin(), weights.end(), 0.0);
        double w = ws*q;
        for (int i = 0; i < weights.size(); i++) {
            w -= weights[i];
            if (w <= 0) {
                sample_index = get_interval_index(intervals[i], prev_intervals);
                return intervals[i];
            }
        }
        cerr << "approx bsp sample_source_interval failed" << endl;
        exit(1);
    } else {
        sample_index = get_interval_index(interval, prev_intervals);
        assert(prev_intervals[sample_index] == interval);
        return interval;
    }
}

int approx_BSP::trace_back_helper(ApproxIntervalPtr interval, int x) {
    int y = get_prev_breakpoint(x);
    if (!interval->full(cut_time)) {
        return y;
    }
    vector<double> &ts = get_time_points(x);
    vector<double> &ws = get_raw_weights(x);
    assert(sample_index < ts.size());
    double t = ts[sample_index];
    double w = ws[sample_index];
    double p = random();
    double q = 1;
    double shrinkage = 0;
    double recomb_prob = 0;
    double non_recomb_prob = 0;
    double all_prob = 0;
    while (x > y) {
        recomb_sum = recomb_sums[x - 1];
        weight_sum = weight_sums[x];
        if (recomb_sum == 0) {
            shrinkage = 1;
        } else {
            recomb_prob = get_recomb_prob(rhos[x - 1], t);
            non_recomb_prob = (1 - recomb_prob)*fp_data[fp_offsets[x - 1] + sample_index];
            all_prob = non_recomb_prob + recomb_sum*w*recomb_prob/weight_sum;
            shrinkage = non_recomb_prob/all_prob;
            assert(shrinkage >= 0 and shrinkage <= 1);
        }
        q *= shrinkage;
        if (p >= q) {
            return x;
        }
        x -= 1;
    }
    return y;
}

double approx_BSP::avg_num_states() {
    int span = 0;
    double count = 0;
    auto x = state_spaces.begin();
    ++x;
    while (x->first != INT_MAX) {
        count += x->second.size()*(x->first - prev(x)->first);
        span = x->first;
        ++x;
    }
    double avg = (double) count/span;
    return avg;
}
