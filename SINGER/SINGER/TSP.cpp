//
//  TSP.cpp
//  SINGER
//
//  Created by Yun Deng on 9/25/23.
//

#include "TSP.hpp"

int TSP::counter = 0;

TSP::TSP() {
}

TSP::~TSP() {
    vector<double>().swap(fp_data);
    vector<size_t>().swap(fp_offsets);
    map<Interval *, Interval *>().swap(source_interval);
    map<int, vector<Interval *>>().swap(state_spaces);
}

void TSP::set_gap(double q) {
    gap = q;
}

void TSP::set_emission(shared_ptr<Emission> e) {
    eh = e;
}

void TSP::set_check_points(set<double> &p) {
    check_points = p;
}

void TSP::reserve_memory(int length) {
    fp_offsets.reserve(length + 1);
    if (fp_data.size() < (size_t)length * 16) {
        fp_data.resize((size_t)length * 16);
    }
    fp_size = 0;
    rhos.reserve(length);
}

void TSP::reset() {
    cut_time = 0;
    lower_bound = 0;
    curr_index = 0;
    curr_branch = Branch();
    prev_rho = -1;
    prev_theta = -1;
    prev_node = nullptr;
    dim = 0;
    sample_index = -1;
    fp_size = 0;
    fp_offsets.clear();
    rhos.clear();
    thetas.clear();
    curr_intervals.clear();
    temp.clear();
    interval_pool.clear();
    source_interval.clear();
    check_points.clear();
    state_spaces.clear();
    state_spaces[INT_MAX] = {};
}

void TSP::start(Branch &branch, double t) {
    cut_time = t;
    curr_index = 0;
    curr_branch = branch;
    set_lower_bound(max(cut_time, branch.lower_node->time));
    generate_intervals(branch, branch.lower_node->time, branch.upper_node->time);
    set_dimensions();
    compute_factors();
    for (int i = 0; i < curr_intervals.size(); i++) {
        temp[i] = exp(-curr_intervals[i]->lb) - exp(-curr_intervals[i]->ub);
    }
    state_spaces[0] = curr_intervals;
    {
        double *row = alloc_fp_row((int)temp.size());
        memcpy(row, temp.data(), temp.size() * sizeof(double));
    }
    temp.clear();
}

void TSP::transfer(Recombination &r, Branch &prev_branch, Branch &next_branch) {
    rhos.emplace_back(0);
    prev_rho = -1;
    prev_theta = -1;
    prev_node = nullptr;
    sanity_check(r);
    curr_index += 1;
    curr_branch = next_branch;
    set_lower_bound(max(cut_time, next_branch.lower_node->time));
    if (prev_branch == r.source_branch and next_branch == r.merging_branch) {
        set_interval_constraint(r);
    } else if (prev_branch == r.target_branch and next_branch == r.recombined_branch) {
        set_point_constraint(r);
    }
    curr_intervals.clear();
    if (prev_branch == r.source_branch and next_branch == r.merging_branch) { // switch to a point mass
        double t = r.deleted_node->time;
        generate_intervals(next_branch, next_branch.lower_node->time, t);
        generate_intervals(next_branch, t, t);
        temp.back() = 1.0f; // set point mass prob marker
        curr_intervals.back()->node = r.deleted_node; // set point mass node marker
        generate_intervals(next_branch, t, next_branch.upper_node->time);
    } else if (prev_branch == r.target_branch and next_branch == r.recombined_branch) { // switch from a point mass
        generate_intervals(next_branch, next_branch.lower_node->time, r.start_time);
        generate_intervals(next_branch, r.start_time, next_branch.upper_node->time);
        for (int i = 0; i < curr_intervals.size(); i++) {
            if (curr_intervals[i]->lb >= r.start_time) {
                temp[i] = 1.0;
            }
        }
    } else {
        double lb;
        double ub;
        lb = next_branch.lower_node->time;
        ub = max(prev_branch.lower_node->time, next_branch.lower_node->time);
        generate_intervals(next_branch, lb, ub);
        transfer_intervals(r, prev_branch, next_branch);
        lb = min(curr_intervals.back()->ub, next_branch.upper_node->time);
        ub = next_branch.upper_node->time;
        generate_intervals(next_branch, lb, ub);
    }
    state_spaces[curr_index] = curr_intervals;
    {
        double *row = alloc_fp_row((int)temp.size());
        memcpy(row, temp.data(), temp.size() * sizeof(double));
    }
    temp.clear();
    set_dimensions();
    compute_factors();
}

void TSP::recombine(Branch &prev_branch, Branch &next_branch) {
    assert(next_branch != Branch());
    vector<Interval *> prev_intervals = curr_intervals;
    curr_intervals.clear();
    rhos.emplace_back(0);
    prev_rho = -1;
    prev_theta = -1;
    prev_node = nullptr;
    curr_branch = next_branch;
    curr_index += 1;
    set_lower_bound(max(cut_time, next_branch.lower_node->time));
    generate_intervals(next_branch, next_branch.lower_node->time, next_branch.upper_node->time);
    {
        double *row = alloc_fp_row((int)temp.size());
        memcpy(row, temp.data(), temp.size() * sizeof(double));
    }
    state_spaces[curr_index] = curr_intervals;
    set_dimensions();
    compute_factors();
    double new_prob;
    double base;
    const double *prev_p = fp_data.data() + fp_offsets[curr_index - 1];
    double *cur_p = fp_data.data() + fp_offsets[curr_index];
    for (int i = 0; i < prev_intervals.size(); i++) {
        base = recomb_prob(prev_intervals[i]->time, curr_intervals.front()->lb, curr_intervals.back()->ub);
        for (int j = 0; j < curr_intervals.size(); j++) {
            if (base == 0) {
                new_prob = 1;
            } else {
                new_prob = recomb_prob(prev_intervals[i]->time, curr_intervals[j]->lb, curr_intervals[j]->ub)*prev_p[i]/base;
            }
            assert(new_prob >= 0);
            cur_p[j] += new_prob + epsilon;
        }
    }
    for (int i = 0; i < dim; i++) {
        assert(cur_p[i] >= 0);
    }
    temp.clear();
}

double TSP::get_exp_quantile(double p) {
    assert(p >= 0 and p <= 1);
    if (p < 1e-6) {
        return 0;
    }
    if (1 - p < 1e-6) {
        return numeric_limits<double>::infinity();
    }
    return -log(1 - p);
}

vector<double> TSP::generate_grid(double lb, double ub) {
    assert(lb < ub);
    vector<double> points = {lb};
    double lq = 1 - exp(-lb);
    double uq = 1 - exp(-ub);
    double q = uq - lq;
    int n = ceil(q/gap);
    double l;
    for (int i = 1; i < n; i++) {
        l = get_exp_quantile(lq + i*q/n);
        points.emplace_back(l);
    }
    points.emplace_back(ub);
    return points;
}

double TSP::recomb_cdf(double s, double t) {
    if (isinf(t)) {
        return 1;
    }
    if (t == 0) {
        return 0;
    }
    double cdf = 0;
    double l = s - cut_time;
    if (s > t) {
        cdf = t + expm1(cut_time - t) - cut_time;
    } else {
        cdf = s + expm1(cut_time - t) - expm1(s - t) - cut_time;
    }
    cdf = cdf/l;
    assert(!isnan(cdf));
    return cdf;
}

void TSP::forward(double rho) {
    rhos.emplace_back(rho);
    if (rho != prev_rho) {
        compute_diagonals(rho);
        compute_lower_diagonals(rho);
        compute_upper_diagonals(rho);
    }
    compute_lower_sums();
    compute_upper_sums();
    curr_index += 1;
    prev_rho = rho;
    size_t prev_off = fp_offsets[curr_index - 1];
    double *cur_p = alloc_fp_row(dim);
    const double *prev_p = fp_data.data() + prev_off;
    const double *ls = lower_sums.data();
    const double *us = upper_sums.data();
    const double *dg = diagonals.data();
    const double *ld = lower_diagonals.data();
    const uint8_t *np = is_non_point.data();
    for (int i = 0; i < dim; i++) {
        double v = ls[i] + (dg[i]*prev_p[i] + ld[i]*us[i]);
        if (np[i] or v > 0) {
            v = max(epsilon, v);
        }
        cur_p[i] = v;
    }
}

void TSP::forward_and_null_emit(double rho, double theta, const Node_ptr &query_node) {
    rhos.emplace_back(rho);
    if (rho != prev_rho) {
        compute_diagonals(rho);
        compute_lower_diagonals(rho);
        compute_upper_diagonals(rho);
        prev_rho = rho;
    }
    if (theta != prev_theta or query_node != prev_node) {
        compute_null_emit_probs(theta, query_node);
        prev_theta = theta;
        prev_node = query_node;
    }
    compute_lower_sums();
    compute_upper_sums();
    curr_index += 1;
    size_t prev_off = fp_offsets[curr_index - 1];
    double *cur_p = alloc_fp_row(dim);
    const double *prev_p = fp_data.data() + prev_off;
    const double *ls = lower_sums.data();
    const double *us = upper_sums.data();
    const double *dg = diagonals.data();
    const double *ld = lower_diagonals.data();
    const double *nep = null_emit_probs.data();
    const uint8_t *np = is_non_point.data();
    double ws = 0.0;
    for (int i = 0; i < dim; i++) {
        double v = ls[i] + (dg[i]*prev_p[i] + ld[i]*us[i]);
        if (np[i] or v > 0) {
            v = max(epsilon, v);
        }
        v *= nep[i];
        ws += v;
        cur_p[i] = v;
    }
    if (ws > 0) {
        for (int i = 0; i < dim; i++) {
            cur_p[i] /= ws;
        }
    } else {
        double inv_d = 1.0/dim;
        for (int i = 0; i < dim; i++) {
            cur_p[i] = inv_d;
        }
    }
}

void TSP::null_emit(double theta, const Node_ptr &query_node) {
    compute_null_emit_probs(theta, query_node);
    prev_theta = theta;
    prev_node = query_node;
    double ws = 0;
    double *cur_p = fp_data.data() + fp_offsets[curr_index];
    const double *nep = null_emit_probs.data();
    for (int i = 0; i < dim; i++) {
        assert(cur_p[i] >= 0);
        cur_p[i] *= nep[i];
        ws += cur_p[i];
    }
    if (ws > 0) {
        for (int i = 0; i < dim; i++) {
            cur_p[i] /= ws;
        }
    } else {
        double inv_d = 1.0/dim;
        for (int i = 0; i < dim; i++) {
            cur_p[i] = inv_d;
        }
    }
}

void TSP::mut_emit(double theta, double bin_size, const set<double> &mut_set, const Node_ptr &query_node) {
    compute_mut_emit_probs(theta, bin_size, mut_set, query_node);
    double ws = 0;
    double *cur_p = fp_data.data() + fp_offsets[curr_index];
    const double *mep = mut_emit_probs.data();
    for (int i = 0; i < dim; i++) {
        cur_p[i] *= mep[i];
        ws += cur_p[i];
    }
    assert(ws > 0);
    for (int i = 0; i < dim; i++) {
        cur_p[i] /= ws;
    }
}

map<double, Node_ptr > TSP::sample_joining_nodes(int start_index, vector<double> &coordinates) {
    prev_rho = -1;
    map<double, Node_ptr > joining_nodes = {};
    int x = curr_index;
    double pos = coordinates[x + start_index + 1];
    Interval *interval = sample_curr_interval(x);
    Node_ptr n = sample_joining_node(interval);
    joining_nodes[pos] = nullptr;
    while (x >= 0) {
        x = trace_back_helper(interval, x);
        pos = coordinates[x + start_index];
        joining_nodes[pos] = n;
        assert(x >= interval->start_pos);
        if (x == 0) {
            break;
        } if (x == interval->start_pos) {
            if (source_interval.count(interval) > 0) {
                x -= 1;
                interval = sample_source_interval(interval, x);
            } else {
                x -= 1;
                interval = sample_recomb_interval(interval, x);
                n = sample_joining_node(interval);
                // n = sample_joining_node(interval, n);
            }
        } else {
            x -= 1;
            interval = sample_prev_interval(interval, x);
            n = sample_joining_node(interval);
            // n = sample_joining_node(interval, n);
        }
        prev_rho = -1;
    }
    return joining_nodes;
}

double TSP::non_recomb_prob(double rho, double s) {
    double l = 2*s - lower_bound - cut_time;
    double p = exp(-rho*l);
    return p;
}

double TSP::recomb_prob(double s, double t1, double t2) {
    assert(t1 <= t2);
    assert(t1 >= cut_time and s >= cut_time);
    if (t1 == t2) {
        return 0;
    }
    if (s - max(lower_bound, cut_time) < 0.005) {
        return max(epsilon, exp(-t1) - exp(-t2));
    }
    double pl = recomb_cdf(s, t1);
    double pu = recomb_cdf(s, t2);
    double p = pu - pl;
    assert(pu >= pl);
    p = max(p, epsilon);
    return p;
}

double TSP::psmc_cdf(double rho, double s, double t) {
    if (t == cut_time and t == lower_bound) {
        return 0;
    }
    double l;
    double pre_factor;
    if (t <= s) {
        l = 2*t - lower_bound - cut_time;
    } else {
        l = 2*s - lower_bound - cut_time;
    }
    if (l == 0) {
        pre_factor = rho;
    } else {
        pre_factor = (1 - exp(-rho*l))/l;
    }
    double integral;
    if (t <= s) {
        integral = 2*t + exp(-t)*exp_cut_plus_lb - cut_time - lower_bound - 2;
    } else if (isinf(t)) {
        integral = 2*s - cut_time - lower_bound;
    } else {
        integral = 2*s + exp(cut_time - t) + exp(lower_bound - t) - 2*exp(s-t) - cut_time - lower_bound;
    }
    return pre_factor*integral;
}

double TSP::psmc_cdf_gt(double rho, double s, double t, double exp_neg_rho_ls) {
    if (t == cut_time and t == lower_bound) {
        return 0;
    }
    double l = 2*s - lower_bound - cut_time;
    double pre_factor = (l == 0) ? rho : (1 - exp_neg_rho_ls)/l;
    double integral;
    if (isinf(t)) {
        integral = 2*s - cut_time - lower_bound;
    } else {
        integral = 2*s + exp(cut_time - t) + exp(lower_bound - t) - 2*exp(s-t) - cut_time - lower_bound;
    }
    return pre_factor*integral;
}

double TSP::standard_recomb_cdf(double rho, double s, double t) {
    double l = 2*s;
    double integral;
    double cdf;
    if (t <= s) {
        integral = t + 0.5*exp(-2*t) - 0.5;
    } else {
        integral = s + 0.5*exp(-2*s) - 0.5 + (1 - exp(s-t))*(1 - exp(-2*s));
    }
    cdf = integral/l;
    return cdf;
}

double TSP::psmc_prob(double rho, double s, double t1, double t2) {
    assert(s != numeric_limits<double>::infinity());
    assert(t1 <= t2);
    assert(t1 >= lower_bound and s >= lower_bound);
    if (t1 == t2) {
        return 0;
    }
    double prob;
    double uq = 0;
    double lq = 0;
    uq = psmc_cdf(rho, s, t2);
    lq = psmc_cdf(rho, s, t1);
    prob = uq - lq;
    assert(!isnan(prob));
    prob = max(prob, epsilon);
    assert(prob <= 1);
    return prob;
}

void TSP::generate_intervals(Branch &next_branch, double lb, double ub) {
    Interval *new_interval = nullptr;
    lb = max(cut_time, lb);
    ub = max(cut_time, ub);
    if (lb == ub) {
        if (lb == max(cut_time, next_branch.lower_node->time) or lb == next_branch.upper_node->time) {
            return;
        }
        else {
            interval_pool.emplace_back(next_branch, lb, ub, curr_index);
            new_interval = &interval_pool.back();
            new_interval->fill_time();
            curr_intervals.emplace_back(new_interval);
            temp.emplace_back(0);
            return;
        }
    }
    vector<double> points = generate_grid(lb, ub);
    double l;
    double u;
    for (int i = 0; i < points.size() - 1; i++) {
        l = points[i];
        u = points[i+1];
        interval_pool.emplace_back(next_branch, l, u, curr_index);
        new_interval = &interval_pool.back();
        new_interval->fill_time();
        curr_intervals.emplace_back(new_interval);
        temp.emplace_back(0);
    }
}

void TSP::transfer_intervals(Recombination &r, Branch &prev_branch, Branch &next_branch) {
    double lb;
    double ub;
    double p;
    vector<Interval *> &prev_intervals = get_state_space(curr_index - 1);
    const double *prev_p = fp_data.data() + fp_offsets[curr_index - 1];
    Interval *interval = nullptr;
    Interval *new_interval = nullptr;
    for (int i = 0; i < prev_intervals.size(); i++) {
        interval = prev_intervals[i];
        lb = max(interval->lb, next_branch.lower_node->time);
        ub = min(interval->ub, next_branch.upper_node->time);
        if (prev_branch == r.source_branch) {
            ub = min(ub, r.start_time);
            if (lb == r.start_time) {
                continue;
            }
        }
        if (lb == ub and ub == next_branch.upper_node->time) {
            continue;
        }
        if (lb == ub and ub == next_branch.lower_node->time) {
            continue;
        }
        if (ub >= lb) {
            double w = get_prop(lb, ub, interval->lb, interval->ub);
            if (w > 0 and prev_p[i] > 0) {
                p = max(epsilon, w*prev_p[i]);
            } else {
                p = 0;
            }
            assert(!isnan(p));
            interval_pool.emplace_back(next_branch, lb, ub, curr_index);
            new_interval = &interval_pool.back();
            new_interval->fill_time();
            new_interval->node = interval->node;
            source_interval[new_interval] = interval;
            curr_intervals.emplace_back(new_interval);
            temp.emplace_back(p);
        }
    }
}

void TSP::set_dimensions() {
    dim = (int) curr_intervals.size();
    diagonals.assign(dim, 0);
    bases.assign(dim, 0);
    lower_diagonals.assign(dim, 0);
    upper_diagonals.assign(dim, 0);
    lower_sums.assign(dim, 0);
    upper_sums.assign(dim, 0);
    null_emit_probs.assign(dim, 0);
    mut_emit_probs.assign(dim, 0);
    factors.assign(dim, 0);
    is_non_point.resize(dim);
    for (int i = 0; i < dim; i++) {
        is_non_point[i] = (curr_intervals[i]->lb != curr_intervals[i]->ub) ? 1 : 0;
    }
}

double TSP::random() {
    double p = uniform_random();
    return p;
}

double TSP::get_prop(double lb1, double ub1, double lb2, double ub2) {
    double p;
    if (ub2 - lb2 < 1e-6) {
        p = 1;
    } else {
        double p1 = exp(-lb1) - exp(-ub1);
        double p2 = exp(-lb2) - exp(-ub2);
        p = p1/p2;
    }
    return p;
}

void TSP::compute_null_emit_probs(double theta, const Node_ptr &query_node) {
    if (theta == prev_theta and query_node == prev_node) {
        return;
    }
    for (int i = 0; i < dim; i++) {
        null_emit_probs[i] = eh->null_emit(curr_branch, curr_intervals[i]->time, theta, query_node);
    }
}

void TSP::compute_mut_emit_probs(double theta, double bin_size, const set<double> &mut_set, const Node_ptr &query_node) {
    compute_emissions(mut_set, curr_branch, query_node);
    for (int i = 0; i < dim; i++) {
        mut_emit_probs[i] = eh->emit(curr_branch, curr_intervals[i]->time, theta, bin_size, emissions, query_node);
    }
}

void TSP::compute_diagonals(double rho) {
    if (rho == prev_rho) {
        return;
    }
    double t;
    double base;
    double lb = curr_intervals.front()->lb;
    double ub = curr_intervals.back()->ub;
    Interval *curr_interval = nullptr;
    double diag = 0;
    double stay_prob = 0;
    double jump_prob = 0;
    double full_jump_prob = 0;
    for (int i = 0; i < dim; i++) {
        curr_interval = curr_intervals[i];
        t = curr_interval->time;
        stay_prob = non_recomb_prob(rho, t);
        if (lb == ub) {
            full_jump_prob = 0;
        } else {
            double uq = (ub > t) ? psmc_cdf_gt(rho, t, ub, stay_prob) : psmc_cdf(rho, t, ub);
            double lq = psmc_cdf(rho, t, lb);
            full_jump_prob = max(uq - lq, epsilon);
        }
        base = stay_prob + full_jump_prob;
        bases[i] = base;
        if (curr_interval->lb == curr_interval->ub) {
            jump_prob = 0;
        } else {
            double uq = (curr_interval->ub > t) ? psmc_cdf_gt(rho, t, curr_interval->ub, stay_prob) : psmc_cdf(rho, t, curr_interval->ub);
            double lq = psmc_cdf(rho, t, curr_interval->lb);
            jump_prob = max(uq - lq, epsilon);
        }
        diag = stay_prob + jump_prob;
        diagonals[i] = diag/base;
        assert(!isnan(diagonals[i]));
    }
}

void TSP::compute_lower_diagonals(double rho) {
    if (rho == prev_rho) {
        return;
    }
    double t;
    lower_diagonals[dim-1] = 0;
    for (int i = 0; i < dim - 1; i++) {
        t = curr_intervals[i+1]->time;
        lower_diagonals[i] = psmc_prob(rho, t, curr_intervals[i]->lb, curr_intervals[i]->ub)/bases[i+1];
    }
}

void TSP::compute_upper_diagonals(double rho) {
    if (rho == prev_rho) {
        return;
    }
    upper_diagonals[0] = 0;
    double t;
    for (int i = 1; i < dim; i++) {
        t = curr_intervals[i-1]->time;
        upper_diagonals[i] = psmc_prob(rho, t, curr_intervals[i]->lb, curr_intervals[i]->ub)/bases[i-1];
        assert(!isnan(upper_diagonals[i]));
    }
}

void TSP::compute_lower_sums() {
    lower_sums[0] = 0;
    const double *fp = fp_data.data() + fp_offsets[curr_index];
    const double *ud = upper_diagonals.data();
    const double *fc = factors.data();
    double *ls = lower_sums.data();
    for (int i = 1; i < dim; i++) {
        ls[i] = ud[i]*fp[i-1] + fc[i]*ls[i-1];
        assert(!isnan(ls[i]));
    }
}

void TSP::compute_upper_sums() {
    const double *fp = fp_data.data() + fp_offsets[curr_index];
    double *us = upper_sums.data();
    double acc = 0.0;
    us[dim - 1] = 0.0;
    for (int i = dim - 2; i >= 0; i--) {
        acc += fp[i + 1];
        us[i] = acc;
    }
}

void TSP::compute_factors() {
    factors[0] = 0;
    for (int i = 1; i < dim; i++) {
        if (curr_intervals[i-1]->ub == curr_intervals[i-1]->lb) {
            factors[i] = 0;
        } else if (curr_intervals[i-1]->ub - curr_intervals[i-1]->lb < 1e-4) {
            factors[i] = 5;
        } else {
            factors[i] = (exp(-curr_intervals[i]->lb) - exp(-curr_intervals[i]->ub))/(exp(-curr_intervals[i-1]->lb) - exp(-curr_intervals[i-1]->ub));
            factors[i] = min(factors[i], 5.0);
        }
        assert(!isnan(factors[i]) and !isinf(factors[i]));
    }
}

void TSP::compute_emissions(const set<double> &mut_set, const Branch &branch, const Node_ptr &node) {
    fill(emissions.begin(), emissions.end(), 0);
    double sl, su, s0, sm = 0;
    for (double x : mut_set) {
        sl = branch.lower_node->get_state(x);
        su = branch.upper_node->get_state(x);
        s0 = node->get_state(x);
        if (sl + su + s0 > 1.5) {
            sm = 1;
        } else {
            sm = 0;
        }
        emissions[0] += abs(sm - sl);
        emissions[1] += abs(sm - su);
        emissions[2] += abs(sm - s0);
        emissions[3] += abs(sl - su);
    }
}

void TSP::compute_trace_back_probs(double rho, Interval *interval, vector<Interval *> &intervals) {
    if (rho == prev_rho) {
        return;
    }
    for (int i = 0; i < trace_back_probs.size(); i++) {
        trace_back_probs[i] = psmc_prob(rho, intervals[i]->time, interval->lb, interval->ub);
        if (intervals[i] == interval) {
            trace_back_probs[i] += non_recomb_prob(rho, intervals[i]->time);
        }
        trace_back_probs[i] = max(epsilon, trace_back_probs[i]);
    }
}

void TSP::sanity_check(Recombination &r) {
    double *cur_p = fp_data.data() + fp_offsets[curr_index];
    for (int i = 0; i < curr_intervals.size(); i++) {
        if (curr_intervals[i]->lb == curr_intervals[i]->ub and curr_intervals[i]->lb == r.inserted_node->time and curr_intervals[i]->branch != r.target_branch) {
            cur_p[i] = 0;
        }
    }
}

vector<Interval *> &TSP::get_state_space(int x) {
    auto state_it = state_spaces.upper_bound(x);
    state_it--;
    return state_it->second;
}

int TSP::get_interval_index(Interval *interval, vector<Interval *> &intervals) {
    auto it = find(intervals.begin(), intervals.end(), interval);
    int index = (int) distance(intervals.begin(), it);
    return index;
}

int TSP::get_prev_breakpoint(int x) {
    auto state_it = state_spaces.upper_bound(x);
    state_it--;
    return state_it->first;
}

Interval *TSP::sample_curr_interval(int x) {
    vector<Interval *> &intervals = get_state_space(x);
    const double *row = fp_data.data() + fp_offsets[x];
    double ws = accumulate(row, row + intervals.size(), 0.0f);
    double q = random();
    double w = ws*q;
    for (int i = 0; i < intervals.size(); i++) {
        w -= row[i];
        if (w <= 0) {
            sample_index = i;
            return intervals[i];
        }
    }
    cerr << "tsp sample curr interval failed" << endl;
    exit(1);
}

Interval *TSP::sample_prev_interval(Interval *interval, int x) {
    vector<Interval *> &intervals = get_state_space(x);
    set_lower_bound(intervals.front()->lb);
    double ws = 0;
    double rho = rhos[x];
    compute_trace_back_probs(rho, interval, intervals);
    const double *probs = fp_data.data() + fp_offsets[x];
    for (int i = 0; i < intervals.size(); i++) {
        if (intervals[i] != interval) {
            ws += trace_back_probs[i]*probs[i];
        }
    }
    double q = random();
    double w = ws*q;
    assert(ws > 0);
    for (int i = 0; i < intervals.size(); i++) {
        if (intervals[i] != interval) {
            w -= trace_back_probs[i]*probs[i];
            if (w <= 0) {
                sample_index = i;
                return intervals[i];
            }
        }
    }
    cerr << "tsp prev sampling failed" << endl;
    exit(1);
}

Interval *TSP::sample_source_interval(Interval *interval, int x) {
    assert(source_interval.count(interval) > 0);
    Interval *sample_interval = source_interval[interval];
    vector<Interval *> &intervals = get_state_space(x);
    sample_index = get_interval_index(sample_interval, intervals);
    return sample_interval;
}

Interval *TSP::sample_recomb_interval(Interval *interval, int x) {
    if (interval->lb == interval->ub) { // handles point mass case nicely
        return sample_curr_interval(x);
    }
    vector<Interval *> &intervals = get_state_space(x);
    const double *row = fp_data.data() + fp_offsets[x];
    double ws = 0;
    Interval *prev_interval = nullptr;
    for (int i = 0; i < intervals.size(); i++) {
        prev_interval = intervals[i];
        ws += recomb_prob(prev_interval->time, interval->lb, interval->ub)*row[i];
    }
    assert(ws > 0);
    double q = random();
    double w = ws*q;
    for (int i = 0; i< intervals.size(); i++) {
        prev_interval = intervals[i];
        w -= recomb_prob(prev_interval->time, interval->lb, interval->ub)*row[i];
        if (w <= 0) {
            sample_index = i;
            return intervals[i];
        }
    }
    cerr << "tsp recomb sampling failed" << endl;
    exit(1);
}

int TSP::trace_back_helper(Interval *interval, int x) {
    int y = get_prev_breakpoint(x);
    double non_recomb_prob = 0;
    double all_prob = 0;
    double q = random();
    double p = 1;
    double shrinkage;
    double rho;
    vector<Interval *> &intervals = get_state_space(x);
    set_lower_bound(intervals.front()->lb);
    trace_back_probs.resize(intervals.size());
    int n_int = (int)intervals.size();
    while (p > q and x > y) {
        rho = rhos[x-1];
        compute_trace_back_probs(rho, interval, intervals);
        prev_rho = rho;
        const double *prev_probs = fp_data.data() + fp_offsets[x - 1];
        all_prob = 0.0;
        for (int i = 0; i < n_int; i++) {
            all_prob += trace_back_probs[i] * prev_probs[i];
        }
        assert(all_prob > 0);
        non_recomb_prob = trace_back_probs[sample_index]*prev_probs[sample_index];
        shrinkage = non_recomb_prob/all_prob;
        assert(!isnan(shrinkage));
        p *= shrinkage;
        if (p <= q) {
            return x;
        }
        x -= 1;
    }
    assert(fp_data[fp_offsets[y] + sample_index] > 0);
    return y;
}

void TSP::set_interval_constraint(Recombination &r) {
    vector<Interval *> &intervals = get_state_space(curr_index - 1);
    double *prev_p = fp_data.data() + fp_offsets[curr_index - 1];
    Interval *interval;
    for (int i = 0; i < intervals.size(); i++) {
        interval = intervals[i];
        if (interval->ub <= r.start_time) {
            prev_p[i] = 0; // curr_index - 1 because the index has already moved forward
        } else {
            interval->lb = max(r.start_time, interval->lb);
            interval->fill_time();
        }
    }
}

void TSP::set_point_constraint(Recombination &r) {
    Interval *interval;
    Interval *point_interval = search_point_interval(r);
    vector<Interval *> &intervals = get_state_space(curr_index - 1);
    double *prev_p = fp_data.data() + fp_offsets[curr_index - 1];
    for (int i = 0; i < intervals.size(); i++) {
        interval = intervals[i];
        if (interval == point_interval) {
            prev_p[i] = 1; // curr_index - 1 because the index has already moved forward
            interval->node = r.inserted_node;
        } else {
            prev_p[i] = 0;
        }
    }
}

Interval *TSP::search_point_interval(Recombination &r) {
    double t = r.inserted_node->time;
    Interval *point_interval = nullptr;
    for (Interval *i : curr_intervals) { // cross interval is always valid
        if (i->ub > t and i->lb < t) {
            point_interval = i;
        }
    }
    for (Interval *i : curr_intervals) {
        if (i->ub == i->lb and i->lb == t and i->node == r.inserted_node) { // point interval valid only the node is correct
            point_interval = i;
        }
    }
    if (point_interval != nullptr) {
        return point_interval;
    }
    vector<Interval *> candidate_point_intervals = {};
    for (Interval *i : curr_intervals) {
        if (i->lb <= t and i->ub >= t and i->lb != i->ub) {
            candidate_point_intervals.emplace_back(i);
        }
    }
    assert(candidate_point_intervals.size() == 2);
    Interval *test_interval = candidate_point_intervals[0];
    while (source_interval.count(test_interval) > 0) {
        test_interval = source_interval[test_interval];
        if (test_interval->branch.upper_node == r.inserted_node or test_interval->branch.lower_node == r.inserted_node) {
            return candidate_point_intervals[1];
        }
    }
    return candidate_point_intervals[0];
}

double TSP::sample_time(double lb, double ub) {
    return exp_median(lb, ub);
}

double TSP::exp_median(double lb, double ub) {
    assert(lb <= ub);
    if (isinf(ub)) {
        return lb + 2*random();
    }
    if (ub - lb <= 0.005) {
        return (0.45 + 0.1*random())*(ub - lb) + lb;
    }
    if (lb > 10) {
        return (0.45 + 0.1*random())*(ub - lb) + lb;
    }
    double lq = 1 - exp(-lb);
    double uq = 1 - exp(-ub);
    double mq = (0.45 + 0.1*random())*(uq - lq) + lq;
    double m = -log(1 - mq);
    assert(m >= lb and m <= ub);
    return m;
}


Node_ptr TSP::sample_joining_node(Interval *interval) {
    Node_ptr n = nullptr;
    double t;
    if (interval->node != nullptr) {
        n = interval->node;
    } else {
        t = sample_time(interval->lb, interval->ub);
        n = new_node(t);
        n->set_index(counter);
        counter += 1;
    }
    assert(n != nullptr);
    return n;
}
