//
//  Tree.hpp
//  SINGER
//
//  Created by Yun Deng on 4/12/22.
//

#ifndef Tree_hpp
#define Tree_hpp

#include <stdio.h>
#include <math.h>
#include <map>
#include <unordered_map>
#include "random_utils.hpp"
#include "Branch.hpp"
#include "Recombination.hpp"

struct SmallChildren {
    Node_ptr c[3] = {nullptr, nullptr, nullptr};
    int count = 0;

    inline void insert(Node_ptr n) {
        for (int i = 0; i < count; i++) {
            if (c[i] == n) return;
        }
        c[count++] = n;
    }

    inline void erase(Node_ptr n) {
        for (int i = 0; i < count; i++) {
            if (c[i] == n) {
                c[i] = c[--count];
                c[count] = nullptr;
                return;
            }
        }
    }

    inline int size() const { return count; }
};

struct FlatParentMap {
    vector<pair<Node_ptr, Node_ptr>> data;

    using iterator = vector<pair<Node_ptr, Node_ptr>>::iterator;
    using const_iterator = vector<pair<Node_ptr, Node_ptr>>::const_iterator;
    using reverse_iterator = vector<pair<Node_ptr, Node_ptr>>::reverse_iterator;

    inline iterator begin() { return data.begin(); }
    inline iterator end() { return data.end(); }
    inline const_iterator begin() const { return data.begin(); }
    inline const_iterator end() const { return data.end(); }
    inline reverse_iterator rbegin() { return data.rbegin(); }
    inline reverse_iterator rend() { return data.rend(); }
    inline size_t size() const { return data.size(); }
    inline bool empty() const { return data.empty(); }
    inline void clear() { data.clear(); }

    inline iterator lower_bound_key(Node_ptr k) {
        compare_node cmp;
        return std::lower_bound(data.begin(), data.end(), k,
            [&cmp](const pair<Node_ptr, Node_ptr> &el, Node_ptr key) {
                return cmp(el.first, key);
            });
    }

    inline iterator find(Node_ptr k) {
        auto it = lower_bound_key(k);
        if (it != data.end() && it->first == k) return it;
        return data.end();
    }

    inline size_t count(Node_ptr k) {
        return find(k) != data.end() ? 1 : 0;
    }

    inline Node_ptr &operator[](Node_ptr k) {
        auto it = lower_bound_key(k);
        if (it != data.end() && it->first == k) return it->second;
        it = data.emplace(it, k, nullptr);
        return it->second;
    }

    inline size_t erase(Node_ptr k) {
        auto it = find(k);
        if (it != data.end()) {
            data.erase(it);
            return 1;
        }
        return 0;
    }

    inline iterator erase(iterator it) {
        return data.erase(it);
    }
};

struct FlatChildrenMap {
    vector<pair<Node_ptr, SmallChildren>> data;

    using iterator = vector<pair<Node_ptr, SmallChildren>>::iterator;

    inline iterator begin() { return data.begin(); }
    inline iterator end() { return data.end(); }
    inline size_t size() const { return data.size(); }
    inline void clear() { data.clear(); }

    inline iterator lower_bound_key(Node_ptr k) {
        return std::lower_bound(data.begin(), data.end(), k,
            [](const pair<Node_ptr, SmallChildren> &el, Node_ptr key) {
                return el.first < key;
            });
    }

    inline iterator find(Node_ptr k) {
        auto it = lower_bound_key(k);
        if (it != data.end() && it->first == k) return it;
        return data.end();
    }

    inline SmallChildren &operator[](Node_ptr k) {
        auto it = lower_bound_key(k);
        if (it != data.end() && it->first == k) return it->second;
        it = data.emplace(it, k, SmallChildren{});
        return it->second;
    }

    inline iterator erase(iterator it) {
        return data.erase(it);
    }

    inline size_t erase(Node_ptr k) {
        auto it = find(k);
        if (it != data.end()) {
            data.erase(it);
            return 1;
        }
        return 0;
    }
};

class Tree {

public:
    
    FlatParentMap parents = {};
    FlatChildrenMap children = {};
    
    Tree();
    
    double length();
    
    void insert_branch(const Branch &b);
    
    void delete_branch(const Branch &b);
    
    void internal_insert_branch(const Branch &b, double cut_time);
    
    void internal_delete_branch(const Branch &b, double cut_time);
    
    void forward_update(Recombination &r);
    
    void backward_update(Recombination &r);
    
    void remove(Branch b, Node_ptr n);
    
    void add(Branch added_branch, Branch joining_branch, Node_ptr n);
    
    Node_ptr find_sibling(Node_ptr n);
    
    Branch find_joining_branch(Branch removed_branch);
    
    pair<Branch, double> sample_cut_point();
    
    void internal_cut(double cut_time);
    
    void internal_forward_update(Recombination &r, double cut_time);
    
    void internal_backward_update(Recombination &r, double cut_time);
    
    double prior_likelihood();
    
    double data_likelihood(double theta, double pos);
    
    double null_likelihood(double theta);
    
    double data_likelihood(double theta, double bin_size, set<double> mutations);
    
    double transition_likelihood(Recombination& r);
    
// private:
    
    double tree_length = 0.0f;
    
    double log_exp(double lambda, double x);
    
    int depth(Node_ptr n);
    
    Node_ptr LCA(Node_ptr n1, Node_ptr n2);
    
    int distance(Node_ptr n1, Node_ptr n2);
    
    void impute_states(double m, set<Branch> &mutation_branches);
    
    void impute_states_helper(Node_ptr n, map<Node_ptr, double> &states);
    
    double random();
    
};

#endif /* Tree_hpp */
