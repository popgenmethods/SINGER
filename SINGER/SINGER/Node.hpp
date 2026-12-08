//
//  Node.hpp
//  SINGER
//
//  Created by Yun Deng on 3/31/22.
//

#ifndef Node_hpp
#define Node_hpp

#include <stdio.h>
#include <iostream>
#include <fstream>
#include <vector>
#include <set>
#include <unordered_map>
#include <map>
#include <unordered_set>
#include <cassert>
#include <climits>
#include <algorithm>
#include <cmath>
#include <memory>
using namespace std;

class Node {
    
public:
    map<double, double> mutation_sites = {{-1, 0}, {INT_MAX, 0}};
    map<double, double>::iterator it = next(mutation_sites.begin());
    vector<double> mut_vec = {-1.0, (double)INT_MAX};
    size_t mut_idx = 0;
    bool vec_valid = true;
    
    int index = 0;
    
    double time = 0;
    
    Node(double t);
    
    void set_index(int index);
    
    void print();
    
    void add_mutation(double pos);
    
    void rebuild_vec();
    
    inline double get_state(double pos) {
        if (!vec_valid) {
            rebuild_vec();
        }
        const double *v = mut_vec.data();
        size_t i = mut_idx;
        if (v[i] == pos) {
            return (i > 0 && i + 1 < mut_vec.size()) ? 1.0 : 0.0;
        }
        if (v[i] < pos) {
            if (v[i + 1] > pos) return 0.0;
            if (v[i + 1] == pos) {
                mut_idx = i + 1;
                return (mut_idx + 1 < mut_vec.size()) ? 1.0 : 0.0;
            }
            size_t j = i + 1;
            while (v[j + 1] <= pos) {
                j++;
                if (j - i > 8) {
                    auto it_u = upper_bound(mut_vec.begin() + j, mut_vec.end(), pos);
                    mut_idx = (size_t)(it_u - mut_vec.begin()) - 1;
                    return (v[mut_idx] == pos && mut_idx > 0 && mut_idx + 1 < mut_vec.size()) ? 1.0 : 0.0;
                }
            }
            mut_idx = j;
            return (v[j] == pos && j > 0 && j + 1 < mut_vec.size()) ? 1.0 : 0.0;
        } else {
            if (v[i - 1] <= pos) {
                mut_idx = i - 1;
                return (v[mut_idx] == pos && mut_idx > 0) ? 1.0 : 0.0;
            }
            size_t j = i - 1;
            while (v[j] > pos) {
                j--;
                if (i - j > 8) {
                    auto it_u = upper_bound(mut_vec.begin(), mut_vec.begin() + j + 1, pos);
                    mut_idx = (size_t)(it_u - mut_vec.begin()) - 1;
                    return (v[mut_idx] == pos && mut_idx > 0) ? 1.0 : 0.0;
                }
            }
            mut_idx = j;
            return (v[j] == pos && j > 0) ? 1.0 : 0.0;
        }
    }
    
    void write_state(double pos, double s);
    
    void read_mutation(string filename);
    
    void move_iterator(double m);

/*
public:
    
    unordered_set<double> mutation_sites = {};
    // unordered_set<double> ambiguous_sites = {};
    
    int index = 0;
    
    double time = 0;
    
    Node(double t);
    
    void set_index(int index);
    
    void print();
    
    void add_mutation(double pos);
    
    double get_state(double pos);
    
    void write_state(double pos, double s);
    
    void read_mutation(string filename);
 */
};

using Node_ptr = Node *;

Node_ptr new_node(double t);

struct compare_node {
    
    inline bool operator() (const Node *n1, const Node *n2) const {
        if (n1 == n2) {
            return false;
        }
        if (n1->time != n2->time) {
            return n1->time < n2->time;
        } else if (n1->index != n2->index) {
            return n1->index < n2->index;
        } else {
            cerr << "bad comparison" << endl;
            exit(1);
        }
    }
};

#endif /* Node_hpp */
