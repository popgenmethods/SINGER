//
//  Node.cpp
//  SINGER
//
//  Created by Yun Deng on 3/31/22.
//

#include "Node.hpp"
#include <deque>

Node::Node(double t) {
    time = t;
}

void Node::set_index(int index) {
    this->index = index;
}

void Node::add_mutation(double pos) {
    mutation_sites[pos] = 1;
    vec_valid = false;
}

void Node::rebuild_vec() {
    mut_vec.clear();
    mut_vec.reserve(mutation_sites.size());
    mut_vec.push_back(-1.0);
    for (const auto &kv : mutation_sites) {
        if (kv.second != 0.0) {
            mut_vec.push_back(kv.first);
        }
    }
    mut_vec.push_back((double)INT_MAX);
    mut_idx = 0;
    vec_valid = true;
}

void Node::write_state(double pos, double s) {
    if (s == 0) {
        auto erased = mutation_sites.erase(pos);
        if (erased > 0) {
            vec_valid = false;
            if (it->first == pos) {
                it = mutation_sites.begin();
            }
        }
        return;
    } else if (s == 1) {
        auto &val = mutation_sites[pos];
        if (val != s) {
            val = s;
            vec_valid = false;
        }
    }
    return;
}

void Node::read_mutation(string filename) {
    ifstream fin(filename);
    if (!fin.good()) {
        cerr << "input file not found" << endl;
        exit(1);
    }
    double x;
    while (fin >> x) {
        add_mutation(x);
    }
}

Node_ptr new_node(double t) {
    static deque<Node> node_arena;
    node_arena.emplace_back(t);
    return &node_arena.back();
}

void Node::move_iterator(double m) {
    if (it->first == m) {
        return;
    }
    if (it->first < m) {
        auto nxt = next(it);
        if (nxt->first > m) {
            return;
        }
        if (nxt->first == m) {
            it = nxt;
            return;
        }
        if (m - it->first < 20.0) {
            it = nxt;
            while (next(it) != mutation_sites.end() and next(it)->first <= m) {
                ++it;
            }
            return;
        }
    } else {
        auto prv = prev(it);
        if (prv->first <= m) {
            it = prv;
            return;
        }
        if (it->first - m < 20.0) {
            it = prv;
            while (it != mutation_sites.begin() and it->first > m) {
                --it;
            }
            return;
        }
    }
    it = mutation_sites.upper_bound(m);
    --it;
    assert(it->first <= m and next(it)->first > m);
}

/*
Node::Node(double t) {
    time = t;
}

void Node::set_index(int index) {
    this->index = index;
}

void Node::add_mutation(double pos) {
    mutation_sites.insert(pos);
}

double Node::get_state(double pos) {
    if (mutation_sites.count(pos) > 0) {
        return 1;
    } else {
        return 0;
    }
}

void Node::write_state(double pos, double s) {
    if (s == 0) {
        mutation_sites.erase(pos);
        // ambiguous_sites.erase(pos);
        return;
    } else if (s == 1) {
        // ambiguous_sites.erase(pos);
        mutation_sites.insert(pos);
    }
    return;
}

void Node::read_mutation(string filename) {
    ifstream fin(filename);
    if (!fin.good()) {
        cerr << "input file not found" << endl;
        exit(1);
    }
    double x;
    while (fin >> x) {
        add_mutation(x);
    }
}

Node_ptr new_node(double t) {
    static deque<Node> node_arena;
    node_arena.emplace_back(t);
    return &node_arena.back();
}
*/
