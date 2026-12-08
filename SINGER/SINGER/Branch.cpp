//
//  Branch.cpp
//  SINGER
//
//  Created by Yun Deng on 3/31/22.
//

#include "Branch.hpp"

Branch::Branch() {
    lower_node = nullptr;
    upper_node = nullptr;
}

Branch::Branch(Node_ptr l, Node_ptr u) {
    assert((l == nullptr and u == nullptr) or l->time < u->time);
    lower_node = l;
    upper_node = u;
}

double Branch::length() {
    return upper_node->time - lower_node->time;
}
