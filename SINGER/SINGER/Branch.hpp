//
//  Branch.hpp
//  SINGER
//
//  Created by Yun Deng on 3/31/22.
//

#ifndef Branch_hpp
#define Branch_hpp

#include <stdio.h>
#include "Node.hpp"

class Branch {
    
public:
    
    /*
    Node *lower_node;
    Node *upper_node;
     */
    
    Node_ptr lower_node;
    Node_ptr upper_node;
    
    Branch();
    
    // Branch(Node *l, Node *u);
    
    Branch(Node_ptr l, Node_ptr u);
    
    double length();
    
    inline bool operator<(const Branch &other) const {
        if (upper_node != other.upper_node) {
            if (upper_node->time != other.upper_node->time) {
                return upper_node->time < other.upper_node->time;
            }
            if (upper_node->index != other.upper_node->index) {
                return upper_node->index < other.upper_node->index;
            }
            return upper_node < other.upper_node;
        }
        if (lower_node != other.lower_node) {
            if (lower_node->time != other.lower_node->time) {
                return lower_node->time < other.lower_node->time;
            }
            if (lower_node->index != other.lower_node->index) {
                return lower_node->index < other.lower_node->index;
            }
            return lower_node < other.lower_node;
        }
        return false;
    }
    
    inline bool operator==(const Branch &other) const {
        return lower_node == other.lower_node && upper_node == other.upper_node;
    }
    
    inline bool operator!=(const Branch &other) const {
        return lower_node != other.lower_node || upper_node != other.upper_node;
    }
};

struct branch_hash {
    std::size_t operator()(const Branch& b) const {
        std::hash<Node_ptr> hasher;
        std::size_t h1 = hasher(b.lower_node);
        std::size_t h2 = hasher(b.upper_node);
        return h1 ^ (h2 << 1);
    }
};

#endif /* Branch_hpp */
