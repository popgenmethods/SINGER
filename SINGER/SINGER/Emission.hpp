//
//  Emission.hpp
//  SINGER
//
//  Created by Yun Deng on 4/3/23.
//

#ifndef Emission_hpp
#define Emission_hpp

#include <stdio.h>
#include "Branch.hpp"
#include "ARG.hpp"

class Emission {
    
public:
    
    virtual double null_emit(const Branch &branch, double time, double theta, const Node_ptr &node) = 0;
    virtual double mut_emit(const Branch &branch, double time, double theta, double bin_size, const set<double> &mut_set, const Node_ptr &node) = 0;
    virtual double emit(const Branch &branch, double time, double theta, double bin_size, const vector<double> &emissions, const Node_ptr &node) = 0;
};

#endif /* Emission_hpp */
