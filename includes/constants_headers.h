#ifndef CONSTANTS_HEADERS_H_
#define CONSTANTS_HEADERS_H_

#include <iostream>
#include <utility>
#include <fstream>
#include <sstream>
#include <cmath>
#include <armadillo>
#include <vector>
#include <map>
#include <list>
#include <boost/filesystem.hpp>
#include <boost/lexical_cast.hpp>

const double beta = 10.;
const int n_part = 384;
const double length_x = 24.94;
const double length_y = 28.8;
const double epsilon = 0.005;
const double rcut = 5.0;
int fact(int n);
bool init_sep(arma::mat r);
#endif
