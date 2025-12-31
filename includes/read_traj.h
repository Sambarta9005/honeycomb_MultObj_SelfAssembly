#include "constants_headers.h"

void proc_out();
void order_neighbor_list(int traj, arma::cube &r_time, arma::vec &order, arma::vec &nc_time, arma::vec &order_nc,std::vector <std::map<int,std::vector<int> > > &neighbor_list, arma::cube &sqdistmap);
