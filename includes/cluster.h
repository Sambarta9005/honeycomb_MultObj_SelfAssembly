#include "constants_headers.h"

arma::vec largest_cluster_time(std::vector<std::map<int,std::vector<int> > > &neighbor_list);
void DFS(std::map<int,std::vector<int> > &current_neigh_list, int v, std::map<int,bool> &visited, int &clus_size);
