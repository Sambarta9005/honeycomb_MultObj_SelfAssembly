#include "process.h"

void analysis(int traj, arma::cube &measures) {
	proc_out();
	arma::cube r_time, sqdistmap;
	arma::vec order, nc_time, order_nc;
	std::vector <std::map<int,std::vector<int> > > neighbor_list;
	order_neighbor_list(traj,r_time,order,nc_time,order_nc,neighbor_list,sqdistmap);
	std::cout<<"neigh list calculated\n";
	arma::vec cluster_size = largest_cluster_time(neighbor_list);
	std::cout<<"clustered..\n";
	for (int i=0;i<order.n_elem;i++) {
		measures(i,0,traj-1) = order(i);
		measures(i,1,traj-1) = nc_time(i);
		measures(i,2,traj-1) = cluster_size(i);
		measures(i,3,traj-1) = order_nc(i);
	}
	std::cout<<"measures updated\n";
}

