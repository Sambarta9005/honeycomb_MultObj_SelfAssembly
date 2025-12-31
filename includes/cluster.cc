#include "cluster.h"

arma::vec largest_cluster_time(std::vector<std::map<int,std::vector<int> > > &neighbor_list) {
	//loop over time, at each time do DFS to find size of largest cluster
	arma::vec l_clus_size = arma::zeros<arma::vec>(neighbor_list.size());
	for (int i=0;i<neighbor_list.size();i++) {//loop over time
		std::vector<std::pair<int,int> > cluster_size_this;//at this t, pair of node(nc atoms) vs clustersize from node
		std::map<int,bool> visited;//node ID vs vist status
		//std::ofstream dfs("dfs.txt");
		for (auto &entry: neighbor_list[i]) 
			visited[entry.first] = false;
		for (auto j: visited) {
			int clus_size = 0;
			if (j.second == false){
		//		dfs<<"calling dfs for atom "<<j.first<<" step "<<i<<std::endl;
				DFS(neighbor_list[i],j.first,visited,clus_size);
			}
		//	dfs<<std::endl<<"clus size for atom "<<j.first<<"\t"<<clus_size<<std::endl;
			//std::cout<<std::endl;
			std::pair<int,int> vc;
			vc = std::make_pair(j.first,clus_size);
			cluster_size_this.push_back(vc);
		}
		//dfs.close();
		for (auto &j: cluster_size_this) {
			int cmax = j.second;
			if (cmax > l_clus_size(i))
				l_clus_size(i) = cmax;
		}
	}
	return l_clus_size;
}

void DFS(std::map<int,std::vector<int> > &current_neigh_list, int v, std::map<int,bool> &visited, int &clus_size) {
	visited[v] = true;
	//std::cout<<v<<" ";
	if (current_neigh_list[v].size() != 0) {
		clus_size++;
		for (int u: current_neigh_list[v]) {
			if (visited[u] == false)
				DFS(current_neigh_list,u,visited,clus_size);
		}
	}
}
		


