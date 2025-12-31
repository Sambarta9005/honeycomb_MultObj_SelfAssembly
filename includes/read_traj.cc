#include "read_traj.h"

void proc_out() {
	std::string in = "traj_ord.txt";
	std::string out = "proc_traj_ord.txt";
	std::ifstream file (in);
	std::ofstream ofs (out);
	if (file.is_open()) {
		std::string line;
		int c=0, ig=1, r=0;
		while(std::getline(file,line)) {
			c++;
			if (c==(9*ig + n_part*r +1)) {
				ig++;
				r++;
				ofs << line << std::endl;
			}
			if ((c>(9*(ig-1)+1+n_part*(r-1))) && (c<=(9*(ig-1)+n_part*r)))
				ofs << line << std::endl;
		}
		file.close();
	}
	ofs.close();
}

void order_neighbor_list(int traj, arma::cube &r_time, arma::vec &order, arma::vec &nc_time, arma::vec &order_nc, std::vector <std::map<int,std::vector<int> > > &neighbor_list, arma::cube &sqdistmap) {
	arma::mat raw;
	std::string f = "proc_traj_ord.txt";
	raw.load(f);
	order = arma::zeros<arma::vec>(raw.n_rows/n_part);
	nc_time = arma::zeros<arma::vec>(order.n_elem);
	order_nc = arma::zeros<arma::vec>(order.n_elem);
	r_time = arma::zeros<arma::cube>(n_part,4,raw.n_rows/n_part);//cols: ID,x,y,mark(0 dis, 1 hc, 2 t1, 3 t2)
	arma::cube order_atom = arma::zeros<arma::cube>(n_part,4,raw.n_rows/n_part);//ID, ohc,ot1,ot2
	double qc = 0.85;

	for (int i=0;i<raw.n_rows;i+=n_part) {
		for (int j=i;j<i+n_part;j++) {
			for (int pid=0;pid<n_part;pid++) {
				if (raw(j,0)==pid+1) {
					r_time(pid,0,floor(i/n_part)) = raw(j,0);
					r_time(pid,1,floor(i/n_part)) = raw(j,1);
					r_time(pid,2,floor(i/n_part)) = raw(j,2);
					order_atom(pid,0,floor(i/n_part)) = raw(j,0);
					order_atom(pid,1,floor(i/n_part)) = sqrt(raw(j,3)*raw(j,3) + raw(j,4)*raw(j,4));
					order_atom(pid,2,floor(i/n_part)) = sqrt(raw(j,5)*raw(j,5) + raw(j,6)*raw(j,6));
					order_atom(pid,3,floor(i/n_part)) = sqrt(raw(j,7)*raw(j,7) + raw(j,8)*raw(j,8));
				}
			}
		}
	}

 	std::cout<<"from the hood: trajectory read"<<std::endl;	
	double neigh_cut = 1.2;
	double neigh_cut_2 = 2.0;
	sqdistmap = arma::zeros<arma::cube>(n_part,n_part,r_time.n_slices);
	

	for (int i=0;i<r_time.n_slices;i++) {
		for (int j=0;j<n_part;j++) {
			for (int k=0;k<n_part;k++) {
				arma::vec dvec = arma::zeros<arma::vec>(2);
				for (int d=0;d<2;d++) 
					dvec(d) = r_time(j,d+1,i) - r_time(k,d+1,i);
				if ((dvec(0)>length_x/2.) || (dvec(0)<-length_x/2.)) {
					if (dvec(0)>0)
						dvec(0) = length_x - dvec(0);
					else
						dvec(0) = length_x + dvec(0);
				}
				if ((dvec(1)>length_y/2.) || (dvec(1)<-length_y/2.)) {
					if (dvec(1)>0)
						dvec(1) = length_y - dvec(1);
					else
						dvec(1) = length_y + dvec(1);
				}
				sqdistmap(j,k,i) = dvec(0)*dvec(0) + dvec(1)*dvec(1);
			}
		}
		//std::cout<<"dist calculated for step "<<i<<std::endl;
		//First, mark particles as 0-not hc or 1-hc
		for (int j=0;j<n_part;j++) {
			std::vector<int> neighbors;//this only carries 1st category of hc atoms
			std::vector<int> neighbors_2;
			for (int k=0;k<n_part;k++) {
				if (k!=j) {
					if (sqdistmap(j,k,i) <= neigh_cut*neigh_cut)
						neighbors.push_back(r_time(k,0,i));
					else if (sqdistmap(j,k,i) <= neigh_cut_2*neigh_cut_2)
						neighbors_2.push_back(r_time(k,0,i));
				}
				if ((neighbors_2.size()>3) && order_atom(j,3,i)>qc)
					r_time(j,3,i) = 3;//t2
				if ((neighbors.size()>3) && order_atom(j,2,i)>qc)
					r_time(j,3,i) = 2;//t1
				if ((neighbors.size()==3) && (order_atom(j,1,i)>qc))
					r_time(j,3,i) = 1;//hc
			}
		}
	}
	std::cout<<"from the hood: distances calculated"<<std::endl;
	for (int i=0;i<r_time.n_slices;i++) {
		std::map<int,std::vector<int> > this_neigh_list;
		int nc=0;
		double avg_ord = 0., ord_nc = 0.;
		//Second, mark all tri or non-hc particles as hc if neighbor is hc
		for (int j=0;j<n_part;j++) {
			if (r_time(j,3,i) != 1) {
				for (int k=0;k<n_part;k++) {
					if ((k!=j) && (r_time(k,3,i)==1) && (sqdistmap(j,k,i) <= neigh_cut*neigh_cut))
						r_time(j,3,i) = 4;//temp
				}
			}
		}
		for (int j=0;j<n_part;j++)
			if (r_time(j,3,i) == 4)
				r_time(j,3,i) = 1; //mark hc-neighboring particles as hc
		//Finally make neighbor list for all hc, add order etc
		for (int j=0;j<n_part;j++) {
			std::vector<int> neighbors;//carries hc + hc-neighboring
			if (r_time(j,3,i) == 1) {
				nc++;
				ord_nc += order_atom(j,1,i);
				for (int k=0;k<n_part;k++) 
					if ((k!=j) && (sqdistmap(j,k,i)<=neigh_cut*neigh_cut))
						neighbors.push_back(r_time(k,0,i));
				this_neigh_list[r_time(j,0,i)] = neighbors;
			}
			avg_ord += order_atom(j,1,i);
			//if (r_time(j,3,i)==-1)
			//	order_atom(j,1,i) = 0.;
		}
		order_nc(i) = ord_nc/((double)(nc));
		avg_ord /= ((double)(n_part));
		neighbor_list.push_back(this_neigh_list);
		order(i) = avg_ord;
		nc_time(i) = nc;
	}
	
	std::cout<<"from the hood: neighbors calculated"<<std::endl;
	std::string cf = "../coords_traj_"+std::to_string(traj)+".txt";
	//std::string cfm = "../coords_mid_traj_"+std::to_string(traj)+".txt";
	std::ofstream coord(cf);
	//std::ofstream mcoord(cfm);
	for (int j=0;j<n_part;j++)
		coord<<r_time(j,1,r_time.n_slices-1)<<"\t"<<r_time(j,2,r_time.n_slices-1)<<"\t"<<r_time(j,3,r_time.n_slices-1)<<std::endl;
	coord.close();
	//for (int j=0;j<n_part;j++)
	//	mcoord<<r_time(j,1,r_time.n_slices/2 -1)<<"\t"<<r_time(j,2,r_time.n_slices/2 -1)<<"\t"<<r_time(j,3,r_time.n_slices/2 -1)<<std::endl;
	//mcoord.close();
	
}
