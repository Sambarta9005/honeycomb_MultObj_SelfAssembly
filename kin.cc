#include <iostream>
#include <fstream>
#include <cmath>
#include <string>
#include <armadillo>

int main() {
	arma::mat traj;
	traj.load("nclus_by_traj_A_p_1.txt");
	std::ofstream ofs("t_63_p_1.txt");
	arma::vec t75 = arma::zeros<arma::vec>(traj.n_cols-1);
	std::cout<<"traj size = "<<traj.n_rows<<" X "<<traj.n_cols<<std::endl;
	std::cout<<"time size = "<<t75.n_elem<<std::endl;
	for (int i=1;i<traj.n_cols;i++) {
		for (int j=0;j<traj.n_rows-1;j++) {
			if ((traj(j,i) >=241) && (traj(j+1,i) >=241)){
				t75(i-1) = traj(j+1,0);
				break;
			}
		}
	}
	for (int i=0;i<t75.n_elem;i++) {
		if (t75(i) == 0)
			t75(i) = 500000;
	}
	for (int i=0;i<t75.n_elem;i++)
		ofs<<t75(i)<<"\t"<<1/t75(i)<<std::endl;
	
	ofs.close();
	return 0;
}
