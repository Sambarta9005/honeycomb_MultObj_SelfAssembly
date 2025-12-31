#include <iostream>
#include <fstream>
#include <cmath>
#include <string>
#include <armadillo>

int main() {
	arma::vec r;
	r.load("r.txt");
	arma::vec p;
	p.load("test_spline_nmo.txt");
	arma::vec f;
	f.load("test_spline_nmo_f.txt");
	arma::mat pot = arma::zeros<arma::mat>(r.n_elem,3);
	for (int i=0;i<r.n_elem;i++){
		pot(i,0) = r(i);
		pot(i,1) = p(i);
		pot(i,2) = f(i);
	}
	std::ofstream ofs("spline_1.txt");
	ofs<<"#Spline potential\n\nSpline_potential\nN "<<r.n_elem<<" R "<<r(0)<<" "<<r(r.n_elem-1)<<"\n\n";
	for (int i=0;i<pot.n_rows;i++)
		ofs<<i+1<<" "<<pot(i,0)<<" "<<pot(i,1)<<" "<<pot(i,2)<<std::endl;
	ofs.close();
	return 0;
}
