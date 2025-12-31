#include <iostream>
#include <fstream>
#include <armadillo>
#include <string>

int main() {
	arma::mat pots;
	pots.load("v7.txt");
	for (int i=0;i<pots.n_rows;i++) {
		std::string p = "r_" + std::to_string(i+51);
		arma::vec a = arma::zeros<arma::vec>(4);
		for (int j=0;j<pots.n_cols;j++)
			a(j) = pots(i,j);
		//a.print("a: ");
		int N = 500;
		double b0 = 5.;
		double b1 = 0.4;
		double b2 = 40.;
		double rlo = 0.0005, rhi = 5.0;
		arma::vec r = arma::linspace(rlo,rhi,N);
		arma::vec U = arma::zeros<arma::vec>(N);
		arma::vec F = arma::zeros<arma::vec>(N);
		std::ofstream aa(p+".txt");
		a.print(aa);
		for (int j=0;j<r.n_elem;j++) {
			double r10 = pow(r(j),10);
			double r2 = pow(r(j),2);
			U(j) = b0/(r10*r2) - a(0)/r10 + a(1)*exp(-a(2)*r(j)) - b1*exp(-b2*(r(j)-a(3))*(r(j)-a(3)));
			F(j) = 12*b0/(r10*r2*r(j)) - 10*a(0)/(r10*r(j)) + a(1)*a(2)*exp(-a(2)*r(j)) - 2*b1*b2*(r(j)-a(3))*exp(-b2*(r(j)-a(3))*(r(j)-a(3)));
			if (U(j)>500.) {
				U(j) = 5000. - 10000.*r(j)*r(j);
				F(j) = 20000.*r(j);
			}
		}
		double Ucut = U(U.n_elem-1);
		for (int j=0;j<r.n_elem;j++)
			U(j) = U(j) - Ucut;
		std::ofstream ofs (p+"_pot.txt");
		ofs << "#Mod potential "<<std::endl<<std::endl;
		ofs << "Mod_potential"<<std::endl;
		ofs << "N "<<N<<" R "<<rlo<<" "<<rhi<<std::endl<<std::endl;
		for (int j=0;j<r.n_elem;j++)
			ofs<<j+1<<" "<<r(j)<<" "<<U(j)<<" "<<F(j)<<std::endl;

		ofs.close();
		//std::cout<<"potential written\n";
	}
	return 0;
}


