#include <iostream>
#include <fstream>
#include <armadillo>

int main() {
	arma::vec a;
	std::string pot = "pareto_k";
	a.load("A_"+pot+".txt");
	a.print("a: ");
	double b0 = 5.0;
	double b1 = 0.4;
	double b2 = 40.0;
	int N = 500;
	double rlo = 0.0005, rhi = 5.0;
	arma::vec r = arma::linspace(rlo,rhi,N);
	arma::vec U = arma::zeros<arma::vec>(N);
	arma::vec F = arma::zeros<arma::vec>(N);
	for (int i=0;i<r.n_elem;i++) {
		double r10 = pow(r(i),10);
		double r2 = pow(r(i),2);
		//U(i) = 10.*exp(-r2/2.);
		//F(i) = 10.*r(i)*exp(-r2/2.);
		U(i) = b0/(r10*r2) - a(0)/r10 + a(1)*exp(-a(2)*r(i)) -b1*exp(-b2*(r(i)-a(3))*(r(i)-a(3)));
		F(i) = 12*b0/(r10*r2*r(i)) - 10*a(0)/(r10*r(i)) + a(1)*a(2)*exp(-a(2)*r(i)) -2*b1*b2*(r(i)-a(3))*exp(-b2*(r(i)-a(3))*(r(i)-a(3)));
		if (U(i)>500.) {
			U(i) = 5000. - 10000.*r(i)*r(i);
			F(i) = 20000.*r(i);
		}
	}
	double Ucut = U(U.n_elem-1);
	for (int i=0;i<r.n_elem;i++)
		U(i) = U(i) - Ucut;
	std::string out = "mod_pot_"+pot+".txt";
	std::ofstream ofs (out);
	ofs << "#Mod potential "<<std::endl<<std::endl;
	ofs << "Mod_potential"<<std::endl;
	ofs << "N "<<N<<" R "<<rlo<<" "<<rhi<<std::endl<<std::endl;
	for (int i=0;i<r.n_elem;i++)
		ofs<<i+1<<" "<<r(i)<<" "<<U(i)<<" "<<F(i)<<std::endl;

	ofs.close();
	std::cout<<"potential written\n";
	return 0;
	}


