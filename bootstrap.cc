#include <iostream>
#include <fstream>
#include <armadillo>
#include <cmath>

//80% OF 63% = 67.2% OF 75%
std::mt19937 gen(std::random_device{}());
 
int main() {
	arma::mat dat;
	double tau = 0.8;
	dat.load("long_nm_1/t_63_nm_1.txt");
	std::uniform_int_distribution<> dist(0,dat.n_rows-1);
	arma::vec means = arma::zeros<arma::vec>(100000);
	arma::vec meansinv = arma::zeros<arma::vec>(100000);
	arma::vec sorted = arma::sort(dat.col(0));
	double t70 = sorted(std::ceil((tau*dat.n_rows)-1));
	means(0) = log(1./t70);
	meansinv(0) = 1./t70;

	for (int i=1;i<100000;i++) {
		arma::vec sample = dat.col(0);
		for (int j=0;j<dat.n_rows;j++) {
			int r1 = dist(gen);
			sample(j) = dat(r1,0);
		}
		arma::vec ssorted = arma::sort(sample);
		double st70 = ssorted(std::ceil((tau*dat.n_rows)-1));
		means(i) = log(1./st70);
		meansinv(i) = 1./st70;
	}
	double mmean = arma::mean(means);
	double mmeaninv = arma::mean(meansinv);
	double std = arma::stddev(means);
	double stdinv = arma::stddev(meansinv);
	double err = std/sqrt(dat.n_rows);
	double errinv = stdinv/sqrt(dat.n_rows);
	//std::ofstream ofs("bs_m_6t8o8.txt");
	//for (int i=0;i<means.n_elem;i++)
	//	ofs<<means(i)<<std::endl;
	//ofs.close();
	//std::cout<<"Org t70 = "<<means(0)<<"\tOrg inv mean = "<<meansinv(0)<<std::endl;
	std::cout<<"BS mean = "<<mmean<<"\tBS std dev = "<<std<<"\tstd err = "<<err<<"\tBS inv mean = "<<mmeaninv<<"\tBS inv std dev = "<<stdinv<<"\tinv std err = "<<errinv<<std::endl;
	return 0;
}

