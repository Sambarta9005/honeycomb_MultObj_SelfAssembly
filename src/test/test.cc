#include <iostream>
#include <fstream>
#include <armadillo>

int main() {
	arma::mat dat;
	dat.load("ex.txt");
	for (int i=0;i<dat.n_rows;i++) {
		if ((dat(i,1)>=5) && (dat(i+1,1)>=5)) {
			std::cout<<dat(i,0)<<std::endl;
			break;
		}
	}
	return 0;
}

