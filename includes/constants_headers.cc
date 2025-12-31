#include "constants_headers.h"

int fact(int n) {
	int ans = 1;
	for (int i=1;i<=n;i++)
		ans = ans*i;
	return ans;
}
//return true if ALL ij separation is > sigma
bool init_sep(arma::mat r) {
	arma::mat d = arma::zeros<arma::mat>(r.n_rows,r.n_rows);
	for (int i=0;i<r.n_rows-1;i++) {
		for (int j=i+1;j<r.n_rows;j++) {
			double dist = 0.;
			for (int dim=0;dim<r.n_cols;dim++)
				dist += (r(i,dim)-r(j,dim))*(r(i,dim)-r(j,dim));
			d(i,j) = sqrt(dist);
		}
	}
	bool ans = true;
	for (int i=0;i<d.n_rows-1;i++) {
		for (int j=i+1;j<d.n_cols;j++) {
			if (d(i,j) < 1.) {
				ans = false;
				break;
			}
		}
	}
	return ans;
}

