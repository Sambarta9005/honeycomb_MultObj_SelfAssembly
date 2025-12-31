#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mpi.h>
#include <string>
#include <random>
#include "constants_headers.h"
#include "read_traj.h"
#include "process.h"
#include <armadillo>
#include <chrono>

#include </home/sc2097/lammps/lammps-patch_4Feb2020/src/lammps.h>
#include </home/sc2097/lammps/lammps-patch_4Feb2020/src/input.h>
#include </home/sc2097/lammps/lammps-patch_4Feb2020/src/atom.h>
#include </home/sc2097/lammps/lammps-patch_4Feb2020/src/library.h>

std::mt19937 gen(std::random_device{}());
std::uniform_real_distribution<double> dist01(0.,1.);
using namespace LAMMPS_NS;
using namespace std::chrono;
int main(int narg, char **arg) {
	MPI_Init (&narg,&arg);
	int me,nprocs;
	MPI_Comm_rank(MPI_COMM_WORLD,&me);
	MPI_Comm_size(MPI_COMM_WORLD,&nprocs);
	int nprocs_lammps = atoi(arg[1]);
	if (nprocs_lammps > nprocs) {
		if (me==0)
			printf("Error: Lammps cant use more procs than available\n");
		MPI_Abort(MPI_COMM_WORLD,1);
	}
	int lammps;
	if (me<nprocs_lammps) lammps=1;
	else lammps = MPI_UNDEFINED;
	MPI_Comm comm_lammps;
	MPI_Comm_split(MPI_COMM_WORLD,lammps,0,&comm_lammps);
	int traj_max = 10;
	std::string freq = "r_60";
	arma::cube measures = arma::zeros<arma::cube>(5001,4,traj_max);
	for (int t=1;t<=traj_max;t++) {
		auto start = high_resolution_clock::now();
		char fn[100];
		snprintf(fn,100,"in_%d.sim",t);
		FILE *fp;
		if (me==0) {
			boost::filesystem::create_directory(("traj_"+boost::lexical_cast<std::string>(t)).c_str());
			std::string name = "traj_"+std::to_string(t);
			chdir(name.c_str());
			std::ofstream lmp_in ("in_"+std::to_string(t)+".sim");
			lmp_in<<"\nunits\tlj\ndimension\t2\nboundary\tf f p\n\n";
			lmp_in<<"atom_style\tatomic\nvariable\tx equal "<<length_x<<"\nvariable\ty equal "<<length_y<<"\nvariable \tt equal 0.1\n\n";
			lmp_in<<"read_data\t/scratch/gpfs/sc2097/hex/init/rho_0.53/rand_init.txt\n";
			lmp_in<<"velocity\tall set 0.0 0.0 0.0\n\n";
			lmp_in<<"pair_style\ttable spline 50000\npair_coeff * * /scratch/gpfs/sc2097/hex/long_fin/ensemble/pots/walls/"<<freq<<"_pot.txt Mod_potential\n\n";
			lmp_in<<"neighbor\t2.0 bin\nneigh_modify\tevery 10 delay 10 check yes\ntimestep\t0.01\n\n";
			lmp_in<<"fix\t1 all wall/reflect xlo 0.0 xhi "<<length_x<<" ylo 0.0 yhi "<<length_y<<"\n";
			lmp_in<<"fix\t2 all nve\nfix\t3 all langevin $t $t 1 "<<((int)(1000000*dist01(gen)))<<"\nfix\t4 all enforce2d\n\n";
			lmp_in<<"thermo\t20000\nthermo_style\tcustom step temp pe ke press vol enthalpy etotal\n";
			lmp_in<<"compute\tohc all hexorder/atom cutoff 1.2 nnn 3 degree 3\n";
			lmp_in<<"compute\tot1 all hexorder/atom cutoff 1.2 nnn 6 degree 6\n";
			lmp_in<<"compute\tot2 all hexorder/atom cutoff 2.0 nnn 6 degree 6\n";
			lmp_in<<"dump\t1 all custom 10000 traj_ord.txt id x y c_ohc[*] c_ot1[*] c_ot2[*]\n";
			//lmp_in<<"dump\t2 all movie 5000 movie_t2_npt.mpg type type size 640 480\n";
			lmp_in<<"run\t50000000\n";
			lmp_in<<"write_data\tfinal.dat\n";
			lmp_in.close();

			fp = fopen(fn,"r");
			if (fp==NULL) {
				printf("Error: Cant open lammps input\n");
				MPI_Abort(MPI_COMM_WORLD,1);
			}
		}
		LAMMPS *lmp = NULL;
		if (lammps==1) lmp = new LAMMPS(0,NULL,comm_lammps);
		int n=0;
		char line[1024];
		while(1) {
			if (me==0) {
				if (fgets(line,1024,fp)==NULL) n=0;
				else n = strlen(line) +1;
				if (n==0) fclose(fp);
			}
			MPI_Bcast(&n,1,MPI_INT,0,MPI_COMM_WORLD);
			if (n==0) break;
			MPI_Bcast(line,n,MPI_CHAR,0,MPI_COMM_WORLD);
			if (lammps==1) lammps_command(lmp,line);
		}
		if (me==0) {
			analysis(t,measures);
			std::cout<<"analysed\n";
			std::string fname = "traj_ord.txt";
			std::remove(fname.c_str());
			fname = "proc_traj_ord.txt";
			std::remove(fname.c_str());
			chdir("../");
		}
		delete lmp;
		auto stop = high_resolution_clock::now();
		auto duration = duration_cast<seconds>(stop-start);
		if (me==0)
			std::cout<<"DURATION FOR TRAJECTORY "<<t<<" = "<<duration.count()<<std::endl;
	}

	if (me==0) {
		std::ofstream ord("order_ptraj_freq_"+freq+".txt");
		//std::ofstream t_ass60("t_60_ass_by_traj_prot_perf_"+pot+".txt");
		//std::ofstream t_ass75("t_75_ass_by_traj_prot_perf_"+pot+".txt");
		//arma::vec t60_by_traj = arma::zeros<arma::vec>(measures.n_slices);
		//arma::vec t75_by_traj = arma::zeros<arma::vec>(measures.n_slices);
		arma::vec avg_ord = arma::zeros<arma::vec>(measures.n_rows);
		arma::vec avg_clus = arma::zeros<arma::vec>(measures.n_rows);
		std::ofstream ot("nclus_by_traj_"+freq+".txt");
		for (int i=0;i<measures.n_rows;i++) {
			arma::vec cl_std = arma::zeros<arma::vec>(measures.n_slices);
			int ncl=0, ncl75=0;
			for (int j=0;j<measures.n_slices;j++){
				avg_ord(i) += measures(i,0,j);
				cl_std(j) = measures(i,2,j);
				avg_clus(i) += measures(i,2,j);
				if (measures(i,2,j)>=288)//75 %
					ncl++;
				if (measures(i,2,j)>=307)//80 %
					ncl75++;
			}
			avg_ord(i) /= ((double)(measures.n_slices));
			avg_clus(i) /= ((double)(measures.n_slices));
			ord<<100*i<<"\t"<<avg_ord(i)<<"\t"<<avg_clus(i)<<"\t"<<arma::stddev(cl_std)<<"\t"<<ncl/((double)(measures.n_slices))<<"\t"<<ncl75/((double)(measures.n_slices))<<std::endl;
		}
		ord.close();
		for (int i=0;i<measures.n_rows;i++) {
			ot<<100*i<<"\t";
			for (int j=0;j<measures.n_slices;j++)
				ot<<measures(i,2,j)<<"\t";
			ot<<std::endl;
		}
		ot.close();
	//	for (int i=0;i<measures.n_slices;i++) {
	//		for (int j=0;j<measures.n_rows;j++) {
	//			if ((measures(j,2,i)>=230) && (measures(j+1,2,i)>=230))
	//				t60_by_traj(i) = 100*(j+1);
	//			if ((measures(j,2,i)>=288) && (measures(j+1,2,i)>=288)) {
	//				t75_by_traj(i) = 100*(j+1);
	//				break;
	//			}
	//		}
	//		if (t60_by_traj(i) == 0)
	//			t60_by_traj(i) = 500000;
	//		if (t75_by_traj(i) == 0)
	//			t75_by_traj(i) = 500000;
	//		t_ass60<<t60_by_traj(i)<<"\t"<<1/t60_by_traj(i)<<std::endl;
	//		t_ass75<<t75_by_traj(i)<<"\t"<<1/t75_by_traj(i)<<std::endl;
	//	}
	//	t_ass60.close();	
	//	t_ass75.close();	

	}
	if (lammps==1) MPI_Comm_free(&comm_lammps);
	MPI_Barrier(MPI_COMM_WORLD);
	MPI_Finalize();
}


