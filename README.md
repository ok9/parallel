# About

This is a parallel HybAlg algorithm (using OpenMPI) for Bayesian-based global search with Hooke–Jeeves local refinement for multi-objective optimization problems.

# Citation

If you use this algorithm in scientific research or academic publications, please cite the following papers:

1. Litvinas, L. (2026). An open-source parallel algorithm of Bayesian-based global search with Hooke–Jeeves local refinement for multi-objective optimization problems. *Nonlinear Analysis: Modelling and Control*, 31(2), 463–476. https://doi.org/10.15388/namc.2026.31.45618
2. Litvinas, L. (2022). A hybrid of Bayesian-based global search with Hooke–Jeeves local refinement for multi-objective optimization problems. *Nonlinear Analysis: Modelling and Control*, 27(3), 534–555. https://doi.org/10.15388/namc.2022.27.26558

# How to compile and run

The project should be compiled in the build folder.
Use the command "cd build" to change directory to ./build.
Build result is in ./build/optimize. 

Use the following commands to

build:
	
	make

clean up: 

	make clean

run (-np 2 specifies how many cores to use):
 
	mpirun -np 2 ./optimize
