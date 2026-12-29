FC = gfortran
MPIFC = mpif90
FFLAGS = -Wall -Wextra -fcheck=all -O2
OMPFLAGS = -fopenmp

OBJS = kinds.o geometry.o particle.o barnes_hut.o
OMP_OBJS = kinds.o geometry.o particle.o barnes_hut_omp.o

.PHONY: all test clean

#target
all: ex2 ex2_mpi ex2_omp

ex2: $(OBJS) ex2.f90
	$(FC) $(FFLAGS) -o $@ ex2.f90 $(OBJS)

ex2_mpi: $(OBJS) ex2_mpi.f90
	$(MPIFC) $(FFLAGS) -o $@ ex2_mpi.f90 $(OBJS)

#openmp version using barnes_hut compiled with -fopenmp
ex2_omp: $(OMP_OBJS) ex2.f90
	$(FC) $(FFLAGS) $(OMPFLAGS) -o $@ ex2.f90 $(OMP_OBJS)

#validation tests (ex2 vs ex1, ex2_mpi vs ex2, ex2_omp vs ex2)
test: ex2 ex2_mpi ex2_omp
	python3 validate.py

#dependencies
kinds.o: kinds.f90
	$(FC) $(FFLAGS) -c $<

geometry.o: geometry.f90 kinds.o
	$(FC) $(FFLAGS) -c $<

particle.o: particle.f90 geometry.o kinds.o
	$(FC) $(FFLAGS) -c $<

barnes_hut.o: barnes_hut.f90 particle.o geometry.o kinds.o
	$(FC) $(FFLAGS) -c $<

#separate object file for openmp so serial ex2 and pure MPI stay without -fopenmp
barnes_hut_omp.o: barnes_hut.f90 barnes_hut.o particle.o geometry.o kinds.o
	$(FC) $(FFLAGS) $(OMPFLAGS) -c $< -o $@

#cleanup
clean:
	rm -f *.o *.mod ex2 ex2_mpi ex2_omp output.dat
