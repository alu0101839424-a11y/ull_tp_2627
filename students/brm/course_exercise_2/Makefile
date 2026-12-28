FC = gfortran
MPIFC = mpif90
FFLAGS = -Wall -Wextra -fcheck=all -O2

OBJS = kinds.o geometry.o particle.o barnes_hut.o

.PHONY: all test clean

#target
all: ex2 ex2_mpi

ex2: $(OBJS) ex2.f90
	$(FC) $(FFLAGS) -o $@ ex2.f90 $(OBJS)

ex2_mpi: $(OBJS) ex2_mpi.f90
	$(MPIFC) $(FFLAGS) -o $@ ex2_mpi.f90 $(OBJS)

#validation tests (ex2 vs ex1 and ex2_mpi vs ex2)
test: ex2 ex2_mpi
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

#cleanup
clean:
	rm -f *.o *.mod ex2 ex2_mpi output.dat
