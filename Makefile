# GNU Fortran. Command-line overrides: make FC=ifx FFLAGS='-O3 -free' ...
FC = gfortran
FFLAGS = -O3 -ffree-form -ffree-line-length-none
LDLIBS = -llapack -lblas
.PHONY: all check clean
all: de_sinc
de_sinc: DE_Sinc_Jacobi.f
	$(FC) $(FFLAGS) $< $(LDLIBS) -o $@
check: de_sinc
	python test_revision.py --exe ./de_sinc
clean:
	rm -f de_sinc de_sinc_checked *.mod
