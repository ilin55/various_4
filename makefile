comp  =  gfortran
flags =  -ffixed-line-length-none -fcheck=all -fbacktrace -Wall -std=f95

#comp  =  ifort
#flags =  -heap-arrays -mcmodel medium -shared-intel -diag-disable 8291 -C -traceback -fpe:0


%.o : %.f90
	$(comp) $(flags) -c  $< -o $@

SRC= Constants.f90 MieMultiLayers.f90 EfficiencyFactors_zubko.f90 main.f90
OBJ=$(SRC:.f90=.o)

program.exe:     $(OBJ)
			$(comp) $(flags) -o $@ $(OBJ)


clean:
	rm *.o *.mod program.exe

cleanall:
	rm *.o *.mod program.exe