#------------------------------------------------------
# Makefile : Construction complete de Daryl
#------------------------------------------------------
include rules.mk

default: rules pstprc daryl
	
daryl: 
	(cd global/src; make clean; make)
	(cd linalg/src; make clean; make)
	(cd graph/src; make clean; make)
	(cd pblms/default; make clean; make)
	(cd kernel/src; make clean; make)
ifeq ($(HSL),1)
	(cd tools/src; make clean; make)
endif
	(cd eqns/MultiPhysics/src; make clean; make)
	(cd nonlin/src; make clean; make)
	
dist:
	(rm -r distrib)
	(mkdir distrib; cp -r bin distrib/; cp -r lib distrib/;  cp -r doc distrib/; cp -r main distrib/)
	(mkdir distrib; cp -r Makefile distrib/; cp -r make.inc distrib/;  cp -r rules.mk distrib/; cp -r rules.py distrib/; cp -r rules.inc distrib/)
	(mkdir distrib/global; cp -r global/lib distrib/global/; cp -r global/include distrib/global/)
	(mkdir distrib/linalg; cp -r linalg/lib distrib/linalg/; cp -r linalg/include distrib/linalg/)
	(mkdir distrib/graph; cp -r graph/lib distrib/graph/; cp -r graph/include distrib/graph/)
	(mkdir distrib/pblms; cp -r pblms/include distrib/pblms/; cp -r pblms/default distrib/pblms/)
	(mkdir distrib/kernel; cp -r kernel/lib distrib/kernel/; cp -r kernel/include distrib/kernel/; cp -r kernel/data distrib/kernel/)
ifeq ($(HSL),1)
	(mkdir distrib/tools; cp -r tools/lib distrib/tools/; cp -r tools/include distrib/tools/)
endif
	(mkdir distrib/eqns)
	(mkdir distrib/eqns/MultiPhysics; cp -r eqns/MultiPhysics/lib distrib/eqns/MultiPhysics/; cp -r eqns/MultiPhysics/include distrib/eqns/MultiPhysics/)
	(mkdir distrib/eqns/MultiPhysics/src; cp eqns/MultiPhysics/src/DarylUI.py distrib/eqns/MultiPhysics/src/)
	(mkdir distrib/nonlin; cp -r nonlin/lib distrib/nonlin/; cp -r nonlin/include distrib/nonlin/)
	(mkdir distrib/postproc; cp -r postproc/bin distrib/postproc/)

eqn:
	(cd eqns/MultiPhysics/src; make clean; make)
	(cd nonlin/src; make clean; make)
	
pstprc: 
	(cd postproc/src; make; make install)

test:
	(cd tests; python DarylTest.py)

clean:
	(cd postproc/src; make clean)
	(cd global/src; make clean)
	(cd linalg/src; make clean)
	(cd graph/src; make clean)
	(cd pblms/default; make clean)
	(cd kernel/src; make clean)
	
ifeq ($(HSL),1)
	(cd tools/src; make clean)
endif 

	(cd eqns/MultiPhysics/src; make clean)
	(cd nonlin/src; make clean)

purge:
	(cd postproc/src; make clean)
	(cd global/src; make purge)
	(cd linalg/src; make purge)
	(cd graph/src; make purge)
	(cd pblms/default; make purge)
	(cd kernel/src; make purge)
	
ifeq ($(HSL),1)
	(cd tools/src; make purge)
endif

	(cd eqns/MultiPhysics/src; make purge)
	(cd nonlin/src; make purge)
	
	
rules:
# On genere le fichier de regles de compilation.
	@rm -f rules.inc
	@touch rules.inc
	@rm -f rules.py
	@touch rules.py
ifeq ($(PARDISO_MKL),1)
	@echo "#define PARDISO_"        > rules.inc
	@echo "#define PARDISO_MKL_"   >> rules.inc
	@echo "PARDISO_MKL = 1"        >> rules.py
else
	@echo "PARDISO_MKL = 0"        >> rules.py
endif 

ifeq ($(PARDISO_PRJ),1)
	@echo "#define PARDISO_"        > rules.inc
	@echo "#define PARDISO_PRJ_"   >> rules.inc
	@echo "PARDISO_PRJ = 1"        >> rules.py
else
	@echo "PARDISO_PRJ = 0"        >> rules.py
endif  

ifeq ($(HSL),1)
	@echo "#define HSL_"           >> rules.inc
	@echo "HSL = 1"                >> rules.py
  ifeq ($(PROJ_KRYLOV),1)
	@echo "#define PROJ_KRYLOV_"   >> rules.inc
	@echo "PROJ_KRYLOV = 1"        >> rules.py
  else
	@echo "PROJ_KRYLOV = 0"        >> rules.py
  endif
else
	@echo "HSL = 0"                >> rules.py
	@echo "PROJ_KRYLOV = 0"        >> rules.py
endif
	@cp rules.py main/
	@cp rules.py tests/
