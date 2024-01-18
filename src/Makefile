$(info -----------------------  MDFF20 compiling info ------------------------)
UNAME:=$(shell uname -a)   
HOST:=$(shell hostname)
$(info compiling on $(HOST))
$(info -----------------------------------------------------------------------)
# installation directory
INSTALL_DIR=../bin
$(info installation dir $(shell readlink -f $(INSTALL_DIR)) )
# List of executable to be built within the package
EXE= mdff23.x

CC=gcc
#CC=mpicc
#CC=clang -fopenmp=libomp 
$(info CC  $(shell which $(CC) ))

CFLAGS=-O3 -msse4 -mavx2 -ffast-math -fopenmp  
#CFLAGS=-O3 -msse4 -mavx2 -ffast-math -fopenmp -Ofast -Wunused-result
CFLAGS+=-I/usr/lib/gcc/x86_64-linux-gnu/6.3.0/include/
#CFLAGS=-g -Wall -fopenmp
$(info CFLAGS   $(CFLAGS))
#LDFLAGS = -lm -fopenmp -lblas -llapack -llapacke # bibliotheque math 
LDFLAGS = -lm -fopenmp  -lblas -llapack -llapacke -llbfgs
$(info LDFLAGS   $(LDFLAGS))
#INC= constants.h rand.h read_posff.h \
    cell.h config.h md.h kinetic.h thermo.h field.h

OBJ=mdff23.o io.o timing.o check_string.o global.o mathff.o cell.o config.o mpiff.o verlet.o \
	field.o md.o kinetic.o run_md.o thermo.o tt_damp.o nmlj.o bhmftd.o integration.o ewald.o \
	kspace.o coulombic.o pim.o radial_distribution.o optimisation.o


# --------------------------------------------------------------------------- 
#   -DHOST      : hostname
#   -DMPI       : 
#   possible debug/timing 
# --------------------------------------------------------------------------- 
ifeq ($(CC),mpicc)
    CPPDEFS=-DMPI -DOMP -DHOST="$(HOST)" -DBRANCH="$(BRANCH)" 
else
#    CPPDEFS=-DHOST="$(HOST)" -DREDUCED_UNITS
    CPPDEFS=-DOMP -DHOST="$(HOST)" -DREDUCED_UNITS
#    CPPDEFS=-DOMP -DHOST="$(HOST)" -DBRANCH="$(BRANCH)" -DREDUCED_UNITS
#    CPPDEFS=-DOMP -DHOST="$(HOST)" -DBRANCH="$(BRANCH)" -DPHYSICAL_UNITS
endif
#CPPDEFS+=-DDEBUG_MD
$(info CPPDEFS  $(CPPDEFS))

.PHONY: clean

%.o: %.c $(DEPS)
	$(CC) -I./ $(CFLAGS) $(CPPDEFS) -o $@ -c $<

$(EXE): $(OBJ)
	$(CC) -o $@ $^ $(LDFLAGS)

install: mdff23.x
	cp $(EXE) $(INSTALL_DIR)

clean:
	rm -rf *.o $(EXE)

$(info -----------------------------------------------------------------------)
