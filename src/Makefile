$(info -----------------------  MDFF20 compiling info ------------------------)
UNAME:=$(shell uname -a)   
HOST:=$(shell hostname)
$(info compiling on $(HOST))
$(info -----------------------------------------------------------------------)
# installation directory
INSTALL_DIR=../bin
$(info installation dir $(shell readlink -f $(INSTALL_DIR)) )

EXE=mdff23.x mdff23_RED.x

CC=clang
#CC=gcc
#CC=mpicc
$(info CC  $(shell which $(CC) ))

#CFLAGS=-O3 -msse4 -mavx2 -ffast-math -fopenmp  
CFLAGS=-O5 -msse4 -mavx2 -ffast-math -fopenmp -Ofast -Wunused-result
CFLAGS+=-I/usr/lib/gcc/x86_64-linux-gnu/6.3.0/include/
#CFLAGS=-g -Wall -fopenmp
$(info CFLAGS   $(CFLAGS))
LDFLAGS = -lm -fopenmp  -lblas -llapack -llapacke -llbfgs
$(info LDFLAGS   $(LDFLAGS))

SRC=$(wildcard *.c)
#OBJ=mdff23.o io.o timing.o check_string.o global.o mathff.o cell.o config.o mpiff.o verlet.o \
	field.o md.o kinetic.o run_md.o thermo.o tt_damp.o nmlj.o bhmftd.o integration.o ewald.o \
	kspace.o coulombic.o pim.o radial_distribution.o optimisation.o
REDOBJ  = $(SRC:%.c=obj_RED/%.o)
PHYOBJ  = $(SRC:%.c=obj_PHY/%.o)

# --------------------------------------------------------------------------- 
#   -DHOST      : hostname
#   -DMPI       : 
#   possible debug/timing 
# --------------------------------------------------------------------------- 
ifeq ($(CC),mpicc)
    CPPDEFS=-DMPI -DOMP -DHOST="$(HOST)" -DBRANCH="$(BRANCH)" 
else
    CPPDEFS=-DOMP -DHOST="$(HOST)" 
endif

$(info CPPDEFS  $(CPPDEFS))

.PHONY: clean

all : $(EXE)

mdff23.x: CPPDEFS+= -DPHYSICAL_UNITS 
mdff23.x: $(PHYOBJ)
	$(CC) -o $@ $^ $(LDFLAGS)

mdff23_RED.x: CPPDEFS+= -DREDUCED_UNITS 
mdff23_RED.x: $(REDOBJ)
	$(CC) -o $@ $^ $(LDFLAGS)

obj_RED/%.o: %.c 
	$(CC) -I./ $(CFLAGS) $(CPPDEFS) -o $@ -c $<
obj_PHY/%.o: %.c 
	$(CC) -I./ $(CFLAGS) $(CPPDEFS) -o $@ -c $<

install: $(EXE)
	cp $(EXE) $(INSTALL_DIR)

clean:
	rm -rf obj_RED/*.o obj_PHY/*.o  $(EXE)

$(info -----------------------------------------------------------------------)
