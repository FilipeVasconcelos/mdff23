$(info -----------------------  MDFF20 compiling info ------------------------)
UNAME:=$(shell uname -a)   
HOST:=$(shell hostname)
$(info compiling on $(HOST))
$(info -----------------------------------------------------------------------)
# installation directory
INSTALL_DIR=../bin
$(info installation dir $(shell readlink -f $(INSTALL_DIR)) )

EXE=mdff23.x mdff23_RED.x

#CC=clang
CC=gcc
#CC=mpicc
$(info CC  $(shell which $(CC) ))

#CFLAGS=-O3 -msse4 -mavx2 -ffast-math -fopenmp  
CFLAGS=-O3 -ffast-math -fopenmp -Wunused-result
# x86 SIMD flags only on x86_64 (they break the build on ARM, e.g. Apple Silicon)
ifeq ($(shell uname -m),x86_64)
    CFLAGS+=-msse4 -mavx2
endif
#CFLAGS=-g -Wall -fopenmp
$(info CFLAGS   $(CFLAGS))
LDFLAGS = -lm -fopenmp  -lblas -llapack -llapacke -llbfgs
$(info LDFLAGS   $(LDFLAGS))

SRC=$(wildcard *.c)
#OBJ=mdff23.o io.o timing.o check_string.o global.o mathff.o cell.o config.o mpiff.o verlet.o \
	field.o md.o kinetic.o run_md.o thermo.o tt_damp.o nmlj.o bmhftd.o morse.o efg.o vois1.o distance.o integration.o ewald.o \
	kspace.o coulombic.o pim.o radial_distribution.o optimisation.o
REDOBJ  = $(SRC:%.c=obj_RED/%.o)
PHYOBJ  = $(SRC:%.c=obj_PHY/%.o)

# --------------------------------------------------------------------------- 
#   -DHOST      : hostname
#   -DMPI       : 
#   possible debug/timing 
# --------------------------------------------------------------------------- 
ifneq ($(findstring mpi,$(CC)),)
    CPPDEFS=-DMPI -DOMP -DHOST="$(HOST)" -DBRANCH="$(BRANCH)" 
else
    CPPDEFS=-DOMP -DHOST="$(HOST)" 
endif

$(info CPPDEFS  $(CPPDEFS))

# rebuild everything when the compiler or flags change (e.g. clang -> gcc):
# objects from another compiler/OpenMP runtime cannot be linked together
BUILD_FLAGS=.build_flags
BUILD_ID:=$(CC) $(CFLAGS) $(CPPDEFS) $(LDFLAGS)
$(shell echo '$(BUILD_ID)' | cmp -s - $(BUILD_FLAGS) || echo '$(BUILD_ID)' > $(BUILD_FLAGS))

.PHONY: clean

all : $(EXE)

# the file is written by $(shell) above, after make has listed the directory:
# without this rule the first build of a fresh clone stops with "No rule to make target"
$(BUILD_FLAGS): ;

mdff23.x: CPPDEFS+= -DPHYSICAL_UNITS 
mdff23.x: $(PHYOBJ)
	$(CC) -o $@ $^ $(LDFLAGS)

mdff23_RED.x: CPPDEFS+= -DREDUCED_UNITS 
mdff23_RED.x: $(REDOBJ)
	$(CC) -o $@ $^ $(LDFLAGS)

obj_RED obj_PHY:
	mkdir -p $@

obj_RED/%.o: %.c $(BUILD_FLAGS) | obj_RED
	$(CC) -I./ $(CFLAGS) $(CPPDEFS) -o $@ -c $<
obj_PHY/%.o: %.c $(BUILD_FLAGS) | obj_PHY
	$(CC) -I./ $(CFLAGS) $(CPPDEFS) -o $@ -c $<

install: $(EXE)
	cp $(EXE) $(INSTALL_DIR)

clean:
	rm -rf obj_RED/*.o obj_PHY/*.o $(EXE) $(BUILD_FLAGS)

$(info -----------------------------------------------------------------------)
