# Makefile for tddft
IPARD?=../
TOPDIR=$(IPARD)/..
BUILD_DIR=$(IPARD)/build
MODFLAGS+=$(MOD_FLAG)$(BUILD_DIR)/

# Source file directories
# Parse the object files.
OBJ_EXT := o
MOD_EXT := mod
ALL_OBJS := $(wildcard $(BUILD_DIR)/*.o)
OBJS = $(filter-out $(BUILD_DIR)/ipard.o, $(ALL_OBJS))
MODS := $(wildcard $(BUILD_DIR)/*.mod)

TEST := $(shell grep -l -i '^[[:space:]]*program[[:space:]]' *.f90)
EXES := $(TEST:.f90=.x)

# Makefile
default: all
all: depend 
	- ( $(MAKE) _all_sub )

_all_sub: $(EXES)
$(EXES): %.x: %.o
	$(LD) $(LDFLAGS) -o $@ $< \
	$(OBJS) $(IMEOW_MOD) $(QE_MODS) $(QELIBS)

depend:
	- (makedepf90 *.f90 $(IPARD)/src/*.f90 -b='' -nosrc >depend.mk)

clean:
	- /bin/rm -f *.x *.o *.a *.mod
	- /bin/rm -f *.i90
	- /bin/rm -f input_tmp.in

include $(IPARD)/mods.mk
include depend.mk
