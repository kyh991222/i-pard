# Makefile for tddft
IPAD=../
TOPDIR=$(IPAD)/..
SRCDIR=$(IPAD)/src
include $(TOPDIR)/make.inc

# Source file directories
VPATH=\
	$(SRCDIR)/ipad \
	$(SRCDIR)/I_PW/   \
	$(SRCDIR)/I_MOD/  \
	$(SRCDIR)/I_BASE/ \
	$(SRCDIR)/Postproc/
# Parse the object files.
SRC_EXT := f90
SRCS := $(foreach ext,$(SRC_EXT),$(foreach dir,$(VPATH),$(wildcard $(dir)/*.$(ext))))
OBJS := $(patsubst %.f90,%.o,$(notdir $(SRCS)))
# Quntum ESPRESSO libraries
MODFLAGS= \
	$(BASEMOD_FLAGS) \
	$(MOD_FLAG)$(TOPDIR)/PW/src \
	$(MOD_FLAG)$(TOPDIR)/dft-d3 
QE_MODS=\
	$(TOPDIR)/PW/src/libpw.a \
	$(TOPDIR)/KS_Solvers/libks_solvers.a \
	$(TOPDIR)/dft-d3/libdftd3qe.a \
	$(TOPDIR)/PP/src/libpp.a \
	$(BASEMODS)
QE_DEPS= pwlibs

# Makefile
default: all
all: build pp

build: ipad.x
ipad.x: $(QE_MODS) $(OBJS)
	$(LD) $(LDFLAGS) -o $@ $(OBJS) $(QE_MODS) $(QELIBS)
	- ( mkdir -p ../bin; cd ../bin; ln -f ../build/$@ . )
	- ( cd $(TOPDIR)/bin; ln -fs ../ipad/build/$@ . )

pp:

qedeps:
	if test -n "$(QE_DEPS)" ; then \
	( cd $(TOPDIR) ; $(MAKE) $(QE_DEPS) || exit 1 ) ; fi

clean:
	- /bin/rm -f depend.mk
	- /bin/rm -f *.x *.o *.a *.mod
	- /bin/rm -f ../bin/*.x
	- /bin/rm -f $(TOPDIR)/bin/ipad.x

include depend.mk