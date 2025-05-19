# Makefile for tddft
TOPDIR=../..
SRCDIR=../src
include $(TOPDIR)/make.inc

# Source file directories
VPATH=\
	$(SRCDIR)/RT_TDDFT \
	$(SRCDIR)/PW_TD/   \
	$(SRCDIR)/TD_MOD/  \
	$(SRCDIR)/TD_BASE/ \
	$(SRCDIR)/Postproc/
# Parse the source files.
SRC_EXT := f90
SRCS := $(foreach ext,$(SRC_EXT),$(foreach dir,$(VPATH),$(wildcard $(dir)/*.$(ext))))
OBJS := $(patsubst %.f90,%.o,$(notdir $(SRCS)))
RTOBJS = ipad.o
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
TLDEPS= pwlibs

# Makefile
default: all
all: tldeps ipad.x
ipad.x: $(OBJS) $(RTOBJS) libtd.a
	$(LD) $(LDFLAGS) -o $@ $(RTOBJS) libtd.a $(QELIBS)
	- ( mkdir -p ../bin; cd ../bin; ln -f ../build/$@ . )
	- ( cd $(TOPDIR)/bin; ln -fs ../ipad/build/$@ . )
libtd.a: $(OBJS)
	$(AR) $(ARFLAGS) $@ $?
	$(RANLIB) $@
tldeps:
	if test -n "$(TLDEPS)" ; then \
	( cd $(TOPDIR) ; $(MAKE) $(TLDEPS) || exit 1 ) ; fi
clean:
	- /bin/rm -f *.x *.o *.a *.mod
	- /bin/rm -f ../bin/*.x
	- /bin/rm -f $(TOPDIR)/bin/ipad.x
