# Makefile for tddft
IPAD=../
TOPDIR=$(IPAD)/..
SRCDIR=$(IPAD)/src
include $(IPAD)/mods.mk

# Source file directories
VPATH=\
	$(SRCDIR)/ipad \
	$(SRCDIR)/I_MOD/  \
	$(SRCDIR)/I_BASE/ \
	$(SRCDIR)/E_MOD/  \
	$(SRCDIR)/E_BASE/ \
	$(SRCDIR)/Postproc/
# Parse the object files.
SRC_EXT := f90
SRCS := $(foreach ext,$(SRC_EXT),$(foreach dir,$(VPATH),$(wildcard $(dir)/*.$(ext))))
OBJS := $(patsubst %.f90,%.o,$(notdir $(SRCS)))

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