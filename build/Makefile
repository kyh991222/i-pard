# Makefile for tddft
ifndef IPARD
IPARD=../
endif

TOPDIR=$(IPARD)/..
SRCDIR=$(IPARD)/src
include $(IPARD)/mods.mk

# Source file directories
VPATH=\
	$(SRCDIR)/ipard \
	$(SRCDIR)/I_MOD/  \
	$(SRCDIR)/I_BASE/ \
	$(SRCDIR)/E_MOD/  \
	$(SRCDIR)/E_BASE/ \
	$(SRCDIR)/Postproc/
# Parse the object files.
SRC_EXT := f90
SRCS := $(foreach ext,$(SRC_EXT),$(foreach dir,$(VPATH),$(wildcard $(dir)/*.$(ext))))
OBJS := $(patsubst %.f90,%.o,$(notdir $(SRCS)))

# LDFLAGS+=-qopenmp

# Makefile
default: all
all: build pp

build: ipard.x
ipard.x: $(QE_MODS) $(IMEOW_MOD) $(OBJS)
	$(LD) $(LDFLAGS) -o $@ $(OBJS) $(IMEOW_MOD) $(QE_MODS) $(QELIBS)

$(IMEOW_MOD): FORCE
	- ( cd $(imeow_path); $(MAKE) )
FORCE:

debug:
	- (cd ../debug ; $(MAKE))
pp:

qedeps:
	if test -n "$(QE_DEPS)" ; then \
	( cd $(TOPDIR) ; $(MAKE) $(QE_DEPS) || exit 1 ) ; fi

clean:
	- /bin/rm -f depend.mk
	- /bin/rm -f *.x *.o *.a *.mod
	- /bin/rm -f ../bin/*.x
	- /bin/rm -f $(TOPDIR)/bin/ipard.x

include $(IPARD)/build/depend.mk
