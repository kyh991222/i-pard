# Sources
IPARD?=../
VPATH=$(IPARD)/src/
IPARD_OBJS=$(call get_objs, $(IPARD)/src/)

default: all
all: build
build: ipard.x

# !important: position of include statement
include $(IPARD)/mods.mk

.SECONDEXPANSION:
ipard.x: $(QE_MODS) $(IMEOW_MOD) $$(IPARD_OBJS)
	@$(call color_echo, Building ipard.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(IPARD_OBJS) $(IMEOW_MOD) $(QE_MODS) $(QELIBS)

IPARD_PATH=$(shell realpath --relative-to=$(TOPDIR)/bin $(shell pwd))
install:
	- ( cd $(TOPDIR)/bin && ln -fs $(IPARD_PATH)/ipard.x; )

clean:
	- /bin/rm -f $(TOPDIR)/bin/ipard.x
	- /bin/rm -f *.x *.o *.a *.mod

include depend.mk
