define build
	cd build;	$(MAKE) $@
endef
TOPDIR=../
include mods.mk

default: all
all:
	@$(call color_echo, Building all...)
	- ( $(MAKE) _all_sub )
_all_sub:depend ipard.x pp
depend:
	@$(call color_echo, Generating dependencies...)
	- (makedepf90 src/**/*.f90 -b='' -nosrc >build/depend.mk)
	- (cp build/depend.mk debug/depend.mk)
build: ipard.x
ipard.x: depend
	@$(call color_echo, Building ipard project...)
	@$(call build)
debug: depend
	@$(call color_echo, Building debug script...)
	@$(call build)
pp: depend
	@$(call color_echo, Building postprocess...)
	@$(call build)
qedeps:
	@$(call color_echo, Building QE dependencies...)
	@$(call build)
install:
	@$(call color_echo, Installing ipard.x)
	- ( mkdir -p ./bin; cd ./bin; ln -fs ../build/ipard.x . )
	- ( cd $(TOPDIR)/bin; ln -fs ../ipard/bin/ipard.x . )
clean:
	@$(call color_echo, Cleaning up...)
	- ( /bin/rm $(shell find -name "*.i90"))
	@$(call build)
