define build
	cd build;	$(MAKE) -j8 $@
endef
TOPDIR=../
include mods.mk

default: all
all:
	@$(call color_echo, Building all...)
	- ( $(MAKE) _all_sub )
_all_sub:depend ipard.x pp install
depend:
	@$(call color_echo, Generating dependencies...)
	- (makedepf90 src/**/*.f90 -b='' -nosrc >build/depend.mk)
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
	- ( cd debug && make clean )
	@$(call build)
	- ( /bin/rm -f $(shell find "src" -name "*.i90"))
	- ( /bin/rm -f $(shell find "src" -name "*.mod"))
