define build
	cd build;	$(MAKE) $@
endef
TOPDIR=../
include mods.mk

default: all
all:
	@$(call color_echo, Building all...)
	- ( $(MAKE) _all_sub )
_all_sub:depend ipad.x pp
depend:
	@$(call color_echo, Generating dependencies...)
	- (makedepf90 src/**/*.f90 -b='' -nosrc >build/depend.mk)
	- (cp build/depend.mk debug/depend.mk)
build: ipad.x
ipad.x: depend
	@$(call color_echo, Building ipad project...)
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
	@$(call color_echo, Installing ipad.x)
	- ( mkdir -p ./bin; cd ./bin; ln -fs ../build/ipad.x . )
	- ( cd $(TOPDIR)/bin; ln -fs ../ipad/bin/ipad.x . )
clean:
	@$(call color_echo, Cleaning up...)
	- ( /bin/rm $(shell find -name "*.i90"))
	@$(call build)
