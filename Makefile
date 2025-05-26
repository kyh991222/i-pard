define color_echo
	@echo -e "${KGRN}$(1)${KNRM}"
endef
define build
	cd build;	$(MAKE) $@
endef
TOPDIR=../
include mods.mk

default: all
all:
	@$(call color_echo, Building all...)
	- ( $(MAKE) _all_sub )
_all_sub:depend ipad.x pp install
depend:
	@$(call color_echo, Generating dependencies...)
	- ( fortdepend -w -o build/depend.mk -f src/**/*.f90 -i $(except_mods) )
ipad.x: depend
	@$(call color_echo, Building ipad project...)
	@$(call build)
pp: depend
	@$(call color_echo, Building postprocess...)
	@$(call build)
qedeps:
	@$(call color_echo, Building QE dependencies...)
	@$(call build)
install:
	- ( mkdir -p ./bin; cd ./bin; ln -f ../build/ipad.x . )
	- ( cd $(TOPDIR)/bin; ln -fs ../ipad/bin/ipad.x . )
clean:
	@$(call color_echo, Cleaning up...)
	@$(call build)
