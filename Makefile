define color_echo
	@echo -e "${KGRN}$(1)${KNRM}"
endef
define run_make
	$(call color_echo,$(2))
	( cd build; $(MAKE) $(1) || exit 1 )
endef

default: build
all: build pp
	$(call run_make, all   , Building all...)
depend:
	$(call color_echo      , Generating dependencies...)
	- ( fortdepend -f src/**/*.f90 -o build/depend.mk -w )
build: depend
	$(call run_make, ipad.x, Building project...)
pp: depend
	$(call run_make, pp    , Building postprocess...)
clean:
	$(call run_make, clean , Cleaning project...)
