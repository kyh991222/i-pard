define run_make
	@echo "$(2)"
	( cd build; $(MAKE) $(1) || exit 1 )
endef

default: all
all:
	$(call run_make, all  , Building all...)
build:
	$(call run_make, build, Building project...)
pp:
	$(call run_make, pp   , Building postprocess...)
clean:
	$(call run_make, clean, Cleaning project...)
