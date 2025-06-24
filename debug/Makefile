include ../build/Makefile
FFLAGS=$(FFLAGS_NOOPT) \
	-no-save-temps -nokeep -nogen-interfaces \
	-check all -warn error \
	-warn alignments -warn unused -warn usage
TOPDIR=$(IPAD)/../../qe-debug/
default: all
clean:
	- /bin/rm -f *.x *.o *.a *.mod
