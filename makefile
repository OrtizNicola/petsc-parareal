XBRAID_DIR ?= $(HOME)/xbraid

all: ex54 xbraid_heat

include $(PETSC_DIR)/lib/petsc/conf/variables
include $(PETSC_DIR)/lib/petsc/conf/rules

ex54: ex54.o
	$(CLINKER) -o $@ $< $(PETSC_LIB)

xbraid_heat: xbraid_heat.c
	$(PCC) -O2 -I$(XBRAID_DIR)/braid -o $@ $< $(XBRAID_DIR)/braid/libbraid.a -lm

clean::
	$(RM) ex54 xbraid_heat *.log *.bin *.bin.info braid.out.cycle
