## Modifications by XG of makefile of Otero
#### Copyright (c) 2019 alberto Otero de la Roza <aoterodelaroza@gmail.com>
#### This file is frere software; distributed under GNU/GPL version 3.

## FC=compiler
## FCSYNTAX=syntax-only compilation flag
## FCMODDIR=flag to set read/write .mod and .smod directory
## FCMODREADDIR=flag to set write-only .mod and .smod directory
## MODDIR=.mod and .smod directory (leave blank for root)

#FC:=gfortran
#FCSYNTAX:=-fsyntax-only
#FCMODDIR:=-J
#MODDIR:=.mod

FC:=mpifort
FCSYNTAX:=
FCMODDIR:=-module
FCMODREADDIR:=-I
FCFLAGS:=-O3 -tp=native -Ktrap=fp -r8 -w -pg
#FCFLAGS:=-O0 -g -Mbounds -Mchkptr -Ktrap=inv,divz,ovf -traceback -r8
#FCFLAGS:=-O1 -g -Mbounds -Mchkptr -Ktrap=inv,divz,ovf -Mnovect -Mnofma -traceback

#FC:=mpifort
#FCSYNTAX:=-fsyntax-only
#FCMODDIR:=-J
#FCMODREADDIR:=-I
#FCFLAGS:=-O3 -mavx -ffpe-trap=invalid,zero,overflow -fdefault-real-8 -w -pg
##FCFLAGS:=-O0 -g -fcheck=all -ffpe-trap=invalid,zero,overflow -fbacktrace -fdefault-real-8 -pg

#FC:=mpiifort
#FCSYNTAX:=-syntax-only
#FCMODDIR:=-module
#FCMODREADDIR:=-I
#FCFLAGS:=-O3 -xAVX -fpe0 -r8 -w -diag-disable=10448 -pg
#FCFLAGS:=-O0 -r8 -g -traceback -C -fpe0 -warn all,noexternal -debug all -check all -check noarg_temp_created
#FCFLAGS:=-O0 -r8 -g -traceback -C -fpe0 -warn all,noexternal,nounused -debug all -check all -check noarg_temp_created -diag-disable=10448

#LDFLAGS:=-L/opt/intel/mkl/lib/intel64/ -lmkl_scalapack_lp64 -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -lmkl_blacs_intelmpi_lp64 -liomp5 -lpthread -lm
LDFLAGS:=

MODDIR:=.mod
OBJDIR:=obj
SRCDIR:=src
VPATH=$(SRCDIR):$(SRCDIR)/Fluid:$(SRCDIR)/Grid:$(SRCDIR)/Boundary:$(SRCDIR)/Time:$(SRCDIR)/Num_dissipation:$(SRCDIR)/Initial_condition:$(SRCDIR)/Compute_flow:$(SRCDIR)/File_IO:$(SRCDIR)/Derivatives:$(SRCDIR)/Utils:$(SRCDIR)/Parallel:$(SRCDIR)/Main:$(SRCDIR)/Preprocessing
#### user input ends here ####

## some tricks for text manipulation
null:=
space:=$(null) $(null)
$(space):=$(space)
define \n


endef

## no implicit rules
.SUFFIXES: 

## auxiliary programs
AWK:=awk
SED:=sed
RM:=rm -f
MKDIR:=mkdir -p
TEST:=test

## known fortran extensions
FORTEXT:=f F fpp FPP for FOR ftn FTN f90 F90 f95 F95 f03 F03 f08 F08 INC

## locate the source files
SOURCES:=$(shell find src/. -regextype posix-awk -regex '.*\.($(subst $( ),|,$(FORTEXT)))$$')
#SOURCES:=$(shell find . -type f -name '*.f90')

## compilation and syntax-compilation commands
COMPILE.f = $(FC) $(FCFLAGS) $(TARGET_ARCH) -c
MAKEMOD.f = $(FC) $(FCFLAGS) $(TARGET_ARCH) $(FCSYNTAX) -c

## create the mod and smod directory; define slashed version of MODDIR
ifneq ($(MODDIR),)
  $(shell $(TEST) -d $(MODDIR) || $(MKDIR) -p $(MODDIR))
  MODDIRSLSH:=$(MODDIR)/
else
  MODDIRSLSH:=./
endif

## create the obj directory
ifneq ($(OBJDIR),)
  $(shell $(TEST) -d $(OBJDIR) || $(MKDIR) -p $(OBJDIR))
endif

## create the temporary mod and smod directory
ifneq ($(FCMODREADDIR),)
  MODDIRTMP:=.tmp$(MODDIR)
  $(shell $(TEST) -d $(MODDIRTMP) || $(MKDIR) -p $(MODDIRTMP))
  MAKEMOD.f+= $(FCMODDIR) $(MODDIR)
  COMPILE.f+= $(FCMODREADDIR) $(MODDIR) $(FCMODDIR) $(MODDIRTMP)
else
  MAKEMOD.f+= $(FCMODDIR) $(MODDIR)
  COMPILE.f+= $(FCMODDIR) $(MODDIR)
endif

## define the anchors and the objects variables
BASESOURCE:=$(basename $(SOURCES))
OBJECTS:=$(addsuffix .o, $(BASESOURCE))
ANCHORS:=$(addsuffix .anc, $(BASESOURCE))

# change path with OBJDIR
OBJECTS:=$(addprefix $(OBJDIR)/, $(notdir $(OBJECTS)))
ANCHORS:=$(addprefix $(OBJDIR)/, $(notdir $(ANCHORS)))

## default target, main and clean targets
all: musicaa

musicaa: $(OBJECTS)
	$(FC) $(FCFLAGS) -o $@ $+ $(LDFLAGS)

print:
	@echo "$(OBJECTS)"
	@echo "$(ANCHORS)"

p_d:
	@echo "Dependencies:"
	@echo "$(shell $(AWK) --traditional -f makedep.awk $(SOURCES) | sort | uniq | $(SED) -e 's!^.mod/!$(MODDIRSLSH)!' -e 's!:.mod/!:$(MODDIRSLSH)!')"

.PHONY: clean
clean:
	-$(RM) $(OBJDIR)/*.o $(OBJDIR)/*.anc $(MODDIR)/*.mod musicaa
	-$(TEST) -d $(MODDIR) && $(RM) -r $(MODDIR)
	-$(TEST) -d $(MODDIRTMP) && $(RM) -r $(MODDIRTMP)

$(OBJDIR)/%.anc: %.f90
	$(MAKEMOD.f) $<
	@touch $@

$(OBJDIR)/%.anc: %.f03
	$(MAKEMOD.f) $<
	@touch $@

## compilation rule: objects depend on their anchor file
$(OBJDIR)/%.o: %.f90 $(OBJDIR)/%.anc
	$(COMPILE.f) $(OUTPUT_OPTION) $<
ifdef MODDIRTMP
	-@$(RM) $(MODDIRTMP)/*.mod $(MODDIRTMP)/*.smod
endif
	@touch $@

$(OBJDIR)/%.o: %.f03 $(OBJDIR)/%.anc
	$(COMPILE.f) $(OUTPUT_OPTION) $<
ifdef MODDIRTMP
	-@$(RM) $(MODDIRTMP)/*.mod $(MODDIRTMP)/*.smod
endif
	@touch $@

## automatically generate the dependency rules
$(eval $(subst $( ),$(\n),$(shell $(AWK) --traditional -f makedep.awk $(SOURCES) | sort | uniq | $(SED) -e 's!^.mod/!$(MODDIRSLSH)!' -e 's!:.mod/!:$(MODDIRSLSH)!')))

