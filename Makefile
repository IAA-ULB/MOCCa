#------------------------------------------------------------------------------------
#
# Makefile for the succesfull compilation of different MOCCa executables.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# For succesful compilation, one needs
#
# * a complete copy of the MOCCa repository, including
#   - a working Hephaestos version
#   - a correct set of MOCCa source code template files
#
# * a working installation of some version of Python3 to run Hephaestos
#   - which should have access to basic Python libraries and numpy in particular
#
# * a configuration file to run Hephaestos with; a ton are provided in configs/.
#
# * a make.inc file configured for your system; a few are provided in make_include/.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
#
# After having verified that make.inc exists (and is correct!), you can
# compile the code with:
#
#    > make
#
# which will compile a standard executable to be placed in the exec/ folder.
# For more control, specify additional options either in make.inc or on the
# command line. For example:
#
#   > make CONFIG=BXL
#
# will compile a MOCCa executable based on the BXL.py configuration file
# (look in the configs/ folder). By default, executables at the end will be
# named MOCCa.$(CONFIG).exe and be placed in the $(EXECDIR) configured
# in make.inc.
#
# An alternative is to not use a make.inc file but directly pass the Makefile the
# extension of the make.inc file in the make_include folder as in the following
# example:
#
#   > make INCLUDE=gnu-serial
#
# which uses the options specified in make_include/make.inc.gnu-serial.
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# The Makefile requires the following to be set. This can either be done inside
# make.inc or from the command line.
#
# Directory structure (will get created if they don't exist)
# EXECDIR  : directory for storage of the final executables
# SRCDIR   : source code for the mean-field executable as processed by Hephaestos
# FAMDIR   : source code for the FAM executable as processed by Hephaestos
# OBJDIR   : storage for intermediate object files
# MODDIR   : storage for final module files
#
# PHYSICS options
# CONFIG   : name of configutation file in the config/ folder
# CALCTYPE : NUCLEI or PASTA
# FAM      : 0/1, depending on whether you want to compile the FAM executable
#
# Compiler options
# CXX      : compiler invokation to be used.
# OPTFLAGS : optimisation compiler flags
# CXXFLAGS : other compiler flags
# MODFLAG  :
# PREPFLAG : syntax to invoke the preprocessor
# PRE      : steps to do before compilation, leave empty to NOT run Hephaestos
# USE_MPI  : 0 => no MPI
#            1 => MPI (note: your compiler should be MPI-capable to use this)
#
# Linking options
# USE_HDF5           : whether to offer HDF5 support, yes(1) or no (0)
# HDF5_LIB           : linking statemetns for the HDF5 library
# LINEAR_ALGEBRA_LIB : linking statements for (Sca)LAPACK and BLAS
#
#
# There is are two specific options that are not set in the example make.inc 
# files, EXENAME and FAMNAME. These allow you to override the default naming 
# scheme of the executables.
#-------------------------------------------------------------------------------
# Acknowledgment:
#   the organisation of this Makefile as well as a bunch of options are
#   inspired by the Makefile of the HFBTHO v4 code, see the repository of
#   P. Marević et al., Computer Physics Communications 276, 108367 (2022).
#-------------------------------------------------------------------------------
INCLUDE=make.inc
INCLUDEFILE=$(INCLUDE)
################################################################################
# Go get the compilation settings
ifeq ("$(wildcard $(INCLUDEFILE))","")
  INCLUDE_ALT := make_include/make.inc.$(INCLUDEFILE)
ifeq ("$(wildcard $(INCLUDE_ALT))","")
  $(error $(INCLUDE_ALT) was not found; MOCCa cannot be compiled.)
else
  INCLUDEFILE=$(INCLUDE_ALT)
endif
endif
include $(INCLUDEFILE)




################################################################################

################################################################################
# Physics details (modify as you want)
################################################################################
CONFIG  := default
CONFIG_FILE := configs/$(CONFIG).py
EXENAME := MOCCa.$(CONFIG).exe
FAMNAME := fam.$(CONFIG).exe

# Obtaining the name of the functional from the config file in order to get 
#  the dependencies right
$(eval FUNC=$(shell grep "FUNC" $(CONFIG_FILE) | cut -f2 -d= | cut -f2 -d\' | cut -f1 -d\'))
FUNC_FILE=functionals/$(FUNC)

# Build directories for the MF code 
#
# Caveat: make sure there are no 'hidden' spaces at the end of these lines, as
#         your make process will fail for weird reasons!
MF_SRC_DIR:=build/$(CONFIG)/src_mf
MF_OBJ_DIR:=build/$(CONFIG)/obj_mf
MF_MOD_DIR:=build/$(CONFIG)/mod_mf

FAM_SRC_DIR:=build/$(CONFIG)/src_fam
FAM_OBJ_DIR:=build/$(CONFIG)/obj_fam
FAM_MOD_DIR:=build/$(CONFIG)/mod_fam

# Content stamps of the tracked inputs. A git checkout stamps every file with
# the checkout time, so on a cluster a pulled tree always looks newer than the
# objects; make only compares mtimes. The stamps below are rewritten only when
# the content of their inputs changes, and the rebuild rules depend on them
# instead of on the raw files.
HASH      := sha256sum
STAMP_DIR := build/$(CONFIG)/stamps

################################################################################
# Compilation details (this section should be modified as you see fit)
################################################################################

# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Type of calculation aimed at: 
#    'NUCLEI':  finite nuclei
#    'PASTA' : nuclear pasta
#
# These categories are the main ones and their choice determines
#    PASTA        = 0/1 
#    USE_Periodic = 0/1 
#    DENSUM       = 0/1 
# but it is possible that the user might want to set these flags differently...
CALCTYPE :=NUCLEI
ifeq ($(CALCTYPE),PASTA)
  PASTA        := 1
  USE_Periodic := 1
else
ifeq ($(CALCTYPE),NUCLEI)
  PASTA        := 0
  USE_Periodic := 0
else
  $(error "Invalid value of CALCTYPE. $(CALCTYPE)")
endif
endif
ifeq ($(USE_Periodic),1)
  DENSUM       := 1
else
  DENSUM       := 0 
endif
# .... but not all combination are meaningful!
ifeq ($(CALCTYPE),PASTA)
ifeq ($(USE_Periodic),0)
    $(error "Periodic boundary conditions should be enforced when attempting pasta calculations.")
endif
endif
ifeq ($(USE_Periodic),1)
ifeq ($(DENSUM),0)
    $(error "Periodic boundary conditions require setting DENSUM = 1")
endif
endif
################################################################################
# Sanity checks (should not be modified)
################################################################################

# 1. Check if compiler exists
ifeq (, $(shell which $(CXX)))
 $(error "The compiler wrapper CXX=$(CXX) cannot be invoked. Is it installed?")
endif

# 2. Check if config file exists
CONFIGPATH := configs/$(CONFIG).py
ifeq ("$(wildcard $(CONFIGPATH))", "")
 $(error "The configuration file '$(CONFIG).py' does not seem to exist in the configs/ directory.")
endif

# 2. Check if python3 interpreter exists
ifeq (, $(shell which $(PYTHON_CMD)))
 $(error "The python interpreter $(PYTHON_CMD) does not seem to be installed.")
endif

################################################################################
# Files to be compiled (This section should NOT be modified without good reason)
################################################################################

# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# MOCCa source files
MF_SRC  :=   compilation.f90 geninfo.f90 timing.f90 constants.f90
ifeq ($(USE_HDF5),1)
MF_SRC    +=   hdf5_auxiliary.f90
endif
MF_SRC  +=   sphericalharmonics.f90 folding.f90 nil8.f90
MF_SRC  +=   derivatives.f90 derivatives_fd.f90 vectors.f90 precondition.f90 wavefunctions.f90
MF_SRC  +=   pairingcutoffs.f90 parameterization.f90
MF_SRC  +=   pairing_strengths.f90 basis_transform.f90 hartree-fock.f90 BCS.f90
MF_SRC  +=   HFB_gradient.f90 HFB_direct.f90 HFB.f90
MF_SRC  +=   pairing.f90 densities.f90 densities_diag.f90 densities_offdiag.f90 densities_perturbed.f90 densities_sphamil.f90 moments.f90
MF_SRC  +=   coulomb.f90 cranking.f90 momentsofinertia.f90 transform.f90
MF_SRC  +=   fission_MOI.f90 functional.f90 functional_energy.f90 functional_potentials.f90 functional_fields.f90 functional_io.f90 functional_coefs.f90 evolution.f90 scfiteration.f90 spectrum_count_module.f90 spectrum_lobpcg_module.f90
MF_SRC  +=   IO_aux.f90 IO_wf.f90
MF_SRC  +=   IO.f90 convergence.f90 printing.f90 version.f90 mocca.f90
MF_SRC  +=   run_single.f90
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# FAM source files
FAM_SRC :=   compilation.f90 geninfo.f90 timing.f90 constants.f90
ifeq ($(USE_HDF5),1)
FAM_SRC    +=   hdf5_auxiliary.f90
endif
FAM_SRC +=   sphericalharmonics.f90 folding.f90 nil8.f90
FAM_SRC +=   derivatives.f90 derivatives_fd.f90 vectors.f90 precondition.f90 wavefunctions.f90
FAM_SRC +=   pairingcutoffs.f90 parameterization.f90
FAM_SRC +=   pairing_strengths.f90 basis_transform.f90 hartree-fock.f90 BCS.f90
FAM_SRC +=   HFB_gradient.f90 HFB_direct.f90 HFB.f90
FAM_SRC +=   pairing.f90 densities.f90 densities_diag.f90 densities_offdiag.f90 densities_perturbed.f90 densities_sphamil.f90 moments.f90
FAM_SRC +=   coulomb.f90 cranking.f90 momentsofinertia.f90 transform.f90
FAM_SRC +=   fission_MOI.f90 functional.f90 functional_energy.f90 functional_potentials.f90 functional_fields.f90 functional_io.f90 functional_coefs.f90 evolution.f90 scfiteration.f90 spectrum_count_module.f90 spectrum_lobpcg_module.f90
FAM_SRC +=   fam_gmres.f90 fam.f90 fam_testing.f90
FAM_SRC  +=  IO_aux.f90 IO_wf.f90
FAM_SRC +=   IO.f90 convergence.f90 printing.f90 version.f90 mocca.f90
FAM_SRC +=   fam_run.f90
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Nilsson source files
NIL_SRC := compilation.f90 geninfo.f90 timing.f90 derivatives.f90 nil8.f90
NIL_SRC += wavefunctions.f90 gennilsson.f90

# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Translate source files into object files
MF_OBJ  :=  $(patsubst %.f90,$(MF_OBJ_DIR)/%.o ,$(MF_SRC))
FAM_OBJ :=  $(patsubst %.f90,$(FAM_OBJ_DIR)/%.o,$(FAM_SRC))
NIL_OBJ :=  $(patsubst %.f90,$(MF_OBJ_DIR)/%.o ,$(NIL_SRC))
# Create a list of all Hephaestos generated code 
MF_SRC_ALL   :=  $(patsubst %.f90,$(MF_SRC_DIR)/%.f90 ,$(MF_SRC))
FAM_SRC_ALL  :=  $(patsubst %.f90,$(FAM_SRC_DIR)/%.f90 ,$(FAM_SRC))

# The content stamps must survive the runs that create them: without this,
# make deletes them as intermediate files, and the next invocation regenerates
# them with a fresh mtime even when the content is unchanged.
SRC_STAMPS := $(patsubst %.f90,$(STAMP_DIR)/%.srcstamp,$(MF_SRC) $(FAM_SRC) version.f90)
.SECONDARY: $(SRC_STAMPS) $(STAMP_DIR)/inputs.stamp

# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
#  The list of all Hephaestos source code - including Fortran templates
HEPH_SRC := fortran_templates/Densities_templates.py      fortran_templates/GenerateAction_templates.py  
HEPH_SRC += fortran_templates/GenerateFields_templates.py fortran_templates/GenTermExpression_templates.py  
HEPH_SRC += fortran_templates/GenVecProd.py               fortran_templates/ProcessParameterization_templates.py

HEPH_SRC += heph_coulomb.py heph_cranking.py heph_densities.py heph_derivatives.py 
HEPH_SRC += heph_fields.py  heph_functional.py heph_IO.py heph_linechecker.py
HEPH_SRC += heph_multipoles.py heph_pairing.py heph_substitute.py heph_symmetries.py
HEPH_SRC += heph_transform.py heph_wavefunctions.py __init__.py preprocess.py 
HEPH_SRC :=  $(patsubst %.py, src_heph/%.py ,$(HEPH_SRC))
HEPH_SRC += Hephaestos.py 


################################################################################
# Explicit precompilation steps:
#
# 1) Check for the existence of all directories
# 2) Run Hephaestos to preprocess the entire code
# 3) Get version information from git
# 4) Get compiler information
# 5) set the version and compiler info in the source code
#
# Note that these steps depend somewhat on whether the mf or fam executable
# is being built.
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
PRE_MF  :=  build/ build/$(CONFIG) $(MF_SRC_DIR)/  $(MF_OBJ_DIR)/  $(MF_MOD_DIR)/  $(EXEC_DIR)/ heph_dry_run_mf
PRE_FAM :=  build/ build/$(CONFIG) $(FAM_SRC_DIR)/ $(FAM_OBJ_DIR)/ $(FAM_MOD_DIR)/ $(EXEC_DIR)/ heph_dry_run_fam
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Internal (to the compiler) preprocessing directives
#    -cpp      => explicitly enable preprocessing
#    -DUSE_MPI => enable (1) or disable (0) MPI (see above)

DIRECTIVES :=-DUSE_MPI=$(USE_MPI) -DUSE_Periodic=$(USE_Periodic) -DPASTA=$(PASTA)
DIRECTIVES +=-DDENSUM=$(DENSUM) -DDEBUG_LEVEL=$(DEBUG_LEVEL) -DUSE_HDF5=$(USE_HDF5)
# USE_OpenMP: set to 1 in the *-openmp make.inc files; guards e.g. the
# omp_lib use in timing.f90. Defaults to 0 for serial/MPI builds.
USE_OpenMP ?= 0
DIRECTIVES +=-DUSE_OpenMP=$(USE_OpenMP)
PREPROCESSOR :=  $(PREPFLAG) $(DIRECTIVES)

# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

################################################################################
# Recipes (This section should NOT be modified in principle)
################################################################################
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
.PHONY: mf fam

mf: $(PRE_MF) $(MF_OBJ)
	$(CXX) $(OPTFLAGS) $(CXXFLAGS) $(PREPROCESSOR) -o exec/$(EXENAME) $(MF_OBJ) $(LINEAR_ALGEBRA_LIB) $(HDF5_LIB)

fam: $(PRE_FAM) $(FAM_OBJ)
	$(CXX) $(OPTFLAGS) $(CXXFLAGS) $(PREPROCESSOR) -o exec/$(FAMNAME) $(FAM_OBJ) $(LINEAR_ALGEBRA_LIB) $(HDF5_LIB)

# The following is an unused recipe which ensures that make does not treat the processed
# source code files as intermediates
all_src: $(MF_SRC_ALL) $(FAM_SRC_ALL)

# Print any Makefile variable, e.g. `make print-PREPROCESSOR CONFIG=NLO`:
# the unit-test scripts reuse the toolchain flags of the real build.
print-%:
	@echo $($*)

# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Creation of required directories
build/:
	mkdir -p build/

build/$(CONFIG):
	mkdir -p build/$(CONFIG)

$(EXEC_DIR)/:
	mkdir -p $(EXEC_DIR)/

# mean-field code
$(MF_OBJ_DIR)/:
	mkdir -p $(MF_OBJ_DIR)/

$(MF_MOD_DIR)/:
	mkdir -p $(MF_MOD_DIR)/

$(MF_SRC_DIR)/:
	mkdir -p $(MF_SRC_DIR)/

# FAM code
$(FAM_OBJ_DIR)/:
	mkdir -p $(FAM_OBJ_DIR)/

$(FAM_MOD_DIR)/:
	mkdir -p $(FAM_MOD_DIR)/

$(FAM_SRC_DIR)/:
	mkdir -p $(FAM_SRC_DIR)/

# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# TODO: re-enable this recipe if needed
gen_nilsson: $(PRE_MF) cp_nil $(NIL_OBJ)
	$(CXX) $(OPTFLAGS) $(CXXFLAGS) $(PREPROCESSOR) -o $@ $(NIL_OBJ) $(LINEAR_ALGEBRA_LIB) $(HDF5_LIB)
	mv gen_nilsson exec/gen_nilsson.exe

$(MF_OBJ_DIR)/%.o : $(MF_SRC_DIR)/%.f90 $(STAMP_DIR)/inputs.stamp
	$(CXX)  $(OPTFLAGS) $(CXXFLAGS) $(PREPROCESSOR) $(MODFLAG) $(MF_MOD_DIR) -c  $< -o $@ $(HDF5_LIB)

$(FAM_OBJ_DIR)/%.o : $(FAM_SRC_DIR)/%.f90 $(STAMP_DIR)/inputs.stamp
	$(CXX)  $(OPTFLAGS) $(CXXFLAGS) $(PREPROCESSOR) $(MODFLAG) $(FAM_MOD_DIR) -c  $< -o $@ $(HDF5_LIB)

# Override the standard recipes for version information, to ensure that the relevant information
#  from git and the compiler is included in the source code. The phony steps hang off the
#  generated version.f90, whose mtime only moves when its content actually changes; otherwise
#  version.o (and the final link) would rebuild on every make invocation.
# The version-stamping steps run on every invocation, but only as order-only
# prerequisites: their remaking must not by itself mark version.f90 (and with
# it version.o and the link) out of date. The real trigger is the content stamp
# of src_orig/version.f90, and setversioninfo_* rewrites the generated file
# only when its content changes.
$(MF_SRC_DIR)/version.f90 : $(STAMP_DIR)/version.srcstamp | $(MF_SRC_DIR)/ getgitinfo getcompilerinfo setversioninfo_mf
$(FAM_SRC_DIR)/version.f90 : $(STAMP_DIR)/version.srcstamp | $(FAM_SRC_DIR)/ getgitinfo getcompilerinfo setversioninfo_fam

$(MF_OBJ_DIR)/version.o : $(MF_SRC_DIR)/version.f90 $(STAMP_DIR)/inputs.stamp
	$(CXX)  $(OPTFLAGS) $(CXXFLAGS) $(PREPROCESSOR) $(MODFLAG) $(MF_MOD_DIR) -c  $< -o $@ $(HDF5_LIB)

$(FAM_OBJ_DIR)/version.o : $(FAM_SRC_DIR)/version.f90 $(STAMP_DIR)/inputs.stamp
	$(CXX)  $(OPTFLAGS) $(CXXFLAGS) $(PREPROCESSOR) $(MODFLAG) $(FAM_MOD_DIR) -c  $< -o $@ $(HDF5_LIB)

# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Module (.mod) dependencies, regenerated whenever the generated sources
# change. The generated tables add every object's module-file prerequisites
# to the rules above, which is what makes parallel builds (-j) safe and
# recompiles consumers automatically after a module interface change.
# On a make invocation that needs a table that does not exist (yet), make
# first regenerates it and then restarts itself with the completed
# dependency graph (the standard gcc -MMD auto-dependency idiom).
MF_DEP  := build/$(CONFIG)/moddeps_mf.mk
FAM_DEP := build/$(CONFIG)/moddeps_fam.mk

$(MF_DEP): $(MF_SRC_ALL)
	@mkdir -p $(MF_SRC_DIR)
	python3 scripts/gen_moddeps.py --src-dir $(MF_SRC_DIR) --obj-dir $(MF_OBJ_DIR) --mod-dir $(MF_MOD_DIR) --out $@

$(FAM_DEP): $(FAM_SRC_ALL)
	@mkdir -p $(FAM_SRC_DIR)
	python3 scripts/gen_moddeps.py --src-dir $(FAM_SRC_DIR) --obj-dir $(FAM_OBJ_DIR) --mod-dir $(FAM_MOD_DIR) --out $@

# Only include (and thus regenerate) the tables for the trees that today's
# invocation actually builds: neither an mf build nor a fam build should
# regenerate the other tree, and a clean or a dry run should not generate
# anything. With no goals, the default target is mf (see .DEFAULT_GOAL above).
ifeq (,$(filter clean heph_dry_run_mf heph_dry_run_fam,$(MAKECMDGOALS)))
  ifneq (,$(filter fam%,$(MAKECMDGOALS)))
    include $(FAM_DEP)
  endif
  ifeq (,$(filter-out fam% heph_dry_run_fam,$(MAKECMDGOALS)))
    ifeq (,$(filter-out heph_dry_run_mf heph_dry_run_fam,$(MAKECMDGOALS)))
      include $(MF_DEP)
    endif
  else
    include $(MF_DEP)
  endif
endif

# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
# Generation of source code 
# A dry-run of Hephaestos to print STDOUT
heph_dry_run_mf:
	python3 Hephaestos.py $(CONFIG) mf $(DENSUM) $(MF_SRC_DIR) dry-run || exit 1
heph_dry_run_fam:
	python3 Hephaestos.py $(CONFIG) fam $(DENSUM) $(FAM_SRC_DIR) dry-run || exit 1

# Content stamps: rewritten only when the hashed inputs actually changed, so a
# fresh git checkout with identical content does not retrigger Hephaestos or
# the compilers.
$(STAMP_DIR)/%.srcstamp : src_orig/%.f90
	@mkdir -p $(STAMP_DIR)
	@$(HASH) $< | cmp -s - $@ || { $(HASH) $< > $@ ; }

$(STAMP_DIR)/inputs.stamp : $(CONFIG_FILE) $(HEPH_SRC) $(FUNC_FILE) $(INCLUDEFILE)
	@mkdir -p $(STAMP_DIR)
	@cat $^ | $(HASH) | cmp -s - $@ || { cat $^ | $(HASH) > $@ ; }

# These make recipes should trigger when
#  a) the generated source code file does not exist, or
#  b) the content of the original source code file changes, or
#  c) the configuration file changes, or
#  d) Hephaestos changes, or
#  e) the DENSUM mode of the build changes (tracked by the .densum stamps:
#     rewritten only when the value differs, so switching CALCTYPE regenerates
#     the sources instead of silently reusing the other mode's output)
.PHONY: densum_check_mf densum_check_fam
$(MF_SRC_DIR)/%.f90 : $(STAMP_DIR)/%.srcstamp $(STAMP_DIR)/inputs.stamp $(MF_SRC_DIR)/.densum | $(MF_SRC_DIR)/
	python3 Hephaestos.py $(CONFIG) mf $(DENSUM) $(MF_SRC_DIR) src_orig/$*.f90 || exit 1
$(FAM_SRC_DIR)/%.f90 : $(STAMP_DIR)/%.srcstamp $(STAMP_DIR)/inputs.stamp $(FAM_SRC_DIR)/.densum | $(FAM_SRC_DIR)/
	python3 Hephaestos.py $(CONFIG) fam $(DENSUM) $(FAM_SRC_DIR) src_orig/$*.f90 || exit 1

$(MF_SRC_DIR)/.densum: densum_check_mf | $(MF_SRC_DIR)/
	@echo $(DENSUM) | cmp -s - $@ || { echo $(DENSUM) > $@ ; \
	  echo "DENSUM changed to $(DENSUM): regenerating $(CONFIG) mf sources" ; }
$(FAM_SRC_DIR)/.densum: densum_check_fam | $(FAM_SRC_DIR)/
	@echo $(DENSUM) | cmp -s - $@ || { echo $(DENSUM) > $@ ; \
	  echo "DENSUM changed to $(DENSUM): regenerating $(CONFIG) fam sources" ; }

setversioninfo_mf:
# Fill in the git and compiler information; the result is written only when it
#  differs from the present file, so unchanged content does not retrigger the
#  compilation of version.o
	@cp src_orig/version.f90 $(MF_SRC_DIR)/version.f90.new
	@sed -i.bak 's~VTAG~"${GIT_INFO5}"~'     $(MF_SRC_DIR)/version.f90.new
	@sed -i.bak 's~VERSION1~"${GIT_INFO1}"~' $(MF_SRC_DIR)/version.f90.new
	@sed -i.bak 's~VERSION2~"${GIT_INFO2}"~' $(MF_SRC_DIR)/version.f90.new
	@sed -i.bak 's~VERSION3~"${GIT_INFO3}"~' $(MF_SRC_DIR)/version.f90.new
# Copy the compiler information
	@sed -i.bak 's!COMPCOMP!"${COMPVERSION}"!' $(MF_SRC_DIR)/version.f90.new
# The above command uses '!' as sed delimiter, because Ubuntu sometimes uses ~ for kernel versions
	@sed -i.bak 's/CFLAGS/"${CXXFLAGS}"/'      $(MF_SRC_DIR)/version.f90.new
	@sed -i.bak 's/OPTFLAGS/"${OPTFLAGS}"/'    $(MF_SRC_DIR)/version.f90.new
	@cmp -s $(MF_SRC_DIR)/version.f90.new $(MF_SRC_DIR)/version.f90 \
	  || mv $(MF_SRC_DIR)/version.f90.new $(MF_SRC_DIR)/version.f90
	@rm -f $(MF_SRC_DIR)/version.f90.new $(MF_SRC_DIR)/version.f90.new.bak

setversioninfo_fam:
# Fill in the git and compiler information; the result is written only when it
#  differs from the present file, so unchanged content does not retrigger the
#  compilation of version.o
	@cp src_orig/version.f90 $(FAM_SRC_DIR)/version.f90.new
	@sed -i.bak 's~VTAG~"${GIT_INFO5}"~'     $(FAM_SRC_DIR)/version.f90.new
	@sed -i.bak 's~VERSION1~"${GIT_INFO1}"~' $(FAM_SRC_DIR)/version.f90.new
	@sed -i.bak 's~VERSION2~"${GIT_INFO2}"~' $(FAM_SRC_DIR)/version.f90.new
	@sed -i.bak 's~VERSION3~"${GIT_INFO3}"~' $(FAM_SRC_DIR)/version.f90.new
# Copy the compiler information
	@sed -i.bak 's!COMPCOMP!"${COMPVERSION}"!' $(FAM_SRC_DIR)/version.f90.new
# The above command uses '!' as sed delimiter, because Ubuntu sometimes uses ~ for kernel versions
	@sed -i.bak 's/CFLAGS/"${CXXFLAGS}"/'      $(FAM_SRC_DIR)/version.f90.new
	@sed -i.bak 's/OPTFLAGS/"${OPTFLAGS}"/'    $(FAM_SRC_DIR)/version.f90.new
	@cmp -s $(FAM_SRC_DIR)/version.f90.new $(FAM_SRC_DIR)/version.f90 \
	  || mv $(FAM_SRC_DIR)/version.f90.new $(FAM_SRC_DIR)/version.f90
	@rm -f $(FAM_SRC_DIR)/version.f90.new $(FAM_SRC_DIR)/version.f90.new.bak


getgitinfo:
# Get information from 'git show', to see what kind of build this is.
	$(eval GIT_INFO1=$(shell git show   | grep 'commit ' | head -1))
	$(eval GIT_INFO2=$(shell git show   | grep 'Author:' | head -1))
	$(eval GIT_INFO3=$(shell git show   | grep 'Date:'   | head -1))
# 	$(eval GIT_INFO4=$(shell git branch | grep '*'       | head -1 | cut -c2- ))
	$(eval GIT_INFO5=$(shell git describe --tags --always ))
# 	echo $(GIT_INFO5)
getcompilerinfo:
# Get information from 'CXX --version'
	$(eval COMPVERSION=$(shell $(CXX) --version | head -1))

cp_nil:
	cp src_orig/gennilsson.f90 $(MF_SRC_DIR)/gennilsson.f90

clean:
	rm  -f build/*/*/*.o
	rm  -f build/*/*/*.mod
	rm  -f build/*/*/*.smod
	rm  -f build/*/*/*.f90
	rm  -f build/*/*.mk
	rm -rf build/*/stamps
################################################################################

