#Some Makefile for CLASS.
#Julien Lesgourgues, 28.11.2011
#Nils Schöneberg, Matteo Lucca, 27.02.2019

MDIR := $(shell pwd)
WRKDIR = $(MDIR)/build

.base:
	if ! [ -e $(WRKDIR) ]; then mkdir $(WRKDIR) ; mkdir $(WRKDIR)/lib; fi;
	touch build/.base

vpath %.c source:tools:main:test
vpath %.o build
vpath %.opp build
vpath .base build
# Automatic detection of your C/C++ compilers. You can manually pass
# CC for C, and CXX for C++ to overwrite the default settings
# To overwrite a tool, you can
# 1) pass it in the command line ('make TOOL=youroption')
# 2) set it as an environment variable ('TOOL=youroption make' or 'export TOOL=youroption' and then 'make' at a later point)
# Make sure that your CC and CXX options are compatible for compilation!

# Checks if a given tool is present (and executes normally)
find_tool = $(firstword $(foreach cmd,$(1),$(if $(shell command -v $(cmd) 2>/dev/null),$(cmd))))


# Your C compiler (set 'CC=... make' to overwrite)
ifeq ($(origin CC),default)
  CC := $(call find_tool,cc gcc clang icc icx pgcc nvc)
endif

# Your C++ compiler (set 'CXX=... make' to overwrite)
ifeq ($(origin CXX),default)
  CXX := $(call find_tool,c++ g++ clang++ icpc icpx pgc++ nvc++)
endif

# Your tool for creating static libraries (set 'AR=... make' to overwrite)
ifeq ($(origin AR),default)
  AR := $(call find_tool,ar llvm-ar)
endif

# Your python (set 'PYTHON=... make' to overwrite)
ifneq ($(filter undefined default,$(origin PYTHON)),)
  PYTHON := $(call find_tool,python3 python)
endif

ARFLAG ?= rv
OPTFLAG ?= -O3
OMPFLAG ?= -pthread
CCFLAG  ?= -g -fPIC
LDFLAG  ?= -g -fPIC
CXXSTD  ?= -std=c++11 -fpermissive -Wno-write-strings

ifeq ($(strip $(CC)),)
  $(error No C compiler found; set CC= on the command line)
endif
ifeq ($(strip $(CXX)),)
  $(error No C++ compiler found; set CXX= on the command line)
endif
ifeq ($(strip $(AR)),)
  $(error No archiver found; set AR= on the command line)
endif
ifeq ($(strip $(PYTHON)),)
  $(error No Python interpreter found; set PYTHON= on the command line)
endif

# leave blank to compile without HyRec, or put path to HyRec directory
# (with no slash at the end: e.g. "external/RecfastCLASS")
HYREC = external/HyRec2020
RECFAST = external/RecfastCLASS
HEATING = external/heating
HALOFIT = external/Halofit
HMCODE = external/HMcode

########################################################
###### IN PRINCIPLE THE REST SHOULD BE LEFT UNCHANGED ##
########################################################

# pass current working directory to the code
CLASSDIR ?= $(MDIR)
CCFLAG += -D__CLASSDIR__='"$(CLASSDIR)"'

# where to find include files *.h
INCLUDES = -I../include
HEADERFILES = $(wildcard ./include/*.h)

# automatically add external programs if needed. First, initialize to blank.
EXTERNAL =

vpath %.c $(RECFAST)
INCLUDES += -I../$(RECFAST)
EXTERNAL += wrap_recfast.o
HEADERFILES += $(wildcard ./$(RECFAST)/*.h)

vpath %.c $(HEATING)
INCLUDES += -I../$(HEATING)
EXTERNAL += injection.o noninjection.o
HEADERFILES += $(wildcard ./$(HEATING)/*.h)

# update flags for including HyRec
ifneq ($(HYREC),)
vpath %.c $(HYREC)
CCFLAG += -DHYREC
INCLUDES += -I../$(HYREC)
EXTERNAL += hyrectools.o helium.o hydrogen.o history.o wrap_hyrec.o energy_injection.o
HEADERFILES += $(wildcard ./$(HYREC)/*.h)
endif

vpath %.c $(HALOFIT)
INCLUDES += -I../$(HALOFIT)
EXTERNAL += halofit.o
HEADERFILES += $(wildcard ./$(HALOFIT)/*.h)

vpath %.c $(HMCODE)
INCLUDES += -I../$(HMCODE)
EXTERNAL += hmcode.opp
HEADERFILES += $(wildcard ./$(HMCODE)/*.h)

%.o:  %.c .base $(HEADERFILES)
	cd $(WRKDIR);$(CC) $(OPTFLAG) $(OMPFLAG) $(CCFLAG) $(INCLUDES) -c ../$< -o $*.o

%.opp:  %.c .base $(HEADERFILES)
	cd $(WRKDIR);$(CXX) $(CXXSTD) $(OPTFLAG) $(OMPFLAG) $(CCFLAG) $(INCLUDES) -c ../$< -o $*.opp

TOOLS = growTable.o dei_rkck.o sparse.o evolver_rkck.o evolver_ndf15.o evolver_rkdp45.o arrays.opp parser.o quadrature.o hyperspherical.opp common.o trigonometric_integrals.o

SOURCE = input.o background.o thermodynamics.o perturbations.opp primordial.opp fourier.o transfer.opp harmonic.opp lensing.opp distortions.o

INPUT = input.o

PRECISION = precision.o

BACKGROUND = background.o

THERMO = thermodynamics.o

PERTURBATIONS = perturbations.o

TRANSFER = transfer.o

PRIMORDIAL = primordial.o

HARMONIC = harmonic.o

FOURIER = fourier.o

LENSING = lensing.o

DISTORTIONS = distortions.o

OUTPUT = output.o

CLASS = class.o

TEST_LOOPS = test_loops.o

TEST_LOOPS_OMP = test_loops_omp.o

TEST_HARMONIC = test_harmonic.o

TEST_TRANSFER = test_transfer.o

TEST_FOURIER = test_fourier.o

TEST_PERTURBATIONS = test_perturbations.o

TEST_THERMODYNAMICS = test_thermodynamics.o

TEST_BACKGROUND = test_background.o

TEST_HYPERSPHERICAL = test_hyperspherical.o

C_TOOLS =  $(addprefix tools/, $(addsuffix .c,$(basename $(TOOLS))))
C_SOURCE = $(addprefix source/, $(addsuffix .c,$(basename $(SOURCE) $(OUTPUT))))
C_TEST = $(addprefix test/, $(addsuffix .c,$(basename $(TEST_DEGENERACY) $(TEST_LOOPS) $(TEST_TRANSFER) $(TEST_FOURIER) $(TEST_PERTURBATIONS) $(TEST_THERMODYNAMICS))))
C_MAIN = $(addprefix main/, $(addsuffix .c,$(basename $(CLASS))))
C_ALL = $(C_MAIN) $(C_TOOLS) $(C_SOURCE)
H_ALL = $(addprefix include/, common.h svnversion.h $(addsuffix .h, $(basename $(notdir $(C_ALL)))))
PRE_ALL = cl_ref.pre clt_permille.pre
INI_ALL = explanatory.ini lcdm.ini
MISC_FILES = Makefile CPU psd_FD_single.dat myselection.dat myselection_bins.dat myevolution.dat README bbn/sBBN.dat external_Pk/* cpp
# The following list of python files is used only to decide what to package together with the code when doing 'make tar'.
# It is not used for building the wrapper.
# The first line refers to the new classy wrapper, the second line to the old one. Uncomment one of them.
PYTHON_FILES = python/classy/classy_auto.pyx python/classy/classy.py python/setup.py python/classy/cclassy_auto.pxd python/test_class.py
#PYTHON_FILES = python/classy.pyx python/setup.py python/cclassy.pxd python/test_class.py

all: class libclass.a classy

# Added by Fynn Janssen: 'make generate_new_wrapper' just generates the python wrapper of C functions
# Use it when you want to perform this step separately. This would be done anyway when you 'make classy' or 'make all'
generate_new_wrapper:
	$(PYTHON) python/classy_auto_gen/generator/generate_main.py

libclass.a: $(TOOLS) $(SOURCE) $(EXTERNAL)
	$(AR) $(ARFLAG)  $@ $(addprefix build/, $(TOOLS) $(SOURCE) $(EXTERNAL))

class: $(TOOLS) $(SOURCE) $(EXTERNAL) $(OUTPUT) $(CLASS)
	$(CXX) $(CXXSTD) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o class $(addprefix build/,$(notdir $^)) -lm

test_loops: $(TOOLS) $(SOURCE) $(EXTERNAL) $(OUTPUT) $(TEST_LOOPS)
	$(CXX) $(CXXSTD) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o $@ $(addprefix build/,$(notdir $^)) -lm

test_loops_omp: $(TOOLS) $(SOURCE) $(EXTERNAL) $(OUTPUT) $(TEST_LOOPS_OMP)
	$(CXX) $(CXXSTD) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o $@ $(addprefix build/,$(notdir $^)) -lm

test_harmonic: $(TOOLS) $(SOURCE) $(EXTERNAL) $(TEST_HARMONIC)
	$(CXX) $(CXXSTD) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o  $@ $(addprefix build/,$(notdir $^)) -lm

test_transfer: $(TOOLS) $(SOURCE) $(EXTERNAL) $(TEST_TRANSFER)
	$(CXX) $(CXXSTD) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o  $@ $(addprefix build/,$(notdir $^)) -lm

test_fourier: $(TOOLS) $(SOURCE) $(EXTERNAL) $(TEST_FOURIER)
	$(CXX) $(CXXSTD) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o  $@ $(addprefix build/,$(notdir $^)) -lm

test_perturbations: $(TOOLS) $(SOURCE) $(EXTERNAL) $(TEST_PERTURBATIONS)
	$(CXX) $(CXXSTD) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o  $@ $(addprefix build/,$(notdir $^)) -lm

test_thermodynamics: $(TOOLS) $(SOURCE) $(EXTERNAL) $(TEST_THERMODYNAMICS)
	$(CXX) $(CXXSTD) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o  $@ $(addprefix build/,$(notdir $^)) -lm

test_background: $(TOOLS) $(SOURCE) $(EXTERNAL) $(TEST_BACKGROUND)
	$(CXX) $(CXXSTD) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o  $@ $(addprefix build/,$(notdir $^)) -lm

test_hyperspherical: $(TOOLS) $(TEST_HYPERSPHERICAL)
	$(CC) $(OPTFLAG) $(OMPFLAG) $(LDFLAG) -o test_hyperspherical $(addprefix build/,$(notdir $^)) -lm

tar: $(C_ALL) $(C_TEST) $(H_ALL) $(PRE_ALL) $(INI_ALL) $(MISC_FILES) $(HYREC) $(PYTHON_FILES)
	tar czvf class.tar.gz $(C_ALL) $(H_ALL) $(PRE_ALL) $(INI_ALL) $(MISC_FILES) $(HYREC) $(PYTHON_FILES)

# `pip install .` always uses the root setup.py, which picks which wrapper to
# build (old classy.pyx, or the auto-generated classy_auto.pyx + classy.py).
# Edit setup.py to switch between wrapper versions.
# The prerequisites below cover both wrappers' sources, so `make classy` rebuilds whenever either one changes.
classy: libclass.a python/classy.pyx python/cclassy.pxd python/classy/classy_auto.pyx python/classy/cclassy_auto.pxd
	export CC="$(CC)" CXX="$(CXX)"; output=$$($(PYTHON) -m pip install . 2>&1); \
    echo "$$output"; \
    if echo "$$output" | grep -q "ERROR: Cannot uninstall"; then \
        site_packages=$$($(PYTHON) -c "import distutils.sysconfig; print(distutils.sysconfig.get_python_lib())" || $(PYTHON) -c "import site; print(site.getsitepackages()[0])") && \
        echo "Cleaning up previous installation in: $$site_packages" && \
        rm -rf $$site_packages/classy $$site_packages/classy.* $$site_packages/classy-* && \
        $(PYTHON) -m pip install .; \
    fi


.PHONY: print-config
print-config:
	@echo "CC      = $(CC) ($(origin CC))"
	@echo "CXX     = $(CXX) ($(origin CXX))"
	@echo "AR      = $(AR) ($(origin AR))"
	@echo "ARFLAGS = $(ARFLAGS)"
	@echo "PYTHON  = $(PYTHON) ($(origin PYTHON))"
	@echo "OPTFLAG = $(OPTFLAG)"
	@echo "OMPFLAG = $(OMPFLAG)"
	@echo "CCFLAG  = $(CCFLAG)"
	@echo "LDFLAG  = $(LDFLAG)"

clean: .base
	rm -rf $(WRKDIR);
	rm -f libclass.a
	rm -f $(MDIR)/python/classy.cpp
	rm -rf $(MDIR)/python/build
