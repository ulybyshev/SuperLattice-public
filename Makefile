#if you want to recompile all:  "make clean"  then "make all"
#Use should choose compiler, set of additional options and provide paths to libraries (GNU GSL is mandatory, SuperLU is optional, see below the lines commented by "to be defined by user" line)
#definitions of the set of scenarios
MAC_COMPILER:=1
GNU_COMPILER:=2
INCLUDE_QMC:=10
USE_OPENMP:=100

#to be defined by user: include QMC or not
OPTIONS:=$(INCLUDE_QMC)
#to be defined by user: include OpenMP or not in the code (warning: SuperLU needed in QMC regime uses OpenMP internally in any case)
OPTIONS_OMP:=$(USE_OPENMP)

#debug option: for debugging - openMP option should be turned off, debug option should be -g and optimization option should be -O0
DEBUG_OPTION:=
#optimization option (must be -O2 for debug)
OPTIMIZATION_OPTION:=-O3  -march=native -ffast-math -fno-math-errno

#to be defined by user: path to GNU GSL library
GNU_GSL_DIR:=$(SUPERLATTICE_PATH)/lib/gsl-install

#compilator name (for example could be mpicc instead)
ifeq ("$(SUPERLATTICE_SYSTEM)", "MAC")
    COMPILERS:=$(MAC_COMPILER)
endif
ifeq ("$(SUPERLATTICE_SYSTEM)", "LINUX")
    COMPILERS:=$(GNU_COMPILER)
endif

CC:=$(SUPERLATTICE_GPP)

ifeq ($(OPTIONS), $(INCLUDE_QMC))
#to be defined by user (only if QMC option is chosen above, otherwise can be left blank): path to SuperLU library
SUPERLU_DIR:=$(SUPERLATTICE_PATH)/lib/superLU_mt
#to be defined by user (only if QMC option is chosen above, otherwise can be left blank): BLAS library used to compile SuperLU
SUPERLU_BLAS_LIB:=$(SUPERLAT_BLAS_LINK) 
#note: avoid conflicts with -lgslcblas in case of the BLAS library also provides C interface. SuperLU always uses single-threaded version of BLAS (should be explicitly sated e.g. for intel MKL)

ifeq ($(COMPILERS), $(GNU_COMPILER))
SUPERLU_LIB:=$(SUPERLU_DIR)/lib/libsuperlu_mt_OPENMP.a  $(SUPERLU_BLAS_LIB)
endif
ifeq ($(COMPILERS), $(MAC_COMPILER))
SUPERLU_LIB:=$(SUPERLU_DIR)/lib/libsuperlu_mt_OPENMP.a  -lgfortran $(SUPERLU_BLAS_LIB)  
endif

SUPERLU_INCLUDE:=-I$(SUPERLU_DIR)/SRC 

ifeq ("$(HDF5_COMPILE)", "yes")
OPTIONAL_FUNCTIONS:=-D __QMC_USAGE -D __HDF5_USAGE
else
OPTIONAL_FUNCTIONS:=-D __QMC_USAGE
endif

ifeq ($(OPTIONS_OMP), $(USE_OPENMP))
OPENMP_OPTION:=-fopenmp -D __OPENMP_USAGE 
else
OPENMP_OPTION:=-fopenmp
endif

else
SUPERLU_DIR:=
SUPERLU_LIB:=
SUPERLU_INCLUDE:=
OPTIONAL_FUNCTIONS:=

ifeq ($(OPTIONS_OMP), $(USE_OPENMP))
OPENMP_OPTION:=-fopenmp -D __OPENMP_USAGE 
else
OPENMP_OPTION:=
endif

endif

#LIBRARIES 
LIB:=$(GNU_GSL_DIR)/lib/libgsl.a   $(SUPERLU_LIB)   $(GNU_GSL_DIR)/lib/libgslcblas.a   -lm  $(HDF5_LIB)

#version control
GIT_COMMIT_HASH := $(shell git rev-parse --short HEAD)
GIT_COMMIT_HASH_FULL := $(shell git rev-parse HEAD)
GIT_COMMIT_DATE := $(shell git log -1 --format=%ai)
GIT_BRANCH := $(shell git rev-parse --abbrev-ref HEAD)
GIT_MODIFIED := $(shell test -z "$$(git status --porcelain)" && echo "clean" || echo "modified")

VERFLAGS := '-D__GIT_COMMIT_HASH="$(GIT_COMMIT_HASH)"'
VERFLAGS += '-D__GIT_COMMIT_HASH_FULL="$(GIT_COMMIT_HASH_FULL)"'
VERFLAGS += '-D__GIT_COMMIT_DATE="$(GIT_COMMIT_DATE)"'
VERFLAGS += '-D__GIT_BRANCH="$(GIT_BRANCH)"'
VERFLAGS += '-D__GIT_MODIFIED="$(GIT_MODIFIED)"'

#Optimization (-O1, -O2 or -O3) and openMP (openMP is needed for superLU in any case)
ifeq ($(COMPILERS), $(GNU_COMPILER))
SYSTEM_SPECIFIC:=-std=c++20  $(OPENMP_OPTION)
endif
ifeq ($(COMPILERS), $(MAC_COMPILER))
SYSTEM_SPECIFIC:=-std=c++20  $(OPENMP_OPTION)
endif
OPT:=-Wall $(DEBUG_OPTION)  $(OPTIMIZATION_OPTION)  $(SYSTEM_SPECIFIC)  $(OPTIONAL_FUNCTIONS) $(VERFLAGS)


#directory for .o files
OBJECT_DIR:=./build/obj

#directory for executables
BIN_DIR:=./build/bin

#directory for .cpp files
SOURCE_DIR:=./src

#directory for .h files
INCLUDE_DIR:=-I./include  -I$(GNU_GSL_DIR)/include   $(SUPERLU_INCLUDE) $(HDF5_INCLUDE)


COMMON_SRC := $(filter-out $(SOURCE_DIR)/main.cpp $(SOURCE_DIR)/main_an_cont.cpp, $(wildcard $(SOURCE_DIR)/*.cpp))
COMMON_OBJ := $(patsubst $(SOURCE_DIR)/%.cpp, $(OBJECT_DIR)/%.o, $(COMMON_SRC))


# Application 1: main.cpp -> bin/superlat
APP1_SRC := $(SOURCE_DIR)/main.cpp
APP1_OBJ := $(OBJECT_DIR)/main.o
APP1_BIN := $(BIN_DIR)/superlat

# Application 2: main_an_cont.cpp -> bin/an_cont
APP2_SRC := $(SOURCE_DIR)/main_an_cont.cpp
APP2_OBJ := $(OBJECT_DIR)/main_an_cont.o
APP2_BIN := $(BIN_DIR)/an_cont

# Phony rules with simple names
.PHONY: superlat an_cont all clean

# Default build rule
all: superlat an_cont

# Aliases for human-friendly targets
superlat: $(APP1_BIN)
an_cont: $(APP2_BIN)

# Actual binary builds
$(APP1_BIN): $(APP1_OBJ) $(COMMON_OBJ) | $(BIN_DIR)
	$(CC) $(OPT) -o $@ $^ $(LIB)

$(APP2_BIN): $(APP2_OBJ) $(COMMON_OBJ) | $(BIN_DIR)
	$(CC) $(OPT) -o $@ $^ $(LIB)

# Compile .cpp to .o
$(OBJECT_DIR)/%.o: $(SOURCE_DIR)/%.cpp | $(OBJECT_DIR)
	$(CC) $(OPT) -c $< -o $@ $(INCLUDE_DIR)

# Cleaning rule
clean:
	rm -rf $(OBJECT_DIR)/*.o $(BIN_DIR)/superlat $(BIN_DIR)/an_cont
