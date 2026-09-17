#!/bin/bash

######USER DEFINED VARIABLES################
SUPERLATTICE_PATH=$(pwd)
SUPERLATTICE_GCC="gcc-12"
SUPERLATTICE_GPP="g++-12"
SUPERLATTICE_SYSTEM="MAC"
COMPILE_LIBRARIES="no"
COMPILE_SUPERLU="no"
COMPILE_GSL="no"
INSTALL_BLAS="no"
INIT="no"
HDF5_COMPILE="no"
USER_BLAS=""
HDF5_LIB=""

ORIGINAL_USER_BLAS="$USER_BLAS"

# Help function to display usage
print_help() {
    echo "Usage: source configure.sh [options]"
    echo "Options:"
    echo "  -c                   Enable compiling both libraries (GSL and SuperLU_MT) (default: no)"
    echo "  -cSLU                Enable compiling SuperLU_MT only (default: no)"
    echo "  -cGSL                Enable compiling GSL only (default: no)"
    echo "  -l                   Enable installing BLAS & LAPACK (default: no)"
    echo "  -g <gcc>             Set GCC compiler (default: gcc-12)"
    echo "  -p <g++>             Set G++ compiler (default: g++-12)"
    echo "  -s <system>          Set system type, MAC or LINUX (default: MAC)"
    echo "  -u <path>            Set user BLAS & LAPACK link (default: empty)"
    echo "  -i                   Run initialization script (default: no)"
    echo "  -hdf5                Install with HDF5 output (default: no)"
    echo "  -h                   Display this help message"
}

# Detect shell and parse options accordingly
if [[ -n "$BASH_VERSION" ]]; then
    # Bash: Use getopts
    OPTIND=1
    while [[ $# -gt 0 ]]; do
        case $1 in
            -c) COMPILE_LIBRARIES="yes" ;;
            -cSLU) COMPILE_SUPERLU="yes" ;;
            -cGSL) COMPILE_GSL="yes" ;;
            -l) INSTALL_BLAS="yes" ;;
            -g) SUPERLATTICE_GCC="$2"; shift ;;
            -p) SUPERLATTICE_GPP="$2"; shift ;;
            -s) SUPERLATTICE_SYSTEM="$2"; shift ;;
            -u) USER_BLAS="$2"; shift ;;
            -i) INIT="yes" ;;
            -hdf5) HDF5_COMPILE="yes" ;;
            -h) print_help; return 0 ;;
            *) echo "Unknown option: $1" >&2; return 1 ;;
        esac
        shift
    done
elif [[ -n "$ZSH_VERSION" ]]; then
    # Zsh: Use zparseopts
    zmodload zsh/zutil
    zparseopts -D -E -F - c=compile_flag cSLU=superlu_flag cGSL=gsl_flag l=blas_flag g:=gcc_flag p:=gpp_flag s:=system_flag u:=user_blas_flag i=init_flag hdf5=hdf5_flag h=help_flag || { echo "Invalid option"; return 1; }

    if (( $#help_flag )); then
        print_help
        return 0
    fi

    if (( $#compile_flag )); then COMPILE_LIBRARIES="yes"; fi
    if (( $#superlu_flag )); then COMPILE_SUPERLU="yes"; fi
    if (( $#gsl_flag )); then COMPILE_GSL="yes"; fi
    if (( $#blas_flag )); then INSTALL_BLAS="yes"; fi
    if (( $#gcc_flag )); then SUPERLATTICE_GCC="${gcc_flag[2]}"; fi
    if (( $#gpp_flag )); then SUPERLATTICE_GPP="${gpp_flag[2]}"; fi
    if (( $#system_flag )); then SUPERLATTICE_SYSTEM="${system_flag[2]}"; fi
    if (( $#user_blas_flag )); then USER_BLAS="${user_blas_flag[2]}"; fi
    if (( $#init_flag )); then INIT="yes"; fi
    if (( $#hdf5_flag )); then HDF5_COMPILE="yes"; fi
else
    echo "Unsupported shell. This script supports Bash and Zsh only."
    return 1
fi

# Override USER_BLAS if -l is specified
if [ "$INSTALL_BLAS" = "yes" ]; then
    USER_BLAS=""
fi


if [ "$HDF5_COMPILE" = "yes" ]; then
    HDF5_LIB="-lhdf5_serial_cpp -lhdf5_serial"
    H5CXX_SHOW=$(h5c++ -show)

    HDF5_INCLUDE=$(echo "$H5CXX_SHOW" | grep -oE -- '-I[^ ]+' | tr '\n' ' ')

    echo "HDF5_INCLUDE=$HDF5_INCLUDE"
    echo "HDF5_LIB=$HDF5_LIB"
fi

# Persist USER_BLAS if it has changed
if [ "$USER_BLAS" != "$ORIGINAL_USER_BLAS" ]; then
    if [[ -n "$BASH_VERSION" ]]; then
        script_file="${BASH_SOURCE[0]}"
    elif [[ -n "$ZSH_VERSION" ]]; then
        script_file="${(%):-%x}"
    else
        script_file="$0"
    fi
    script_file="$(\cd "$(dirname "$script_file")" && pwd)/$(basename "$script_file")"
    if [ "$SUPERLATTICE_SYSTEM" = "MAC" ]; then
        sed -i '' "s|^USER_BLAS=\".*\"|USER_BLAS=\"$USER_BLAS\"|" "$script_file"
    else
        sed -i "s|^USER_BLAS=\".*\"|USER_BLAS=\"$USER_BLAS\"|" "$script_file"
    fi
fi

# Check if BLAS is required but not available
if [ "$INSTALL_BLAS" = "no" ] && [ -z "$USER_BLAS" ]; then
    if [ ! -f "$SUPERLATTICE_PATH/lib/lapack-3.12.1/liblapack.a" ]; then
        echo -e "\033[0;31mError: BLAS & LAPACK not found. You need to either specify a location for BLAS & LAPACK with the \"-u\" flag, or run \"source configure.sh\" with the \"-l\" flag to install BLAS & LAPACK.\033[0m"
        return 1
    fi
fi

# Check if SuperLU_MT is required but not available
if [ "$COMPILE_LIBRARIES" = "no" ] && [ "$COMPILE_SUPERLU" = "no" ]; then
    if [ ! -d "$SUPERLATTICE_PATH/lib/superLU_mt" ]; then
        echo -e "\033[0;31mError: SuperLU_MT not found. You need to run \"source configure.sh\" with the \"-c\" or \"-cSLU\" flag to compile SuperLU_MT.\033[0m"
        return 1
    fi
fi

# Check if GSL is required but not available
if [ "$COMPILE_LIBRARIES" = "no" ] && [ "$COMPILE_GSL" = "no" ]; then
    if [ ! -d "$SUPERLATTICE_PATH/lib/gsl-install" ]; then
        echo -e "\033[0;31mError: GSL not found. You need to run \"source configure.sh\" with the \"-c\" or \"-cGSL\" flag to compile GSL.\033[0m"
        return 1
    fi
fi

# Export variables (moved here, after verification)
export SUPERLATTICE_PATH
export SUPERLATTICE_GCC
export SUPERLATTICE_GPP
export SUPERLATTICE_SYSTEM
export HDF5_LIB
export HDF5_INCLUDE
export HDF5_COMPILE

####################################

if [ "$INSTALL_BLAS" = "yes" ]; then
    do_build="no"
    if [ -f "$SUPERLATTICE_PATH/lib/lapack-3.12.1/liblapack.a" ]; then
        printf "BLAS & LAPACK are already installed. Do you want to recompile BLAS & LAPACK? [y/n] "
        read response
        if [[ "$response" =~ ^[yY]$ ]]; then
            do_build="yes"
        fi
    else
        do_build="yes"
    fi
    if [ "$do_build" = "yes" ]; then
        \cd $SUPERLATTICE_PATH/lib
        pwd
        gunzip -c res/lapack-3.12.1.tar.gz > lapack-install.tar & wait
        tar -xvf lapack-install.tar & wait
        \rm -rf lapack-install.tar
        \cd $SUPERLATTICE_PATH/lib/lapack-3.12.1
        make clean & wait
        make blaslib & wait
        make lapacklib & wait
    fi
    export SUPERLAT_BLAS_LINK="$SUPERLATTICE_PATH/lib/lapack-3.12.1/liblapack.a $SUPERLATTICE_PATH/lib/lapack-3.12.1/librefblas.a"
fi

if [ -z "$USER_BLAS" ]; then
    export SUPERLAT_BLAS_LINK="$SUPERLATTICE_PATH/lib/lapack-3.12.1/liblapack.a $SUPERLATTICE_PATH/lib/lapack-3.12.1/librefblas.a"
else
    export SUPERLAT_BLAS_LINK="$USER_BLAS"
fi

if [ "$COMPILE_LIBRARIES" = "yes" ]; then
    # GSL
    \rm -rf $SUPERLATTICE_PATH/lib/gsl-2.5 & wait
    \rm -rf $SUPERLATTICE_PATH/lib/gsl-install & wait
    mkdir $SUPERLATTICE_PATH/lib/gsl-install & wait 
    \cd $SUPERLATTICE_PATH/lib
    gunzip -c res/gsl-2.5.tar.gz > gsl-2.5.tar & wait 
    tar -xvf gsl-2.5.tar & wait 
    \rm -rf gsl-2.5.tar
    \cd $SUPERLATTICE_PATH/lib/gsl-2.5
    make clean & wait
    ./configure CC=$SUPERLATTICE_GCC --prefix=$SUPERLATTICE_PATH/lib/gsl-install
    make & wait
    make install & wait
    
    # SuperLU_MT
    \rm -rf $SUPERLATTICE_PATH/lib/superLU_mt & wait
    \cd $SUPERLATTICE_PATH/lib
    gunzip -c res/superLU_mt.tar.gz > superLU_mt.tar & wait 
    tar -xvf superLU_mt.tar & wait 
    \rm -rf superLU_mt.tar
    cp res/superLU_make.inc $SUPERLATTICE_PATH/lib/superLU_mt/make.inc
    \cd $SUPERLATTICE_PATH/lib/superLU_mt
    make clean & wait
    make all & wait
fi

if [ "$COMPILE_SUPERLU" = "yes" ]; then
    \rm -rf $SUPERLATTICE_PATH/lib/superLU_mt & wait
    \cd $SUPERLATTICE_PATH/lib
    gunzip -c res/superLU_mt.tar.gz > superLU_mt.tar & wait 
    tar -xvf superLU_mt.tar & wait 
    \rm -rf superLU_mt.tar
    cp res/superLU_make.inc $SUPERLATTICE_PATH/lib/superLU_mt/make.inc
    \cd $SUPERLATTICE_PATH/lib/superLU_mt
    make clean & wait
    make all & wait
fi

if [ "$COMPILE_GSL" = "yes" ]; then
    \rm -rf $SUPERLATTICE_PATH/lib/gsl-2.5 & wait
    \rm -rf $SUPERLATTICE_PATH/lib/gsl-install & wait
    mkdir $SUPERLATTICE_PATH/lib/gsl-install & wait 
    \cd $SUPERLATTICE_PATH/lib
    gunzip -c res/gsl-2.5.tar.gz > gsl-2.5.tar & wait 
    tar -xvf gsl-2.5.tar & wait 
    \rm -rf gsl-2.5.tar
    \cd $SUPERLATTICE_PATH/lib/gsl-2.5
    make clean & wait
    ./configure CC=$SUPERLATTICE_GCC --prefix=$SUPERLATTICE_PATH/lib/gsl-install
    make & wait
    make install & wait
fi

# Change directory to $SUPERLATTICE_PATH
\cd "$SUPERLATTICE_PATH"

# Run initialization script if INIT is "yes"
if [ "$INIT" = "yes" ]; then
    sh ./tools/scripts/sim_init/init.sh
fi

# Define and export superlattice command
superlattice() {
    if [ "$1" = "-h" ]; then
        if [ -f "$SUPERLATTICE_PATH/docs/run-flag-description.sh" ]; then
            bash "$SUPERLATTICE_PATH/docs/run-flag-description.sh"
        else
            # Only print if explicitly requested with -h
            echo "Help script not found. Please ensure docs/run-flag-description.sh exists."
        fi
        return 0
    fi
    # Suppress error message for unknown commands to keep it quiet
    # Optionally, you could log to a file instead of echoing
    return 1
}
if [[ -n "$BASH_VERSION" ]]; then
    export -f superlattice
fi

alias SUPERLAT_SCRIPTS="$SUPERLATTICE_PATH/tools/scripts"

# TODO: Include command to print all "SUPERLAT_" variables with their meaning!
