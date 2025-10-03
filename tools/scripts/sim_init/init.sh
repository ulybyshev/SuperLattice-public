export SIM_DIR=$(realpath "$SUPERLATTICE_PATH/..")

cd $SIM_DIR
mkdir _SIMS
mkdir _src
mkdir _scripts

cd $SUPERLATTICE_PATH/scripts/sim_init/src/
cp example_init.sh $SIM_DIR
