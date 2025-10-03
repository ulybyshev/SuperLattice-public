#!/bin/bash
cd $SUPERLATTICE_PATH/

echo "Usage:·superlattice·[options]"
echo ""
awk '/^\/\*/{flag=1; next} flag && !/\*\//{print} /\*\//{exit}' src/input_output.cpp
