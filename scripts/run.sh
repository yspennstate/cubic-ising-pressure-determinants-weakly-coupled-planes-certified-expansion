#!/bin/sh
# Reproduce the computations of the paper. Needs Python 3 (standard library) and a C++ compiler.
set -e
cd "$(dirname "$0")"
python3 B00.py
python3 C00-box.py 10 > moments.txt
python3 C00-animals.py 7 > animals.txt
python3 C00-cert.py < moments.txt > cert.txt
g++ -O3 C00-loops.cpp -o cycle_counts && ./cycle_counts > loops.txt
python3 C00-lower.py > lower.txt
python3 C00-transfer.py > transfer.txt
