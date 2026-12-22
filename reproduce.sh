#!/usr/bin/env bash
# One-command reproduction of all three bounds. Needs: python3, a C compiler (cc), g++ with OpenMP. ~10-15 min on 12 cores.
set -euo pipefail
cd "$(dirname "$0")"
B=$(mktemp -d); trap 'rm -rf "$B"' EXIT
echo "== 1. Original verifiers (rebuild from definition, compare with stored witness, exhaustive clique search)"
python3 verify.py 7,25            # Bound R(7,27) >= 1880 (and its 1842-vertex base G)
python3 verify_r5_31.py 31        # R(5,31) >= 1152 glued graph (K5-free, structure)
python3 verify_r5_31.py 32        # R(5,32) >= 1166
echo "== 2. Independent verifier (separate code, reads stored witness files)"
g++ -O3 -march=native -fopenmp -std=c++17 -o "$B/indep2"  independent/indep2.cpp
g++ -O3 -march=native -fopenmp -std=c++17 -o "$B/indep2t" independent/indep2_target_only.cpp
g++ -O3 -march=native -fopenmp -std=c++17 -o "$B/ctl28"   independent/ctl28.cpp
"$B/indep2"  witnesses/r7_27_glued_n1879.hex 1842 613 3 7 25 3   # no K7 in F; alpha(G)<25
"$B/indep2"  witnesses/r5_31_glued_n1151.hex 1128 281 4 5 29 1   # no K5 in F (1151)
"$B/indep2"  witnesses/r5_32_glued_n1165.hex 1128 281 4 5 29 1   # no K5 in F (1165)
"$B/indep2t" witnesses/r5_31_glued_n1151.hex 1128 281 4 5 29 2  # alpha(X(281,4,{0})) <= 28  (the former hypothesis; ~8 min)
echo "== 3. Positive control: the same search must FIND an independent 28-set (expected to print RESULT FAIL / exit 1)"
if "$B/ctl28" witnesses/r5_31_glued_n1151.hex 1128 281 4 5 28 2; then echo "control did NOT fire"; exit 1; else echo "control fired as expected"; fi
echo "== 4. Gluing structure: F is exactly the Xu-Shao-Radziszowski gluing of G and H along M"
python3 independent/hyp.py witnesses
python3 tools/check_graph6.py
echo "ALL CHECKS PASSED"
