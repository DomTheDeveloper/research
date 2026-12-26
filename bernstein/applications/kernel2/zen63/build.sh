#!/bin/bash
# From applications/kernel2
set -eu
mkdir -p zen63/bin
flags=(-std=c++20 -O3 -march=znver4 -ffp-contract=off -pthread)
cd zen63/bin
for variant in fast stock same; do
  args=()
  opts=()
  if [[ $variant = stock ]]; then
    args+=(--stock)
  else
    opts+=(-mprefer-vector-width=512 -fno-math-errno)
  fi
  if [[ $variant = same ]]; then opts+=(-DPOLICY=0); fi
  (cd ../.. && python3 -B zen63/build.py "${args[@]}" --bench) > "$variant.cpp"
  g++ "${flags[@]}" "${opts[@]}" "$variant.cpp" -o "$variant"
done
# Compare the fast ordering to a kernel which materializes every row.
(cd ../.. && python3 -B zen63/control.py) > fullrow.cpp
g++ "${flags[@]}" -mprefer-vector-width=512 -fno-math-errno fullrow.cpp -o fullrow
