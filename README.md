# Hide45 optimization experiments

Code and data accompanying **An Analysis of Optimization Methods for Hide45**, by Marco Botta, Davide Cavagnino, and Alessandro Druetto, prepared for submission to *Information Processing Letters*.

## Contents

- `hide45.cpp`: MIP (`SOLVER`), greedy (`GREEDY`), and linear-time (`LINEAR`) assignment methods.
- `table.hpp`: helper for packing and compressing encoding/decoding tables; required for all three builds.
- `inst/`: 40 frequency instances covering JPEG, TIFF, PNG, ZIP, BZ2, GZ, PDF, and MP3.
- `results.ods`: collected payload, timing, optimality-gap, and compressed-table results.

## Compilation and execution

Requires a C++17 compiler and the zlib development headers and library. `SOLVER` additionally requires IBM ILOG CPLEX Optimization Studio, including Concert, and an appropriate CPLEX license; the paper uses CPLEX 22.1. Place `hide45.cpp` and `table.hpp` in the repository root, with the source including `"table.hpp"`.

Linux examples:

```sh
g++ -std=c++17 -O3 -DGREEDY hide45.cpp -o greedy -lz
g++ -std=c++17 -O3 -DLINEAR hide45.cpp -o linear -lz
```

For `SOLVER`, set the installation path and adjust the library directories for your platform:

```sh
CPLEX_STUDIO=/path/to/CPLEX_Studio221
g++ -std=c++17 -O3 -DSOLVER -DIL_STD hide45.cpp \
  -I"$CPLEX_STUDIO/cplex/include" -I"$CPLEX_STUDIO/concert/include" \
  -L"$CPLEX_STUDIO/cplex/lib/x86-64_linux/static_pic" \
  -L"$CPLEX_STUDIO/concert/lib/x86-64_linux/static_pic" \
  -lilocplex -lconcert -lcplex -lm -lpthread -ldl -lz -o solver
```

Run one frequency instance, replacing `greedy` with `linear` or `solver` as needed:

```sh
./greedy inst/statJPGFor001-100.freq
```

Inputs must be sorted by non-increasing frequency. Each run appends metrics to the method-specific CSV and writes `.sol`, `.sol.bin`, and `.sol.bin.gz` files in the current directory. These output files use the instance basename and are overwritten on subsequent runs of that instance, including runs with another method.

## Archival version and license

Zenodo DOI of the submission release: **to be added after archiving**. Cite that release's version DOI when referring to the code and data used in the paper.

The source code, frequency files, and experimental results are released under the [MIT License](LICENSE). External dependencies retain their own licenses; CPLEX is not included.
