# Successive Cancellation NB polar code decoding (FFT-based)
 
## Projet compilation

To get the most of this program, ensure that code.hpp contains:

```
#ifndef CONFIG_CODE_H
#define CONFIG_CODE_H
#include "codes/N<N>_GF<q>.hpp"
#endif
```

With `<N>` replaced by the frame length targeted (i.e., 8, 16, 32...) and `<q>` replaced by the Galois field cardinality targeted (i.e., 8, 16, 32, 64...). The couple `N = 8` and `q = 64` is known to work fine.

Then you can configure the project with:

```
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release
```

If you want to select a specific compiler, you can alternatively execute :

```
# For instance, to use clang++-20
cmake -B build -S . -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=clang++-20
```

Then build the main programs for testing and benchmarking with:

```
cmake --build build -j
```

Note: playing with different values of N and GF values is possible, but only for geeks :-)

## Behavior verification


## Performance benchmarking

Python scripts are provided to streamline building and benchmarking different code configuration.
Log files are generated under the `log` directory, in a `platform` sub directory for a given `platform`.

For instance, to test the decoder `dec3` (Dual probability-frequency fast successive cancellation without pruning) on a platform named `optiplex`, you can run:

```
python3 ../build_all_GF.py --decoder dec3 --platform optiplex
python3 ../build_all_N.py  --decoder dec3 --platform optiplex
```

For the DPF-FSC "runtime" (`dec4`), run:

```
python3 ../build_all_GF.py --decoder dec4 --platform optiplex
python3 ../build_all_N.py  --decoder dec4 --platform optiplex
```
