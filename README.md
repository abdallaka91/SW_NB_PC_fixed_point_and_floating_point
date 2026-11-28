# Non-Binary Polar SC Simulator

FFT-based successive-cancellation simulation for non-binary polar codes, with
floating-point and configurable fixed-point decoders.

## Build

Requirements: CMake 3.21+, a C++20 compiler, and OpenMP.

```bash
cmake --fresh -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j2
```

The simulator is created at `build/Sim2`. The release build uses
`-march=native`, so build it on the machine where it will run.

## Decoders

| CLI name | Arithmetic | Notes |
|---|---|---|
| `naive` | float | Baseline SC |
| `spec` | float | Specialized SC |
| `pruned` | float | Specialized pruned SC |
| `naive_integer` | `int32_t` | GF(64), requires `-nbits 6..16` |
| `specialized_pruning_integer` | `int32_t` | GF(64), requires `-nbits 6..16` |

The integer widths from 6 through 16 are compiled as separate template
specializations. `-nbits` selects one specialization when the decoder is
created; there is no width branch in the decoding loop. SPC pruning is
disabled for all decoders.

Integer probability clipping is configured once in
`src/definitions/custom_types.hpp`:

```cpp
constexpr ProbabilityClipping PROBABILITY_CLIPPING = ProbabilityClipping::ReplaceNonPositive;
constexpr int32_t PROBABILITY_CLIP_VALUE = 1;
```

Set `PROBABILITY_CLIP_VALUE` to `0` to replace nonpositive values with zero,
or set `PROBABILITY_CLIPPING` to `ProbabilityClipping::Disabled` to preserve
nonpositive values. The disabled path is removed at compile time.

## Run

Example using the specialized fixed-point decoder at 10 bits:

```bash
./build/Sim2 \
  -snr-min -10.5 -snr-max -10 -snr-step 0.1 \
  -q 64 -N 1024 -K 512 \
  -dec specialized_pruning_integer -nbits 10 \
  -errors 100 -cores 1 \
  -llr_sigma 4
```

Floating-point example:

```bash
./build/Sim2 \
  -snr-min -10.5 -snr-max -10 -snr-step 0.1 \
  -q 64 -N 1024 -K 512 \
  -dec pruned \
  -errors 100 -cores 1 \
  -llr_sigma 4
```

`-snr-min` must be less than or equal to `-snr-max`. Simulation stops at the
requested number of frame errors or the configured frame limit (`-cw`).

## Shortening

Use either the transmitted length or the number of shortened channels:

```bash
# Mother length N=1024, transmitted length NS=768
./build/Sim2 ... -N 1024 -K 512 -NS 768

# Equivalent form
./build/Sim2 ... -N 1024 -K 512 -shorten-count 256
```

The simulator selects the shortened channels, constrains their encoded values
to zero, and injects ideal Dirac probability vectors at those positions.
Shortening must satisfy `K <= NS <= N`.

Generated simulation results are written under `simulator/results/` and are
excluded from Git.
