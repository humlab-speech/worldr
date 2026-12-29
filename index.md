# worldr

Splits speech into F0, spectral envelope and aperiodicity, and
resynthesises it. A C++ port of the MATLAB version of the WORLD vocoder,
tested for equal output.

## Install

``` r

# install.packages("remotes")
remotes::install_github("humlab-speech/worldr")
```

This compiles C++ code, so it needs Xcode Command Line Tools on macOS or
Rtools on Windows.

## Use

`x` is a numeric vector with one channel and `fs` its sampling
frequency.

``` r

library(worldr)
f0 <- harvest(x, fs)
sp <- cheaptrick(x, fs, f0)
ap <- d4c(x, fs, f0)
ap$f0 <- ap$f0 * 1.5          # raise the pitch by a fifth
y  <- synthesis(ap, sp)
```

[`vignette("worldr")`](https://humlab-speech.github.io/worldr/articles/worldr.md)
goes through each step. For large collections,
[`dio()`](https://humlab-speech.github.io/worldr/reference/dio.md) and
[`stonemask()`](https://humlab-speech.github.io/worldr/reference/stonemask.md)
find F0 in a small fraction of the time that
[`harvest()`](https://humlab-speech.github.io/worldr/reference/harvest.md)
takes.

## Speed

Seconds for 59.5 s of speech at 8 kHz on an Apple silicon Mac:

|            | MATLAB | worldr |
|------------|--------|--------|
| Harvest    | 16.6   | 1.3    |
| CheapTrick | 0.95   | 0.15   |
| D4C        | 0.16   | 0.04   |
| Synthesis  | 1.42   | 0.31   |

## Differences from MATLAB

`QUIRKS.md` lists what differs from the MATLAB code and which oddities
are kept.

The tests compare with stored MATLAB output. `tools/matlab/run.sh` makes
it anew; it needs MATLAB with the Signal Processing and Statistics
toolboxes, and a checkout of Voxit.
