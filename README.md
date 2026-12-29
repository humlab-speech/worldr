# worldr

A C++ port of the MATLAB version of the WORLD vocoder, tested for equal output.

```r
library(worldr)
f0 <- harvest(x, fs)
sp <- cheaptrick(x, fs, f0)
ap <- d4c(x, fs, f0)
y  <- synthesis(ap, sp)
```

Seconds for 59.5 s of speech at 8 kHz on an Apple silicon Mac:

| | MATLAB | worldr |
|---|---|---|
| Harvest | 16.6 | 2.4 |
| CheapTrick | 0.95 | 0.23 |
| D4C | 0.16 | 0.04 |
| Synthesis | 1.42 | 0.31 |

`QUIRKS.md` lists what differs from the MATLAB code and which oddities are kept.

The tests compare with stored MATLAB output. `tools/matlab/run.sh` makes it anew; it needs MATLAB with the Signal
Processing and Statistics toolboxes, and a checkout of Voxit.
