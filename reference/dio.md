# Fast F0 estimation with DIO

Estimates the F0 contour of a speech signal at a small fraction of the
cost of
[`harvest()`](https://humlab-speech.github.io/worldr/reference/harvest.md).
Choose it for large collections, slow machines or battery power, when
the recordings are clean enough for a less robust method. Refine the
result with
[`stonemask()`](https://humlab-speech.github.io/worldr/reference/stonemask.md),
as in the example.

## Usage

``` r
dio(
  x,
  fs,
  f0_floor = 71,
  f0_ceil = 800,
  frame_period = 5,
  channels_in_octave = 2,
  target_fs = 4000,
  allowed_range = 0.1
)
```

## Arguments

- x:

  Numeric vector with the samples of one channel.

- fs:

  Sampling frequency in Hz.

- f0_floor, f0_ceil:

  Lowest and highest F0 to look for, in Hz.

- frame_period:

  Time between frames, in ms.

- channels_in_octave:

  Number of low-pass filters per octave. More filters give more
  candidates and take longer.

- target_fs:

  Sampling frequency (Hz) the signal is decimated to.

- allowed_range:

  Largest relative F0 change allowed between frames; 0.1 is 10%.

## Value

A list like the one from
[`harvest()`](https://humlab-speech.github.io/worldr/reference/harvest.md).

## Details

For one minute of speech at 16 kHz on an Apple M1 Pro, `dio()` takes
about 0.04 s and
[`stonemask()`](https://humlab-speech.github.io/worldr/reference/stonemask.md)
0.05 s, against 1.3 s for
[`harvest()`](https://humlab-speech.github.io/worldr/reference/harvest.md).

Frames without voicing have `f0` 0. Very short signals give an error,
because voiced stretches near the ends cannot be judged.

## Method

The signal is low-pass filtered at several cut-off frequencies, and the
F0 is the one whose zero crossings, peaks and dips agree best (Morise et
al. 2009) .

## References

Morise M, Kawahara H, Katayose H (2009). “Fast and Reliable F0
Estimation Method Based on the Period Extraction of Vocal Fold Vibration
of Singing Voice and Speech.” In *Proceedings of the AES 35th
International Conference: Audio for Games*. Paper 11,
<https://aes.org/publications/elibrary-page/?id=15165>.

## Examples

``` r
fs <- 16000
t <- seq(0, 0.5, by = 1 / fs)
x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
f0 <- dio(x, fs)
f0$f0 <- stonemask(x, fs, f0)
median(f0$f0[f0$vuv == 1])
#> [1] 120.0078
```
