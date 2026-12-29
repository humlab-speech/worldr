# Analyse, change and resynthesise speech

WORLD describes speech by three things: F0, the spectral envelope and
the aperiodicity. This vignette takes a signal apart, changes its pitch,
and puts it together again.

## A signal

All functions take a numeric vector with one channel, and its sampling
frequency. To keep the example self-contained we make a vowel-like
sound: a pulse train with a falling and rising F0, sent through three
resonances, with a pause in the middle.

``` r

library(worldr)
fs <- 16000
time <- seq(0, 1.4, by = 1 / fs)
true_f0 <- 130 + 30 * cos(2 * pi * time / 1.4)

phase <- cumsum(true_f0) / fs
pulses <- c(0, diff(floor(phase)))
x <- pulses
for (formant in list(c(700, 80), c(1200, 90), c(2600, 120))) {
  r <- exp(-pi * formant[2] / fs)
  x <- as.numeric(stats::filter(x, c(2 * r * cos(2 * pi * formant[1] / fs), -r^2), method = "recursive"))
}
set.seed(1)
x <- 0.3 * x / max(abs(x)) * (time < 0.6 | time > 0.8) + rnorm(length(x), sd = 1e-4)
```

With a recording of your own, read the file with a package such as av or
tuneR, pick one channel, and continue from here.

## F0

``` r

f0 <- harvest(x, fs)
str(f0)
#> List of 3
#>  $ temporal_positions: num [1:281] 0 0.005 0.01 0.015 0.02 0.025 0.03 0.035 0.04 0.045 ...
#>  $ f0                : num [1:281] 165 163 161 160 160 ...
#>  $ vuv               : num [1:281] 1 1 1 1 1 1 1 1 1 1 ...
```

There is a value every 5 ms. Unvoiced frames have an `f0` of 0, so leave
them out of plots and statistics:

``` r

voiced <- f0$vuv == 1
plot(time, true_f0, type = "l", col = "grey60", ylim = c(80, 180), xlab = "Time (s)", ylab = "F0 (Hz)")
points(f0$temporal_positions[voiced], f0$f0[voiced], pch = 20, cex = 0.6)
```

![F0 from Harvest as points, on top of the true F0 as a line. The points
follow the line, except in the first and last few frames of each voiced
stretch.](worldr_files/figure-html/f0-plot-1.png)

``` r

median(f0$f0[voiced])
#> [1] 136.3503
```

The line is the F0 we put in, the points are the estimate. They agree
inside the voiced stretches. At the edges of the pause Harvest continues
the contour for some frames, and those values are wrong. Our signal
stops more abruptly than speech does, but it is wise to leave out the
first and last frames of a stretch when single values matter. The median
is hardly affected.

### Harvest or DIO

[`harvest()`](https://humlab-speech.github.io/worldr/reference/harvest.md)
is the more robust method, and the slowest step of the analysis.
[`dio()`](https://humlab-speech.github.io/worldr/reference/dio.md) with
[`stonemask()`](https://humlab-speech.github.io/worldr/reference/stonemask.md)
is the low-power option. For one minute of speech at 16 kHz on an Apple
M1 Pro they take

|  | Seconds |
|----|----|
| [`harvest()`](https://humlab-speech.github.io/worldr/reference/harvest.md) | 1.3 |
| [`dio()`](https://humlab-speech.github.io/worldr/reference/dio.md) | 0.04 |
| [`stonemask()`](https://humlab-speech.github.io/worldr/reference/stonemask.md) | 0.05 |

``` r

fast <- dio(x, fs)
fast$f0 <- stonemask(x, fs, fast)
both <- voiced & fast$vuv == 1
c(harvest = sum(voiced), dio = sum(fast$vuv), both = sum(both))
#> harvest     dio    both 
#>     246     240     240
quantile(abs(f0$f0[both] - fast$f0[both]), c(0.5, 0.9, 1))
#>        50%        90%       100% 
#>  0.1797267  0.5278278 19.6486021
```

These are the median, the 90th percentile and the maximum of the
difference in Hz. Most frames agree closely on this clean signal; the
large differences are at the edges of the voiced stretches. Check a few
of your own recordings before you choose DIO for a whole collection.

## Spectral envelope

``` r

spectrum <- cheaptrick(x, fs, f0)
dim(spectrum$spectrogram)
#> [1] 513 281

frequency <- seq(0, fs / 2, length.out = nrow(spectrum$spectrogram))
image(spectrum$temporal_positions, frequency / 1000, t(10 * log10(spectrum$spectrogram)),
      col = hcl.colors(64), xlab = "Time (s)", ylab = "Frequency (kHz)")
```

![Image of the spectral envelope over time, with bands at the three
resonances and a weak stretch in the
pause.](worldr_files/figure-html/envelope-1.png)

Each column is a frame and each row a frequency. The bright bands are
the resonances at 700, 1200 and 2600 Hz. The harmonics of the voice are
gone, which is what allows the pitch to change without changing the
vowel.

If you need only the intensity,
[`envelope_power()`](https://humlab-speech.github.io/worldr/reference/envelope_power.md)
gives it without storing the matrix:

``` r

power <- envelope_power(x, fs, f0)
plot(f0$temporal_positions, 10 * log10(power), type = "l", xlab = "Time (s)", ylab = "Relative power (dB)")
```

![Intensity over time, high in both voiced stretches and low in the
pause.](worldr_files/figure-html/power-1.png)

## Aperiodicity and synthesis

[`d4c()`](https://humlab-speech.github.io/worldr/reference/d4c.md) adds
the aperiodicity to the F0 information. Together with the envelope that
is all
[`synthesis()`](https://humlab-speech.github.io/worldr/reference/synthesis.md)
needs.

``` r

source <- d4c(x, fs, f0)
y <- synthesis(source, spectrum)
```

`y` is not a copy of `x`, sample by sample, since WORLD does not keep
the phase. It has the same pitch and envelope.

## Change the pitch

Multiply the F0 to transpose the voice. A factor of 1.5 is a fifth up.
Unvoiced frames stay 0.

``` r

raised <- source
raised$f0 <- source$f0 * 1.5
higher <- synthesis(raised, spectrum)

new_f0 <- harvest(higher, fs)
new_voiced <- new_f0$vuv == 1
plot(f0$temporal_positions[voiced], f0$f0[voiced], pch = 20, cex = 0.6, ylim = c(80, 300), xlab = "Time (s)", ylab = "F0 (Hz)")
points(new_f0$temporal_positions[new_voiced], new_f0$f0[new_voiced], pch = 20, cex = 0.6, col = "firebrick")
legend("top", c("raised", "original"), col = c("firebrick", "black"), pch = 20, horiz = TRUE, bty = "n")
```

![F0 of the original and of the raised signal, which has the same shape
at 1.5 times the frequency, apart from the edges of the
pause.](worldr_files/figure-html/transpose-1.png)

``` r

median(new_f0$f0[new_voiced]) / median(f0$f0[voiced])
#> [1] 1.508252
```

The same works for the shape of the contour. This makes the voice
monotone:

``` r

flat <- source
flat$f0[voiced] <- median(source$f0[voiced])
monotone <- synthesis(flat, spectrum)
g <- harvest(monotone, fs)
round(quantile(g$f0[g$vuv == 1], c(0.1, 0.5, 0.9)), 1)
#>   10%   50%   90% 
#> 136.2 136.3 136.5
```

Before you write the result to a file, scale it if `max(abs(y))` is
above 1.

## Related packages

[rsacc](https://humlab-speech.github.io/rsacc/) has a pitch tracker made
for noisy recordings, and
[voxitr](https://humlab-speech.github.io/voxitr/) uses both packages to
measure pitch, intensity, pauses and rhythm.
