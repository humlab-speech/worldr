# Changelog

## worldr 0.1.0

First version.

- Harvest, DIO, StoneMask, CheapTrick, D4C, D4C Requiem and both
  synthesis methods of the MATLAB version (0.2.3) of WORLD, tested
  against stored MATLAB output.
- [`envelope_power()`](https://humlab-speech.github.io/worldr/reference/envelope_power.md)
  gives the intensity contour of a recording without storing its
  spectrogram.
- New vignette
  [`vignette("worldr")`](https://humlab-speech.github.io/worldr/articles/worldr.md):
  analyse, change and resynthesise speech.
- Harvest takes about half the time of the first port, with identical
  output.
- [`harvest()`](https://humlab-speech.github.io/worldr/reference/harvest.md)
  needs less memory for long recordings, with identical output. 10
  minutes at 48 kHz now add about 0.5 GB to the size of the signal
  instead of 1.5 to 2 GB. The other functions no longer copy the signal.
