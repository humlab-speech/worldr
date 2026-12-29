# Differences from the MATLAB code, and oddities kept

## Kept, because the output must be the same

- Harvest adds and subtracts 1 Hz where it bridges short gaps; indices
  were probably meant.
- Harvest reads its band-pass output one sample after the centre of the
  filter.
- The first and last frame always count as unvoiced when Harvest and DIO
  look for voiced sections.
- DIO centres its low-pass filter on the first maximum of a window whose
  two middle samples are equal in theory. Rounding decides which one
  MATLAB finds. The cases in which it is the second (R2025b) are
  tabulated in `src/f0.cpp`.
- CheapTrick, D4C and synthesis treat the Nyquist quefrency like the
  others and double it.
- When synthesis adds a pulse at the edge of the signal, only the last
  of the samples outside it counts.
- StoneMask keeps the input F0 in digital silence.

## Different

- CheapTrick adds noise at the machine precision, which shows only in
  digital silence. In MATLAB it continues from the state that the random
  number generator happens to have. Here each call starts as in a new
  session (`rng('default')`), so frames of digital silence equal those
  of MATLAB for the first call in a session only.
- [`synthesis_requiem()`](https://humlab-speech.github.io/worldr/reference/synthesis_requiem.md)
  starts reading its noise from the beginning in each call. MATLAB keeps
  its position in a persistent variable.
- The random numbers of the packages do not touch those of R.
- Harvest and DIO do not return `f0_candidates`, and D4C does not return
  `coarse_ap`: they are only intermediate results.
- `WorldSynthesizer.m`, an example that asks for a file, is not ported.

## Random numbers

`rand`, `randi` and `randn` give the numbers of MATLAB (R2025b, Mersenne
Twister), so
[`synthesis()`](https://humlab-speech.github.io/worldr/reference/synthesis.md)
equals MATLAB sample by sample. `randn` is the 256-layer ziggurat of
Marsaglia and Tsang (2000). How it uses the bits of the generator was
found from its output for chosen generator states, and 200 000
consecutive draws agree to 1.2e-14.
