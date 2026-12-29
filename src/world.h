// Shared pieces of the WORLD port: MATLAB-compatible ranges, rounding, interpolation, FFT and RNG.
#pragma once
// No fused multiply-add: MATLAB's element-wise code does not fuse, and fusing moves threshold ties.
// Pragmas because CRAN rejects -ffp-contract=off in Makevars.
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize("O3", "fp-contract=off")
#endif
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <functional>
#include <random>
#include <stdexcept>
#include <vector>

namespace world {
using Vec = std::vector<double>;
using CVec = std::vector<std::complex<double>>;
// Samples that somebody else owns: recordings are long, so they are not copied
class Signal {
 public:
  Signal(const double* x, size_t n) : x_(x), n_(n) {}
  Signal(const Vec& v) : x_(v.data()), n_(v.size()) {}
  const double& operator[](size_t i) const { return x_[i]; }
  const double* data() const { return x_; }
  const double* begin() const { return x_; }
  const double* end() const { return x_ + n_; }
  size_t size() const { return n_; }
 private:
  const double* x_;
  size_t n_;
};
constexpr double kPi = 3.141592653589793;
constexpr double kEps = 2.220446049250313e-16;

inline int pow2_at_least(double n) { return 1 << int(std::ceil(std::log2(n))); }
inline int clamp_index(double i, int n) { return i < 0 ? 0 : i > n - 1 ? n - 1 : int(i); }  // 0-based

// Spectra of real signals hold bins 0..n/2 only
void rfft(const double* x, double* scratch_n, int len, int n, std::complex<double>* out);
CVec rfft(const Vec& x, int n);                     // zero-padded or truncated to n, n even
Vec irfft(const CVec& half, int n);                 // real(ifft()) of the full spectrum
// Batches laid out one after the other
void rfft_many(const double* in, std::complex<double>* out, int n, int count);
void irfft_many(const std::complex<double>* in, double* out, int n, int count);

Vec colon(double start, double step, double stop);  // start:step:stop
double rem(double x, double y);                     // MATLAB's rem(), snaps near-integer ratios to 0
Vec hanning(int n);
Vec nuttall(int n);
Vec decimate3(const Signal& x, int r, int pad = 0); // decimate(x, r, 3), of x with `pad` more copies of its end values
void remove_mean(Vec& x);
// interp1(x, y, q, 'linear', 'extrap') for increasing x and increasing q
Vec interp_sorted(const Vec& x, const Vec& y, const Vec& q);
inline double lerp(double x0, double x1, double y0, double y1, double q) {
  const double t = (q - x0) / (x1 - x0);            // the exact arithmetic of MATLAB's interp1
  return (1 - t) * y0 + t * y1;
}

// MATLAB's rand after rng(seed), 'twister'; rng('default') is seed 0, which means 5489.
class MatlabRng {
 public:
  explicit MatlabRng(unsigned seed) : g_(seed ? seed : 5489u) {}
  double uniform() {
    for (;;) {
      const double a = double(g_() >> 5), b = double(g_() >> 6);
      const double u = (a * 67108864.0 + b) / 9007199254740992.0;
      if (u > 0) return u;
    }
  }
  int integer(int max) { return int(uniform() * max) + 1; }  // randi(max)
  // randn: the ziggurat of Marsaglia and Tsang (2000) with 256 layers. The first word and the low 24 bits of
  // the second make a 53-bit value, the high 8 bits of the second choose the layer.
  double normal() {
    static const Ziggurat z;
    for (;;) {
      const std::uint32_t a = std::uint32_t(g_()), b = std::uint32_t(g_());
      const int i = int(b >> 24);
      const double y = (double(a >> 3) * 16777216.0 + double(b & 0xffffffu) - 4503599627370496.0) / 4503599627370496.0 * z.x[i + 1];
      if (std::fabs(y) < z.x[i]) return y;
      if (i == 255) {   // the tail beyond x[255]
        for (;;) {
          const double e = -std::log(uniform()) / z.x[255], t = -std::log(uniform());
          if (t + t > e * e) return y > 0 ? z.x[255] + e : -z.x[255] - e;
        }
      }
      if (z.f[i + 1] + uniform() * (z.f[i] - z.f[i + 1]) < std::exp(-0.5 * y * y)) return y;
    }
  }
 private:
  struct Ziggurat {
    double x[257], f[257];   // x[256] is the width that gives the lowest layer, with the tail, the common area
    Ziggurat() {
      const double r = 3.6541528853610088, area = r * std::exp(-r * r / 2) + std::sqrt(kPi / 2) * std::erfc(r / std::sqrt(2.0));
      x[256] = area / std::exp(-r * r / 2);
      x[255] = r;
      for (int i = 254; i > 0; --i) x[i] = std::sqrt(-2 * std::log(area / x[i + 1] + std::exp(-x[i + 1] * x[i + 1] / 2)));
      x[0] = 0;
      for (int i = 0; i < 257; ++i) f[i] = std::exp(-0.5 * x[i] * x[i]);
    }
  };
  std::mt19937 g_;
};

struct F0 { Vec t, f0, vuv; };
F0 harvest(const Signal& x, double fs, double f0_floor, double f0_ceil, double frame_period);
F0 dio(const Signal& x, double fs, double f0_floor, double f0_ceil, double frame_period,
       double channels_in_octave, double target_fs, double allowed_range);
Vec stonemask(const Signal& x, double fs, const Vec& t, const Vec& f0);

// Column-major matrices with one column per frame
int cheaptrick_fft_size(double fs);
// column(i) says where the envelope of frame i goes; frames come in order
void cheaptrick(const Signal& x, double fs, const Vec& t, const Vec& f0, const Vec& vuv, int fft_size, double q1,
                const std::function<double*(size_t)>& column);
struct Bands { int rows; Vec ap; std::vector<char> voiced; };
Bands d4c_bands(const Signal& x, double fs, const Vec& t, const Vec& f0, const Vec& vuv, double threshold);
Vec d4c(const Bands& b, double fs, int fft_size);

struct Seeds { int fft_size, noise_length, bands; Vec pulse, noise; };
Seeds seeds(double fs, int fft_size, int noise_length);
Vec synthesis(const F0& src, double fs, const double* spectrogram, const double* aperiodicity, int rows);
Vec synthesis_requiem(const F0& src, double fs, const double* spectrogram, int rows,
                      const double* bands, const Seeds& s);
}
