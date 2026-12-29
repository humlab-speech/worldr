#include "world.h"
#include <Rcpp.h>
using namespace world;

namespace {
Signal signal(const Rcpp::NumericVector& x) { return Signal(x.begin(), x.size()); }
Rcpp::NumericMatrix matrix(const Vec& v, int rows) {
  return Rcpp::NumericMatrix(rows, int(v.size() / rows), v.begin());
}
Rcpp::List f0_list(const F0& f) {
  return Rcpp::List::create(Rcpp::Named("temporal_positions") = f.t, Rcpp::Named("f0") = f.f0,
                            Rcpp::Named("vuv") = f.vuv);
}
}

// [[Rcpp::export]]
Rcpp::List harvest_cpp(const Rcpp::NumericVector& x, double fs, double f0_floor, double f0_ceil, double frame_period) {
  return f0_list(harvest(signal(x), fs, f0_floor, f0_ceil, frame_period));
}

// [[Rcpp::export]]
Rcpp::List dio_cpp(const Rcpp::NumericVector& x, double fs, double f0_floor, double f0_ceil, double frame_period,
                   double channels_in_octave, double target_fs, double allowed_range) {
  return f0_list(dio(signal(x), fs, f0_floor, f0_ceil, frame_period, channels_in_octave, target_fs, allowed_range));
}

// [[Rcpp::export]]
std::vector<double> stonemask_cpp(const Rcpp::NumericVector& x, double fs, const std::vector<double>& t,
                                  const std::vector<double>& f0) {
  return stonemask(signal(x), fs, t, f0);
}

// [[Rcpp::export]]
int fft_size_cpp(double fs) { return cheaptrick_fft_size(fs); }

// [[Rcpp::export]]
Rcpp::NumericMatrix cheaptrick_cpp(const Rcpp::NumericVector& x, double fs, const std::vector<double>& t,
                                   const std::vector<double>& f0, const std::vector<double>& vuv, int fft_size, double q1) {
  Rcpp::NumericMatrix out(Rcpp::no_init(fft_size / 2 + 1, t.size()));
  cheaptrick(signal(x), fs, t, f0, vuv, fft_size, q1, [&](size_t i) { return &out(0, i); });
  return out;
}

// Sum over frequency of each frame, relative to the largest value of all: colSums(s / max(s)) without storing s
// [[Rcpp::export]]
Rcpp::NumericVector envelope_power_cpp(const Rcpp::NumericVector& x, double fs, const std::vector<double>& t,
                                       const std::vector<double>& f0, const std::vector<double>& vuv, int fft_size, double q1) {
  Vec frame(fft_size / 2 + 1);
  Rcpp::NumericVector sum(t.size());
  double top = 0;
  auto add = [&](size_t i) { for (double v : frame) { sum[i] += v; top = std::max(top, v); } };
  cheaptrick(signal(x), fs, t, f0, vuv, fft_size, q1, [&](size_t i) {
    if (i) add(i - 1);
    return frame.data();
  });
  if (t.size()) add(t.size() - 1);
  return sum / top;
}

// [[Rcpp::export]]
Rcpp::List d4c_cpp(const Rcpp::NumericVector& x, double fs, const std::vector<double>& t, const std::vector<double>& f0,
                   const std::vector<double>& vuv, double threshold, int fft_size) {
  const Bands b = d4c_bands(signal(x), fs, t, f0, vuv, threshold);
  Rcpp::List out = Rcpp::List::create(Rcpp::Named("band_aperiodicity") = matrix(b.ap, b.rows));
  if (fft_size > 0) out["aperiodicity"] = matrix(d4c(b, fs, fft_size), fft_size / 2 + 1);
  return out;
}

// [[Rcpp::export]]
std::vector<double> synthesis_cpp(const std::vector<double>& t, const std::vector<double>& f0, const std::vector<double>& vuv,
                                  double fs, const Rcpp::NumericMatrix& sp, const Rcpp::NumericMatrix& ap) {
  return synthesis({t, f0, vuv}, fs, sp.begin(), ap.begin(), sp.nrow());
}

// [[Rcpp::export]]
Rcpp::List seeds_cpp(double fs, int fft_size, int noise_length) {
  const Seeds s = seeds(fs, fft_size, noise_length);
  return Rcpp::List::create(Rcpp::Named("pulse") = matrix(s.pulse, s.fft_size),
                            Rcpp::Named("noise") = matrix(s.noise, s.noise_length));
}

// [[Rcpp::export]]
std::vector<double> synthesis_requiem_cpp(const std::vector<double>& t, const std::vector<double>& f0,
                                          const std::vector<double>& vuv, double fs, const Rcpp::NumericMatrix& sp,
                                          const Rcpp::NumericMatrix& bap, const Rcpp::NumericMatrix& pulse,
                                          const Rcpp::NumericMatrix& noise) {
  const Seeds s{pulse.nrow(), noise.nrow(), pulse.ncol(), Rcpp::as<Vec>(pulse), Rcpp::as<Vec>(noise)};
  return synthesis_requiem({t, f0, vuv}, fs, sp.begin(), sp.nrow(), bap.begin(), s);
}

// Test hooks
// [[Rcpp::export]]
std::vector<double> decimate_cpp(const std::vector<double>& x, int r) { return decimate3(x, r); }

// [[Rcpp::export]]
Rcpp::List rng_cpp(int seed, int n, int max) {
  MatlabRng a(seed), b(seed), c(seed);
  std::vector<double> u, k, z;
  for (int i = 0; i < n; ++i) { u.push_back(a.uniform()); k.push_back(b.integer(max)); z.push_back(c.normal()); }
  return Rcpp::List::create(Rcpp::Named("rand") = u, Rcpp::Named("randi") = k, Rcpp::Named("randn") = z);
}
