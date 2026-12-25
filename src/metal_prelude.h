// What the shared steps expect of a C++ compiler, for the Metal language. It has no
// double, so a pair of floats takes its name and size, with 48 bits of precision. Needs
// exact arithmetic without the reordering of fast math. metal_device.mm includes the
// standard library of Metal ahead of it.
using namespace metal;

struct alignas(8) FloatPair {
  float h, l;
  FloatPair() = default;
  constexpr FloatPair(float a) : h(a), l(0.0f) {}
  constexpr FloatPair(float a, float b) : h(a), l(b) {}
  FloatPair(int a) : h(a), l(a - (int)h) {}
  FloatPair(long a) : h(a), l(a - (long)h) {}
  explicit operator float() const { return h; }
  explicit operator float() const device { return h; }
  // Towards zero, for whole numbers and for the numbers of grid cells.
  explicit operator int() const { return (int)h - (trunc(h) == h && h * l < 0.0f); }
  explicit operator long() const { return (long)h + (long)l; }
};
#define double FloatPair
#define AI inline __attribute__((always_inline))

AI FloatPair renormalized(float a, float b) {
  const float s = a + b;
  return FloatPair(s, b - (s - a));
}
AI FloatPair exact_sum(float a, float b) {
  const float s = a + b, v = s - a;
  return FloatPair(s, (a - (s - v)) + (b - v));
}
AI FloatPair operator-(FloatPair a) { return FloatPair(-a.h, -a.l); }
AI FloatPair operator+(FloatPair a, FloatPair b) {
  const FloatPair s = exact_sum(a.h, b.h), t = exact_sum(a.l, b.l);
  const FloatPair u = renormalized(s.h, s.l + t.h);
  return renormalized(u.h, u.l + t.l);
}
AI FloatPair operator-(FloatPair a, FloatPair b) { return a + (-b); }
AI FloatPair operator*(FloatPair a, FloatPair b) {
  const float p = a.h * b.h;
  return renormalized(p, fma(a.h, b.h, -p) + (a.h * b.l + a.l * b.h));
}
AI FloatPair operator/(FloatPair a, FloatPair b) {
  const float q = a.h / b.h;
  const FloatPair r = a - b * FloatPair(q);
  return renormalized(q, r.h / b.h);
}
AI bool operator<(FloatPair a, FloatPair b) { return a.h < b.h || (a.h == b.h && a.l < b.l); }
AI bool operator>(FloatPair a, FloatPair b) { return b < a; }
AI FloatPair fma(FloatPair a, FloatPair b, FloatPair c) { return a * b + c; }
AI FloatPair fabs(FloatPair a) { return a.h < 0.0f ? -a : a; }
AI FloatPair floor(FloatPair a) {
  const float f = floor(a.h);
  return f == a.h ? renormalized(f, floor(a.l)) : FloatPair(f);
}
AI FloatPair sqrt(FloatPair a) {
  if (!(a.h > 0.0f)) return FloatPair(sqrt(a.h));
  const float root = sqrt(a.h);
  const FloatPair rest = a - FloatPair(root) * FloatPair(root);
  return renormalized(root, rest.h / (2.0f * root));
}
AI float sqrtf(float a) { return sqrt(a); }
AI float fabsf(float a) { return fabs(a); }
AI float expf(float a) { return exp(a); }
AI float logf(float a) { return log(a); }
AI float fmaf(float a, float b, float c) { return fma(a, b, c); }
// Abramowitz and Stegun 7.1.26 for x >= 1, to 1.5e-7.
AI float erff(float x) {
  const float t = 1.0f / (1.0f + 0.3275911f * x);
  return 1.0f - ((((1.061405429f * t - 1.453152027f) * t + 1.421413741f) * t - 0.284496736f) * t +
                 0.254829592f) * t * exp(-x * x);
}
