// Guiding centres, full orbits and Pauli particles on a Metal device.
#include <math.h>
#include <stddef.h>
#include <string.h>

#include <memory>
#include <string>

#include "device_trace.h"
#include "metal_device.h"
#include "orbit_tracers.h"

namespace {

// Steps of a marker in one kernel call. macOS stops calls that keep the display waiting.
constexpr int kDeviceSteps = 128;

// A double as metal_prelude.h reads it.
struct FloatPair {
  float high, low;
};
static_assert(sizeof(FloatPair) == sizeof(double));

void to_pairs(void *values, size_t count) {
  char *at = static_cast<char *>(values);
  for (size_t i = 0; i < count; ++i, at += sizeof(double)) {
    double a;
    memcpy(&a, at, sizeof a);
    const float high = (float)a;
    const FloatPair pair = {high, isfinite(high) ? (float)(a - high) : 0.0f};
    memcpy(at, &pair, sizeof pair);
  }
}

void from_pairs(void *values, size_t count) {
  char *at = static_cast<char *>(values);
  for (size_t i = 0; i < count; ++i, at += sizeof(double)) {
    FloatPair pair;
    memcpy(&pair, at, sizeof pair);
    const double a = (double)pair.high + pair.low;
    memcpy(at, &a, sizeof a);
  }
}

// The leading doubles of a marker.
template <typename Marker>
constexpr size_t kDoubles = 0;
template <>
constexpr size_t kDoubles<simple_simd_marker> = offsetof(simple_simd_marker, id) / 8;
template <>
constexpr size_t kDoubles<simple_fo_marker> = offsetof(simple_fo_marker, history) / 8;

struct Device {
  std::unique_ptr<simple_metal, decltype(&simple_metal_close)> metal;
  bool failed;

  Device(int program, const std::string &kernel)
      : metal(simple_metal_open(program, kernel.c_str()), simple_metal_close),
        failed(!metal) {}

  int make(size_t bytes) {
    const int buffer = failed ? -1 : simple_metal_buffer(metal.get(), bytes);
    failed = failed || buffer < 0;
    return buffer;
  }

  // Replace host by the address of a copy on the device.
  template <typename T>
  void copy(const T *&host, size_t count) {
    if (!host || count == 0) {
      host = nullptr;
      return;
    }
    const int buffer = make(count * sizeof(T));
    if (failed) return;
    void *to = simple_metal_contents(metal.get(), buffer);
    memcpy(to, host, count * sizeof(T));
    if (sizeof(T) == sizeof(double)) to_pairs(to, count);
    host = reinterpret_cast<const T *>(simple_metal_address(metal.get(), buffer));
  }

  void copy(SimdField &f, size_t nodes, size_t profiles) {
    copy(f.nodes, nodes);
    copy(f.profiles, profiles);
    copy(f.aphi.coeff, 6 * (size_t)f.aphi.num_points);
    copy(f.bcov.coeff, 12 * (size_t)f.bcov.num_points);
    CollisionTable &c = f.collisions;
    copy(c.rows, c.interval > 0 ? (size_t)c.num_points * kCollisionColumns : 0);
    for (SimdProfile *p : {&f.aphi, &f.bcov}) {
      to_pairs(&p->x_min, 1);
      to_pairs(&p->h_step, 1);
    }
    to_pairs(f.x_min, 3);
    to_pairs(f.inv_h_step, 3);
    for (double *value : {&f.torflux, &f.potential_slope, &f.phi_period, &f.rmax,
                          &f.r_double, &f.momentum, &c.x_min, &c.inv_h_step,
                          &c.lorentz_rate, &c.substep_fraction, &c.thermal_stop})
      to_pairs(value, 1);
  }

  template <typename Marker, typename Field, typename HostKick>
  int trace(const simple_trace_callbacks &call, int threads, int lanes,
            void *const *contexts, int interval, const Field &field, HostKick kick) {
    const size_t count = (size_t)threads * lanes;
    const int entries = make(count * sizeof(Entry<Marker>)), state = make(count * kLaneBytes);
    if (failed) return 1;
    auto *shared = static_cast<Entry<Marker> *>(simple_metal_contents(metal.get(), entries));
    return trace_device<Marker>(
        call, threads, lanes, contexts, interval, kDeviceSteps,
        [&](int n, Entry<Marker> *host) {
          for (int i = 0; i < n; ++i) {
            shared[i] = host[i];
            to_pairs(&shared[i].marker, kDoubles<Marker>);
          }
          const int error =
              simple_metal_run(metal.get(), &field, sizeof field, n, entries, state);
          for (int i = 0; i < n; ++i) {
            from_pairs(&shared[i].marker, kDoubles<Marker>);
            host[i] = shared[i];
          }
          return error;
        },
        kick);
  }
};

}  // namespace

extern "C" int simple_simd_trace_gpu(const void *tracer,
                                     const struct simple_trace_callbacks *callbacks,
                                     int threads, int lanes, void *const *contexts) {
  const GcTracer &t = *static_cast<const GcTracer *>(tracer);
  SimdField field = t.field;
  const int interval = field.collisions.interval;
  Device device(SIMPLE_METAL_GC, "gc_" + std::to_string(field.kind) + "_" +
                                     std::to_string(interval > 0));
  field.nodes = t.nodes.data();
  field.profiles = t.form.profiles.data();
  device.copy(field, t.nodes.size(), t.form.profiles.size());
  return device.trace<simple_simd_marker>(
      *callbacks, threads, lanes, contexts, interval, field,
      [&](simple_simd_marker *marker, int steps, int64_t index) {
        return simple_simd_kick(tracer, marker, steps, index);
      });
}

extern "C" int simple_fo_trace_gpu(const void *tracer,
                                   const struct simple_trace_callbacks *callbacks,
                                   int threads, int lanes, void *const *contexts) {
  const FoTracer &t = *static_cast<const FoTracer *>(tracer);
  FoField field = t.field;
  const int interval = field.grid.collisions.interval;
  Device device(SIMPLE_METAL_FO, "fo_" + std::to_string(field.pauli) + "_" +
                                     std::to_string(interval > 0));
  field.grid.nodes = t.nodes.data();
  field.grid.bcov.coeff = nullptr;
  device.copy(field.grid, t.nodes.size(), 0);
  to_pairs(field.origin, 3);
  to_pairs(&field.direction, 1);
  return device.trace<simple_fo_marker>(
      *callbacks, threads, lanes, contexts, interval, field,
      [&](simple_fo_marker *marker, int steps, int64_t index) {
        return simple_fo_kick(tracer, marker, steps, index);
      });
}
