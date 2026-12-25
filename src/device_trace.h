// Tracer of the CUDA device for the steps shared with the vectorised CPU tracers. The CPU
// takes over a marker for a while where a step cannot decide: next to the axis, near the
// edge and wherever the iteration fails.
#ifndef SIMPLE_DEVICE_TRACE_H
#define SIMPLE_DEVICE_TRACE_H

#include <omp.h>

#include <algorithm>
#include <vector>

#include "orbit_simd_params.h"

namespace {

constexpr int kBlock = 64;
// Steps of a marker in one kernel call, and on the CPU after the GPU gave it back.
constexpr int kDeviceSteps = 1024, kHostSteps = 64;

// Reasons for the end of a kernel: a step that the CPU decides, or the end of the trace.
constexpr int kEnded = 2;

template <typename Marker>
struct Entry {
  Marker marker;
  int64_t done, total;
  int lane, steps, stopped, fresh;
};

struct DeviceBuffers {
  std::vector<void *> all;
  cudaError_t error = cudaSuccess;
  template <typename T>
  T *make(size_t count) {
    void *p = nullptr;
    if (error == cudaSuccess) error = cudaMalloc(&p, count * sizeof(T));
    all.push_back(p);
    return static_cast<T *>(p);
  }
  template <typename T>
  T *copy(const T *host, size_t count) {
    if (!host || count == 0) return nullptr;
    T *p = make<T>(count);
    if (error == cudaSuccess)
      error = cudaMemcpy(p, host, count * sizeof(T), cudaMemcpyHostToDevice);
    return p;
  }
  ~DeviceBuffers() {
    for (void *p : all) cudaFree(p);
  }
};

// The rows of the collision table on the device.
inline CollisionTable copy_collisions(DeviceBuffers &device, CollisionTable t) {
  t.rows = t.interval > 0
               ? device.copy(t.rows, (size_t)t.num_points * kCollisionColumns)
               : nullptr;
  return t;
}

// Trace markers until next returns 0. contexts has one entry per host thread, each with
// `lanes` markers at once. launch(n, entries) starts the kernel. kick(marker, steps, index)
// applies the collisions of the last steps on the CPU, after every `interval` steps and at
// the end. Returns a CUDA error code.
template <typename Marker, typename Launch, typename HostKick>
cudaError_t trace_device(DeviceBuffers &device, const simple_trace_callbacks &call,
                         int threads, int lanes, void *const *contexts, int interval,
                         Launch launch, HostKick kick) {
  struct Lane {
    Marker marker;
    int64_t left, done;
    bool fresh;
  };
  std::vector<Lane> state((size_t)threads * lanes);
  std::vector<Entry<Marker>> entries(state.size());
  std::vector<int> live;
  Entry<Marker> *on_device = device.make<Entry<Marker>>(entries.size());
  cudaError_t &e = device.error;
  if (e != cudaSuccess) return e;

  auto refill = [&](int thread, int l) {
    Lane &s = state[(size_t)thread * lanes + l];
    s.done = 0;
    s.fresh = true;
    s.left = call.next(contexts[thread], l, &s.marker);
  };
  auto resume = [&](int thread, int l) {
    Lane &s = state[(size_t)thread * lanes + l];
    for (int k = 0; s.fresh && k < kHostSteps && s.left > 0; ++k) {
      if (call.step(contexts[thread], l, &s.marker) != 0) {
        s.left = 0;
        break;
      }
      ++s.done;
      --s.left;
      if (interval > 0 && (s.done % interval == 0 || s.left == 0)) {
        const int64_t index = (s.done - 1) / interval;
        if (kick(&s.marker, (int)(s.done - index * interval), index) != 0) {
          s.left = 0;
          break;
        }
      }
    }
    if (s.left > 0) return;
    call.done(contexts[thread], l, &s.marker, s.done);
    refill(thread, l);
  };
#pragma omp parallel for num_threads(threads) schedule(static, 1)
  for (int thread = 0; thread < threads; ++thread)
    for (int l = 0; l < lanes; ++l) refill(thread, l);
  for (;;) {
    live.clear();
    for (size_t i = 0; i < state.size(); ++i)
      if (state[i].left > 0) live.push_back((int)i);
    const int n = (int)live.size();
    if (n == 0) break;
    for (int i = 0; i < n; ++i) {
      const Lane &s = state[live[i]];
      entries[i] = {s.marker, s.done, s.done + s.left, live[i],
                    (int)std::min<int64_t>(s.left, kDeviceSteps), 0, s.fresh};
    }
    e = cudaMemcpy(on_device, entries.data(), n * sizeof(entries[0]),
                   cudaMemcpyHostToDevice);
    if (e != cudaSuccess) break;
    launch(n, on_device);
    e = cudaGetLastError();
    if (e == cudaSuccess)
      e = cudaMemcpy(entries.data(), on_device, n * sizeof(entries[0]),
                     cudaMemcpyDeviceToHost);
    if (e != cudaSuccess) break;
#pragma omp parallel for num_threads(threads) schedule(static, 1)
    for (int thread = 0; thread < threads; ++thread)
      for (int i = 0; i < n; ++i) {
        if (live[i] / lanes != thread) continue;
        Lane &s = state[live[i]];
        s.marker = entries[i].marker;
        s.done += entries[i].steps;
        s.left -= entries[i].steps;
        s.fresh = entries[i].stopped;
        if (entries[i].stopped == kEnded) {
          call.done(contexts[thread], live[i] % lanes, &s.marker, s.done);
          refill(thread, live[i] % lanes);
          continue;
        }
        if (s.fresh || s.left == 0) resume(thread, live[i] % lanes);
      }
  }
  return e;
}

// The kernel of a step, whose state of a marker stays on the device between the calls.
#define SIMPLE_ADVANCE(Marker, Lanes, F, n, entries, lanes, INTERVAL, STEP, KICK) \
  const int i = blockIdx.x * blockDim.x + threadIdx.x;            \
  if (i >= n) return;                                             \
  Entry<Marker> e = entries[i];                                   \
  Lanes G = lanes[e.lane];                                        \
  if (e.fresh) put(F, G, 0, e.marker);                            \
  const M take = {true};                                          \
  int k = 0;                                                      \
  bool ended = false;                                             \
  while (k < e.steps && !ended && bits(STEP(F, G, take))) {       \
    ++k;                                                          \
    if constexpr (kCollide) {                                     \
      const int64_t done = e.done + k;                            \
      if (done % (INTERVAL) == 0 || done == e.total) {            \
        const int64_t index = (done - 1) / (INTERVAL);            \
        ended = !bits(KICK(F, G, take, D((double)(done - index * (INTERVAL))), &index)); \
      }                                                           \
    }                                                             \
  }                                                               \
  read(G, 0, e.marker);                                           \
  lanes[e.lane] = G;                                              \
  e.stopped = ended ? kEnded : k < e.steps;                       \
  e.steps = k;                                                    \
  entries[i] = e

}  // namespace

#endif
