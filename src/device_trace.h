// Tracer of a GPU for the steps shared with the vectorised CPU tracers. The CPU
// takes over a marker for a while where a step cannot decide: next to the axis, near the
// edge and wherever the iteration fails.
#ifndef SIMPLE_DEVICE_TRACE_H
#define SIMPLE_DEVICE_TRACE_H

#include <omp.h>

#include <algorithm>
#include <vector>

#include "device_entry.h"
#include "orbit_fo_simd.h"
#include "orbit_simd.h"

namespace {

// Steps of a marker on the CPU after the GPU gave it back.
constexpr int kHostSteps = 64;

// Trace markers until next returns 0. contexts has one entry per host thread, each with
// `lanes` markers at once. kick(marker, steps, index)
// applies the collisions of the last steps on the CPU, after every `interval` steps and at
// the end. Returns the error code of launch, which runs the kernel on n entries for up to
// device_steps steps.
template <typename Marker, typename Launch, typename HostKick>
int trace_device(const simple_trace_callbacks &call, int threads, int lanes,
                 void *const *contexts, int interval, int device_steps, Launch launch,
                 HostKick kick) {
  struct Lane {
    Marker marker;
    int64_t left, done;
    bool fresh;
  };
  std::vector<Lane> state((size_t)threads * lanes);
  std::vector<Entry<Marker>> entries(state.size());
  std::vector<int> live;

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
                    (int)std::min<int64_t>(s.left, device_steps), 0, s.fresh};
    }
    const int error = launch(n, entries.data());
    if (error != 0) return error;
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
  return 0;
}

}  // namespace

#endif
