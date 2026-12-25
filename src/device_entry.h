// One call of the kernel of a device, shared by the host and the kernels.
#ifndef SIMPLE_DEVICE_ENTRY_H
#define SIMPLE_DEVICE_ENTRY_H

#include "orbit_simd_params.h"

SHARED_STEPS {

// Reason for the end of a kernel other than a step that the CPU decides.
CONSTANT int kEnded = 2;
// Bound for the state of a marker that stays on the device.
CONSTANT int kLaneBytes = 1024;

// The marker takes `steps` steps, of which it has taken `done` of `total` before.
template <typename Marker>
struct Entry {
  Marker marker;
  int64_t done, total;
  int lane, steps, stopped, fresh;
};

// The kernel of a step, whose state of a marker stays on the device between the calls.
#define SIMPLE_ADVANCE(Marker, Lanes, F, i, n, entries, lanes, INTERVAL, STEP, KICK) \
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
