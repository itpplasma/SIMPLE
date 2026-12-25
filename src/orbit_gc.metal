// The midpoint step of the guiding centre on a Metal device.
#include "metal_prelude.h"
#include "device_entry.h"
#include "orbit_gc_step.h"

static_assert(sizeof(Lanes) <= kLaneBytes, "the host allocates too little");

template <int kind, bool kCollide>
kernel void advance(constant SimdField &field [[buffer(0)]], constant int &n [[buffer(1)]],
                    device Entry<simple_simd_marker> *entries [[buffer(2)]],
                    device Lanes *lanes [[buffer(3)]], uint i [[thread_position_in_grid]]) {
  const SimdField F = field;
  SIMPLE_ADVANCE(simple_simd_marker, Lanes, F, i, n, entries, lanes, F.collisions.interval,
                 step<kind>, kick<kind>);
}

#define KERNEL(kind, collide)                                                               \
  template [[host_name("gc_" #kind "_" #collide)]] kernel void advance<kind, collide != 0>( \
      constant SimdField &, constant int &, device Entry<simple_simd_marker> *,             \
      device Lanes *, uint);
KERNEL(0, 0)
KERNEL(0, 1)
KERNEL(1, 0)
KERNEL(1, 1)
KERNEL(2, 0)
KERNEL(2, 1)
KERNEL(3, 0)
KERNEL(3, 1)
