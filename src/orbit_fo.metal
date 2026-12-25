// Full orbits and Pauli particles on a Metal device.
#include "metal_prelude.h"
#include "device_entry.h"
#include "orbit_fo_step.h"

static_assert(sizeof(Lanes) <= kLaneBytes, "the host allocates too little");

template <bool kPauli, bool kCollide>
kernel void advance(constant FoField &field [[buffer(0)]], constant int &n [[buffer(1)]],
                    device Entry<simple_fo_marker> *entries [[buffer(2)]],
                    device Lanes *lanes [[buffer(3)]], uint i [[thread_position_in_grid]]) {
  const FoField F = field;
  SIMPLE_ADVANCE(simple_fo_marker, Lanes, F, i, n, entries, lanes, F.grid.collisions.interval,
                 step<kPauli>, kick<kPauli>);
}

#define KERNEL(pauli, collide)                                         \
  template [[host_name("fo_" #pauli "_" #collide)]] kernel void        \
  advance<pauli != 0, collide != 0>(constant FoField &, constant int &, \
                                    device Entry<simple_fo_marker> *, device Lanes *, uint);
KERNEL(0, 0)
KERNEL(0, 1)
KERNEL(1, 0)
KERNEL(1, 1)
