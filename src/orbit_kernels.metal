// The kernels of a Metal device around the generated steps. ORBIT_FULL selects the full
// orbits.
#ifdef ORBIT_FULL
#include "generated/orbit_fo_steps.h"
typedef fo_field_t field_t;
typedef fo_marker_t marker_t;
typedef fo_state_t state_t;
#else
#include "generated/orbit_gc_steps.h"
typedef gc_field_t field_t;
typedef gc_marker_t marker_t;
typedef gc_state_t state_t;
#endif

#define KERNEL(name)                                                                         \
  kernel void name##_kernel(                                                                 \
      constant field_t &field [[buffer(0)]], constant collisions_t &collisions [[buffer(1)]], \
      device marker_t *markers [[buffer(2)]], device trace_range_t *ranges [[buffer(3)]],     \
      device state_t *states [[buffer(4)]], uint i [[thread_position_in_grid]]) {             \
    const field_t f = field;                                                                 \
    const collisions_t c = collisions;                                                       \
    marker_t m = markers[i];                                                                 \
    trace_range_t range = ranges[i];                                                         \
    state_t s = states[range.slot];                                                          \
    name(f, c, m, range, s);                                                                 \
    states[range.slot] = s;                                                                  \
    markers[i] = m;                                                                          \
    ranges[i] = range;                                                                       \
  }

#ifdef ORBIT_FULL
KERNEL(fo_advance_boris)
KERNEL(fo_advance_boris_collide)
KERNEL(fo_advance_pauli)
KERNEL(fo_advance_pauli_collide)
#else
KERNEL(gc_advance_boozer_single)
KERNEL(gc_advance_boozer_single_collide)
KERNEL(gc_advance_flux_single)
KERNEL(gc_advance_flux_single_collide)
KERNEL(gc_advance_meiss_single)
KERNEL(gc_advance_meiss_single_collide)
KERNEL(gc_advance_albert_single)
KERNEL(gc_advance_albert_single_collide)
#endif
