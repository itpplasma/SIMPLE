// Metal names the address space of every pointer, reference and constant at namespace
// scope, and reads literals in single precision. PRECISE is the constant high + low.
#ifndef SIMPLE_ADDRESS_SPACE_H
#define SIMPLE_ADDRESS_SPACE_H

// A kernel that takes a type of an anonymous namespace is missing in a Metal library, while
// the CPU needs its own copy for every instruction set.
#ifdef __METAL_VERSION__
#define SHARED_STEPS inline namespace steps
#define LOCAL thread
#define TABLE device
#define CONSTANT constexpr constant
#define PRECISE(high, low) FloatPair(high, low)
#else
#define SHARED_STEPS namespace
#define LOCAL
#define TABLE
#define CONSTANT constexpr
#define PRECISE(high, low) ((high) + (low))
#endif

#endif
