// The generated orbit steps on a Metal device. The kernels are compiled for the device at
// run time, which needs no Metal compiler where SIMPLE is built.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <string.h>

#include <type_traits>

#include "generated/orbit_gc_steps.h"
#include "generated/orbit_fo_steps.h"
#include "generated/orbit_rk4_steps.h"
#include "orbit_device.h"

// The programs with their headers, preprocessed by the build.
static const char kMidpoint[] = {
#embed "orbit_gc.metal.i" suffix(, )
    0};
static const char kFullOrbit[] = {
#embed "orbit_fo.metal.i" suffix(, )
    0};
static const char kExplicit[] = {
#embed "orbit_rk4.metal.i" suffix(, )
    0};

// A method of orbit_device.h: its program, the names of its kernels and its state.
struct Method {
  const char *program, *prefix, *kinds[6];
  size_t state;
};
static const Method kMethods[] = {
    {kMidpoint, "gc", {"boozer", "flux", "meiss", "albert"},
     sizeof(gc_state_t)},
    {kFullOrbit, "fo", {"boris", "pauli"}, sizeof(fo_state_t)},
    {kExplicit, "rk4", {"boozer", "flux", "meiss", "albert", "reference", "general"},
     sizeof(rk4_state_t)}};

// Steps of a marker in one kernel call, which macOS stops if it keeps the display waiting,
// and columns of the collision table.
static const int kSteps = 128, kColumns = 16;

// A double as the kernels read it.
struct FloatPair {
  float high, low;
};
static_assert(sizeof(FloatPair) == sizeof(double));

static void to_pairs(void *values, size_t bytes) {
  char *at = static_cast<char *>(values);
  for (const char *end = at + bytes; at < end; at += sizeof(double)) {
    double a;
    memcpy(&a, at, sizeof a);
    const float high = (float)a;
    const FloatPair pair = {high, isfinite(high) ? (float)(a - high) : 0.0f};
    memcpy(at, &pair, sizeof pair);
  }
}

static void from_pairs(void *values, size_t bytes) {
  char *at = static_cast<char *>(values);
  for (const char *end = at + bytes; at < end; at += sizeof(double)) {
    FloatPair pair;
    memcpy(&pair, at, sizeof pair);
    const double a = (double)pair.high + pair.low;
    memcpy(at, &a, sizeof a);
  }
}

struct simple_device {
  id<MTLDevice> device;
  id<MTLCommandQueue> queue;
  id<MTLComputePipelineState> pipeline;
  NSMutableArray<id<MTLBuffer>> *arrays = [NSMutableArray new];
  id<MTLBuffer> markers, ranges, states;
  bool full_orbit;
  gc_field_t gc;
  fo_field_t fo;
  collisions_t collisions;

  id<MTLBuffer> make(size_t bytes) {
    return [device newBufferWithLength:bytes > 0 ? bytes : 1
                               options:MTLResourceStorageModeShared];
  }
  // Replace the array of the host by a copy on the device.
  template <typename T>
  bool move(const T *&p, size_t count) {
    const T *host = p;
    p = nullptr;
    if (!host || count == 0) return true;
    id<MTLBuffer> buffer = make(count * sizeof(T));
    if (!buffer) return false;
    memcpy(buffer.contents, host, count * sizeof(T));
    if (sizeof(T) == sizeof(double)) to_pairs(buffer.contents, count * sizeof(T));
    p = reinterpret_cast<const T *>(buffer.gpuAddress);
    [arrays addObject:buffer];
    return true;
  }
};

static int report(NSError *error) {
  fprintf(stderr, "Metal: %s\n",
          error ? error.localizedDescription.UTF8String : "no device, kernel or memory");
  return error && error.code != 0 ? (int)error.code : -1;
}

#define PAIRS(object, first, end) \
  to_pairs(&(object).first, offsetof(std::remove_reference_t<decltype(object)>, end) - \
                                offsetof(std::remove_reference_t<decltype(object)>, first))

extern "C" simple_device *simple_device_open(int method, int kind, const void *field,
                                             size_t nodes, size_t profiles,
                                             const collisions_t *collisions, int markers,
                                             int *steps, int *error) {
  const Method &m = kMethods[method];
  const bool full_orbit = method == SIMPLE_FULL_ORBIT;
  @autoreleasepool {
    simple_device *d = new simple_device;
    *steps = kSteps;
    d->full_orbit = full_orbit;
    d->device = MTLCreateSystemDefaultDevice();
    d->queue = [d->device newCommandQueue];
    MTLCompileOptions *options = [MTLCompileOptions new];
    options.languageVersion = MTLLanguageVersion4_0;
    options.mathMode = MTLMathModeSafe;  // the float pairs need exact arithmetic
    NSError *problem = nil;
    id<MTLLibrary> library = [d->device
        newLibraryWithSource:[@"#include <metal_stdlib>\n"
                                 stringByAppendingString:@(m.program)]
                     options:options
                       error:&problem];
    id<MTLFunction> function = [library
        newFunctionWithName:[NSString stringWithFormat:@"%s_advance_%s%s_kernel",
                                                       m.prefix, m.kinds[kind],
                                                       collisions->interval > 0 ? "_collide"
                                                                                : ""]];
    if (function)
      d->pipeline = [d->device newComputePipelineStateWithFunction:function error:&problem];
    bool ready = d->pipeline != nil;
    if (full_orbit) {
      d->fo = *static_cast<const fo_field_t *>(field);
      ready = ready && d->move(d->fo.nodes, nodes) &&
              d->move(d->fo.pitch, 6 * (size_t)d->fo.pitch_points);
      PAIRS(d->fo, x_min, num_points);
    } else {
      d->gc = *static_cast<const gc_field_t *>(field);
      ready = ready && d->move(d->gc.nodes, nodes) && d->move(d->gc.profiles, profiles) &&
              d->move(d->gc.weights, 144) &&
              d->move(d->gc.aphi, 6 * (size_t)d->gc.aphi_points) &&
              d->move(d->gc.bcov, 12 * (size_t)d->gc.bcov_points);
      PAIRS(d->gc, x_min, num_points);
    }
    d->collisions = *collisions;
    ready = ready &&
            d->move(d->collisions.rows,
                    collisions->interval > 0 ? (size_t)collisions->num_points * kColumns : 0);
    PAIRS(d->collisions, x_min, seed);
    d->markers = d->make(markers * (full_orbit ? sizeof(fo_marker_t) : sizeof(gc_marker_t)));
    d->states = d->make(markers * m.state);
    d->ranges = d->make(markers * sizeof(trace_range_t));
    ready = ready && d->markers && d->states && d->ranges;
    *error = ready ? 0 : report(problem);
    return d;
  }
}

extern "C" int simple_device_run(simple_device *d, int n, void *markers,
                                 trace_range_t *ranges) {
  const size_t size = d->full_orbit ? sizeof(fo_marker_t) : sizeof(gc_marker_t);
  // The leading members of a marker are doubles, the rest integers.
  const size_t doubles =
      d->full_orbit ? offsetof(fo_marker_t, history) : offsetof(gc_marker_t, id);
  char *shared = static_cast<char *>(d->markers.contents);
  memcpy(shared, markers, n * size);
  for (int i = 0; i < n; ++i) to_pairs(shared + i * size, doubles);
  memcpy(d->ranges.contents, ranges, n * sizeof(trace_range_t));
  @autoreleasepool {
    id<MTLCommandBuffer> commands = [d->queue commandBuffer];
    id<MTLComputeCommandEncoder> encoder = [commands computeCommandEncoder];
    [encoder setComputePipelineState:d->pipeline];
    if (d->full_orbit)
      [encoder setBytes:&d->fo length:sizeof d->fo atIndex:0];
    else
      [encoder setBytes:&d->gc length:sizeof d->gc atIndex:0];
    [encoder setBytes:&d->collisions length:sizeof d->collisions atIndex:1];
    [encoder setBuffer:d->markers offset:0 atIndex:2];
    [encoder setBuffer:d->ranges offset:0 atIndex:3];
    [encoder setBuffer:d->states offset:0 atIndex:4];
    // The field and the collisions hold the addresses of the arrays.
    for (id<MTLBuffer> buffer in d->arrays)
      [encoder useResource:buffer usage:MTLResourceUsageRead];
    [encoder dispatchThreads:MTLSizeMake(n, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(d->pipeline.threadExecutionWidth, 1, 1)];
    [encoder endEncoding];
    [commands commit];
    [commands waitUntilCompleted];
    if (commands.status != MTLCommandBufferStatusCompleted) return report(commands.error);
  }
  for (int i = 0; i < n; ++i) from_pairs(shared + i * size, doubles);
  memcpy(markers, shared, n * size);
  memcpy(ranges, d->ranges.contents, n * sizeof(trace_range_t));
  return 0;
}

extern "C" void simple_device_close(simple_device *d) { delete d; }
