// Memory and kernel calls of the CUDA device for device_trace.h.
#ifndef SIMPLE_CUDA_DEVICE_H
#define SIMPLE_CUDA_DEVICE_H

#include "device_trace.h"

namespace {

// Threads of a block, and steps of a marker in one kernel call.
constexpr int kBlock = 64, kDeviceSteps = 1024;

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

// Run kernel(field, n, entries, state) on n entries and bring them back.
template <typename Kernel, typename Field, typename Marker, typename State>
int run_kernel(DeviceBuffers &device, Kernel kernel, const Field &field, int n,
               Entry<Marker> *entries, Entry<Marker> *on_device, State *state) {
  if (device.error != cudaSuccess) return device.error;
  cudaError_t e = cudaMemcpy(on_device, entries, n * sizeof(*entries), cudaMemcpyHostToDevice);
  if (e != cudaSuccess) return e;
  kernel<<<(n + kBlock - 1) / kBlock, kBlock>>>(field, n, on_device, state);
  e = cudaGetLastError();
  if (e != cudaSuccess) return e;
  return cudaMemcpy(entries, on_device, n * sizeof(*entries), cudaMemcpyDeviceToHost);
}

}  // namespace

#endif
