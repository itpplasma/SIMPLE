/* The Metal device behind a C interface (metal_device.mm). */
#ifndef SIMPLE_METAL_DEVICE_H
#define SIMPLE_METAL_DEVICE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

struct simple_metal;

enum { SIMPLE_METAL_GC = 0, SIMPLE_METAL_FO = 1 };

/* The default device with one kernel of a program, or null. */
struct simple_metal *simple_metal_open(int program, const char *kernel);
void simple_metal_close(struct simple_metal *metal);
/* Number of a new buffer in memory that the device shares with the CPU, or -1. */
int simple_metal_buffer(struct simple_metal *metal, size_t bytes);
void *simple_metal_contents(struct simple_metal *metal, int buffer);
uint64_t simple_metal_address(struct simple_metal *metal, int buffer);
/* Run the kernel(field, n, entries, lanes) on n threads. Returns 0 if it completed. */
int simple_metal_run(struct simple_metal *metal, const void *field, size_t bytes, int n,
                     int entries, int lanes);

#ifdef __cplusplus
}
#endif

#endif
