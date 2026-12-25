// The Metal device for orbit_metal.cpp. The kernels are compiled for the device at run
// time, which needs no Metal compiler where SIMPLE is built.
#include "metal_device.h"

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <stdio.h>

// The programs with their headers, preprocessed by the build.
static const char kGuidingCentre[] = {
#embed "orbit_gc.metal.i" suffix(, )
    0};
static const char kFullOrbit[] = {
#embed "orbit_fo.metal.i" suffix(, )
    0};

struct simple_metal {
  id<MTLDevice> device;
  id<MTLCommandQueue> queue;
  id<MTLComputePipelineState> pipeline;
  NSMutableArray<id<MTLBuffer>> *buffers;
};

static void report(NSError *error) {
  fprintf(stderr, "Metal: %s\n",
          error ? error.localizedDescription.UTF8String : "no device or kernel");
}

struct simple_metal *simple_metal_open(int program, const char *kernel) {
  @autoreleasepool {
    id<MTLDevice> device = MTLCreateSystemDefaultDevice();
    MTLCompileOptions *options = [MTLCompileOptions new];
    options.languageVersion = MTLLanguageVersion4_0;
    options.mathMode = MTLMathModeSafe;  // the float pairs need exact arithmetic
    NSString *source = @(program == SIMPLE_METAL_GC ? kGuidingCentre : kFullOrbit);
    NSError *error = nil;
    id<MTLLibrary> library = [device
        newLibraryWithSource:[@"#include <metal_stdlib>\n" stringByAppendingString:source]
                     options:options
                       error:&error];
    id<MTLFunction> function = [library newFunctionWithName:@(kernel)];
    id<MTLComputePipelineState> pipeline =
        function ? [device newComputePipelineStateWithFunction:function error:&error] : nil;
    if (!pipeline) {
      report(error);
      return nullptr;
    }
    return new simple_metal{device, [device newCommandQueue], pipeline,
                            [NSMutableArray new]};
  }
}

void simple_metal_close(struct simple_metal *metal) { delete metal; }

int simple_metal_buffer(struct simple_metal *metal, size_t bytes) {
  id<MTLBuffer> buffer = [metal->device newBufferWithLength:bytes > 0 ? bytes : 1
                                                    options:MTLResourceStorageModeShared];
  if (!buffer) return -1;
  [metal->buffers addObject:buffer];
  return (int)metal->buffers.count - 1;
}

void *simple_metal_contents(struct simple_metal *metal, int buffer) {
  return metal->buffers[buffer].contents;
}

uint64_t simple_metal_address(struct simple_metal *metal, int buffer) {
  return metal->buffers[buffer].gpuAddress;
}

int simple_metal_run(struct simple_metal *metal, const void *field, size_t bytes, int n,
                     int entries, int lanes) {
  @autoreleasepool {
    id<MTLCommandBuffer> commands = [metal->queue commandBuffer];
    id<MTLComputeCommandEncoder> encoder = [commands computeCommandEncoder];
    [encoder setComputePipelineState:metal->pipeline];
    [encoder setBytes:field length:bytes atIndex:0];
    [encoder setBytes:&n length:sizeof(n) atIndex:1];
    [encoder setBuffer:metal->buffers[entries] offset:0 atIndex:2];
    [encoder setBuffer:metal->buffers[lanes] offset:0 atIndex:3];
    // The field holds the addresses of the others.
    for (id<MTLBuffer> buffer in metal->buffers)
      [encoder useResource:buffer usage:MTLResourceUsageRead];
    [encoder dispatchThreads:MTLSizeMake(n, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(metal->pipeline.threadExecutionWidth, 1, 1)];
    [encoder endEncoding];
    [commands commit];
    [commands waitUntilCompleted];
    if (commands.status == MTLCommandBufferStatusCompleted) return 0;
    report(commands.error);
    return commands.error ? (int)commands.error.code : -1;
  }
}
