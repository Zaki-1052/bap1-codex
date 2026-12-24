// discussion/methylation-film/device.mm
#import <Metal/Metal.h>
#include <cstdio>
int main(){ @autoreleasepool {
  auto gpu = MTLCreateSystemDefaultDevice();
  if (!gpu) {fprintf(stderr,"No Metal device available.\n");return 1;}
  printf("%s (unified memory %s)\n",gpu.name.UTF8String,gpu.hasUnifiedMemory?"yes":"no");
  return 0;
}}
