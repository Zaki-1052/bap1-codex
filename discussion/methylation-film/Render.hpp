// discussion/methylation-film/Render.hpp
#pragma once
#import <Metal/Metal.h>
#import <CoreGraphics/CoreGraphics.h>
#import <CoreText/CoreText.h>
#include "Molecules.hpp"
struct Renderer {
    int w,h;
    id<MTLDevice> gpu;
    id<MTLCommandQueue> queue;
    id<MTLRenderPipelineState> draw;
    id<MTLDepthStencilState> depth;
    id<MTLComputePipelineState> shade,finish;
    id<MTLBuffer> geometry,output;
    id<MTLTexture> albedo,normal,lit,zbuf;
    MTLRenderPassDescriptor *pass;
    CGColorSpaceRef cs;
    CGContextRef cg;
    Renderer(int width,int height):w(width),h(height) {
        gpu=MTLCreateSystemDefaultDevice();
        if(!gpu)throw std::runtime_error("No Metal device. Run the renderer with GPU access.");
        fprintf(stderr,"%s, %dx%d\n",gpu.name.UTF8String,w,h);
        queue=[gpu newCommandQueue];
        NSError* err=nil;
        NSString *src=[NSString stringWithContentsOfFile:@"lighting.metal" encoding:NSUTF8StringEncoding error:&err];
        if(!src)throw std::runtime_error(err.localizedDescription.UTF8String);
        auto lib=[gpu newLibraryWithSource:src options:nil error:&err];
        if(!lib)throw std::runtime_error(err.localizedDescription.UTF8String);
        auto tex=[&](MTLPixelFormat fmt,MTLTextureUsage usage){
            auto d=[MTLTextureDescriptor texture2DDescriptorWithPixelFormat:fmt width:w height:h mipmapped:NO];
            d.storageMode=MTLStorageModePrivate;d.usage=usage;
            return [gpu newTextureWithDescriptor:d];
        };
        albedo=tex(MTLPixelFormatRGBA8Unorm,MTLTextureUsageRenderTarget|MTLTextureUsageShaderRead);
        normal=tex(MTLPixelFormatRGBA16Float,MTLTextureUsageRenderTarget|MTLTextureUsageShaderRead);
        zbuf=tex(MTLPixelFormatDepth32Float,MTLTextureUsageRenderTarget);
        lit=tex(MTLPixelFormatRGBA16Float,MTLTextureUsageShaderWrite|MTLTextureUsageShaderRead);
        auto pipe=[MTLRenderPipelineDescriptor new];
        pipe.vertexFunction=[lib newFunctionWithName:@"place"];
        pipe.fragmentFunction=[lib newFunctionWithName:@"surf"];
        pipe.colorAttachments[0].pixelFormat=albedo.pixelFormat;
        pipe.colorAttachments[1].pixelFormat=normal.pixelFormat;
        pipe.depthAttachmentPixelFormat=zbuf.pixelFormat;
        draw=[gpu newRenderPipelineStateWithDescriptor:pipe error:&err];
        if(!draw)throw std::runtime_error(err.localizedDescription.UTF8String);
        auto dep=[MTLDepthStencilDescriptor new];dep.depthCompareFunction=MTLCompareFunctionLess;dep.depthWriteEnabled=YES;
        depth=[gpu newDepthStencilStateWithDescriptor:dep];
        shade=[gpu newComputePipelineStateWithFunction:[lib newFunctionWithName:@"light"] error:&err];
        if(!shade)throw std::runtime_error(err.localizedDescription.UTF8String);
        finish=[gpu newComputePipelineStateWithFunction:[lib newFunctionWithName:@"finish"] error:&err];
        if(!finish)throw std::runtime_error(err.localizedDescription.UTF8String);
        geometry=[gpu newBufferWithLength:sizeof(Ball)*160000 options:MTLResourceStorageModeShared];
        output=[gpu newBufferWithLength:4*w*h options:MTLResourceStorageModeShared];
        pass=[MTLRenderPassDescriptor renderPassDescriptor];
        for(int i=0;i<2;i++) {
            auto att=pass.colorAttachments[i];att.texture=i?normal:albedo;
            att.loadAction=MTLLoadActionClear;att.storeAction=MTLStoreActionStore;
            att.clearColor=MTLClearColorMake(0,0,0,0);
        }
        pass.depthAttachment.texture=zbuf;pass.depthAttachment.clearDepth=1.;
        pass.depthAttachment.loadAction=MTLLoadActionClear;pass.depthAttachment.storeAction=MTLStoreActionDontCare;
        cs=CGColorSpaceCreateWithName(kCGColorSpaceSRGB);
        cg=CGBitmapContextCreate(output.contents,w,h,8,4*w,cs,kCGImageAlphaPremultipliedFirst|kCGBitmapByteOrder32Little);
        if(!cg)throw std::runtime_error("Failed to create the caption canvas");
        CGContextScaleCTM(cg,w/1920.,h/1080.);
    }
    void render(const Scene& scene,double fade){
        Camera c{float(w),float(h),float(scene.time),float(fade),float(scene.focus),float(scene.aperture),float(scene.dim),float(scene.chart)};
        if(sizeof(Ball)*scene.balls.size()>geometry.length)throw std::runtime_error("Geometry overflow");
        if(!scene.balls.empty())memcpy(geometry.contents,scene.balls.data(),sizeof(Ball)*scene.balls.size());
        auto cmd=[queue commandBuffer];auto e=[cmd renderCommandEncoderWithDescriptor:pass];
        [e setRenderPipelineState:draw];[e setDepthStencilState:depth];[e setVertexBytes:&c length:sizeof(c) atIndex:0];
        [e setVertexBuffer:geometry offset:0 atIndex:1];
        [e drawPrimitives:MTLPrimitiveTypeTriangleStrip vertexStart:0 vertexCount:4 instanceCount:scene.balls.size()];
        [e endEncoding];
        auto run=[&](id<MTLComputeCommandEncoder> k){
            [k dispatchThreads:MTLSizeMake(w,h,1) threadsPerThreadgroup:MTLSizeMake(16,16,1)];
            [k endEncoding];
        };
        auto light=[cmd computeCommandEncoder];
        [light setComputePipelineState:shade];[light setTexture:albedo atIndex:0];[light setTexture:normal atIndex:1];
        [light setTexture:lit atIndex:2];[light setBytes:&c length:sizeof(c) atIndex:0];run(light);
        auto last=[cmd computeCommandEncoder];
        [last setComputePipelineState:finish];[last setTexture:lit atIndex:0];[last setBuffer:output offset:0 atIndex:0];
        [last setBytes:&c length:sizeof(c) atIndex:1];run(last);
        [cmd commit];[cmd waitUntilCompleted];
        if(cmd.error)throw std::runtime_error(cmd.error.localizedDescription.UTF8String);
    }
    void write(){
        CGContextFlush(cg);
        if(fwrite(output.contents,1,4*w*h,stdout)!=size_t(4*w*h))throw std::runtime_error("Encoder stopped");
    }
    ~Renderer(){CGContextRelease(cg);CGColorSpaceRelease(cs);}
};
struct Pen {
    CGContextRef c;
    double alpha=1;
    void fill(V col,double a=1){CGContextSetRGBFillColor(c,col.x,col.y,col.z,a*alpha);}
    void line(double x,double y,double u,double v,double w,V col,double a=1){
        CGContextSetRGBStrokeColor(c,col.x,col.y,col.z,a*alpha);
        CGContextSetLineWidth(c,w);CGContextMoveToPoint(c,x,1080-y);CGContextAddLineToPoint(c,u,1080-v);CGContextStrokePath(c);
    }
    void disk(double x,double y,double r,V col,double a=1){
        fill(col,a);CGContextFillEllipseInRect(c,CGRectMake(x-r,1080-y-r,r*2,r*2));
    }
    void rect(double x,double y,double w,double h,V col,double a=1){
        fill(col,a);CGContextFillRect(c,CGRectMake(x,1080-y-h,w,h));
    }
    double text(std::string s,double x,double y,double size,V col=white,int style=0,double align=0,double maxw=2000,double a=1){
        if(s.empty())return 0;
        CFStringRef name=style==2?CFSTR("Menlo-Bold"):style==1?CFSTR("HelveticaNeue-Bold"):CFSTR("HelveticaNeue");
        auto font=CTFontCreateWithName(name,size,nullptr);
        auto string=CFStringCreateWithCString(nullptr,s.c_str(),kCFStringEncodingUTF8);
        const void *keys[]={kCTFontAttributeName,kCTForegroundColorFromContextAttributeName};
        const void *vals[]={font,kCFBooleanTrue};
        auto attrs=CFDictionaryCreate(nullptr,keys,vals,2,&kCFTypeDictionaryKeyCallBacks,&kCFTypeDictionaryValueCallBacks);
        auto str=CFAttributedStringCreate(nullptr,string,attrs);
        auto l=CTLineCreateWithAttributedString(str);
        double width=CTLineGetTypographicBounds(l,nullptr,nullptr,nullptr);
        double f=std::min(1.,maxw/std::max(1.,width));
        CGContextSaveGState(c);
        fill(col,a);CGContextTranslateCTM(c,x-align*f*width,1080.-y);
        CGContextScaleCTM(c,f,f);CGContextSetTextMatrix(c,CGAffineTransformIdentity);
        CGContextSetTextPosition(c,0,0);CTLineDraw(l,c);
        CGContextRestoreGState(c);
        CFRelease(l);CFRelease(str);CFRelease(attrs);CFRelease(string);CFRelease(font);
        return width*f;
    }
};
