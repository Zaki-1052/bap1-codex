// discussion/methylation-film/Film.mm
#include "Render.hpp"
#include "Shots.hpp"
#include <chrono>
int main(int argc,char **argv) {
    @autoreleasepool { try {
        if(argc<4)throw std::runtime_error("Usage: ./film WIDTH FPS movie | ./film WIDTH FPS still SECONDS [...]");
        int w=atoi(argv[1]),fps=atoi(argv[2]);
        bool movie=std::string(argv[3])=="movie";
        if(w<640||w>3840||w%16||fps<1||fps>60||(!movie&&argc<5))throw std::runtime_error("Unsupported dimensions, rate or time.");
        Renderer r(w,w*9/16);
        int count=movie?duration*fps:argc-4;
        auto start=std::chrono::steady_clock::now();
        for(int i=0;i<count;i++) { @autoreleasepool {
            double t=movie?double(i)/fps:atof(argv[i+4]);
            if(t<0||t>=duration)throw std::runtime_error("Timestamp outside film");
            shot(r,t);
            r.write();
            if(i%120==0||!movie||i+1==count)
                fprintf(stderr,"t=%6.2f   %d/%d frames   %.2fs elapsed\n",t,i+1,count,
                    std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());
        }}
        return 0;
    }catch(const std::exception& e){fprintf(stderr,"Film: %s\n",e.what());return 1;}}
}
