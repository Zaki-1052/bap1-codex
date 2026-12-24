# discussion/methylation-film/Makefile
CXX := env -u CPATH -u CPLUS_INCLUDE_PATH xcrun clang++
CXXFLAGS := -std=c++17 -O3 -fobjc-arc -Wall -Wextra
FRAMEWORKS := -framework Foundation -framework Metal -framework CoreGraphics -framework CoreText
film: Film.mm Shots.hpp Choreography.hpp Render.hpp Molecules.hpp lighting.metal
	$(CXX) $(CXXFLAGS) Film.mm $(FRAMEWORKS) -o $@

SHELL := /bin/bash
OUT ?= BAP1-replay.mp4
.PHONY: render
render: film chapters.ffmeta
	test ! -e "$(OUT)" && test ! -e "$(OUT).log"
	set -o pipefail; (set -x; ./film 1920 24 movie | \
	  ffmpeg -n -nostdin -hide_banner -nostats -f rawvideo -pixel_format bgra -video_size 1920x1080 -framerate 24 -i pipe:0 \
	  -f ffmetadata -i chapters.ffmeta -map 0:v:0 -map_metadata 1 -map_chapters 1 -an \
	  -vf 'scale=out_color_matrix=bt709:out_range=tv,format=yuv420p' -c:v libx264 -preset fast -threads 6 -crf 17 -g 48 \
	  -colorspace bt709 -color_primaries bt709 -color_trc bt709 -movflags +faststart "$(OUT)") 2>&1 | tee "$(OUT).log"
