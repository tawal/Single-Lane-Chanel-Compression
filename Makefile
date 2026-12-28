CXX = clang++
CXXFLAGS = -std=c++11 -Wall -Wextra -O3 -march=native

all: SLC_Compress

SLC_Compress: SLC_Compress.cpp
	$(CXX) $(CXXFLAGS) -o SLC_Compress SLC_Compress.cpp
