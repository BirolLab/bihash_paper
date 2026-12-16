CXX ?= g++
CC  ?= gcc
BTLLIB_PREFIX ?= $(CONDA_PREFIX)
comma := ,

CPPFLAGS_EXTRA := -I. $(if $(BTLLIB_PREFIX),-isystem $(BTLLIB_PREFIX)/include,)
LDFLAGS_EXTRA  := $(if $(BTLLIB_PREFIX),-L$(BTLLIB_PREFIX)/lib -Wl$(comma)-rpath$(comma)$(BTLLIB_PREFIX)/lib,)

CXXFLAGS ?= -std=c++17 -O2 -fopenmp -Wall -Wextra -Wno-implicit-fallthrough -Wno-vla
CFLAGS   ?= -O2 -fopenmp -Wall -Wextra -Wno-implicit-function-declaration

TARGET = bihash_benchmark

.PHONY: all clean

all: $(TARGET)

$(TARGET): bihash_benchmark.o city.o MurmurHash2.o xxhash.o
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS_EXTRA) -lbtllib -fopenmp

bihash_benchmark.o: bihash_benchmark.cpp seqgen.hpp rabin_karp.hpp BloomFilter.hpp city.h MurmurHash2.h xxhash.h config.h
	$(CXX) $(CXXFLAGS) $(CPPFLAGS_EXTRA) -c $< -o $@

city.o: city.cc city.h config.h
	$(CXX) $(CXXFLAGS) $(CPPFLAGS_EXTRA) -c $< -o $@

MurmurHash2.o: MurmurHash2.cpp MurmurHash2.h
	$(CXX) $(CXXFLAGS) $(CPPFLAGS_EXTRA) -c $< -o $@

xxhash.o: xxhash.c xxhash.h
	$(CC) $(CFLAGS) $(CPPFLAGS_EXTRA) -c $< -o $@

clean:
	rm -f $(TARGET) *.o