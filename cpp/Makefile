CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++20 -pthread -Wall
BINS = search nullsearch stats nullfit spellfit chunkvar nullsim grid
all: $(BINS)
%: %.cpp lp.hpp
	$(CXX) $(CXXFLAGS) -o $@ $<
clean:
	rm -f $(BINS)
