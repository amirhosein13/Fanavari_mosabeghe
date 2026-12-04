#
# Makefile for graphchamp (the solver).
#   make            build ./graphchamp
#   make test       build and run the brute-force self test
#   make NATIVE=1   tune for this CPU (-march=native)
#
CXX      ?= g++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra -pthread
ifeq ($(NATIVE),1)
CXXFLAGS += -march=native
endif
LDFLAGS  += -pthread

SRC = $(wildcard src/*.cpp)
OBJ = $(SRC:src/%.cpp=build/%.o)

graphchamp: $(OBJ)
	$(CXX) $(CXXFLAGS) -o $@ $(OBJ) $(LDFLAGS)

build/%.o: src/%.cpp $(wildcard src/*.hpp)
	@mkdir -p build
	$(CXX) $(CXXFLAGS) -c -o $@ $<

test: graphchamp
	./graphchamp selftest

clean:
	rm -rf build graphchamp results

.PHONY: test clean
