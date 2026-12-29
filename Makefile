CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -pthread
HEADERS := $(wildcard src/*.hpp)

all: certmos

certmos: src/main.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -o $@ $<

# with cycle counters, only needed for "certmos-profile profile"
certmos-profile: src/main.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -DCERT_PROF -o $@ $<

tests/%: tests/%.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -o $@ $<

test: certmos tests/test_hierarchy tests/test_enumeration
	./certmos selftest 2000 7
	./certmos qtest 1000 11
	./tests/test_hierarchy | diff - results/controlled/hierarchy.csv
	./tests/test_enumeration | diff - results/controlled/exhaustive.csv
	@echo "all tests passed"

clean:
	rm -f certmos certmos-profile tests/test_hierarchy tests/test_enumeration

.PHONY: all test clean
