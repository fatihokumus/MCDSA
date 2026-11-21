CXX ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra

mcdsa: src/mcdsa.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -f mcdsa

.PHONY: clean
