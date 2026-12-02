CXX ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra

mcdsa: src/mcdsa.cpp
	$(CXX) $(CXXFLAGS) -o $@ $<

cds_compare: src/cds_compare.cpp src/mcdsa.cpp
	$(CXX) $(CXXFLAGS) -o $@ src/cds_compare.cpp

cds_interop: src/cds_interop.cpp src/cds_compare.cpp src/mcdsa.cpp
	$(CXX) $(CXXFLAGS) -o $@ src/cds_interop.cpp

cds_ablation: src/cds_ablation.cpp src/cds_compare.cpp src/mcdsa.cpp
	$(CXX) $(CXXFLAGS) -o $@ src/cds_ablation.cpp

clean:
	rm -f mcdsa cds_compare cds_interop cds_ablation

test:
	$(CXX) $(CXXFLAGS) -o /tmp/mcdsa-ablation-test tests/centrality_ablation_test.cpp
	/tmp/mcdsa-ablation-test
	$(CXX) $(CXXFLAGS) -o /tmp/mcdsa-centrality-heap-test tests/centrality_heap_test.cpp
	/tmp/mcdsa-centrality-heap-test
	$(CXX) $(CXXFLAGS) -o /tmp/mcdsa-bfs-dsu-test tests/bfs_dsu_test.cpp
	/tmp/mcdsa-bfs-dsu-test
	$(CXX) $(CXXFLAGS) -o /tmp/mcdsa-structural-test tests/structural_theorem_test.cpp
	/tmp/mcdsa-structural-test
	$(CXX) $(CXXFLAGS) -o /tmp/mcdsa-baseline-test tests/baseline_comparison_test.cpp
	/tmp/mcdsa-baseline-test
	PYTHONPYCACHEPREFIX=/tmp/mcdsa-python-cache python3 tests/test_graph_conversion.py
	PYTHONPYCACHEPREFIX=/tmp/mcdsa-python-cache python3 tests/test_fastcds_integration.py

.PHONY: clean test
