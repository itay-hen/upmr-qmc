CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wno-sign-compare -Wno-unused-variable -Wno-self-assign -Wno-nontrivial-memcall
upmr: upmr.cpp ../bin_error.hpp block.hpp cluster.hpp trajectory.hpp subgroup.hpp mixing.hpp roots.hpp model.hpp sampler.hpp measure.hpp divdiff.hpp opitz.hpp edd.h ddstate.hpp
	$(CXX) $(CXXFLAGS) -o upmr upmr.cpp
clean:
	rm -f upmr tests/spin_driver tests/spin_checks

.PHONY: test-v37
test-v37: upmr
	python3 tests/v37_ed.py
	python3 tests/closed_ed.py

SPIN_SRC = closed_proposal.cpp closed_proposal.hpp spin_half.hpp spin_half.inc $(wildcard *.hpp) edd.h
tests/spin_driver: tests/spin_driver.cpp $(SPIN_SRC)
	$(CXX) $(CXXFLAGS) -I. $< closed_proposal.cpp -o $@
tests/spin_checks: tests/spin_checks.cpp $(SPIN_SRC)
	$(CXX) $(CXXFLAGS) -I. $< closed_proposal.cpp -o $@
.PHONY: test-spin
test-spin: tests/spin_driver tests/spin_checks
	./tests/spin_checks
	python3 tests/spin_ed.py
	python3 tests/spin_ed.py --sites 6 --start 910000
	python3 tests/spin_ed.py --signed --start 1210000
