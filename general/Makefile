CXX ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wno-sign-compare -Wno-unused-variable -Wno-self-assign -Wno-nontrivial-memcall
upmr: upmr.cpp timed.hpp flip_cluster.hpp timed_run.hpp closure.hpp momentum.hpp multi.hpp ../bin_error.hpp block.hpp cluster.hpp trajectory.hpp subgroup.hpp mixing.hpp roots.hpp model.hpp sampler.hpp measure.hpp divdiff.hpp opitz.hpp edd.h ddstate.hpp
	$(CXX) $(CXXFLAGS) -o upmr upmr.cpp
clean:
	rm -f upmr
