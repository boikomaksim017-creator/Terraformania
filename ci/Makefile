# Portable, CPU-only simulation and host-side tests. Run from repository root.
CXX ?= g++
CXXFLAGS ?= -O2
override CXXFLAGS += -std=c++17 -pthread -UNDEBUG -ffp-contract=off
OUT := build/portable
CORE := $(wildcard src/sim/*/*.cpp) src/platform/resources.cpp
APP := $(CORE) src/runtime/runner.cpp src/platform/replace.cpp $(wildcard src/storage/*.cpp)
core := $(patsubst %.cpp,$(OUT)/%.o,$(CORE))
app := $(patsubst %.cpp,$(OUT)/%.o,$(APP))
QUICK := initialization session hybrid relief scale ground engine calendar
TESTS := $(QUICK) compatibility reference planet climate solar performance
.PHONY: all quick headless
all: headless $(addprefix $(OUT)/,$(TESTS))
headless: $(OUT)/headless
$(OUT)/headless: $(OUT)/src/tools/headless.o $(core)
	$(CXX) $(CXXFLAGS) $^ -o $@
$(OUT)/grid-1: $(OUT)/src/tools/grid.o $(core)
	$(CXX) $(CXXFLAGS) $^ -o $@
$(OUT)/%: $(OUT)/tests/%.o $(app)
	$(CXX) $(CXXFLAGS) $^ -o $@
$(OUT)/%.o: %.cpp
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) -MMD -MP -c $< -o $@
quick: headless $(OUT)/grid-1 $(addprefix $(OUT)/,$(QUICK))
	@set -e; $(OUT)/headless 1; $(OUT)/grid-1 --bench; for t in $(QUICK); do echo "$$t"; $(OUT)/$$t; done
.SECONDARY:
-include $(app:.o=.d) $(OUT)/src/tools/headless.d $(OUT)/src/tools/grid.d $(patsubst %,$(OUT)/tests/%.d,$(TESTS))

SCALE ?= 2
.PHONY: grid
grid:
	bash ci/grid.sh $(SCALE)
