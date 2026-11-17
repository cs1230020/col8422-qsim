# COL8422 Part 1 — builds every backend kernel with a plain `make`.
#
# Each backend's C++ sources live in src/<backend>/*.cpp and are compiled into
# one shared library src/<backend>/lib<backend>.so, which backends/<backend>.py
# loads (ctypes or pybind11) using a path relative to its own __file__.
#
# Rules for keeping this portable to the evaluation machine
# (Ubuntu 22.04, GCC 12, CUDA 11.5, Python 3.10):
#   * no absolute paths anywhere
#   * no laptop-only dependencies (vendor headers into src/third_party/ if needed)
#   * a backend with no sources yet is skipped, so `make` always succeeds

CXX       ?= g++
# -march=native where the compiler supports it (Apple clang on arm64 may not)
ARCHFLAG := $(shell $(CXX) -march=native -x c++ -E /dev/null >/dev/null 2>&1 && echo -march=native)
# OpenMP (used by the statevector kernel) only if the compiler supports it:
# GCC on the evaluation machine does; Apple clang does not by default, and the
# kernel then simply runs single-threaded (the pragmas are ignored).
OMPFLAG := $(shell echo 'int main(){return 0;}' | $(CXX) -fopenmp -x c++ - -o /dev/null >/dev/null 2>&1 && echo -fopenmp)
CXXFLAGS  ?= -O3 $(ARCHFLAG) $(OMPFLAG) -std=c++17 -fPIC -Wall -Wextra
LDFLAGS   ?= -shared $(OMPFLAG)
NVCC      ?= nvcc
NVCCFLAGS ?= -O3 -std=c++17 -Xcompiler -fPIC -arch=sm_86

PYTHON    ?= python3

BACKENDS := statevector stabilizer mps dd

# Libraries only for backends that actually have C++ sources.
LIBS := $(strip $(foreach b,$(BACKENDS),$(if $(wildcard src/$(b)/*.cpp src/$(b)/*.cu),src/$(b)/lib$(b).so)))

.PHONY: all clean gpu $(BACKENDS) part2 test-part2 report-part2 test-all

all: $(LIBS)
	@if command -v $(NVCC) >/dev/null 2>&1; then \
	  $(MAKE) --no-print-directory gpu || echo "[statevector-gpu] CUDA build failed; CPU libraries are unaffected"; \
	else \
	  echo "[statevector-gpu] nvcc not found, GPU library skipped"; \
	fi
	@echo "Built: $(if $(LIBS),$(LIBS),(no backend sources yet))"

# One rule per backend: all .cpp (and .cu, if nvcc exists) in src/<b>/ -> src/<b>/lib<b>.so
# `make stabilizer`, `make dd`, ... builds just that backend.
define BACKEND_RULE
$(1): src/$(1)/lib$(1).so

src/$(1)/lib$(1).so: $$(wildcard src/$(1)/*.cpp src/$(1)/*.cu src/$(1)/*.h src/$(1)/*.hpp)
	@if [ -z "$$(wildcard src/$(1)/*.cpp src/$(1)/*.cu)" ]; then \
	  echo "[$(1)] no sources yet, skipping"; \
	elif [ -n "$$(wildcard src/$(1)/*.cu)" ] && command -v $$(NVCC) >/dev/null 2>&1; then \
	  echo "[$(1)] building with CUDA"; \
	  $$(NVCC) $$(NVCCFLAGS) -shared -o $$@ $$(wildcard src/$(1)/*.cpp src/$(1)/*.cu); \
	else \
	  echo "[$(1)] building CPU-only"; \
	  $$(CXX) $$(CXXFLAGS) $$(LDFLAGS) -o $$@ $$(wildcard src/$(1)/*.cpp) -lm; \
	fi
endef
$(foreach b,$(BACKENDS),$(eval $(call BACKEND_RULE,$(b))))

# GPU statevector. A plain `make` builds it when nvcc is on PATH; a missing or
# failing CUDA toolkit only skips it, so `make` never breaks. Run with QSIM_SV_GPU=1.
# CUDA 11.5 officially supports GCC <= 11; the evaluation machine has GCC 12.
GPU_LIB := src/statevector/libstatevector_gpu.so
gpu: $(GPU_LIB)
$(GPU_LIB): src/statevector/gpu/statevector_gpu.cu
	$(NVCC) -O3 -std=c++17 -arch=sm_86 -allow-unsupported-compiler -Xcompiler -fPIC -shared -o $@ $<

clean:
	rm -f src/*/*.so src/*/*.dll src/*/*.o

part2:
	$(PYTHON) part2/grader/route_harness.py --router router --improved router_improved --csv results/mine.csv

test-part2:
	$(PYTHON) tests/test_router.py

report-part2:
	$(PYTHON) build_part2_report.py

test-all:
	@for t in tests/test_statevector.py tests/test_stabilizer.py tests/test_mps.py tests/test_dd.py tests/test_integration.py tests/test_router.py; do \
	  echo "-- $$t"; $(PYTHON) $$t; \
	done

