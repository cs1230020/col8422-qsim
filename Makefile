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
CXXFLAGS  ?= -O3 $(ARCHFLAG) -std=c++17 -fPIC -Wall -Wextra -fopenmp
LDFLAGS   ?= -shared -fopenmp
NVCC      ?= nvcc
NVCCFLAGS ?= -O3 -std=c++17 -Xcompiler -fPIC -arch=sm_86

BACKENDS := statevector stabilizer mps dd

# Libraries only for backends that actually have C++ sources.
LIBS := $(strip $(foreach b,$(BACKENDS),$(if $(wildcard src/$(b)/*.cpp src/$(b)/*.cu),src/$(b)/lib$(b).so)))

.PHONY: all clean $(BACKENDS)

all: $(LIBS)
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

clean:
	rm -f src/*/*.so src/*/*.dll src/*/*.o
