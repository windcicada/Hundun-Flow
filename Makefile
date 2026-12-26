# SPDX-License-Identifier: Apache-2.0
# GNU Make orchestrates CMake. Recursive Make shares the caller's jobserver.
.DEFAULT_GOAL := all
.NOTPARALLEL:
.PHONY: all debug tools install check clean configure

-include config.mk

CMAKE ?= cmake
CTEST ?= ctest
PYTHON ?= python3
PREFIX ?= $(HOME)/.local
EXE ?= hundun
CXXFLAGS ?= -ffp-contract=off -fno-fast-math
HUNDUN_BUILD_PORTABLE_CANTERA ?= OFF
HUNDUN_ENABLE_REACTING_CANTERA ?= OFF
HUNDUN_ENABLE_HYPRE ?= OFF
HUNDUN_ENABLE_CUDA ?= OFF

# A call from src/ has already anchored a command-line EXEDIR there.
HUNDUN_START ?= $(CURDIR)
HUNDUN_CASE_DIR ?= $(if $(EXEDIR),$(if $(filter /%,$(EXEDIR)),,$(HUNDUN_START)/)$(EXEDIR))
export EXE PREFIX HUNDUN_START HUNDUN_CASE_DIR

build := build/make
release := $(build)/release
debug := $(build)/debug
check := $(build)/check

# Do not replace a compiler chosen by CMake with GNU Make's built-in cc/g++.
compiler = $(if $(filter-out undefined default,$(origin $(1))),"-DCMAKE_$(2)_COMPILER=$($(1))")
configure = $(CMAKE) -S . -B "$(1)" -G "Unix Makefiles" \
	$(call compiler,CC,C) $(call compiler,CXX,CXX) \
	$(if $(MPICC),"-DMPI_C_COMPILER=$(MPICC)") \
	"-DCMAKE_C_FLAGS=$(CFLAGS)" "-DCMAKE_CXX_FLAGS=$(CXXFLAGS)" \
	"-DHUNDUN_DVODE_LIBRARY:FILEPATH=$(HUNDUN_DVODE_LIBRARY)" \
	"-DHUNDUN_GFORTRAN_LIBRARY:FILEPATH=$(HUNDUN_GFORTRAN_LIBRARY)" \
	"-DHUNDUN_COAST_IJ_LIBRARY:FILEPATH=$(HUNDUN_COAST_IJ_LIBRARY)" \
	-DHUNDUN_ENABLE_CUDA=$(HUNDUN_ENABLE_CUDA) \
	"-DHUNDUN_CANTERA_PACKAGE_ROOT:PATH=$(HUNDUN_CANTERA_PACKAGE_ROOT)" \
	-DHUNDUN_ENABLE_REACTING_CANTERA=$(HUNDUN_ENABLE_REACTING_CANTERA) \
	-DHUNDUN_BUILD_PORTABLE_CANTERA=$(HUNDUN_BUILD_PORTABLE_CANTERA) \
	-DHUNDUN_ENABLE_HYPRE=$(HUNDUN_ENABLE_HYPRE) $(CMAKE_ARGS) \
	-DCMAKE_BUILD_TYPE=$(2) -DHUNDUN_BUILD_TESTS=$(3)

# Stage with the installed library search path before publishing an executable.
stage = $(CMAKE) --install "$(1)" --prefix "$(CURDIR)/$(1)/stage" --component "$(2)"
publish = $(CMAKE) -DBUILD="$(1)" -DACTION=$(2) -P cmake/HundunDeploy.cmake

configure:
	$(call configure,$(release),Release,OFF)

all: configure
	+$(MAKE) -C "$(release)" hundun
	$(call stage,$(release),runtime)
	$(call publish,$(release),runtime)

debug:
	$(call configure,$(debug),Debug,OFF)
	+$(MAKE) -C "$(debug)" hundun
	$(call stage,$(debug),runtime)
	$(call publish,$(debug),debug)

tools: configure
	+$(MAKE) -C "$(release)" tools
	$(call stage,$(release),tools)
	$(call publish,$(release),tools)

install: configure
	+$(MAKE) -C "$(release)" all
	$(call stage,$(release),runtime)
	$(call stage,$(release),tools)
	$(call publish,$(release),install)

check:
	$(PYTHON) tools/check_architecture.py --base HEAD
	$(CMAKE) -P cmake/tests/current_source_layout_test.cmake
	$(call configure,$(check),Release,ON)
	+$(MAKE) -C "$(check)" pdf_group_test
	$(CTEST) --test-dir "$(check)" --output-on-failure --no-tests=error -R '^pdf_group$$'

clean:
	@for dir in $(release) $(debug) $(check); do \
		if test -f "$$dir/CMakeCache.txt"; then \
			$(CMAKE) --build "$$dir" --target clean || exit 1; \
		fi; \
	done
	$(call publish,$(build),clean)
