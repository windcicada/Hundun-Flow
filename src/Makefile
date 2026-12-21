# SPDX-License-Identifier: Apache-2.0
.DEFAULT_GOAL := all
.NOTPARALLEL:
.PHONY: all debug tools install check clean
export HUNDUN_START := $(CURDIR)
ifneq ($(strip $(EXEDIR)),)
export HUNDUN_CASE_DIR := $(if $(filter /%,$(EXEDIR)),,$(CURDIR)/)$(EXEDIR)
endif

all debug tools install check clean:
	+$(MAKE) -C .. $@
