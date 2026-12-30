# Top-level build configuration
#
# Default compiler settings target the Komondor Cray programming environment.
# They can be overridden from the command line, for example:
# make CC=gcc MPICC=mpicc MPICXX=mpicxx

EXPERIMENT_DIRS := \
	experiments/ode/error_scaling/controller_comparison \
	experiments/ode/error_scaling/refinement_comparison \
	experiments/ode/presolve_tolerance_sensitivity \
	experiments/ode/stepsize_analysis/controller_comparison \
	experiments/ode/stepsize_analysis/grid_refinement_comparison \
	experiments/ode/stepsize_analysis/refinement_comparison \
	experiments/ode/stepsize_analysis/step_ratio_geometry \
	experiments/ode/stepsize_analysis/terminal_step_treatment \
	experiments/pde/performance_analysis/heatlin_IE \
	experiments/pde/performance_analysis/heatlin_SDIRK \
	experiments/pde/performance_analysis/heatnonlin_IE \
	experiments/pde/performance_analysis/heatnonlin_SDIRK \
	experiments/pde/solution_analysis

CC ?= cc
MPICC ?= cc
MPICXX ?= CC

XBRAID_DIR := xbraid
XBRAID_BRAID_DIR := $(XBRAID_DIR)/braid
XBRAID_LIB := $(XBRAID_BRAID_DIR)/libbraid.a

.PHONY: all xbraid experiments $(EXPERIMENT_DIRS) list clean clean-experiments clean-xbraid

all: experiments

# User-facing target for building only the XBraid library.
xbraid: $(XBRAID_LIB)

# Build only libbraid.a, not the XBraid examples.
$(XBRAID_LIB):
	@echo "Building the XBraid library with CC=$(CC), MPICC=$(MPICC), MPICXX=$(MPICXX)..."
	$(MAKE) -C $(XBRAID_BRAID_DIR) CC=$(CC) MPICC=$(MPICC) MPICXX=$(MPICXX)

experiments: $(EXPERIMENT_DIRS)

# Every experiment requires libbraid.a, but the library is built only when needed.
$(EXPERIMENT_DIRS): $(XBRAID_LIB)
	@echo "Building programs in $@..."
	$(MAKE) -C $@ CC=$(CC) MPICC=$(MPICC) MPICXX=$(MPICXX)

list:
	@for dir in $(EXPERIMENT_DIRS); do \
		echo ""; \
		echo "Sources for $$dir:"; \
		$(MAKE) -C $$dir list || exit $$?; \
	done

clean: clean-experiments clean-xbraid

clean-experiments:
	@for dir in $(EXPERIMENT_DIRS); do \
		echo "Cleaning $$dir..."; \
		$(MAKE) -C $$dir clean || exit $$?; \
	done

clean-xbraid:
	@echo "Cleaning the XBraid library..."
	$(MAKE) -C $(XBRAID_BRAID_DIR) clean