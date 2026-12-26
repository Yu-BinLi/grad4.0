.DEFAULT_GOAL := all
CONFIG_MK ?= $(HOME)/make.inc
-include $(CONFIG_MK)
ifeq ($(origin FC),default)
FC = mpif90
endif
FC ?= mpif90
PYTHON ?= python3
TNSP_DIR ?= $(if $(wildcard build/tnsp-compat/libTensor-3.1.a),$(abspath build/tnsp-compat),$(HOME)/installGNU/libTNSP/libTensor-3.1)
TENSOR_LIB ?= Tensor-3.1
L ?= 2
BASE ?= 2
D ?= 8
DC ?= 12
MODE ?= release
BUILD ?= build/l$(L)-b$(BASE)-d$(D)-dc$(DC)-$(MODE)
COMPAT_LIB_DIR ?= $(abspath build/toolchain)
CPPFLAGS += -cpp -DPBC_L=$(L) -DPBC_BASE=$(BASE) -DPBC_D=$(D) -DPBC_DC=$(DC)
FFLAGS_COMMON = -ffree-line-length-none -fallow-argument-mismatch
ifeq ($(MODE),debug)
FFLAGS_MODE = -O0 -g -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow
else
FFLAGS_MODE = -O2
endif
FFLAGS ?= $(FFLAGS_COMMON) $(FFLAGS_MODE)
BLAS_BACKEND ?= system
ifeq ($(BLAS_BACKEND),mkl-sequential)
CPPFLAGS += -DPBC_MKL_SEQUENTIAL
BLAS_LIBS = -Wl,--no-as-needed -lmkl_intel_lp64 -lmkl_sequential -lmkl_core -Wl,--as-needed -lm -ldl
LIBS = -L$(TNSP_DIR) -l$(TENSOR_LIB) $(filter-out -lblas -llapack,$(PACKAGE)) $(BLAS_LIBS)
else ifeq ($(BLAS_BACKEND),system)
LIBS = -L$(TNSP_DIR) -l$(TENSOR_LIB) $(PACKAGE) -lblas -llapack
else
$(error Unknown BLAS_BACKEND: $(BLAS_BACKEND))
endif
ifneq ($(wildcard $(COMPAT_LIB_DIR)/libgfortran.so),)
LDFLAGS += -L$(COMPAT_LIB_DIR) -Wl,-rpath,$(COMPAT_LIB_DIR)
endif
SOURCES = run_config.f90 optimizer_timing.f90 mc_numerics.f90 sr_solver.f90 datas.f90 bond_op.f90 core.f90 impurity_op.f90 init.f90 sampling.f90 energy_compute.f90 correlation_compute.f90 grad_op_mc.f90 stochastic_reconf.f90 str_fac.f90
OBJECTS = $(addprefix $(BUILD)/,$(SOURCES:.f90=.o))
TEST_SOURCES = $(wildcard tests/*.f90)
ALL_SOURCES = $(SOURCES) main.f90 tools/replay_correlations.f90 $(TEST_SOURCES)
DEPFILE = $(BUILD)/dependencies.mk

.PHONY: all test unit small benchmark clean print-config FORCE runtime-probe
all: $(BUILD)/pbc_opt $(BUILD)/pbc_opt.build.json
test: unit small
unit: $(BUILD)/test_mc_numerics $(BUILD)/test_sr_solver
small: $(BUILD)/test_small_system
input-test: $(BUILD)/test_input_state
chain-test: $(BUILD)/test_chain_reuse
benchmark: $(BUILD)/benchmark_optimizers
contraction-benchmark: $(BUILD)/benchmark_contractions
scaling: $(BUILD)/benchmark_sr_scaling
fixture: $(BUILD)/write_fixture
runtime-probe: $(BUILD)/test_mpi_runtime
$(BUILD)/test_mpi_runtime: $(BUILD)/tests/test_mpi_runtime.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
$(BUILD)/pbc_opt: $(OBJECTS) $(BUILD)/main.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
$(BUILD)/pbc_opt.build.json: $(BUILD)/pbc_opt $(BUILD)/flags.txt tools/write_build_metadata.py
	$(PYTHON) tools/write_build_metadata.py --exe $< --flags $(BUILD)/flags.txt
$(BUILD)/test_mc_numerics: $(BUILD)/mc_numerics.o $(BUILD)/tests/test_mc_numerics.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
$(BUILD)/test_sr_solver: $(BUILD)/sr_solver.o $(BUILD)/tests/test_sr_solver.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
$(BUILD)/benchmark_sr_scaling: $(BUILD)/sr_solver.o $(BUILD)/tests/benchmark_sr_scaling.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
$(BUILD)/test_small_system: $(OBJECTS) $(BUILD)/tests/small_system_support.o $(BUILD)/tests/test_small_system.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
$(BUILD)/test_input_state: $(OBJECTS) $(BUILD)/tests/small_system_support.o $(BUILD)/tests/test_input_state.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
$(BUILD)/test_chain_reuse: $(OBJECTS) $(BUILD)/tests/small_system_support.o $(BUILD)/tests/test_chain_reuse.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
$(BUILD)/benchmark_optimizers: $(OBJECTS) $(BUILD)/tests/small_system_support.o $(BUILD)/tests/benchmark_optimizers.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
$(BUILD)/benchmark_contractions: $(OBJECTS) $(BUILD)/tests/benchmark_contractions.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
$(BUILD)/write_fixture: $(OBJECTS) $(BUILD)/tests/small_system_support.o $(BUILD)/tests/write_fixture.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
$(BUILD)/%.o: %.f90 $(BUILD)/flags.txt
	@mkdir -p $(dir $@)
	cd $(BUILD) && $(FC) $(CPPFLAGS) $(FFLAGS) -J. -I. -I$(TNSP_DIR) -c $(abspath $<) -o $(abspath $@)
$(DEPFILE): $(ALL_SOURCES) tools/fortran_deps.py makefile
	@mkdir -p $(BUILD)
	$(PYTHON) tools/fortran_deps.py --objdir $(BUILD) $(ALL_SOURCES) > $@
$(BUILD)/flags.txt: FORCE
	@mkdir -p $(BUILD)
	@printf '%s\n' '$(FC) $(CPPFLAGS) $(FFLAGS) $(TNSP_DIR) $(LDFLAGS) $(LIBS)' > $@.tmp
	@cmp -s $@.tmp $@ || cp $@.tmp $@
	@rm -f $@.tmp
print-config:
	@printf '%s\n' 'BUILD=$(BUILD)' 'FC=$(FC)' 'FFLAGS=$(FFLAGS)' 'TNSP_DIR=$(TNSP_DIR)'
clean:
	rm -f $(BUILD)/*.o $(BUILD)/*.mod $(BUILD)/tests/*.o $(BUILD)/pbc_opt $(BUILD)/test_* $(BUILD)/benchmark_optimizers
ifneq ($(filter clean,$(MAKECMDGOALS)),clean)
-include $(DEPFILE)
endif

.PHONY: correlations
correlations: $(BUILD)/replay_correlations
$(BUILD)/replay_correlations: $(OBJECTS) $(BUILD)/tools/replay_correlations.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)

.PHONY: distributed-test distributed-benchmark
distributed-test: $(BUILD)/test_sr_distributed $(BUILD)/replay_sr_samples
distributed-benchmark: $(BUILD)/benchmark_distributed
$(BUILD)/test_sr_distributed $(BUILD)/replay_sr_samples $(BUILD)/benchmark_distributed: $(BUILD)/%: $(BUILD)/sr_solver.o $(BUILD)/tests/%.o
	$(FC) $(LDFLAGS) -o $@ $^ $(LIBS)
