# GNU Make 4.3+. Plain make builds the single-node GPU program.
# Use "make cpu" or "make USE_GPU=0" on a host without CUDA.
.DEFAULT_GOAL := default
.DELETE_ON_ERROR:
.SUFFIXES:
USE_GPU ?= 1
USE_MPI ?= 0
ifneq ($(filter-out 0 1,$(USE_GPU) $(USE_MPI)),)
$(error USE_GPU and USE_MPI must each be 0 or 1)
endif

# Keep command-line options used by existing MEGADOCK build scripts.
ifdef CPPCOMPILER
CXX := $(CPPCOMPILER)
endif
MPICXX ?= $(or $(MPICOMPILER),mpicxx)
CXXFLAGS ?= $(or $(OPTIMIZATION),-O3)
PYTHON ?= python3
MD_SMALL_BUILD ?= 0
SM ?= $(or $(SM_VERSIONS),75)
ifdef CUDA_INSTALL_PATH
CUDA_HOME ?= $(CUDA_INSTALL_PATH)
endif
ifdef CUDA_HOME
NVCC ?= $(CUDA_HOME)/bin/nvcc
else
NVCC ?= nvcc
CUDA_HOME = $(or $(patsubst %/bin/,%,$(dir $(realpath $(shell command -v $(NVCC))))),/usr/local/cuda)
endif
NVCCFLAGS ?= -O3 --use_fast_math

INC := -Isrc -Ikernels -Itable
HOST := $(CXXFLAGS) -std=c++17 -fopenmp -fno-strict-aliasing
GPU_DEFS := -DMD_GPU_FFT -include src/md_config.h
GPU_INC = $(GPU_DEFS) -I$(CUDA_HOME)/include
ARCH := -arch=sm_$(patsubst sm_%,%,$(SM))
CUDA := -ccbin $(CXX) $(ARCH) -Xcompiler -fopenmp
DEVICE := $(CUDA) -std=c++17 -Xcompiler -fno-strict-aliasing $(NVCCFLAGS)
DEPS = -MMD -MP -MF $(@:.o=.d) -MT $@

# Compile the same entry point and FFT code as C++ or CUDA.
SOURCES := control.cpp cpu_time.cpp docking.cpp parameter.cpp pdb_entry.cpp mmcif.cpp \
           protein.cpp receptor.cpp ligand.cpp fft_process.cu main.cu
CPU := work/build/cpu
GPU := work/build/gpu
FFT := work/build/simd
CPU_OBJ := $(addprefix $(CPU)/,$(addsuffix .o,$(SOURCES)))
GPU_OBJ := $(addprefix $(GPU)/,$(addsuffix .o,$(SOURCES)))
LIB := $(FFT)/libmdcpu.a


.PHONY: default cpu gpu mpi-cpu mpi-gpu all kernels tools check test clean allclean help FORCE
default: $(if $(filter 1,$(USE_MPI)),mpi-)$(if $(filter 1,$(USE_GPU)),gpu,cpu)
cpu: megadock
gpu: megadock-gpu
mpi-cpu: megadock-dp
mpi-gpu: megadock-gpu-dp
all: cpu gpu
kernels: $(LIB)
tools: decoygen calcrg
help:
	@echo 'Default: make gpu (USE_GPU=1 USE_MPI=0). Without CUDA, run make cpu.'
	@echo 'make cpu | gpu | mpi-cpu | mpi-gpu | all | tools | check | test | clean'
	@echo 'Options: CXX=g++ MPICXX=mpicxx SM=75 CUDA_HOME=/usr/local/cuda MD_SMALL_BUILD=1'

# Keep the documented executables in the source root.
megadock: bin/megadock-cpu | tools
	ln -sf $< $@
megadock-gpu megadock-dp megadock-gpu-dp: %: bin/% | tools
	ln -sf $< $@
decoygen calcrg: %: bin/%
	ln -sf $< $@
bin/decoygen: $(CPU)/mmcif.cpp.o
bin/decoygen bin/calcrg: bin/%: $(CPU)/%.cpp.o | bin
	$(CXX) $(HOST) $(LDFLAGS) -o $@ $^ -lm $(LDLIBS)

bin/megadock-cpu: $(CPU_OBJ) $(LIB) | bin
	$(CXX) -fopenmp $(LDFLAGS) -o $@ $^ -lm $(LDLIBS)
bin/megadock-gpu: $(GPU_OBJ) $(LIB) | bin
	$(NVCC) $(CUDA) --cudart shared $(LDFLAGS) -o $@ $^ -lm $(LDLIBS)

$(CPU)/%.o: src/% $(CPU)/.config
	$(CXX) $(CPPFLAGS) $(INC) $(HOST) $(DEPS) -x c++ -c $< -o $@
.PHONY: check-nvcc
check-nvcc:
	@command -v "$(firstword $(NVCC))" >/dev/null 2>&1 || { \
		echo 'CUDA compiler not found. Set CUDA_HOME or NVCC, or run make cpu without CUDA.' >&2; exit 1; }
$(GPU)/.config: | check-nvcc
$(GPU)/%.cpp.o: src/%.cpp $(GPU)/.config src/md_config.h
	$(CXX) $(CPPFLAGS) $(INC) $(GPU_INC) $(HOST) $(DEPS) -c $< -o $@
$(GPU)/%.cu.o: src/%.cu $(GPU)/.config src/md_config.h
	$(NVCC) $(CPPFLAGS) $(INC) $(GPU_DEFS) $(DEVICE) $(DEPS) -c $< -o $@

# MPI uses the same worker objects and a separate application entry point.
MPI_DIR := work/build/mpi
MPI_OBJ := $(MPI_DIR)/driver.o
MPI_DEPS := $(MPI_OBJ) $(CPU)/mpi_entry.o $(GPU)/mpi_entry.o
$(MPI_DIR)/.config: FORCE Makefile
	@mkdir -p $(@D)
	@echo "$(MPICXX) $(CPPFLAGS) $(HOST) $(LDFLAGS) $(LDLIBS)" > $@.tmp
	@if cmp -s $@.tmp $@ && test ! Makefile -nt $@; then rm -f $@.tmp; else mv $@.tmp $@; fi
$(MPI_OBJ): src/mpidp.cpp $(MPI_DIR)/.config
	$(MPICXX) $(CPPFLAGS) $(HOST) $(DEPS) -c $< -o $@
$(CPU)/mpi_entry.o: src/main.cu $(CPU)/.config
	$(CXX) $(CPPFLAGS) $(INC) $(HOST) -DMPI_DP $(DEPS) -x c++ -c $< -o $@
$(GPU)/mpi_entry.o: src/main.cu $(GPU)/.config src/md_config.h
	$(NVCC) $(CPPFLAGS) $(INC) $(GPU_DEFS) $(DEVICE) -DMPI_DP $(DEPS) -c $< -o $@
bin/megadock-dp: $(MPI_OBJ) $(CPU)/mpi_entry.o $(filter-out $(CPU)/main.cu.o,$(CPU_OBJ)) $(LIB) | bin
	$(MPICXX) -fopenmp $(LDFLAGS) -o $@ $^ -lm $(LDLIBS)
bin/megadock-gpu-dp: $(MPI_OBJ) $(GPU)/mpi_entry.o $(filter-out $(GPU)/main.cu.o,$(GPU_OBJ)) $(LIB) | bin
	$(MPICXX) -fopenmp $(LDFLAGS) -o $@ $^ -L$(CUDA_HOME)/lib64 -lcudart -lm $(LDLIBS)

# One shared host library. The dispatcher is built without AVX requirements.
GEN := $(foreach b,256 512,$(foreach i,0 1 2 3 4,gen$(b)_$(i)))
GENERATED := $(addprefix $(FFT)/,entries.h supported.h $(addsuffix .cpp,$(GEN)))
FFT_OBJ := $(addprefix $(FFT)/,dispatch.o $(addsuffix .o,$(GEN)))
$(GENERATED) &: kernels/generate.py $(FFT)/.config
	cd $(FFT) && MD_SMALL_BUILD=$(MD_SMALL_BUILD) $(PYTHON) ../../../kernels/generate.py
	@touch $(GENERATED)
$(FFT)/gen256_%.o: ISA := -mavx2 -mfma
$(FFT)/gen512_%.o: ISA := -mavx512f -mavx512dq -mfma -mprefer-vector-width=512
$(FFT)/gen%.o: $(FFT)/gen%.cpp
	$(CXX) $(CPPFLAGS) -Ikernels $(HOST) -fPIC -ffast-math $(ISA) $(DEPS) -c $< -o $@
$(FFT)/dispatch.o: kernels/dispatch.cpp $(FFT)/entries.h $(FFT)/supported.h
	$(CXX) $(CPPFLAGS) -I$(FFT) -Ikernels $(HOST) -fPIC $(DEPS) -c $< -o $@
$(LIB): $(FFT_OBJ)
	$(AR) rcs $@ $^

test: cpu
	$(PYTHON) tests/cli.py
	$(PYTHON) tests/pdb_input.py
	$(PYTHON) tests/mmcif_input.py
	$(PYTHON) tests/block.py
	$(PYTHON) tests/decoygen.py
	$(PYTHON) tests/ppiscore.py

check: $(FFT)/fused
	MD_X_FUSION=1 MD_RECPACK=1 $< 1 80 128
$(FFT)/fused: validation/fused.cpp $(LIB) kernels/md_cpu.h
	$(CXX) $(CPPFLAGS) -Ikernels $(HOST) -fno-fast-math -ffp-contract=off $< $(LIB) -o $@

# Change only the affected timestamps when compiler options or FFT lengths change.
$(CPU)/.config: private OPTIONS := $(CXX) $(CPPFLAGS) $(HOST) $(LDFLAGS) $(LDLIBS)
$(GPU)/.config: private OPTIONS = $(CXX) $(CPPFLAGS) $(HOST) $(GPU_INC) $(NVCC) $(DEVICE) $(LDFLAGS) $(LDLIBS)
$(FFT)/.config: private OPTIONS := $(CXX) $(CPPFLAGS) $(HOST) $(AR) $(PYTHON) $(MD_SMALL_BUILD)
$(CPU)/.config $(GPU)/.config $(FFT)/.config: FORCE Makefile
	@mkdir -p $(@D)
	@printf '%s\n' "$(OPTIONS)" > $@.tmp
	@if cmp -s $@.tmp $@ && test ! Makefile -nt $@; then rm -f $@.tmp; else mv $@.tmp $@; fi
bin:
	mkdir -p $@
clean:
	rm -rf $(CPU) $(GPU) $(FFT) $(MPI_DIR)
	rm -f bin/megadock-cpu bin/megadock-gpu bin/megadock-dp bin/megadock-gpu-dp bin/decoygen bin/calcrg
	rm -f megadock megadock-gpu megadock-dp megadock-gpu-dp decoygen calcrg
allclean: clean
	rm -rf obj_cs obj_gs obj_cm obj_gm

-include $(CPU_OBJ:.o=.d) $(GPU_OBJ:.o=.d) $(FFT_OBJ:.o=.d) $(MPI_DEPS:.o=.d)
-include $(CPU)/decoygen.cpp.d $(CPU)/calcrg.cpp.d
