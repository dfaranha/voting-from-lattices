# Cumulative voting with homomorphic tallying. The ring arithmetic is
# include/zq.hpp; GMP is the only library the voter's proof needs. election
# also links the trustees' threshold decryption (trustees/, from
# lattice-verifiable-mixnet and ntru_voting_impl), whose bound proof needs
# FLINT (3.1 or later).
CXX      = g++
CC       = gcc
OPT      = -O3 -march=native -mtune=native
CXXFLAGS = -std=c++17 $(OPT) -Wall -I include -I lib $(CONFIG)
CFLAGS   = $(OPT) -Wall -I lib
# Extra defines for a build, e.g. make CONFIG="-DNV=10 -DNC=8 -DLC=4 -DLS=8".
CONFIG   =
LIBS     = -lgmpxx -lgmp

VERDEC   = ../verifiable-decryption-BGV
# Its fips202.c is the same file as lib/fips202.c, which is linked already.
VERDEC_SRC = encryption.cpp commitment.cpp helper.cpp linearityproof.cpp \
             shortnessproof.cpp fiatshamir.cpp
VERDEC_OBJ = $(addprefix $(OBJ)/verdec_,$(VERDEC_SRC:.cpp=.o))

OBJ      = obj
LIBOBJ   = $(OBJ)/fips202.o $(OBJ)/sp800-185.o $(OBJ)/cpucycles.o

# The trustees' half, compiled apart from the voters' (trustees/common.h).
# Its objects bake NV and LC in (B_Drown, ND and with them the shape of the
# bound proof), and make cannot see CONFIG change: the stamp below is
# rewritten when it does, and every trustee object depends on it. (The
# voters' targets do not; use make -B after changing CONFIG.)
TCXXFLAGS = -std=gnu++17 $(OPT) -Wall -I trustees -I include -I lib $(CONFIG)
FLINT    = -lflint
# PiSMALL amortizes over TAU statements, a power of two; a trustee proves one,
# padded to the smallest TAU the engine supports (trustees/pismall.cpp).
TAU      = 2
STAMP    = $(OBJ)/.config
BLAKE3_SRC = trustees/blake3/blake3.c trustees/blake3/blake3_dispatch.c \
             trustees/blake3/blake3_portable.c \
             trustees/blake3/blake3_sse2_x86-64_unix.S \
             trustees/blake3/blake3_sse41_x86-64_unix.S \
             trustees/blake3/blake3_avx2_x86-64_unix.S \
             trustees/blake3/blake3_avx512_x86-64_unix.S
TOBJ     = $(OBJ)/t_bdlop.o $(OBJ)/t_pismall-dec.o $(OBJ)/t_threshold.o \
           $(OBJ)/t_sample_z.o $(OBJ)/t_blake3.o
THDR     = trustees/*.h trustees/*.hpp include/zq.hpp include/sizes.hpp

.PHONY: all clean trustees-test FORCE
.DEFAULT_GOAL := all
all: vericrypt election

$(OBJ):
	mkdir -p $(OBJ)

$(STAMP): FORCE | $(OBJ)
	@printf '%s' '$(CONFIG) TAU=$(TAU)' | cmp -s - $@ 2>/dev/null || printf '%s' '$(CONFIG) TAU=$(TAU)' > $@

$(OBJ)/t_%.o: trustees/%.cpp $(THDR) $(STAMP) | $(OBJ)
	$(CXX) $(TCXXFLAGS) -c $< -o $@

$(OBJ)/t_pismall-dec.o: trustees/pismall.cpp $(THDR) $(STAMP) | $(OBJ)
	$(CXX) $(TCXXFLAGS) -DPISMALL_DEC -DTAU=$(TAU) -c $< -o $@

# BLAKE3 is bundled as a mix of C and assembly; one object, as
# lattice-verifiable-mixnet builds it.
$(OBJ)/t_blake3.o: $(BLAKE3_SRC) | $(OBJ)
	$(CXX) $(TCXXFLAGS) -r -nostdlib $(BLAKE3_SRC) -o $@

$(OBJ)/t_test.o: trustees/test.c | $(OBJ)
	$(CXX) $(TCXXFLAGS) -c $< -o $@
$(OBJ)/t_bench.o: trustees/bench.c | $(OBJ)
	$(CXX) $(TCXXFLAGS) -c $< -o $@

$(OBJ)/%.o: lib/%.c | $(OBJ)
	$(CC) $(CFLAGS) -c $< -o $@

vericrypt: main.cpp src/vericrypt.cpp include/*.hpp $(LIBOBJ)
	$(CXX) $(CXXFLAGS) main.cpp src/vericrypt.cpp $(LIBOBJ) -o $@ $(LIBS)

# verifiable-decryption-BGV is compiled as its own makefile does, -O2, and
# never in the same translation unit as this code: see include/verdec_bridge.h.
$(OBJ)/verdec_%.o: $(VERDEC)/%.cpp $(VERDEC)/*.h | $(OBJ)
	$(CXX) -std=c++17 -O2 -march=native -pthread -I $(VERDEC) -c $< -o $@

$(OBJ)/verdec_bridge.o: src/verdec_bridge.cpp include/verdec_bridge.h $(VERDEC)/*.h | $(OBJ)
	$(CXX) -std=c++17 -O2 -march=native -pthread -I include -I $(VERDEC) -c $< -o $@

# Branch threshold: the paper's single-decryptor proof (verdec_bridge, NTL)
# is replaced by the trustees' threshold decryption (PLAN-THRESHOLD.md, phase
# 3); its rules above are kept for reference.
election: election.cpp src/vericrypt.cpp include/*.hpp trustees/threshold.h \
		$(LIBOBJ) $(TOBJ)
	$(CXX) $(CXXFLAGS) -I trustees -pthread election.cpp src/vericrypt.cpp \
		$(LIBOBJ) $(TOBJ) -o $@ $(FLINT) $(LIBS) -lm

# The ported engine's own self-tests: BDLOP on this q, and PiSMALL's tests at
# the trustees' relation. make trustees-test TAU=8 runs PiSMALL's at TAU = 8.
TDEPS    = $(OBJ)/t_test.o $(OBJ)/t_bench.o $(OBJ)/cpucycles.o $(OBJ)/fips202.o
bdlop-test: trustees/bdlop.cpp $(THDR) $(TDEPS) $(STAMP)
	$(CXX) $(TCXXFLAGS) -DMAIN trustees/bdlop.cpp $(TDEPS) -o $@ $(LIBS)

pismall-test: trustees/pismall.cpp $(OBJ)/t_bdlop.o $(OBJ)/t_blake3.o $(THDR) \
		$(TDEPS) $(STAMP)
	$(CXX) $(TCXXFLAGS) -DMAIN -DPISMALL_DEC -DTAU=$(TAU) trustees/pismall.cpp \
		$(OBJ)/t_bdlop.o $(OBJ)/t_blake3.o $(TDEPS) -o $@ $(FLINT) $(LIBS)

trustees-test: bdlop-test pismall-test
	./bdlop-test && ./pismall-test

clean:
	rm -rf $(OBJ) vericrypt election bdlop-test pismall-test
