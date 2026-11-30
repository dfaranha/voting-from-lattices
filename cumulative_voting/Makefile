# Cumulative voting with homomorphic tallying. The ring arithmetic is
# include/zq.hpp; GMP is the only library the voter's proof needs. election
# also links the proof of correct decryption of ../verifiable-decryption-BGV,
# reimplemented without NTL in src/verdec_bridge.cpp (its ring is
# include/zq62.hpp). make test checks it; make oracle checks it against the
# NTL code, and is the only target that needs NTL.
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

.PHONY: all clean test oracle
all: vericrypt election

$(OBJ):
	mkdir -p $(OBJ)

$(OBJ)/%.o: lib/%.c | $(OBJ)
	$(CC) $(CFLAGS) -c $< -o $@

vericrypt: main.cpp src/vericrypt.cpp include/*.hpp $(LIBOBJ)
	$(CXX) $(CXXFLAGS) main.cpp src/vericrypt.cpp $(LIBOBJ) -o $@ $(LIBS)

# The decryption proof, compiled apart from params.hpp's macros: see
# include/verdec_bridge.h.
VFLAGS   = -std=c++17 $(OPT) -Wall -I include -I lib
VHDR     = include/verdec_bridge.h include/zq62.hpp include/dgauss.hpp

$(OBJ)/verdec_bridge.o: src/verdec_bridge.cpp $(VHDR) | $(OBJ)
	$(CXX) $(VFLAGS) -c $< -o $@

election: election.cpp src/vericrypt.cpp include/*.hpp include/verdec_bridge.h \
		$(LIBOBJ) $(OBJ)/verdec_bridge.o
	$(CXX) $(CXXFLAGS) election.cpp src/vericrypt.cpp $(LIBOBJ) \
		$(OBJ)/verdec_bridge.o -o $@ $(LIBS) -lm

# The decryption proof's own tests: its ring, its sampler and the proof.
verdec-test: test/verdec_test.cpp $(OBJ)/verdec_bridge.o $(OBJ)/fips202.o $(VHDR)
	$(CXX) $(VFLAGS) test/verdec_test.cpp $(OBJ)/verdec_bridge.o $(OBJ)/fips202.o -o $@

test: verdec-test
	./verdec-test

# The oracle: the NTL code the decryption proof was, built as before
# (verifiable-decryption-BGV as its own makefile does, -O2, never in the same
# translation unit as this code), against the new one. Needs NTL.
$(OBJ)/verdec_%.o: $(VERDEC)/%.cpp $(VERDEC)/*.h | $(OBJ)
	$(CXX) -std=c++17 -O2 -march=native -pthread -I $(VERDEC) -c $< -o $@

$(OBJ)/verdec_ntl.o: test/verdec_bridge_ntl.cpp test/verdec_ntl.h $(VERDEC)/*.h | $(OBJ)
	$(CXX) -std=c++17 -O2 -march=native -pthread -I test -I $(VERDEC) -c $< -o $@

verdec-oracle: test/verdec_oracle.cpp test/*.h $(VHDR) $(OBJ)/verdec_bridge.o \
		$(OBJ)/verdec_ntl.o $(VERDEC_OBJ) $(OBJ)/fips202.o
	$(CXX) $(VFLAGS) -pthread -I test test/verdec_oracle.cpp $(OBJ)/verdec_bridge.o \
		$(OBJ)/verdec_ntl.o $(VERDEC_OBJ) $(OBJ)/fips202.o -o $@ -lntl -lgmp -lm

oracle: verdec-oracle
	./verdec-oracle

clean:
	rm -rf $(OBJ) vericrypt election verdec-test verdec-oracle
