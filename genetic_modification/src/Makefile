# eviVLP genetic-modification build.
#
# Tracked in the repo at genetic_modification/src/Makefile and synced into the
# genetic run folder by sync_repo.py (setup.sh does both and then runs
# `make all` there).
#
# The genetic GUI binary is called GGUI (the chemical-modification GUI is GUI), so
# the two can be told apart and started by name.
#
# Rebuild the GUI after any change to gen_GUI.cpp or FileProcessor.cpp, and a
# placement program after any change to its source.

CXX      := g++
CXXSTD   := -std=c++17
WX_CXX   := $(shell wx-config --cxxflags)
WX_LIBS  := $(shell wx-config --libs core,base)

.PHONY: all gui tools clean
all: gui tools

gui: GGUI
GGUI: gen_GUI.cpp FileProcessor.cpp FileProcessor.h
	$(CXX) $(CXXSTD) gen_GUI.cpp FileProcessor.cpp $(WX_CXX) $(WX_LIBS) -o GGUI

# Placement programs: standalone, no wxWidgets. The GUI runs `rotate` for
# Qbeta (protein outside a sphere, checked against partial_capsid.xyz) and
# `rotate_TMV` for TMV (protein outside a cylinder, checked against
# TMV_rod.xyz).
#
# rotate_matrix_internal.cpp places a protein INSIDE the Qbeta capsid. It is
# kept for reference but is not built and not used by the GUI.
tools: rotate rotate_TMV
rotate: rotate_matrix_external.cpp
	$(CXX) $(CXXSTD) -O2 rotate_matrix_external.cpp -o rotate
rotate_TMV: rotate_matrix_TMV.cpp
	$(CXX) $(CXXSTD) -O2 rotate_matrix_TMV.cpp -o rotate_TMV

clean:
	rm -f GGUI rotate rotate_TMV
