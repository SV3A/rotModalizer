GCC ?= 0
DEBUG ?= 0
OS := $(shell uname)

ifeq ($(DEBUG), 1)
	CXXFLAGS = -std=c++11 -march=native -g -Wall
else
	CXXFLAGS = -std=c++11 -march=native -O3
endif

# Eigen headers: use ./src/Eigen if present, otherwise look for a system
# install (e.g. `brew install eigen`). Override with EIGEN_DIR=/path/to/eigen3
EIGEN_DIR ?= $(firstword $(wildcard /opt/homebrew/include/eigen3 \
                                    /usr/local/include/eigen3 \
                                    /usr/include/eigen3))
ifneq ($(EIGEN_DIR),)
	CXXFLAGS += -I$(EIGEN_DIR)
endif

# Mitigate "stack_not_16_byte_aligned_error" on macOS
ifeq ($(OS), Darwin)
ifeq ($(DEBUG), 0)
	CXXFLAGS += -fno-stack-check
endif
endif

# Define program name, directories and objects:
TARGET = ./bin
SRCDIR = ./src
OBJDIR = ./objs
OBJ = main.o ModalAnalysis.o Mesh.o Util.o NodeComponents.o

VPATH = $(SRCDIR):$(OBJDIR)

# Define compiler and suffixes
ifeq ($(GCC), 1)
	CC = g++
else
	CC = clang++
endif

# Compile rule
.cc.o:
	@mkdir -p $(OBJDIR)
	$(CC) $(CXXFLAGS) -c -o $(OBJDIR)/$@ $<

# Link rule:
$(TARGET): $(OBJ)
	$(CC) $(CXXFLAGS) -o $(TARGET) $(addprefix $(OBJDIR)/, $(OBJ))
	chmod go+rx $(TARGET)

# Dependencies:
ModalAnalysis.o: NodeComponents.o Util.o
main.o: Mesh.o ModalAnalysis.o NodeComponents.o Util.o

.PHONY: clean

# Clean-up rule:
clean:
	rm -rf $(OBJDIR)
