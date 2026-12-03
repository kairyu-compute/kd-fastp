DIR_INC := ./inc
DIR_SRC := ./src
DIR_OBJ := ./obj

PREFIX ?= /usr/local
BINDIR ?= $(PREFIX)/bin
INCLUDE_DIRS ?=
LIBRARY_DIRS ?=

# Portable kd-fastp build options:
# HAVE_LIBDEFLATE=1 (default): uses libdeflate for parallel BGZF decode, compact
#   single-member gzip decode, and parallel gzip output, with streaming zlib fallback.
# HAVE_LIBDEFLATE=0: pure zlib build requiring zero third-party compression libraries.
# HAVE_HWY=0 (default): uses native ARM64 NEON / x86-64 SSE2 / portable scalar SIMD.
HAVE_LIBDEFLATE ?= 1
HAVE_HWY ?= 0

PKG_CONFIG ?= pkg-config
UNAME_S := $(shell uname -s)

DEFLATE_CFLAGS :=
DEFLATE_LIBS :=
ifeq ($(HAVE_LIBDEFLATE),1)
  DEFLATE_PKG_CFLAGS := $(shell $(PKG_CONFIG) --cflags libdeflate 2>/dev/null)
  DEFLATE_PKG_LIBS := $(shell $(PKG_CONFIG) --libs libdeflate 2>/dev/null)
  ifneq ($(strip $(DEFLATE_PKG_LIBS)),)
    DEFLATE_CFLAGS := -DHAVE_LIBDEFLATE $(DEFLATE_PKG_CFLAGS)
    DEFLATE_LIBS := $(DEFLATE_PKG_LIBS)
  else
    ifeq ($(UNAME_S),Darwin)
      ifneq ($(wildcard /opt/homebrew/opt/libdeflate/include/libdeflate.h),)
        DEFLATE_CFLAGS := -DHAVE_LIBDEFLATE -I/opt/homebrew/opt/libdeflate/include
        DEFLATE_LIBS := -L/opt/homebrew/opt/libdeflate/lib -ldeflate
      else
        DEFLATE_CFLAGS := -DHAVE_LIBDEFLATE
        DEFLATE_LIBS := -ldeflate
      endif
    else
      DEFLATE_CFLAGS := -DHAVE_LIBDEFLATE
      DEFLATE_LIBS := -ldeflate
    endif
  endif
endif

HWY_CFLAGS :=
HWY_LIBS :=
ifeq ($(HAVE_HWY),1)
  HWY_CFLAGS := -DFASTP_USE_HIGHWAY $(shell $(PKG_CONFIG) --cflags libhwy 2>/dev/null)
  HWY_LIBS := $(shell $(PKG_CONFIG) --libs libhwy 2>/dev/null)
  ifeq ($(strip $(HWY_LIBS)),)
    HWY_LIBS := -lhwy
  endif
endif

ZLIB_CFLAGS := $(shell $(PKG_CONFIG) --cflags zlib 2>/dev/null)
ZLIB_LIBS := $(shell $(PKG_CONFIG) --libs zlib 2>/dev/null)
ifeq ($(strip $(ZLIB_LIBS)),)
  ZLIB_LIBS := -lz
endif

SRC := $(wildcard ${DIR_SRC}/*.cpp)
OBJ := $(patsubst %.cpp,${DIR_OBJ}/%.o,$(notdir ${SRC}))

TARGET := kd-fastp
BIN_TARGET := ${TARGET}

CXX ?= g++
BASE_CXXFLAGS := -std=c++11 -pthread -g -O3 -MD -MP -I. -I${DIR_INC} \
  $(foreach includedir,$(INCLUDE_DIRS),-I$(includedir)) \
  $(DEFLATE_CFLAGS) $(HWY_CFLAGS) $(ZLIB_CFLAGS)
ALL_CXXFLAGS := $(BASE_CXXFLAGS) $(CXXFLAGS)

LD_FLAGS := $(foreach librarydir,$(LIBRARY_DIRS),-L$(librarydir)) \
  $(DEFLATE_LIBS) $(HWY_LIBS) $(ZLIB_LIBS) -lpthread $(LDFLAGS)

.PHONY: all clean install fastp

all: $(BIN_TARGET)

$(BIN_TARGET): $(OBJ)
	$(CXX) $(OBJ) -o $@ $(LD_FLAGS)

fastp: $(BIN_TARGET)
	cp $(BIN_TARGET) fastp

${DIR_OBJ}/%.o:${DIR_SRC}/%.cpp
	@mkdir -p $(@D)
	$(CXX) -c $< -o $@ $(ALL_CXXFLAGS)

clean:
	@rm -rf $(DIR_OBJ)
	@rm -f $(TARGET) fastp

install: $(BIN_TARGET)
	mkdir -p $(BINDIR)
	install $(BIN_TARGET) $(BINDIR)/$(BIN_TARGET)
	@echo "Installed $(BIN_TARGET)."

-include $(OBJ:.o=.d)
