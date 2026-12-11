# 原生内核构建：-O3 单线程，无第三方依赖，产物为可被 ctypes dlopen 的共享库
CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O3 -Wall -Wextra -fPIC -pthread
LDFLAGS  ?= -shared

LIB = libfhkernel.so
SRC = kernel/fh_kernel.cpp

.PHONY: all clean test bench
all: $(LIB)

$(LIB): $(SRC) kernel/fh_kernel.h
	$(CXX) $(CXXFLAGS) $(LDFLAGS) -o $@ $(SRC)

test: $(LIB)
	python3 -m pytest tests/ -v

bench: $(LIB)
	python3 benchmarks/bench.py

clean:
	rm -f $(LIB)
