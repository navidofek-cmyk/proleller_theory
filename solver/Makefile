CXX      ?= g++
CXXFLAGS ?= -std=c++20 -O2 -Wall -Wextra -fopenmp -Iinclude
BIN      := propvlm

.PHONY: all run optimize clean

all: $(BIN)

$(BIN): src/main.cpp $(wildcard include/prop/*.hpp)
	@mkdir -p out
	$(CXX) $(CXXFLAGS) src/main.cpp -o $(BIN)

run: $(BIN)
	./$(BIN) analyze

optimize: $(BIN)
	./$(BIN) optimize

clean:
	rm -f $(BIN)
	rm -rf out
