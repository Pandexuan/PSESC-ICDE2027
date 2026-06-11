CXX := g++
CXXFLAGS := -std=c++17 -O3 -Wall -Wextra
TARGET := psesc

SRC := src/main.cpp \
       src/Graph.cpp \
       src/Node.cpp \
       src/Edge.cpp \
       src/Util.cpp

.PHONY: all clean

all: $(TARGET)

$(TARGET): $(SRC)
	$(CXX) $(CXXFLAGS) -o $@ $(SRC)

clean:
	$(RM) $(TARGET) $(TARGET).exe *.o src/*.o *.exe
