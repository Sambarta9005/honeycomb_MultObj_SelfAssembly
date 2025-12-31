HDRS := $(wildcard *.h)
SRCS := $(wildcard *.cc)
OBJS := $(addprefix ../lib/, $(notdir $(SRCS:.cc=.o)))

CC := mpiicpc
LDFLAGS := -lboost_filesystem -lboost_system -std=c++11 -lblas -llapack -larmadillo

all: $(OBJS)

../lib/%.o: %.cc $(HDRS)
	$(CC) $(LDFLAGS) -c $< -o $@

clean:
	rm $(OBJS)
