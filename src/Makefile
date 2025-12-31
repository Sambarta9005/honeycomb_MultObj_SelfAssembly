HDRS := $(wildcard ../includes/*.h)
SRCS := $(wildcard *.cc)
OBJS := $(wildcard ../lib/*.o)
OBJMAIN := $(SRCS:.cc=.o)
EXE := $(addprefix ../, $(notdir $(SRCS:.cc=.out)))

CC := mpiicpc
LDFLAGS := -lboost_filesystem -lboost_system -lblas -llapack -larmadillo -std=c++11 
LMP := -llammps
LINK := /home/sc2097/lammps/lammps-patch_4Feb2020/src

all: $(EXE)

$(EXE): $(OBJS) $(HDRS) $(OBJMAIN)
	$(CC) -L$(LINK) $(OBJS) $(subst ../,, $*.o) -o $@ $(LMP) $(LDFLAGS)

$(OBJMAIN): $(SRCS) $(HDRS)
	$(CC) -I$(LINK) -I../includes/ -c $< -o $@ $(LDFLAGS)

clean:
	rm $(OBJMAIN)
