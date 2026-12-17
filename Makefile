#
# makefile for bin_catalog
#
# layout: C sources in src/, headers in include/, EISPACK eigenvalue
# library in eispack/, test programs and scripts in test/, binaries
# go to bin/ and object files to objects/
#
# targets:  all (default), progs, eigen_progs, test_progs, libs,
#           test, clean, dist_clean
#
#CFLAGS = -g
#DEBUG_DEF = -DDEBUG

CFLAGS = -O3 -march=x86-64-v3 
DEBUG_DEF =

F90FLAGS = $(CFLAGS)
FFLAGS =  $(CFLAGS)

# copy out if you do not have sincos
SINCOS_DEF = -DHAVE_SINCOS


DEFINES = $(SINCOS_DEF) $(DEBUG_DEF)

# cproto -f2 src/*.c | grep -v main > include/proto.h
HFILES = include/catalog.h include/proto.h include/eigen.h

LDFLAGS = -lm
SDIR = src
TDIR = test
BDIR = bin
ODIR = objects

ARCH=$(shell uname -m | awk '{print(tolower($$1))}')

# for eigenroutines, my version of NETLIB eispack
EISLIB = -Leispack/$(ARCH)/ -lmyeis



CAT_OBJS = $(ODIR)/handle_catalog.o  $(ODIR)/fault_eq.o   \
	$(ODIR)/linalg_misc_geo.o  $(ODIR)/bvalue.o \
	$(ODIR)/handle_catalog_gmt.o $(ODIR)/michael_leasq.o \
	$(ODIR)/geo_search.o  $(ODIR)/eigen.o \
	$(MECA_OBJS) 

# from Michael and Vavrychuk
SINV_OBS = 	$(ODIR)/stress_inversion.o 	$(ODIR)/stress_inversion_michael.o \
	$(ODIR)/stress_inversion_vavrycuk.o 


INCLUDES = $(GMT_INC) -Iinclude/
#
# main programs
PROGS = $(BDIR)/merge_catalog $(BDIR)/bin_catalog \
	$(BDIR)/nsample_catalog $(BDIR)/psample_catalog $(BDIR)/solve_stress_one_bin \
	$(BDIR)/calc_aux_plane \
	$(BDIR)/m02dcfp $(BDIR)/calc_gr $(BDIR)/calc_gr_time $(BDIR)/m02mag

# standalone codes needed for Simpson style stress state plotting
EIGEN_PROGS = $(BDIR)/eigen  \
	$(BDIR)/eigenvalues $(BDIR)/eigen3ds  \
	$(BDIR)/eigenvalues3ds 

#
TEST_PROGS = $(BDIR)/test_eigen $(BDIR)/test_weights $(BDIR)/test_known_plane

all: dirs libs progs eigen_progs test_progs

progs:
	make $(PROGS)

eigen_progs:
	make $(EIGEN_PROGS)

test_progs:
	make $(TEST_PROGS)

libs:
	cd eispack; make ; cd ..

dirs:
	mkdir -p $(BDIR) $(ODIR)

# run the regression tests against the binaries in bin/ (needs gawk)
test: all
	$(TDIR)/run_tests.sh $(CURDIR)/$(BDIR)

clean:
	rm -f $(ODIR)/*

dist_clean:
	rm -f $(BDIR)/*

$(BDIR)/merge_catalog: $(SDIR)/merge_catalog.c $(CAT_OBJS) 
	$(CC) $(CFLAGS) $(SDIR)/merge_catalog.c  $(INCLUDES)  $(CAT_OBJS) \
	-o $(BDIR)/merge_catalog $(EISLIB)   $(LDFLAGS)


$(BDIR)/bin_catalog: $(SDIR)/bin_catalog.c $(CAT_OBJS)  $(SINV_OBS) include/catalog.h
	$(CC) $(CFLAGS) $(SDIR)/bin_catalog.c $(INCLUDES)  $(CAT_OBJS) $(SINV_OBS)  \
	-o $(BDIR)/bin_catalog     $(EISLIB) $(LDFLAGS)

$(BDIR)/calc_aux_plane: $(SDIR)/calc_aux_plane.c $(CAT_OBJS)  $(SINV_OBS) include/catalog.h
	$(CC) $(CFLAGS) $(SDIR)/calc_aux_plane.c $(INCLUDES)  $(CAT_OBJS) $(SINV_OBS)  \
	-o $(BDIR)/calc_aux_plane     $(EISLIB) $(LDFLAGS)

$(BDIR)/nsample_catalog: $(SDIR)/nsample_catalog.c $(CAT_OBJS)  $(SINV_OBS)  include/catalog.h
	$(CC) $(CFLAGS) $(SDIR)/nsample_catalog.c $(INCLUDES)  $(CAT_OBJS)  $(SINV_OBS)  \
	-o $(BDIR)/nsample_catalog     $(EISLIB) $(LDFLAGS)

$(BDIR)/psample_catalog: $(SDIR)/psample_catalog.c $(CAT_OBJS)  $(SINV_OBS)  include/catalog.h
	$(CC) $(CFLAGS) $(SDIR)/psample_catalog.c $(INCLUDES)  $(CAT_OBJS)  $(SINV_OBS)  \
	-o $(BDIR)/psample_catalog     $(EISLIB) $(LDFLAGS)

$(BDIR)/solve_stress_one_bin: $(SDIR)/solve_stress_one_bin.c $(CAT_OBJS)  $(SINV_OBS) include/catalog.h
	$(CC) $(CFLAGS) $(SDIR)/solve_stress_one_bin.c $(INCLUDES)  $(CAT_OBJS) $(SINV_OBS)  \
	-o $(BDIR)/solve_stress_one_bin     $(EISLIB) $(LDFLAGS)

$(BDIR)/m02mag: $(SDIR)/m02mag.c $(CAT_OBJS) include/catalog.h  
	$(CC) $(CFLAGS) $(SDIR)/m02mag.c $(INCLUDES)   $(CAT_OBJS) \
	-o $(BDIR)/m02mag  $(EISLIB)   $(LDFLAGS)

$(BDIR)/m02dcfp: $(SDIR)/m02dcfp.c $(CAT_OBJS)    include/catalog.h
	$(CC) $(CFLAGS) $(SDIR)/m02dcfp.c $(INCLUDES)  $(CAT_OBJS) \
	-o $(BDIR)/m02dcfp    $(EISLIB)   $(LDFLAGS)

$(BDIR)/calc_gr: $(SDIR)/calc_gr.c  $(CAT_OBJS)   include/catalog.h
	$(CC) $(CFLAGS) $(SDIR)/calc_gr.c $(INCLUDES)  $(CAT_OBJS)  \
	-o $(BDIR)/calc_gr     $(EISLIB)  $(LDFLAGS)

$(BDIR)/calc_gr_time: $(SDIR)/calc_gr_time.c  $(CAT_OBJS)   include/catalog.h
	$(CC) $(CFLAGS) $(SDIR)/calc_gr_time.c $(INCLUDES)  $(CAT_OBJS)  \
	-o $(BDIR)/calc_gr_time  $(EISLIB)     $(LDFLAGS)


$(BDIR)/eigen: $(ODIR)/eigen.main.o $(ODIR)/eigen.o
	$(CC) $(CFLAGS) $(ODIR)/eigen.main.o $(ODIR)/eigen.o \
	-o $(BDIR)/eigen $(EISLIB) $(LDFLAGS) 

$(BDIR)/eigenvalues: $(ODIR)/eigen.ov.o $(ODIR)/eigen.o
	$(CC) $(CFLAGS) $(ODIR)/eigen.ov.o $(ODIR)/eigen.o \
	-o $(BDIR)/eigenvalues \
	$(EISLIB) $(LDFLAGS) 

$(BDIR)/eigen3ds: $(ODIR)/eigen.tds.o $(ODIR)/eigen.o
	$(CC) $(CFLAGS) $(ODIR)/eigen.tds.o  $(ODIR)/eigen.o \
	-o $(BDIR)/eigen3ds $(EISLIB) $(LDFLAGS) 

$(BDIR)/eigenvalues3ds: $(ODIR)/eigen.tds.ov.o $(ODIR)/eigen.o
	$(CC) $(CFLAGS) $(ODIR)/eigen.tds.ov.o $(ODIR)/eigen.o \
	-o $(BDIR)/eigenvalues3ds \
	$(EISLIB) $(LDFLAGS) 

$(BDIR)/test_eigen: $(TDIR)/test_eigen.c $(CAT_OBJS)
	$(CC) $(CFLAGS) $(TDIR)/test_eigen.c $(INCLUDES)  $(CAT_OBJS) \
	-o $(BDIR)/test_eigen  $(EISLIB)   $(LDFLAGS)

$(BDIR)/test_weights: $(TDIR)/test_weights.c $(CAT_OBJS) $(SINV_OBS)
	$(CC) $(CFLAGS) $(TDIR)/test_weights.c $(INCLUDES)  $(CAT_OBJS) $(SINV_OBS) \
	-o $(BDIR)/test_weights  $(EISLIB)   $(LDFLAGS)

$(BDIR)/test_known_plane: $(TDIR)/test_known_plane.c $(CAT_OBJS) $(SINV_OBS)
	$(CC) $(CFLAGS) $(TDIR)/test_known_plane.c $(INCLUDES)  $(CAT_OBJS) $(SINV_OBS) \
	-o $(BDIR)/test_known_plane  $(EISLIB)   $(LDFLAGS)


$(ODIR)/eigen.main.o: $(SDIR)/eigen_driver.c $(HFILES)
	$(CC) $(CFLAGS) $(DEFINES) $(INCLUDES)  -c $(SDIR)/eigen_driver.c -o $(ODIR)/eigen.main.o 

$(ODIR)/eigen.ov.o: $(SDIR)/eigen_driver.c $(HFILES)
	$(CC) $(CFLAGS)  $(DEFINES) $(INCLUDES) -c $(SDIR)/eigen_driver.c -DONLY_VALUES -o $(ODIR)/eigen.ov.o

$(ODIR)/eigen.tds.o: $(SDIR)/eigen_driver.c $(HFILES)
	$(CC) $(CFLAGS)  $(DEFINES) $(INCLUDES) -c $(SDIR)/eigen_driver.c -DTHREED_SYMMETRIC -o $(ODIR)/eigen.tds.o

$(ODIR)/eigen.tds.ov.o: $(SDIR)/eigen_driver.c $(HFILES)
	$(CC) $(CFLAGS) $(DEFINES) $(INCLUDES)   -c $(SDIR)/eigen_driver.c -DTHREED_SYMMETRIC \
		-DONLY_VALUES -o $(ODIR)/eigen.tds.ov.o


$(ODIR)/%.o: $(SDIR)/%.c  $(HFILES)
	$(CC) $(CFLAGS) $(DEFINES)  $(INCLUDES) -c $< -o $(ODIR)/$*.o

