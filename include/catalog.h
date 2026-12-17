#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>

#ifndef __BC_DEFINES_DEFINED__

/* modes */
#define BC_AKI 0
#define BC_CMT 1 			/* mdat format with time as code */
#define BC_ENG 2			/* lon lat dep mw time */
#define BC_CMT_FP 3 		/* Harvard FP mode */

/* catalog and our stress tensors are is in spherical coordinate system , r theta phi */
#define BC_RR 0			/* vector */
#define BC_RT 1
#define BC_RP 2
#define BC_TT 3
#define BC_TP 4
#define BC_PP 5

#define BC_R 0
#define BC_THETA 1
#define BC_PHI 2

#define BC_NDIM 3 			/* three dimensions */
#define BC_MICHAEL_NPAR  5	/* five parameters for michael inversion */
#define BC_GAUS_REL_TOL 1e-10	/* relative pivot tolerance in michael_gaus */
#define BC_MICHAEL_NNE 20	/* 15 upper triangle of A^T A plus 5 of A^T b */

#ifndef BC_BOOLEAN
#define BC_BOOLEAN unsigned short
#endif
#define BC_SWITCH unsigned short int

#define BC_TRUE 1
#define BC_FALSE 0

#define BC_CPREC double
#define BC_EPS 5e-15
#define BC_PREC_FMT "%lf"
/*
   parse the argument of a command line option (in the getopt loop of
   a main program with option character c) into *ptr, exit with a
   message if it is not a single number of the given format
*/
#define BC_OPT_SCAN(fmt,ptr) do{ char bc_opt_end_;\
    if(sscanf(optarg, fmt "%c", (ptr), &bc_opt_end_) != 1){\
      fprintf(stderr,"%s: cannot parse argument \"%s\" of option -%c\n",argv[0],optarg,c);\
      exit(-1);}}while(0)
#define BC_PREC2_FMT "%lf %lf"

#define BC_CHAR_LEN 500

#define BC_RGEN ran2

/* from GMT 4.5.18 */
#ifndef M_PI
#define M_PI 3.1415926535897932384626433832795
#endif
#ifndef HALF_PI
#define HALF_PI 1.570157963267948966192313216916 /* 90 dege */
#endif
#ifndef TWO_PI
#define TWO_PI 6.283185307179586476925286766559
#endif

#ifndef BC_D2R_FAC
#define BC_D2R_FAC 0.0174532925199432957692369076849 // (M_PI / 180.0)
#endif
#ifndef BC_R2D_FAC
#define BC_R2D_FAC 57.295779513082320876798154814105 // (180.0 / M_PI)
#endif


#define BC_R2D(x) ((x)* BC_R2D_FAC)
#define BC_D2R(x) ((x)* BC_D2R_FAC)
#ifndef BC_MEMERROR
#define BC_MEMERROR(x) {fprintf(stderr,"memory allocation error: %s\n",x);exit(-1);}
#endif


/* 


   constants

   
*/
/* from meca */
#define BC_EPSIL 0.0001

/* angle in deg for random fluctuations */
#define BC_EPS_ANGLE_FOR_RANDOM_DEG 30
/*  */
#define BC_FRIC_DEF 0.6
#define BC_FRIC_SCAN_INC 0.025	/* increment for friction scan 0...1 */
#define BC_FRIC_SCAN_INC2 0.01	/* increment for friction scan 0.2...0.8 */

#define BC_VI_ITER 6
#define BC_VI_NREAL 10
#define BC_VI_MC_ERR 200	/* error resampling */


/* normalization of the tensor returned by stress_inversion_mstyle */
#define BC_STRESS_NORM_EV     0	/* max abs eigenvalue normalization */
#define BC_STRESS_NORM_TENSOR 1	/* tensor (Frobenius) norm */
/* 

   catalog closeness
*/

/*
   two entries are treated as the same event if they are closer than
   these thresholds in horizontal distance [km], depth [km], and
   origin time [s]. the within-catalog values apply when reading a
   catalog (read_catalog, compared against the last 30 entries), the
   merge values when combining two catalogs (merge_catalog). the time
   threshold is shared. of a pair of duplicates, the larger magnitude
   is kept.
*/
#define BC_DUP_TIME_CLOSE    5.0 /* origin time difference, s */
#define BC_DUP_HDIST_CLOSE   0.2 /* within catalog: horizontal distance, km */
#define BC_DUP_DEP_CLOSE     0.4 /* within catalog: depth difference, km */
#define BC_MERGE_HDIST_CLOSE 1.0 /* merging catalogs: horizontal distance, km */
#define BC_MERGE_DEP_CLOSE  15.0 /* merging catalogs: depth difference, km */

#define BC_RADIUS 6371.

#define BC_DEG_SCALE (BC_RADIUS*TWO_PI/360.)
/*  */
#define BC_MICHAEL_NMC 5000	/* monte carlo for michael inversion, 2000 good number for 95% confidence? */

/* two bail crit */
#define BC_MICHAEL_RSWEEP_MAX 50000	/* max sweep number for random sampling */
#define BC_MICHAEL_RACC 1e-4	/* random sweep accuracy */
#define BC_KNOWN_NBOOT 1000	/* bootstrap resamples, known plane Michael inversion */

#define __BC_DEFINES_DEFINED__

#endif

/* structures */

/* from GMT 4.5.18 */
struct AXIS {
    double str;
    double dip;
    double val;
    long int e;
};
struct M_TENSOR {
    long int expo;
    double f[6];
};
struct nodal_plane {
    double str;
    double dip;
    double rake;
}; 


/* 

 */

//#define USE_POT

/* quake structure */
struct qke{
  BC_CPREC strike,dip,rake;
  BC_CPREC strike2,dip2,rake2;	/* alternate fault plane */
  BC_CPREC dlon,dlat,depth,coslat,lkm;
  BC_CPREC lon,lat;		/* radian versions, for now, keep both */
  BC_CPREC mag,m0,m[6],tsec;
  BC_BOOLEAN deleted;
  int exp;
  BC_CPREC plon,plat;
};
/* Kostrov bin structure */
struct bn{
  BC_CPREC lon,lat,dlon,dlat,area,coslat;
  BC_CPREC sumw;			/* sum of weights, number of entries
					   if no weighting*/
  unsigned int n;		  /* number of entries */
  unsigned int *quake ;	  /* quake list */
  BC_CPREC s[6],ds[6];		  /* stress tensor, from randomized scan*/
  BC_CPREC mn[6],m[6];		/* normalized and scaled moment */
  BC_CPREC me,mens,men;		/* mean horizontal strain */
  BC_CPREC smn[6],mnloc[6];		/* std for monte carlo, local
					   realization */
  float dotp[3];		/* dot product misfit for three different inversions */
  float mean_best_fric,std_best_fric,best_fric;
  BC_CPREC def_s[6],best_s[6];		/* default friction and best friction detemined stress */
  BC_CPREC *weight;
  /* known fault plane (first plane) inversion, see known_plane in struct cat */
  BC_CPREC ks[6],dks[6];		/* Michael stress on the given planes, bootstrap std */
  BC_CPREC kstd_azi,kstd_phi;		/* bootstrap std of SHmax azimuth [deg] and shape ratio phi */
  BC_CPREC kmisfit[3];			/* mean misfit angle [deg] on the given planes of ks, s, def_s */
  BC_CPREC vfrac;			/* fraction of given planes picked by the fixed friction Vavrycuk inversion */
};
/* kostrov summation structure */
struct kostrov_sum{
  /* for binning */
  BC_CPREC dlonmin,dlonmax,dlatmin,dlatmax;
  BC_CPREC minmag,maxmag,mindepth,maxdepth,mtot;
  BC_CPREC dx,dy;
  BC_BOOLEAN init;
  int nmin;			/*  */
  BC_CPREC dist_max;		/*  */
  int weighting_method;
  struct bn *bin;
  int nx,ny,nxny;
};




/* KD tree */

#include "geo_kdtree.h"


/* catalog structure */
  
struct cat{
  struct kostrov_sum sum[1];
  struct qke *quake;
  int n;
  BC_CPREC minlond,maxlond,minlatd,maxlatd,lkm_min,lkm_max;
  BC_CPREC minmag,maxmag,mindepth,maxdepth;
  /* those are auto-determined */
  BC_CPREC tcenter,tmin,tmax,trange;
  /* 0: lon-lat coordinates 1: x(e.g. distance along profile)-y(e.g. depth) coordinates */
  BC_BOOLEAN is_xy,use_friction_solve;
  /* the first plane of each AKI entry is the actual fault plane with
     known slip sense, e.g. field fault-slip data */
  BC_BOOLEAN known_plane;
  BC_BOOLEAN dtree_init;
  /* for random numbers */
  long int seed;
  /* KD tree */
  //geo_tree_t *tree;
  geo_search_t *tree;
};


extern void GROUT(int *, int *, double *,double *, 
		  double *, int *, double *, int *, 
		  double *, int *);
// symmetric real
extern void SROUT(int *, int *, double *,double *, int *, 
		  double *, double *,double *, int *);
/* 
 cproto -f2 *.c | grep -v main\( > proto.h
*/
#include "proto.h"
