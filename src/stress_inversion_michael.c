#include "catalog.h"
/* 

   bunch of stress inversion stuff

   some routines modified from code by Andy Michael 

   Michael, A.J., 1984. Determination of stress from slip data: Faults
   and folds, J. Geophys. Res. 89, 11.517-11.526.

   Michael, A.J., 1987. Use of focal mechanisms to determine stress: A
   control study, J. Geophys. Res. 92, 357-368.

   some routines are modified from STRESSINVERSE
   https://www.ig.cas.cz/en/stress-inverse/ 

   Vavryčuk, V., 2014. Iterative joint inversion for stress and fault
   orientations from focal mechanisms, Geophysical Journal
   International, 199, 69-77, doi: 10.1093/gji/ggu224.


*/
/* 
   solve for the five component stress tensor a la Andy Michael 

   angles [6 = 2 times 3] are given in radians TWO SETS OF ANGLES


   michael_rsweep_max is by default something like 50000, but can be
   zero to not do any random sweeps (there is also
   solve_stress_michael_specified_plane which does ~the same thing)
   


   input:

   nquakes number of events
   angles strike1/dip1/rake1 strik2/dip2/rake2
   weights

   output:

   stress[6] tensor
   sig_stress[6] tensor
 
*/
void solve_stress_michael_random_sweep(int nquakes, BC_CPREC *angles,BC_CPREC *weights,
				       BC_CPREC *stress, BC_CPREC *sig_stress,
				       long int *seed, int michael_rsweep_max)
{
  BC_BOOLEAN proceed,acc_bail,iter_warned;
  static BC_BOOLEAN warned = BC_FALSE;
  int iquake,nrandom,ntry,i,iquake6,icheck,j,k;
  BC_CPREC ind_stress[6],*ne,*nep,sum_ne[BC_MICHAEL_NNE],tot_stress[6],tot_stress2[6],snorm,last_stress[6],this_stress[6],ds,tmp;
  size_t ssize = 6*sizeof(BC_CPREC);
  BC_CPREC bail_acc_squared = BC_MICHAEL_RACC*BC_MICHAEL_RACC;
 
  if(michael_rsweep_max == 0){	/* running the stuff below only once
				   gives the same answer, do like so
				   to avoid having an if statement */
    solve_stress_michael_specified_plane(nquakes,angles,weights,stress,BC_TRUE);
    for(i=0;i < 6;i++)
      sig_stress[i]=NAN;
  }else{
    /*
       normal equation contributions of both planes of each event,
       computed once. each sweep then only adds up the contributions
       of the randomly chosen planes and solves the 5x5 system, which
       is algebraically identical to assembling the full design matrix
       (as michael_solve_lsq does) but avoids trigonometry and O(n)
       reallocations per sweep
    */
    ne = (BC_CPREC *)malloc(sizeof(BC_CPREC)*BC_MICHAEL_NNE*2*nquakes);
    if(!ne)BC_MEMERROR("solve_stress_michael_random_sweep");
    michael_setup_normal_eq(nquakes,angles,weights,ne);
    for(i=0;i < 6;i++){
      tot_stress[i] = tot_stress2[i] = last_stress[i] = 0.0;
    }
    iter_warned = BC_FALSE;
    proceed  = BC_TRUE;
    nrandom = ntry = 0;
    ds = NAN;
    
    do{
      acc_bail = BC_FALSE;
      ntry++;
      /* converted from Andy Michael's slick routine */
      for(k=0;k < BC_MICHAEL_NNE;k++)
	sum_ne[k] = 0.0;
      for(iquake=0;iquake < nquakes;iquake++){
	/* randomly assign fault planes, same random sequence as before */
	if(BC_RGEN(seed) >= 0.5)
	  nep = ne + (2*iquake)  *BC_MICHAEL_NNE;
	else			/* alternate FP */
	  nep = ne + (2*iquake+1)*BC_MICHAEL_NNE;
	for(k=0;k < BC_MICHAEL_NNE;k++)
	  sum_ne[k] += nep[k];
      }  /* end of data assignment loop */
      michael_normal_eq_solve(sum_ne,ind_stress);
      for(i=icheck=0;i<6;i++){
	if(!finite(ind_stress[i])){
	  if(!iter_warned){
	    fprintf(stderr,"ssm random_sweep: WARNING: ind_stress not finite\n");
	    for(iquake=iquake6=0;iquake < nquakes;iquake++,iquake6+=6){
	      for(j=0;j<6;j++)
		fprintf(stderr,"%6.3f ",(float)*(angles+iquake6+j));
	      fprintf(stderr,"\n");
	    }
	  }
	  iter_warned = BC_TRUE;
	}else{
	  icheck++;
	}      
      }
      if(icheck == 6){		/* all finite */
	for(i=0;i<6;i++){
	  tot_stress[i]  += ind_stress[i];
	  tot_stress2[i] += ind_stress[i] * ind_stress[i];
	}
	nrandom++;
      }
      if((icheck == 6) && (nrandom%100==0)){ /* only after a new sample was added */
	/* every 100 iterations, check for finiteness and convergence */
	ds = 0;
	for(i=0;i<6;i++){
	  if(!finite(tot_stress[i])){
	    fprintf(stderr,"ssm random_sweep: ERROR: tot_stress not finite\n");
	    exit(-1);
	  }
	  this_stress[i] = tot_stress[i]/(BC_CPREC)nrandom;
	  tmp = this_stress[i] - last_stress[i];
	  ds += tmp*tmp;
	}
	if(ds < bail_acc_squared)
	  acc_bail = BC_TRUE;
#ifdef SUPER_DEBUG
	fprintf(stderr,"ssm random_sweep: iter %05i s %12g %12g %12g %12g %12g %12g: diff: %12.5e\n",nrandom,
		this_stress[0], this_stress[1], this_stress[2], this_stress[3], this_stress[4],this_stress[5],sqrt(ds));
#endif
	memcpy(last_stress,this_stress,ssize);
      }
      if(acc_bail || (nrandom > michael_rsweep_max) ||
	 (ntry > 2*michael_rsweep_max)) /* also stop if solutions keep being non-finite */
	proceed = BC_FALSE;
    }while(proceed);
    if(nrandom > michael_rsweep_max){
      if(!warned){
	fprintf(stderr,"ssm random_sweep: WARNING: bailed on max sweeps (%i) not accuracy (%12.5e) on at least one bin\n",
		nrandom,sqrt(ds));
	warned = BC_TRUE;
      }
    }
    if(nrandom == 0){
      fprintf(stderr,"ssm random_sweep: WARNING: no finite solution in %i attempts, returning NaN\n",ntry);
      for(i=0;i<6;i++)
	stress[i] = sig_stress[i] = NAN;
      free(ne);
      return;
    }
    for(i=0;i<6;i++){
      sig_stress[i] = std_quick(nrandom,tot_stress[i],tot_stress2[i]);
      stress[i] = tot_stress[i]/(BC_CPREC)nrandom;
    }
    /* normalize tensor */
    snorm = tensor6_norm(stress);
    for(i=0;i<6;i++){
      stress[i]     /= snorm;
      sig_stress[i] /= snorm;
    }
    /*
      fprintf(stderr,"stress_solve: avg: %12g(%12g) %12g(%12g) %12g(%12g) %12g(%12g) %12g(%12g) %12g(%12g)\n",
      stress[0],sig_stress[0],stress[1],sig_stress[1],stress[2],sig_stress[2],
      stress[3],sig_stress[3],stress[4],sig_stress[4],stress[5],sig_stress[5]);
    */
    free(ne);
  }
}



/* 

   Michael, just one set of angles to use - like slick.c (but note
   that we are using the strike azimuth, not dip azimuth, for the
   angles)

*/
void solve_stress_michael_specified_plane(int nquakes, BC_CPREC *angles,
					  BC_CPREC *weights,BC_CPREC *stress,
					  BC_BOOLEAN normalize)
{
  int iquake,iquake6,k;
  BC_CPREC ne[BC_MICHAEL_NNE],sum_ne[BC_MICHAEL_NNE];
  /*
     accumulate the normal equations event by event (first plane of
     each 6-block), same solution as assembling the design matrix
     with michael_assign_to_matrix and solving with michael_solve_lsq
  */
  for(k=0;k < BC_MICHAEL_NNE;k++)
    sum_ne[k] = 0.0;
  for(iquake=iquake6=0;iquake < nquakes;iquake++,iquake6+=6){
    michael_plane_normal_eq((angles+iquake6),weights[iquake],ne);
    for(k=0;k < BC_MICHAEL_NNE;k++)
      sum_ne[k] += ne[k];
  }
  michael_normal_eq_solve(sum_ne,stress);
  if(normalize)
    normalize_tens6(stress,stress);
}

/*
   design matrix rows (3 x 5) and slickenside vector (3) for one
   plane, angles strike, dip, rake in radians, as in
   michael_assign_to_matrix
*/
static void michael_plane_rows(const BC_CPREC *angles, BC_CPREC a[3][5], BC_CPREC sl[3])
{
  BC_CPREC sin_z,cos_z,sin_z2,cos_z2,sin_z3,cos_z3,n1,n2,n3,n12,n22,n32;
  sincos(angles[0]+ M_PI_2, &sin_z, &cos_z); /* dip azimuth = strike + pi/2 */
  sincos(angles[1],         &sin_z2,&cos_z2);
  sincos(angles[2],         &sin_z3,&cos_z3);
  n1=sin_z*sin_z2;  /* normal vector to fault plane */
  n2=cos_z*sin_z2;
  n3=cos_z2;
  n12 = n1*n1;
  n22 = n2*n2;
  n32 = n3*n3;
  sl[0] = -cos_z3*cos_z-sin_z3*sin_z*cos_z2;
  sl[1] =  cos_z3*sin_z-sin_z3*cos_z*cos_z2;
  sl[2] =  sin_z3*sin_z2;
  a[0][0] = n1-n12*n1+n1*n32;
  a[0][1] = n2-2.*n12*n2;
  a[0][2] = n3-2.*n12*n3;
  a[0][3] = -n1*n22+n1*n32;
  a[0][4] = -2.*n1*n2*n3;
  a[1][0] = -n2*n12+n2*n32;
  a[1][1] = n1-2.*n1*n22;
  a[1][2] = -2.*n1*n2*n3;
  a[1][3] = n2-n22*n2+n2*n32;
  a[1][4] = n3-2.*n22*n3;
  a[2][0] = -n3*n12-n3+n32*n3;
  a[2][1] = -2.*n1*n2*n3;
  a[2][2] = n1-2.*n1*n32;
  a[2][3] = -n3*n22-n3+n32*n3;
  a[2][4] = n2-2.*n2*n32;
}
/*
   weighted normal equation contribution of one plane:

   ne[0..14]  upper triangle of w A^T A, row by row
   ne[15..19] w A^T s

   i.e. each event enters the least squares misfit with weight w (an
   event with w = 2 counts like the same event entered twice). w must
   not be negative.
*/
void michael_plane_normal_eq(const BC_CPREC *angles, BC_CPREC w, BC_CPREC *ne)
{
  BC_CPREC a[3][5],sl[3];
  int i,j,k;
  if(!(w >= 0)){
    fprintf(stderr,"michael_plane_normal_eq: weight %g invalid, needs to be >= 0\n",w);
    exit(-1);
  }
  michael_plane_rows(angles,a,sl);
  for(i=k=0;i < 5;i++)
    for(j=i;j < 5;j++,k++)
      ne[k] = a[0][i]*a[0][j] + a[1][i]*a[1][j] + a[2][i]*a[2][j];
  for(i=0;i < 5;i++)
    ne[15+i] = a[0][i]*sl[0] + a[1][i]*sl[1] + a[2][i]*sl[2];
  if(w != 1.0)
    for(k=0;k < BC_MICHAEL_NNE;k++)
      ne[k] *= w;
}
/*
   normal equations for both planes of each of n events:
   ne[(2*i+p)*BC_MICHAEL_NNE ...] for event i, plane p = 0, 1
*/
void michael_setup_normal_eq(int n, BC_CPREC *angles, BC_CPREC *weights, BC_CPREC *ne)
{
  int i;
  for(i=0;i < n;i++){
    michael_plane_normal_eq((angles+6*i),  weights[i],(ne+(2*i)  *BC_MICHAEL_NNE));
    michael_plane_normal_eq((angles+6*i+3),weights[i],(ne+(2*i+1)*BC_MICHAEL_NNE));
  }
}
/*
   solve summed normal equations (see michael_plane_normal_eq) with
   Michael's Gaussian elimination, apply the zero trace constraint, and
   convert from ENU to (r,t,p) as michael_solve_lsq does
*/
void michael_normal_eq_solve(const BC_CPREC *ne, BC_CPREC *stress)
{
  BC_CPREC a2[25],c[5],lstress[6];
  int i,j,k;
  for(i=k=0;i < 5;i++)
    for(j=i;j < 5;j++,k++)
      a2[i*5+j] = a2[j*5+i] = ne[k];
  for(i=0;i < 5;i++)
    c[i] = ne[15+i];
  michael_gaus(a2,5,lstress,c);
  lstress[5]= -(lstress[0]+lstress[3]);
  stress[BC_RR] =  lstress[5];	/*  zz =  UU */
  stress[BC_RT] = -lstress[4];	/* -yz = -NU */
  stress[BC_RP] =  lstress[2];	/*  xz =  EU */
  stress[BC_TT] =  lstress[3];	/*  yy =  NN */
  stress[BC_TP] = -lstress[1];	/* -yx = -EN */
  stress[BC_PP] =  lstress[0];	/*  xx =  EE */
}


/* 
   given assigned slick and amat vectors and matrices, use Andy
   Michael's least squares solver

   this will overwrite amat and slick

*/
// debug the matrix assemble and solution?
//#define BC_SDD_DEBUG
void michael_solve_lsq(int npar,int ndim, int nobs, BC_CPREC *amat,
		       BC_CPREC *slick,BC_CPREC *weights,
		       BC_CPREC *stress)
{
  int m,i,j,k,moff;
  BC_CPREC *a2,*cc,sigma,lstress[6],w;
#ifdef BC_SDD_DEBUG
  FILE *out1,*out2;
#endif
  m = nobs * ndim;
  a2 = (BC_CPREC *)malloc(sizeof(BC_CPREC)*npar*npar);
  cc = (BC_CPREC *)malloc(sizeof(BC_CPREC)*npar);
  /* rescale with the square root of the weights, so that each event
     enters the misfit with weight w, as in michael_plane_normal_eq */
  for(i=0;i < nobs;i++){
    w = sqrt(weights[i]);	/* weight for each observation */
    for(j=0;j < ndim;j++){
      moff = i*ndim+j;
      slick[moff] *= w;
      for(k=0;k < npar;k++)
	amat[moff*npar+k] *= w;
    }
  }
#ifdef BC_SDD_DEBUG
  out1 = fopen("a.dat","w");
  out2 = fopen("b.dat","w");
  for(i=0;i < nobs;i++){
    for(j=0;j < ndim;j++){
      moff = i*ndim+j;
      fprintf(out2,"%15.7e\n",slick[moff]);
      for(k=0;k < npar;k++)
	fprintf(out1,"%15.7e ",amat[moff*npar+k]);
      fprintf(out1,"\n");
    }
  }
  fclose(out1);  fclose(out2);
#endif
    
  /* solve equations via linear least squares */
  /*               0    1   2  3    4   5   */
  /* lstress is in xx, xy, xz, yy, yz, zz format E, N, U */
  /* 
x     solve amat.ltress = slick in a least squares sense 
  */
  michael_leasq(amat,npar,m,lstress,slick,a2,cc,&sigma); 
#ifdef BC_SDD_DEBUG
  out1 = fopen("x.dat","w");
  for(k=0;k < npar;k++)
    fprintf(out1,"%15.7e\n",lstress[k]);
  fclose(out1);
#endif 
  /* 
     we solve for five components, assign sixth (zz) element by using
     the trace = 0 constraint
  */
  lstress[5]= -(lstress[0]+lstress[3]);

  /* 
     reassign from Michael cooridnate system (xyz = ENU) to my
     spherical coordinates
  */
  stress[BC_RR] =  lstress[5];	/*  zz =  UU */
  stress[BC_RT] = -lstress[4];	/* -yz = -NU */
  stress[BC_RP] =  lstress[2];	/*  xz =  EU */
  stress[BC_TT] =  lstress[3];	/*  yy =  NN */
  stress[BC_TP] = -lstress[1];	/* -yx = -EN */
  stress[BC_PP] =  lstress[0];	/*  xx =  EE */
  
  free(a2);free(cc);
}
/* 
   convert my polar stress vector to a matrix in Michael format, ENU 
*/
void my6stress2m3x3(BC_CPREC *svec,BC_CPREC msmat[3][3])
{
  msmat[0][0]            =  svec[BC_PP];
  msmat[0][1]=msmat[1][0]= -svec[BC_TP];
  msmat[0][2]=msmat[2][0]=  svec[BC_RP];
  msmat[1][1]            =  svec[BC_TT];
  msmat[1][2]=msmat[2][1]= -svec[BC_RT];
  msmat[2][2]            =  svec[BC_RR];
}
/* 

   build the design matrix and data vector (slickenside)

   z,z2,z3 are 

   angles[3] strike, dip, rake angles (Aki and Richards) convention IN RADIANS

   from Andy Michael's slick.c routine

   NOTE: 
   
   this is converted from Michael who uses 

   dip direction (i.e. strike + pi/2), dip, and rake 
   
   From Michael's description:

   "The first number on each line is the dip direction of the fault
    plane in degrees East of North.  The second number on each line is the
    dip of the fault plane.  The third number on each line is the rake of
    the fault, such that 0 is left lateral motion, 90 is thrust motion, 
    180 is right lateral motion, and 270 is normal faulting."

   else, this checks out against SATSI
   
*/
void michael_assign_to_matrix(BC_CPREC *angles,int *nobs,BC_CPREC **slick,BC_CPREC **amat)
{
  BC_CPREC sin_z,cos_z,sin_z2,cos_z2,sin_z3,cos_z3,n1,n2,n3,n12,n22,n32;
  int ind,j;
  const int ndim = BC_NDIM;
  const int npar = BC_MICHAEL_NPAR;
  
  /* strike */
  /* 
     using this convention, A, b, and x are identical with Michael
     slick.c and x solution checks out for both as actual least
     squares solution
  */
  //sincos(angles[0],         &sin_z, &cos_z); 
  sincos(angles[0]+ M_PI_2, &sin_z, &cos_z); /* convert from A&R
						strike azimuth to dip
						azimuth which is
						strike + 90 = strike + pi/2 */
  /* dip */
  sincos(angles[1],         &sin_z2,&cos_z2);
  /* rake */
  sincos(angles[2],         &sin_z3,&cos_z3);
    
    
  n1=sin_z*sin_z2;  /* normal vector to fault plane */
  n2=cos_z*sin_z2;
  n3=cos_z2;
  /* squared normal vector components */
  n12 = n1*n1;
  n22 = n2*n2;
  n32 = n3*n3;

  j = (*nobs) * ndim;
  
  /* slickenside vector calculation */
  *(*slick+j)=  -cos_z3*cos_z-sin_z3*sin_z*cos_z2;
  *(*slick+j+1)= cos_z3*sin_z-sin_z3*cos_z*cos_z2;
  *(*slick+j+2)= sin_z3*sin_z2;
 
  /* find the matrix elements */
  ind = j*npar;
  *(*amat+ind+0)    = n1-n12*n1+n1*n32;
  *(*amat+ind+1)    = n2-2.*n12*n2;
  *(*amat+ind+2)    = n3-2.*n12*n3;
  *(*amat+ind+3)    = -n1*n22+n1*n32;
  *(*amat+ind+4)    = -2.*n1*n2*n3;
  //fprintf(stderr,"%8.4f %8.4f %8.4f %8.4f %8.4f\n", *(*amat+ind+0), *(*amat+ind+1), *(*amat+ind+2), *(*amat+ind+3), *(*amat+ind+4));
  ind += npar;
  *(*amat+ind+0)= -n2*n12+n2*n32;
  *(*amat+ind+1)= n1-2.*n1*n22;
  *(*amat+ind+2)= -2.*n1*n2*n3;
  *(*amat+ind+3)= n2-n22*n2+n2*n32;
  *(*amat+ind+4)= n3-2.*n22*n3;
  //fprintf(stderr,"%8.4f %8.4f %8.4f %8.4f %8.4f\n", *(*amat+ind+0), *(*amat+ind+1), *(*amat+ind+2), *(*amat+ind+3), *(*amat+ind+4));
  ind += npar;
  *(*amat+ind+0)= -n3*n12-n3+n32*n3;
  *(*amat+ind+1)= -2.*n1*n2*n3;
  *(*amat+ind+2)= n1-2.*n1*n32;
  *(*amat+ind+3)= -n3*n22-n3+n32*n3;
  *(*amat+ind+4)= n2-2.*n2*n32;
  //fprintf(stderr,"%8.4f %8.4f %8.4f %8.4f %8.4f\n", *(*amat+ind+0), *(*amat+ind+1), *(*amat+ind+2), *(*amat+ind+3), *(*amat+ind+4));
  /* increment counter and make room for more */
  *nobs = *nobs + 1;
  /*  */
  *slick = (BC_CPREC *)realloc(*slick,sizeof(BC_CPREC)*ndim*     (*nobs+1));
  if(!slick)BC_MEMERROR("assign to Michael mat, slick");
  *amat = (BC_CPREC *) realloc(*amat, sizeof(BC_CPREC)*ndim*npar*(*nobs+1));
  if(!amat)BC_MEMERROR("assign to Michael mat, amat");
}

/*

   known fault planes, as for field fault-slip data where the plane
   and the slip sense are measured: Michael (1984) inversion on the
   FIRST plane of each 6-block of angles only, no nodal plane sweep.

   point estimate from all data (tensor norm normalized), and a
   bootstrap estimate of the uncertainty from nboot resamples of the
   events with replacement (as in Michael, 1987). each resample is
   normalized before the statistics are computed

   input:

   nquakes   number of events
   angles    6 * nquakes, strike/dip/rake of the measured plane first,
             radians
   weights   nquakes
   nboot     number of bootstrap resamples, < 2 for none
   seed      random number seed

   output:

   stress[6]      normalized stress tensor, r,t,p, tension positive
   sig_stress[6]  bootstrap standard deviation of each component
   std_azi        bootstrap circular standard deviation of the azimuth
                  of the most compressive horizontal axis, degrees
   std_phi        bootstrap standard deviation of the shape ratio phi
                  (see stress_shape_ratio_phi)

   uncertainties are NAN if nboot < 2 or fewer than two resamples
   gave a finite solution

*/
void solve_stress_michael_known_plane(int nquakes, BC_CPREC *angles, BC_CPREC *weights,
				      int nboot, long int *seed,
				      BC_CPREC *stress, BC_CPREC *sig_stress,
				      BC_CPREC *std_azi, BC_CPREC *std_phi)
{
  BC_CPREC *rangles,*rweights;
  BC_CPREC bstress[6],sum[6],sum2[6];
  BC_CPREC azi,phi,c2sum,s2sum,rbar,phisum,phisum2;
  int iboot,nvalid,j,j6,idx,k;
  BC_BOOLEAN finite_sol;

  solve_stress_michael_specified_plane(nquakes,angles,weights,stress,BC_TRUE);
  for(k=0;k < 6;k++)
    sig_stress[k] = NAN;
  *std_azi = NAN;
  *std_phi = NAN;
  if(nboot < 2)
    return;

  rangles  = (BC_CPREC *)malloc(sizeof(BC_CPREC)*6*nquakes);
  rweights = (BC_CPREC *)malloc(sizeof(BC_CPREC)*nquakes);
  if((!rangles) || (!rweights))
    BC_MEMERROR("solve_stress_michael_known_plane");
  for(k=0;k < 6;k++){
    sum[k] = 0.0;
    sum2[k] = 0.0;
  }
  c2sum = 0.0;
  s2sum = 0.0;
  phisum = 0.0;
  phisum2 = 0.0;
  nvalid = 0;
  for(iboot=0;iboot < nboot;iboot++){
    /* draw nquakes events with replacement */
    for(j=j6=0;j < nquakes;j++,j6+=6){
      idx = (int)(BC_RGEN(seed) * (BC_CPREC)nquakes);
      if(idx >= nquakes)
	idx = nquakes - 1;
      memcpy((rangles+j6),(angles+idx*6),6*sizeof(BC_CPREC));
      rweights[j] = weights[idx];
    }
    solve_stress_michael_specified_plane(nquakes,rangles,rweights,bstress,BC_TRUE);
    /* resamples with too few distinct planes can be singular */
    finite_sol = BC_TRUE;
    for(k=0;k < 6;k++)
      if(!finite(bstress[k]))
	finite_sol = BC_FALSE;
    if(!finite_sol)
      continue;
    for(k=0;k < 6;k++){
      sum[k]  += bstress[k];
      sum2[k] += bstress[k]*bstress[k];
    }
    /* axial data: average doubled angles */
    azi = BC_D2R(stress_horizontal_azimuth(bstress));
    c2sum += cos(2.0*azi);
    s2sum += sin(2.0*azi);
    phi = stress_shape_ratio_phi(bstress);
    phisum  += phi;
    phisum2 += phi*phi;
    nvalid++;
  }
  if(nvalid > 1){
    for(k=0;k < 6;k++)
      sig_stress[k] = std_quick(nvalid,sum[k],sum2[k]);
    rbar = sqrt(c2sum*c2sum + s2sum*s2sum)/(BC_CPREC)nvalid;
    if(rbar > 1.0)
      rbar = 1.0;
    if(rbar > 0)
      *std_azi = BC_R2D(sqrt(-2.0*log(rbar))/2.0);
    else
      *std_azi = 90.0;
    *std_phi = std_quick(nvalid,phisum,phisum2);
  }
  if(nvalid < nboot)
    fprintf(stderr,"solve_stress_michael_known_plane: %i out of %i bootstrap resamples not finite, skipped\n",
	    nboot-nvalid,nboot);
  free(rangles);
  free(rweights);
}

/*

   mean angle, in degrees, between the observed slip vector and the
   shear traction predicted by stress (r,t,p storage, any trace) on
   the FIRST plane of each 6-block of angles, weighted by weights.
   uses the same fault normal and slip vector as the Michael design
   matrix (michael_plane_rows), so a perfect fit gives zero

*/
BC_CPREC michael_mean_misfit_angle(int nquakes, BC_CPREC *angles, BC_CPREC *weights,
				   BC_CPREC *stress)
{
  BC_CPREC a[3][5],sl[3],x[5],tau[3],tnorm,dotp,trace3,wsum,asum;
  int iquake,iquake6,i,k;

  /* Michael parameters EE, EN, EU, NN, NU of the deviatoric tensor */
  trace3 = (stress[BC_RR]+stress[BC_TT]+stress[BC_PP])/3.0;
  x[0] =  stress[BC_PP] - trace3;
  x[1] = -stress[BC_TP];
  x[2] =  stress[BC_RP];
  x[3] =  stress[BC_TT] - trace3;
  x[4] = -stress[BC_RT];
  wsum = 0.0;
  asum = 0.0;
  for(iquake=iquake6=0;iquake < nquakes;iquake++,iquake6+=6){
    michael_plane_rows((angles+iquake6),a,sl);
    for(i=0;i < 3;i++){
      tau[i] = 0.0;
      for(k=0;k < 5;k++)
	tau[i] += a[i][k]*x[k];
    }
    tnorm = sqrt(tau[0]*tau[0] + tau[1]*tau[1] + tau[2]*tau[2]);
    if(tnorm > 0)
      dotp = (tau[0]*sl[0] + tau[1]*sl[1] + tau[2]*sl[2])/tnorm;
    else
      dotp = 0.0;		/* no shear traction, counts as 90 degrees */
    if(dotp > 1.0)
      dotp = 1.0;
    if(dotp < -1.0)
      dotp = -1.0;
    asum += weights[iquake] * BC_R2D(acos(dotp));
    wsum += weights[iquake];
  }
  if(wsum > 0)
    return asum/wsum;
  else
    return NAN;
}

/*

   azimuth, in degrees from north within [0,180), of the most
   compressive principal axis of the horizontal part of a stress
   tensor (r,t,p storage, tension positive), i.e. a simple SHmax
   estimate from the 2 x 2 horizontal sub-tensor

*/
BC_CPREC stress_horizontal_azimuth(BC_CPREC *stress)
{
  BC_CPREC snn,see,sne,azi;
  snn =  stress[BC_TT];
  see =  stress[BC_PP];
  sne = -stress[BC_TP];
  /* direction of the largest (least compressive) horizontal eigenvalue */
  azi = 0.5*atan2(2.0*sne,snn-see);
  /* most compressive axis is perpendicular */
  azi = BC_R2D(azi) + 90.0;
  while(azi < 0)
    azi += 180.0;
  while(azi >= 180.0)
    azi -= 180.0;
  return azi;
}

/*

   shape ratio phi = (s2 - s3)/(s1 - s3) with s1 the most compressive
   and s3 the least compressive principal stress (stress tensor in
   r,t,p storage, tension positive). phi = 0 for s2 = s3, 1 for s2 =
   s1. note that the Vavrycuk routines report R = 1 - phi

*/
BC_CPREC stress_shape_ratio_phi(BC_CPREC *stress)
{
  BC_CPREC eval[3],evec[9],tmp[6],denom;
  int k;
  for(k=0;k < 6;k++)
    tmp[k] = stress[k];
  calc_eigensystem_vec6(tmp,eval,evec,BC_FALSE,BC_FALSE); /* ascending */
  denom = eval[0] - eval[2];
  if(fabs(denom) < BC_EPS)
    return NAN;
  return (eval[1] - eval[2])/denom;
}
