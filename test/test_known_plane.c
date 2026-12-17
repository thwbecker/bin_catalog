#include "catalog.h"
/*
   checks of the known fault plane (fault-slip data) Michael
   inversion and its helpers:

   - SHmax azimuth and shape ratio phi of constructed tensors
   - zero misfit angle for the tensor that generated the slip data
   - the inversion recovers the generating tensor closely (the
     Michael method assumes similar shear traction magnitudes on all
     planes, so recovery is not exact for random planes)
   - reversing the slip sense of all data reverses the tensor
   - the bootstrap returns finite, small uncertainties

   returns the number of failures
*/
#define NQ 60

static int check(char *name, double val, double ref, double tol)
{
  double d;
  d = fabs(val - ref);
  printf("%-60s %10.6f ref %10.6f %s\n",name,val,ref,(d <= tol)?("PASS"):("FAIL"));
  return (d <= tol)?(0):(1);
}

/*
   tensor in r,t,p storage from principal values and the horizontal
   azimuth az3 [deg] of the axis with value v3; vh is the value of the
   other horizontal axis, vv the vertical one. trace removed
*/
static void make_tensor(double vv, double v3, double vh, double az3, double *t)
{
  double h3e,h3n,hpe,hpn,see,snn,sen,suu,tr;
  h3e = sin(BC_D2R(az3));
  h3n = cos(BC_D2R(az3));
  hpe = sin(BC_D2R(az3+90.0));
  hpn = cos(BC_D2R(az3+90.0));
  see = v3*h3e*h3e + vh*hpe*hpe;
  snn = v3*h3n*h3n + vh*hpn*hpn;
  sen = v3*h3e*h3n + vh*hpe*hpn;
  suu = vv;
  tr = (see + snn + suu)/3.0;
  t[BC_RR] = suu - tr;
  t[BC_RT] = 0.0;		/* -nu */
  t[BC_RP] = 0.0;		/*  eu */
  t[BC_TT] = snn - tr;
  t[BC_TP] = -sen;
  t[BC_PP] = see - tr;
}

/*
   Aki & Richards rake [rad] of the hanging wall slip parallel to the
   shear traction of tensor t on the plane strike, dip [rad], same
   conventions as the Michael design matrix
*/
static double wallace_bott_rake(double *t, double strike, double dip)
{
  double z,ne,nn,nu,te,tn,tu,sn,he,hn,hu,ese,esn,eue,eun,euu;
  double see,snn,suu,sen,seu,snu;
  see =  t[BC_PP];
  snn =  t[BC_TT];
  suu =  t[BC_RR];
  sen = -t[BC_TP];
  seu =  t[BC_RP];
  snu = -t[BC_RT];
  z = strike + M_PI/2.0;
  ne = sin(z)*sin(dip);
  nn = cos(z)*sin(dip);
  nu = cos(dip);
  te = see*ne + sen*nn + seu*nu;
  tn = sen*ne + snn*nn + snu*nu;
  tu = seu*ne + snu*nn + suu*nu;
  sn = te*ne + tn*nn + tu*nu;
  he = te - sn*ne;
  hn = tn - sn*nn;
  hu = tu - sn*nu;
  ese = sin(strike);
  esn = cos(strike);
  eue = -sin(z)*cos(dip);
  eun = -cos(z)*cos(dip);
  euu = sin(dip);
  return atan2(he*eue + hn*eun + hu*euu, he*ese + hn*esn);
}

/* normalized contraction of two tensors, 1 for parallel */
static double tdot(double *a, double *b)
{
  double ab,aa,bb;
  ab = a[0]*b[0] + 2*a[1]*b[1] + 2*a[2]*b[2] + a[3]*b[3] + 2*a[4]*b[4] + a[5]*b[5];
  aa = a[0]*a[0] + 2*a[1]*a[1] + 2*a[2]*a[2] + a[3]*a[3] + 2*a[4]*a[4] + a[5]*a[5];
  bb = b[0]*b[0] + 2*b[1]*b[1] + 2*b[2]*b[2] + b[3]*b[3] + 2*b[4]*b[4] + b[5]*b[5];
  return ab/sqrt(aa*bb);
}

int main(void)
{
  long int seed = -13;
  int i,k,fail;
  double t[6],ks[6],ks2[6],dks[6],mks[6],w[NQ],ang[6*NQ],ang2[6*NQ];
  double phi,std_azi,std_phi,mis,azi;

  fail = 0;
  /* normal faulting, s3 horizontal at N30E, phi 0.3 */
  phi = 0.3;
  make_tensor(-1.0, 1.0, 1.0 + phi*(-2.0), 30.0, t);
  fail += check("SHmax azimuth, normal faulting, s3 at N30E",stress_horizontal_azimuth(t),120.0,1e-8);
  fail += check("shape ratio phi, normal faulting",stress_shape_ratio_phi(t),phi,1e-8);
  /* strike-slip, s3 at N100E, s1 at N10E */
  make_tensor(1.0 + 0.6*(-2.0), 1.0, -1.0, 100.0, t);
  fail += check("SHmax azimuth, strike-slip, s3 at N100E",stress_horizontal_azimuth(t),10.0,1e-8);
  fail += check("shape ratio phi, strike-slip",stress_shape_ratio_phi(t),0.6,1e-8);

  /* synthetic slip data from the normal faulting tensor */
  make_tensor(-1.0, 1.0, 1.0 + phi*(-2.0), 30.0, t);
  for(i=0;i < NQ;i++){
    ang[6*i]   = ran2(&seed)*2.0*M_PI;
    ang[6*i+1] = BC_D2R(30.0 + ran2(&seed)*50.0);
    ang[6*i+2] = wallace_bott_rake(t,ang[6*i],ang[6*i+1]);
    find_alt_plane(ang[6*i],ang[6*i+1],ang[6*i+2],(ang+6*i+3),(ang+6*i+4),(ang+6*i+5));
    w[i] = 1.0;
  }
  mis = michael_mean_misfit_angle(NQ,ang,w,t);
  fail += check("misfit angle of the generating tensor [deg]",mis,0.0,1e-6);

  solve_stress_michael_known_plane(NQ,ang,w,200,&seed,ks,dks,&std_azi,&std_phi);
  fail += check("known plane inversion vs generating tensor, dot > 0.99",
		(tdot(ks,t) > 0.99)?(1.0):(0.0),1.0,0.0);
  azi = stress_horizontal_azimuth(ks);
  fail += check("known plane SHmax azimuth within 5 deg of 120",
		(fabs(azi-120.0) < 5.0)?(1.0):(0.0),1.0,0.0);
  fail += check("bootstrap SHmax std finite and < 10 deg",
		(finite(std_azi) && (std_azi < 10.0))?(1.0):(0.0),1.0,0.0);
  fail += check("bootstrap phi std finite and < 0.2",
		(finite(std_phi) && (std_phi < 0.2))?(1.0):(0.0),1.0,0.0);
  for(k=0;k < 6;k++){
    if(!finite(dks[k]))
      fail += check("bootstrap component std finite",0.0,1.0,0.0);
  }
  /* reversed slip sense on all planes gives the reversed tensor */
  for(i=0;i < NQ;i++){
    for(k=0;k < 6;k++)
      ang2[6*i+k] = ang[6*i+k];
    ang2[6*i+2] = ang[6*i+2] + M_PI;
  }
  solve_stress_michael_known_plane(NQ,ang2,w,0,&seed,ks2,dks,&std_azi,&std_phi);
  for(k=0;k < 6;k++)
    mks[k] = -ks[k];
  fail += check("reversed slip sense reverses the tensor (dot)",tdot(ks2,mks),1.0,1e-10);
  fail += check("no bootstrap gives NaN uncertainty",(isnan(std_azi))?(1.0):(0.0),1.0,0.0);
  return fail;
}
