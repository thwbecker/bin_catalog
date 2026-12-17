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

   known plane quantities for one bin that need no random numbers,
   computed right after the focal mechanism type inversions of that
   bin (catalog->known_plane set, the first plane of each event is
   the measured fault plane):

   kmisfit[1..2]   mean misfit angle on the measured planes of the
                   randomized Michael tensor s and of the Vavrycuk
                   fixed friction tensor def_s
   vfrac           fraction of events for which the Vavrycuk fixed
                   friction inversion selected the measured plane;
                   sel holds its selected planes (selected plane
                   first), NULL if not computed

*/
static void known_plane_diagnostics_for_bin(struct bn *bin, int n, BC_CPREC *angles,
					    BC_CPREC *weights, BC_CPREC *sel)
{
  int j,j6,nsame;
  bin->kmisfit[1] = michael_mean_misfit_angle(n,angles,weights,bin->s);
  if(sel){
    bin->kmisfit[2] = michael_mean_misfit_angle(n,angles,weights,bin->def_s);
    nsame = 0;
    for(j=j6=0;j < n;j++,j6+=6){
      /* sel is a copy of angles with the planes swapped where the
	 second plane was selected, so equality is exact */
      if((sel[j6] == angles[j6]) && (sel[j6+1] == angles[j6+1]) &&
	 (sel[j6+2] == angles[j6+2]))
	nsame++;
    }
    bin->vfrac = (BC_CPREC)nsame/(BC_CPREC)n;
  }else{
    bin->kmisfit[2] = NAN;
    bin->vfrac = NAN;
  }
}

/*

   Michael inversion on the measured planes with bootstrap
   uncertainty for one bin: ks, dks, kstd_azi, kstd_phi, kmisfit[0]

*/
static void known_plane_stress_for_bin(struct bn *bin, int n, BC_CPREC *angles,
				       BC_CPREC *weights, long int *seed)
{
  solve_stress_michael_known_plane(n,angles,weights,BC_KNOWN_NBOOT,seed,
				   bin->ks,bin->dks,&bin->kstd_azi,&bin->kstd_phi);
  bin->kmisfit[0] = michael_mean_misfit_angle(n,angles,weights,bin->ks);
}

/*

   assign the angles and weights of the events of a bin, resizing the
   arrays as needed

*/
static void assign_bin_angles(struct cat *catalog, struct bn *bin,
			      BC_CPREC **angles, BC_CPREC **weights)
{
  int j,j6,iq;
  *angles = (BC_CPREC *)realloc(*angles,bin->n*6*sizeof(BC_CPREC));
  *weights = (BC_CPREC *)realloc(*weights,bin->n*sizeof(BC_CPREC));
  if((!(*angles)) || (!(*weights)))
    BC_MEMERROR("assign_bin_angles");
  for(j=j6=0;j < bin->n;j++,j6+=6){
    (*weights)[j] = bin->weight[j];
    iq = (int)bin->quake[j];
    assign_quake_angles((catalog->quake+iq),(*angles+j6));
  }
}

/* 
   
   compute the stress tensor as expected from a Michael (1984, 1987)
   inversion for each bin, using the assigned weights, and possibly add Vavrychuk style
   
*/
void calc_stress_tensor_for_kbins(struct cat *catalog)
{
  struct kostrov_sum *kostrov;
  int i,j,j6,iq,opt;
  BC_CPREC *angles,*weights,*sel,adotp[2],shape_ratio,fopt,mdotp,fmin,fmax,finc;
  BC_CPREC fr_best, fr_mean, fr_std, fr_16, fr_84;
  BC_BOOLEAN calc_fric_uncertainty;
  long int kseed = -7;		/* seed for the known plane bootstrap, see below */
#ifdef DEBUG
  int k;
  BC_CPREC dotp[2];
#endif
  kostrov = catalog->sum;
  if(catalog->use_friction_solve > 4){ /* unsigned, negative input wraps */
    fprintf(stderr,"calc_stress_tensor_for_kbins: friction solve mode %i undefined, use 0...4\n",
	    catalog->use_friction_solve);
    exit(-1);
  }
  angles = (BC_CPREC *)malloc(6*sizeof(BC_CPREC));
  weights = (BC_CPREC *)malloc(sizeof(BC_CPREC));
  sel = NULL;			/* Vavrycuk plane selection, only for known planes */

  for(i=0;i < kostrov->nxny;i++){	
    /* 
       
       for each bin, pass all events with their two fault planes

    */
    if(kostrov->bin[i].n >= kostrov->nmin){	/* five parameters, at least nmin events */
#ifdef DEBUG
      fprintf(stderr,"bin %05i: %g, %g working on stress inversion, N %i\n",
	      i, kostrov_bdlon(i,kostrov),kostrov_bdlat(i,kostrov),kostrov->bin[i].n);
#endif
      angles = (BC_CPREC *)realloc(angles,kostrov->bin[i].n*6*sizeof(BC_CPREC));
      weights = (BC_CPREC *)realloc(weights,kostrov->bin[i].n*sizeof(BC_CPREC));
      if(catalog->known_plane && catalog->use_friction_solve){
	sel = (BC_CPREC *)realloc(sel,kostrov->bin[i].n*6*sizeof(BC_CPREC));
	if(!sel)
	  BC_MEMERROR("calc_stress_tensor_for_kbins");
      }

      for(j=j6=0;j < kostrov->bin[i].n;j++,j6+=6){ /* assign */
	weights[j] = kostrov->bin[i].weight[j]; /* weight of this
						   earthquake in the
						   bin */
	iq = (int)kostrov->bin[i].quake[j]; /* number of this earthquake */
	assign_quake_angles((catalog->quake+iq),(angles+j6));
#ifdef DEBUG
	for(k=0;k<6;k++)
	  if(!finite(angles[j6+k])){
	    fprintf(stderr,"calc_stress_tensor_for_kbins: ERROR: quake %i angle %i not finite: %g\n",
		    iq,k,angles[j6+k]);
	    exit(-1);
	  }
#endif
      }
      /* randomized Michael: point estimate s and Monte Carlo uncertainty ds */
      solve_stress_michael_random_sweep(kostrov->bin[i].n,angles,weights,kostrov->bin[i].s,
					kostrov->bin[i].ds,&catalog->seed,BC_MICHAEL_RSWEEP_MAX);
      /* instability of the Michael stress, MATLAB/Vavrycuk convention  */
      vavrycuk_average_instability(kostrov->bin[i].n,angles,weights,BC_FRIC_DEF,kostrov->bin[i].s,adotp);
      kostrov->bin[i].dotp[0] = adotp[0];
      
#ifdef DEBUG
      calc_misfits_from_single_angle_set(kostrov->bin[i].s,angles,kostrov->bin[i].n, dotp);
      fprintf(stderr,"srandom:          %6.3f %6.3f %6.3f %6.3f %6.3f %6.3f\tdotp: %7.5f a%7.5f\tdotp: %7.5f %7.5f\n",
	      kostrov->bin[i].s[0],kostrov->bin[i].s[1],kostrov->bin[i].s[2],kostrov->bin[i].s[3],
	      kostrov->bin[i].s[4],kostrov->bin[i].s[5],
	      dotp[0],dotp[1],adotp[0],adotp[1]);
#endif
      if(catalog->use_friction_solve){
	/* Vavrycuk , default fixed friction -> def_s, dotp[1] */
	stress_inversion_vavrycuk(kostrov->bin[i].n,angles,weights,BC_FRIC_DEF,BC_FRIC_DEF,1.0,
				BC_VI_ITER,BC_VI_NREAL,&catalog->seed,
				kostrov->bin[i].def_s,&shape_ratio,&fopt,&mdotp,sel,
				BC_STRESS_NORM_TENSOR);
	kostrov->bin[i].dotp[1] = mdotp;
      }
      if(catalog->use_friction_solve > 1){
	/* best friction by scan -> best_s, best_fric, dotp[2].
	   scan range mirrors the old optimize flag (use_friction_solve-1):
	   use_friction_solve 2: 0..1, 3: 0.2..0.8, 4: 0..1 with uncertainty.
	   mode 1 (fixed friction only) skips the scan, its best_s is not
	   printed */
	opt = catalog->use_friction_solve - 1;
	if(opt == 2){		/* use_friction_solve == 3 */
	  fmin = 0.2; fmax = 0.8; finc = BC_FRIC_SCAN_INC2;calc_fric_uncertainty = BC_FALSE;
	}else{			/* use_friction_solve == 2 or 4 */
	  fmin = 0.0; fmax = 1.0; finc = BC_FRIC_SCAN_INC;
	  calc_fric_uncertainty = (opt == 3)?(BC_TRUE):(BC_FALSE);
	}
	/* best solution from scan */
	stress_inversion_vavrycuk(kostrov->bin[i].n,angles,weights,fmin,fmax,finc,
				  BC_VI_ITER,BC_VI_NREAL,&catalog->seed,
				  kostrov->bin[i].best_s,&shape_ratio,&fr_best,
				  &mdotp,NULL,BC_STRESS_NORM_TENSOR);
	kostrov->bin[i].best_fric = fr_best;
	if(calc_fric_uncertainty){
	  vavrycuk_friction_error(kostrov->bin[i].n, angles, weights,fmin,fmax,finc,
				  BC_VI_ITER, BC_VI_NREAL, BC_VI_MC_ERR, &catalog->seed,
				  &fr_best, &fr_mean, &fr_std, &fr_16, &fr_84);
	  kostrov->bin[i].mean_best_fric = fr_mean; /* replace with mean */
	  kostrov->bin[i].std_best_fric = fr_std; 
	}else{
	  kostrov->bin[i].mean_best_fric = NAN; 
	  kostrov->bin[i].std_best_fric = NAN; 
	}
	kostrov->bin[i].dotp[2] = mdotp;
      }
      if(catalog->known_plane){
	/* diagnostics without random numbers */
	known_plane_diagnostics_for_bin((kostrov->bin+i),kostrov->bin[i].n,angles,weights,
					(catalog->use_friction_solve)?(sel):(NULL));
      }
    }
  }
  if(catalog->known_plane){
    /*
       the bootstrap of the known plane inversion is run in a second
       pass, after the focal mechanism type inversions of all bins.
       ran2 keeps part of its state in static variables that are
       shared between all seeds, so interleaving the bootstrap with
       the bin loop above would change the random sequences, and hence
       the results, of the focal mechanism type inversions of later
       bins. the first call with the negative kseed reinitializes
       ran2, so the bootstrap results do not depend on the draws
       before
    */
    for(i=0;i < kostrov->nxny;i++){
      if(kostrov->bin[i].n < kostrov->nmin)
	continue;
      assign_bin_angles(catalog,(kostrov->bin+i),&angles,&weights);
      known_plane_stress_for_bin((kostrov->bin+i),kostrov->bin[i].n,angles,weights,&kseed);
    }
  }
  free(angles);free(weights);
  if(sel)
    free(sel);
}

