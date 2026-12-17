/* bin_catalog.c */
/* bvalue.c */
void calc_b_value_bpos_mc(double *, long int, double, double, double *);
void calc_b_value_bpos(double *, long int, double, double *);
void calc_b_value_marzocci(double *, long int, double, double, double *, double *);
void calc_b_value_thomas(double *, long int, double, double, double *, double *);
void calc_b_value_ml(double *, long int, double, double *, double *);
/* calc_aux_plane.c */
/* calc_gr.c */
/* calc_gr_time.c */
void calc_gr_switch(double *, long, double, double, double *, double *, int);
/* eigen.c */
void calc_eigensystem_vec6(double *, double *, double *, unsigned short, unsigned short);
void calc_eigensystem_sym_3x3(double [3][3], double *, double *, unsigned short, unsigned short);
void calc_eigensystem_sym_9(double *, double *, double *, unsigned short, unsigned short);
void indexx(int, double *, int *);
/* eigen_3ds_simple.c */
/* eigen_driver.c */
/* fault_eq.c */
void stridip(double, double, double, double *, double *);
void find_alt_plane(double, double, double, double *, double *, double *);
void aki2mom(double, double, double, double, double *, double *);
double mean_hor_strain(double *);
double mag2mom(double);
double mom2mag(double);
double mag2pot(double);
double scalar_mom(double *);
/* geo_kdtree.c */
geo_search_t *geo_search_create(int);
void geo_search_destroy(geo_search_t *);
int geo_search_add_point(geo_search_t *, double, double, int);
result_array_t *geo_search_query_radius(geo_search_t *, double, double, double);
result_array_t *geo_search_query_k_nearest(geo_search_t *, double, double, int);
result_array_t *geo_search_query_k_nearest_within(geo_search_t *, double, double, int, double);
result_array_t *result_array_create(int);
void result_array_add(result_array_t *, geo_point_t, double);
void result_array_destroy(result_array_t *);
int compare_by_distance(const void *, const void *);
void print_results(result_array_t *);
/* handle_catalog.c */
void relocate_catalog(struct cat *, struct cat *, struct cat *);
void kostrov_set_defaults(struct kostrov_sum *);
void sum_kostrov_bins(struct cat *, unsigned short, int, unsigned short);
void assemble_bins_based_on_distance(struct cat *, unsigned short, int, unsigned short);
void sum_smoothed_seismicity(struct cat *, int);
void make_histogram(double *, int, double, double *, double *, int **, double **, int *);
void print_histogram(int *, double *, int, FILE *);
void setup_kostrov_grid(struct cat *, int);
void setup_kostrov_points(struct cat *, int, FILE *);
void clear_bins(struct cat *);
void print_kostrov_bins(struct cat *, char *, unsigned short);
void print_stress_tensors(struct cat *, char *);
void print_known_plane_stress(struct cat *, char *);
double kostrov_bdlon(int, struct kostrov_sum *);
double kostrov_bdlat(int, struct kostrov_sum *);
void print_summed_moment(struct cat *, char *);
void merge_catalog(struct cat *, struct cat *, struct cat *, double, double);
int print_catalog(char *, struct cat *, int);
int read_catalog(char *, struct cat *, int, unsigned short);
void copy_quake(struct qke *, struct qke *);
char *mode_name(int);
int read_quake(FILE *, struct qke *, int,int *);
void print_quake(FILE *, struct qke, int);
int read_quake_aki(FILE *, struct qke *,int *);
int read_quake_cmt(FILE *, struct qke *, int *);
int read_quake_eng(FILE *, struct qke *, int *);
void print_quake_aki(FILE *, struct qke);
void print_quake_cmt(FILE *, struct qke);
void print_quake_cmt_fp(FILE *, struct qke);
void create_catalog(struct cat *, long int);
void make_room_for_quake(struct cat *);
double quake_weight(double, double, double, int);
double quake_scale_lkm(double);
void add_quake_to_bin_list(unsigned int, struct bn *, double);
void assign_quake_angles(struct qke *, double *);
void swap_angles(double *);
void swap(double *, double *);
unsigned short quake_qualified(double, double, double, double, double, double);
/* handle_catalog_gmt.c */
void tensor2fpangle(double *, double *, double *, double *, double *, double *, double *);
void GMT_momten2axe(struct M_TENSOR, struct AXIS *, struct AXIS *, struct AXIS *);
void axe2dc(struct AXIS, struct AXIS, struct nodal_plane *, struct nodal_plane *);
double computed_rake2(double, double, double, double, double);
int GMT_jacobi(double *, int *, int *, double *, double *, double *, double *, int *);
/* linalg_misc_geo.c */
double gamma_clvd(double *);
double rclvd(double *);
int eigen_values_3dsym_vec6(double *, double *);
double det3x3(double [3][3]);
void ranger(double *);
double max_x_from_int_vector(double *, int *, int);
void rotate_vec6(double *, double *, double, double, double);
void sixsymtomat(double *, double [3][3]);
void mattosixsym(double [3][3], double *);
void get_gen_rot(double [3][3], double, double, double);
void rotate_mat(double [3][3], double [3][3], double [3][3]);
double trace6(double *);
void remove_trace(double *);
double distance_cart(double, double, double, double);
double distance_geo(double, double, double, double, double, double);
double distance(struct cat *, struct cat *, int, int);
void get_index_vector(int **, int, int, long *);
void normalize_tens6(double *, double *);
void max_normalize_tens6(double *, double *);
void max_ev_normalize_tens6(double *, double *);
double tensor6_norm(double *);
void tens6to3by3(double *, double [3][3]);
double std_quick(int, double, double);
double ran2(long int *);
double gauss_ran(long int *, double);
double gasdev(long int *);
FILE *myopen(char *, char *, char *);
void sincos(double, double *, double *);
int use_quake_based_on_angles(struct qke *);
/* m02dcfp.c */
/* m02mag.c */
/* merge_catalog.c */
/* michael_leasq.c */
void michael_leasq(double *, int, int, double *, double *, double *, double *, double *);
int michael_gaus(double *, int, double *, double *);
double dabs(double);
void michael_atransa(double *, int, int, double *);
void michael_atransb(double *, int, int, double *, double *);
void michael_sigsq(double *, int, int, double *, double *, double *);
/* nsample_catalog.c */
/* solve_stress_one_bin.c */
/* stress_inversion.c */
void calc_stress_tensor_for_kbins(struct cat *);
/* stress_inversion_michael.c */
void solve_stress_michael_random_sweep(int, double *, double *, double *, double *, long int *, int);
void solve_stress_michael_specified_plane(int, double *, double *, double *, unsigned short);
void solve_stress_michael_known_plane(int, double *, double *, int, long int *, double *, double *, double *, double *);
double michael_mean_misfit_angle(int, double *, double *, double *);
double stress_horizontal_azimuth(double *);
double stress_shape_ratio_phi(double *);
void michael_solve_lsq(int, int, int, double *, double *, double *, double *);
void my6stress2m3x3(double *, double [3][3]);
void michael_assign_to_matrix(double *, int *, double **, double **);
void michael_plane_normal_eq(const double *, double, double *);
void michael_setup_normal_eq(int, double *, double *, double *);
void michael_normal_eq_solve(const double *, double *);
/* stress_inversion_vavrycuk.c */
void vavrycuk_eigen(const double *, double *, double *, double *, double *);
void vavrycuk_eigen_eispack(const double *, double *, double *, double *, double *);
void vavrycuk_plane_inst(const double *, const double *, const double *, double, double, double, const double *, double *);
void vavrycuk_select_planes(int, double *, double, double *, double *, double *);
void vavrycuk_average_instability(int, double *, double *, double, double *, double *);
void stress_inversion_vavrycuk(int, double *, double *, double, double, double, int, int, long int *, double *, double *, double *, double *, double *, int);
void vavrycuk_friction_error(int, double *, double *, double, double, double, int, int, int, long int *, double *, double *, double *, double *, double *);
void calc_misfits_from_single_angle_set(double *, double *, int, double *);
void slip_deviation_mmat_single(double [3][3], double *, double *, double *);
double slip_dev_dotp(double *, double *, double [3][3]);
/* test_eigen.c */
/* test_kdtree.c */
void demo2(void);
