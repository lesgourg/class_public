"""
Define headers for the part of the module 'classy' called 'classy_auto',
which is a semi-automatic-generated Cython wrapper of the CLASS C code.
The module 'classy' inherits from its properties and
completes them with the end-user functions defined manually in classy.py
Author: Fynn Janssen, July 2025
"""

##############################################################
#     AUTOMATICALLY GENERATED FILE! NEVER EDIT MANUALLY!     #
##############################################################
# This file is re-generated at each build 'pip install .',   #
# when setup.py calls generate_new_wrapper(), which executes #
# python/classy_auto_gen/generator/generate_main.py,         #
# which executes
# python python/classy_auto_gen/generator/generate_pxd.py.   #
# If you made changes in CLASS, they will automatically      #
# be applied to this file in the next build.                 #
#                                                            #
# To change/add functionalities in 'classy', you simply      #
# need to edit python/classy/classy.py                       #
#                                                            #
# (For advanced structural changes in 'classy_auto', you     #
# would need to edit some files in                           #
# python/classy_auto_gen/generator/)                         #
#                                                            #
# More details in: https://class-code.readthedocs.io         #
##############################################################

cdef extern from 'class.h':
    cdef char[10] _VERSION_
    ctypedef char FileArg[40]
    ctypedef char* ErrorMsg
    ctypedef char FileName[256]
    enum: _ARGUMENT_LENGTH_MAX_
    enum: _BASEPATHSIZE_
    enum: _COLUMNWIDTH_
    enum: _ERRORMSGSIZE_
    enum: _FILENAMESIZE_
    enum: _LINE_LENGTH_MAX_
    enum: _MAXTITLESTRINGLENGTH_
    enum: _MAX_DETECTOR_NAME_LENGTH_
    enum: _MAX_IT_
    enum: _MAX_NUMBER_OF_K_FILES_
    enum: _MAX_NUM_EXTRAPOLATION_
    enum: _OUTPUTPRECISION_
    enum: _QUADRATURE_MAX_
    enum: _QUADRATURE_MAX_BG_
    enum: _SELECTION_FILE_LINE_LENGTH_MAX_
    enum: _SELECTION_NUM_MAX_
    enum: _SUFFIXNAMESIZE_
    enum: _Z_PK_NUM_MAX_

    cdef int _FAILURE_
    cdef int _FALSE_
    cdef int _TRUE_
    cdef double _Mpc_over_m_
    cdef double _c_
    cdef double _G_
    cdef double _eV_

    int input_read_from_file(void*, void*, void*, void*, void*, void*, void*, void*, void*, void*, void*, void*, char*)

    void background_free(void*)
    void thermodynamics_free(void*)
    void perturbations_free(void*)
    void primordial_free(void*)
    void fourier_free(void*)
    void transfer_free(void*)
    void harmonic_free(void*)
    void lensing_free(void*)
    void distortions_free(void*)

    void background_free_input(void*)
    void thermodynamics_free_input(void*)
    void perturbations_free_input(void*)

    # enum's from the background module
    cdef enum equation_of_state:
        CLP
        EDE

    cdef enum varconst_dependence:
        varconst_none
        varconst_instant

    cdef enum vecback_format:
        short_info
        normal_info
        long_info

    cdef enum interpolation_method:
        inter_normal
        inter_closeby

    # enum's from the thermodynamics module
    cdef enum recombination_algorithm:
        recfast
        hyrec

    cdef enum reionization_parametrization:
        reio_none
        reio_camb
        reio_bins_tanh
        reio_half_tanh
        reio_many_tanh
        reio_inter

    cdef enum reionization_z_or_tau:
        reio_z
        reio_tau

    # enum's from the perturbations module
    cdef enum tca_flags:
        tca_on
        tca_off

    cdef enum rsa_flags:
        rsa_off
        rsa_on

    cdef enum tca_idm_dr_flags:
        tca_idm_dr_on
        tca_idm_dr_off

    cdef enum rsa_idr_flags:
        rsa_idr_off
        rsa_idr_on

    cdef enum ufa_flags:
        ufa_off
        ufa_on

    cdef enum ncdmfa_flags:
        ncdmfa_off
        ncdmfa_on

    cdef enum tca_method:
        first_order_MB
        first_order_CAMB
        first_order_CLASS
        second_order_CRS
        second_order_CLASS
        compromise_CLASS

    cdef enum rsa_method:
        rsa_null
        rsa_MD
        rsa_MD_with_reio
        rsa_none

    cdef enum idr_method:
        idr_free_streaming
        idr_fluid

    cdef enum rsa_idr_method:
        rsa_idr_none
        rsa_idr_MD

    cdef enum ufa_method:
        ufa_mb
        ufa_hu
        ufa_CLASS
        ufa_none

    cdef enum ncdmfa_method:
        ncdmfa_mb
        ncdmfa_hu
        ncdmfa_CLASS
        ncdmfa_none

    cdef enum tensor_methods:
        tm_photons_only
        tm_massless_approximation
        tm_exact

    cdef enum vector_methods:
        vm_massless_approximation
        vm_exact

    cdef enum possible_gauges:
        newtonian
        synchronous

    cdef enum hierarchies:
        optimal
        tam

    cdef enum selection_type:
        gaussian
        tophat
        dirac
        tabulated

    # enum's from the primordial module
    cdef enum primordial_spectrum_type:
        analytic_Pk
        two_scales
        inflation_V
        inflation_H
        inflation_V_end
        external_Pk

    cdef enum linear_or_logarithmic:
        linear
        logarithmic

    cdef enum potential_shape:
        polynomial
        natural
        higgs_inflation

    cdef enum target_quantity:
        _aH_
        _phi_
        _end_inflation_
        _a_

    cdef enum integration_direction:
        backward
        forward

    cdef enum time_definition:
        conformal
        proper

    cdef enum phi_pivot_methods:
        N_star
        ln_aH_ratio
        ln_aH_ratio_auto

    cdef enum inflation_module_behavior:
        numerical
        analytical

    # enum's from the fourier module
    cdef enum non_linear_method:
        nl_none
        nl_halofit
        nl_HMcode

    cdef enum pk_outputs:
        pk_linear
        pk_nonlinear
        pk_numerical_nowiggle
        pk_analytic_nowiggle

    cdef enum source_extrapolation:
        extrap_zero
        extrap_only_max
        extrap_only_max_units
        extrap_max_scaled
        extrap_hmcode
        extrap_user_defined

    cdef enum hmcode_baryonic_feedback_model:
        hmcode_emu_dmonly
        hmcode_owls_dmonly
        hmcode_owls_ref
        hmcode_owls_agn
        hmcode_owls_dblim
        hmcode_user_defined

    cdef enum hmcode_version:
        hmcode_version_2015
        hmcode_version_2020
        hmcode_version_2020_unfitted
        hmcode_version_2020_baryonic

    cdef enum out_sigmas:
        out_sigma
        out_sigma_prime
        out_sigma_disp

    # enum's from the transfer module
    cdef enum transfer_window_type:
        window_none
        window_cmb_lensing
        window_selection
        window_integrated

    cdef enum transfer_sampling_type:
        sampling_from_perturbations
        sampling_uniform
        sampling_logarithmic

    cdef enum transfer_integration_method:
        transfer_set_zero
        transfer_limber_approximation
        transfer_line_of_sight

    cdef enum Hermite_Interpolation_Order:
        HERMITE3
        HERMITE4
        HERMITE6

    # enum's from the harmonic module
    # enum's from the lensing module
    # enum's from the distortions module
    cdef enum br_approx:
        bra_sharp_sharp
        bra_sharp_soft
        bra_soft_soft
        bra_soft_soft_cons
        bra_exact

    cdef enum reio_approx:
        sd_reio_Nozawa
        sd_reio_Chluba

    # enum's from the output module
    # enum's from the parser module
    # enum's from the common module
    cdef enum evolver_type:
        rk
        ndf15
        rkdp45

    cdef enum pk_def:
        delta_m_squared
        delta_tot_squared
        delta_bc_squared
        delta_tot_from_poisson_squared

    cdef enum file_format:
        class_format
        camb_format


    # struct's from the background module
    cdef struct background:
        double H0
        double h
        double Omega0_g
        double T_cmb
        double Omega0_b
        double Omega0_ur
        double Omega0_cdm
        double Omega0_idm
        double Omega0_idr
        double T_idr
        double Omega0_dcdmdr
        double Omega_ini_dcdm
        double Gamma_dcdm
        double tau_dcdm
        int N_ncdm
        char * ncdm_psd_files
        int * got_files
        double * ncdm_psd_parameters
        double * M_ncdm
        double * m_ncdm_in_eV
        double * Omega0_ncdm
        double Omega0_ncdm_tot
        double * T_ncdm,T_ncdm_default
        double * ksi_ncdm, ksi_ncdm_default
        double * deg_ncdm, deg_ncdm_default
        int * ncdm_input_q_size
        double * ncdm_qmax
        double Omega0_k
        double Omega0_lambda
        double Omega0_fld
        double Omega0_scf
        short use_ppf
        double c_gamma_over_c_fld
        int fluid_equation_of_state
        double w0_fld
        double wa_fld
        double cs2_fld
        double Omega_EDE
        double * scf_parameters
        short attractor_ic_scf
        int scf_tuning_index
        double phi_ini_scf
        double phi_prime_ini_scf
        int scf_parameters_size
        double varconst_alpha
        double varconst_me
        int varconst_dep
        double varconst_transition_redshift
        double age
        double conformal_age
        double K
        int sgnK
        double Neff
        double Omega0_dcdm
        double Omega0_dr
        double Omega0_m
        double Omega0_r
        double Omega0_de
        double Omega0_nfsm
        double a_eq
        double H_eq
        double z_eq
        double tau_eq
        int index_bg_a
        int index_bg_H
        int index_bg_H_prime
        int index_bg_rho_g
        int index_bg_rho_b
        int index_bg_rho_cdm
        int index_bg_rho_idm
        int index_bg_rho_lambda
        int index_bg_rho_fld
        int index_bg_w_fld
        int index_bg_rho_idr
        int index_bg_rho_ur
        int index_bg_rho_dcdm
        int index_bg_rho_dr
        int index_bg_phi_scf
        int index_bg_phi_prime_scf
        int index_bg_V_scf
        int index_bg_dV_scf
        int index_bg_ddV_scf
        int index_bg_rho_scf
        int index_bg_p_scf
        int index_bg_p_prime_scf
        int index_bg_rho_ncdm1
        int index_bg_p_ncdm1
        int index_bg_pseudo_p_ncdm1
        int index_bg_rho_tot
        int index_bg_p_tot
        int index_bg_p_tot_prime
        int index_bg_Omega_r
        int index_bg_rho_crit
        int index_bg_Omega_m
        int index_bg_conf_distance
        int index_bg_ang_distance
        int index_bg_lum_distance
        int index_bg_time
        int index_bg_rs
        int index_bg_D
        int index_bg_f
        int index_bg_varc_alpha
        int index_bg_varc_me
        int bg_size_short
        int bg_size_normal
        int bg_size
        int bt_size
        double * loga_table
        double * tau_table
        double * z_table
        double * background_table
        double * d2tau_dz2_table
        double * d2z_dtau2_table
        double * d2background_dloga2_table
        int index_bi_rho_dcdm
        int index_bi_rho_dr
        int index_bi_rho_fld
        int index_bi_phi_scf
        int index_bi_phi_prime_scf
        int index_bi_time
        int index_bi_rs
        int index_bi_tau
        int index_bi_D
        int index_bi_D_prime
        int bi_B_size
        int bi_size
        short has_cdm
        short has_idm
        short has_dcdm
        short has_dr
        short has_scf
        short has_ncdm
        short has_lambda
        short has_fld
        short has_ur
        short has_idr
        short has_curvature
        short has_varconst
        int * ncdm_quadrature_strategy
        double ** q_ncdm_bg
        double ** w_ncdm_bg
        double ** q_ncdm
        double ** w_ncdm
        double ** dlnf0_dlnq_ncdm
        int * q_size_ncdm_bg
        int * q_size_ncdm
        double * factor_ncdm
        short shooting_failed
        ErrorMsg shooting_error
        int number_of_titles
        int data_size
        short background_verbose
        ErrorMsg error_message
        short is_allocated

    # struct's from the thermodynamics module
    cdef struct thermodynamics:
        double YHe
        double bbn_alpha_sensitivity
        int recombination
        int recfast_photoion_mode
        int reio_parametrization
        int reio_z_or_tau
        double tau_reio
        double z_reio
        short compute_cb2_derivatives
        short compute_damping_scale
        short has_idm_b
        short has_idm_g
        short has_idm_dr
        double reionization_width
        double reionization_exponent
        double helium_fullreio_redshift
        double helium_fullreio_width
        int binned_reio_num
        double * binned_reio_z
        double * binned_reio_xe
        double binned_reio_step_sharpness
        int many_tanh_num
        double * many_tanh_z
        double * many_tanh_xe
        double many_tanh_width
        int reio_inter_num
        double * reio_inter_z
        double * reio_inter_xe
        short has_exotic_injection
        double annihilation
        short has_on_the_spot
        double decay
        double annihilation_variation
        double annihilation_z
        double annihilation_zmax
        double annihilation_zmin
        double annihilation_f_halo
        double annihilation_z_halo
        short has_varconst
        int index_th_xe
        int index_th_dkappa
        int index_th_kappa_b
        int index_th_ddkappa
        int index_th_dddkappa
        int index_th_exp_m_kappa
        int index_th_g
        int index_th_dg
        int index_th_ddg
        int index_th_T_idm
        int index_th_c2_idm
        int index_th_T_idr
        int index_th_dmu_idm_dr
        int index_th_ddmu_idm_dr
        int index_th_dddmu_idm_dr
        int index_th_dmu_idr
        int index_th_tau_idm_dr
        int index_th_tau_idr
        int index_th_g_idm_dr
        int index_th_dmu_idm_g
        int index_th_ddmu_idm_g
        int index_th_dddmu_idm_g
        int index_th_exp_mu_idm_g
        int index_th_R_idm_b
        int index_th_dR_idm_b
        int index_th_ddR_idm_b
        int index_th_Tb
        int index_th_dTb
        int index_th_wb
        int index_th_cb2
        int index_th_dcb2
        int index_th_ddcb2
        int index_th_rate
        int index_th_r_d
        int th_size
        int tt_size
        double * z_table
        double * tau_table
        double * thermodynamics_table
        double * d2thermodynamics_dz2_table
        double z_rec
        double tau_rec
        double rs_rec
        double ds_rec
        double ra_rec
        double da_rec
        double rd_rec
        double z_star
        double tau_star
        double rs_star
        double ds_star
        double ra_star
        double da_star
        double rd_star
        double z_d
        double tau_d
        double ds_d
        double rs_d
        double conf_time_reio
        double tau_cut
        double angular_rescaling
        double tau_free_streaming
        double tau_idr_free_streaming
        double tau_idr
        double tau_idm_dr
        double tau_ini
        double fHe
        double n_e
        double m_idm
        double a_idm_dr
        double b_idr
        double n_index_idm_dr
        double cross_idm_b
        int n_index_idm_b
        double n_coeff_idm_b
        double cross_idm_g
        double u_idm_g
        int n_index_idm_g
        short inter_normal
        short inter_closeby
        short thermodynamics_verbose
        short hyrec_verbose
        int number_of_titles
        int data_size
        ErrorMsg error_message
        short is_allocated

    # struct's from the perturbations module
    cdef struct perturbations:
        short has_perturbations
        short has_cls
        short has_scalars
        short has_vectors
        short has_tensors
        short has_ad
        short has_bi
        short has_cdi
        short has_nid
        short has_niv
        short has_iso_v
        short has_oct_v
        short has_perturbed_recombination
        int tensor_method
        int vector_method
        short evolve_tensor_ur
        short evolve_tensor_ncdm
        short evolve_vector_ur
        short evolve_vector_ncdm
        short has_cl_cmb_temperature
        short has_cl_cmb_polarization
        short has_cl_cmb_lensing_potential
        short has_cl_lensing_potential
        short has_cl_number_count
        short has_pk_matter
        short has_density_transfers
        short has_velocity_transfers
        short has_metricpotential_transfers
        short has_Nbody_gauge_transfers
        short has_vector_velocity_transfers
        short has_nl_corrections_based_on_delta_m
        short has_nc_density
        short has_nc_rsd
        short has_nc_lens
        short has_nc_gr
        int l_scalar_max
        int l_vector_max
        int l_tensor_max
        int l_lss_max
        double k_max_for_pk
        short want_lcmb_full_limber
        int selection_num
        int selection
        double selection_mean[100]
        double selection_width[100]
        int switch_sw
        int switch_eisw
        int switch_lisw
        int switch_dop
        int switch_pol
        double eisw_lisw_split_z
        int store_perturbations
        int k_output_values_num
        double k_output_values[30]
        double three_ceff2_ur
        double three_cvis2_ur
        double z_max_pk
        double * alpha_idm_dr
        double * beta_idr
        int idr_nature
        short has_cmb
        short has_lss
        short has_idm_dr
        short has_idm_soundspeed
        int gauge
        short has_matter_source_in_current_gauge
        short get_perturbations_in_current_gauge
        int hierarchy
        int index_md_scalars
        int index_md_tensors
        int index_md_vectors
        int md_size
        int index_ic_ad
        int index_ic_cdi
        int index_ic_bi
        int index_ic_nid
        int index_ic_niv
        int index_ic_ten
        int index_ic_iso_v
        int index_ic_oct_v
        int * ic_size
        short has_source_t
        short has_source_p
        short has_source_delta_m
        short has_source_delta_cb
        short has_source_delta_tot
        short has_source_delta_g
        short has_source_delta_b
        short has_source_delta_cdm
        short has_source_delta_idm
        short has_source_delta_idr
        short has_source_delta_dcdm
        short has_source_delta_fld
        short has_source_delta_scf
        short has_source_delta_dr
        short has_source_delta_ur
        short has_source_delta_ncdm
        short has_source_theta_m
        short has_source_theta_cb
        short has_source_theta_tot
        short has_source_theta_g
        short has_source_theta_b
        short has_source_theta_cdm
        short has_source_theta_idm
        short has_source_theta_idr
        short has_source_theta_dcdm
        short has_source_theta_fld
        short has_source_theta_scf
        short has_source_theta_dr
        short has_source_theta_ur
        short has_source_theta_ncdm
        short has_source_phi
        short has_source_phi_prime
        short has_source_phi_plus_psi
        short has_source_psi
        short has_source_h
        short has_source_h_prime
        short has_source_eta
        short has_source_eta_prime
        short has_source_H_T_Nb_prime
        short has_source_k2gamma_Nb
        short has_source_vector_theta_g
        short has_source_vector_theta_b
        short has_source_vector_theta_ur
        int index_tp_t0
        int index_tp_t1
        int index_tp_vector_t1
        int index_tp_t2
        int index_tp_p
        int index_tp_delta_m
        int index_tp_delta_cb
        int index_tp_delta_tot
        int index_tp_delta_g
        int index_tp_delta_b
        int index_tp_delta_cdm
        int index_tp_delta_idm
        int index_tp_delta_dcdm
        int index_tp_delta_fld
        int index_tp_delta_scf
        int index_tp_delta_dr
        int index_tp_delta_ur
        int index_tp_delta_idr
        int index_tp_delta_ncdm1
        int index_tp_perturbed_recombination_delta_temp
        int index_tp_perturbed_recombination_delta_chi
        int index_tp_theta_m
        int index_tp_theta_cb
        int index_tp_theta_tot
        int index_tp_theta_g
        int index_tp_theta_b
        int index_tp_theta_cdm
        int index_tp_theta_dcdm
        int index_tp_theta_fld
        int index_tp_theta_scf
        int index_tp_theta_ur
        int index_tp_theta_idr
        int index_tp_theta_idm
        int index_tp_theta_dr
        int index_tp_theta_ncdm1
        int index_tp_phi
        int index_tp_phi_prime
        int index_tp_phi_plus_psi
        int index_tp_psi
        int index_tp_h
        int index_tp_h_prime
        int index_tp_eta
        int index_tp_eta_prime
        int index_tp_H_T_Nb_prime
        int index_tp_k2gamma_Nb
        int index_tp_vector_theta_g
        int index_tp_vector_theta_b
        int index_tp_vector_theta_ur
        int index_tp_V
        int * tp_size
        int * k_size_cmb
        int * k_size_cl
        int k_size_pk
        int * k_size
        double ** k
        double k_min
        double k_max
        double * tau_sampling
        int tau_size
        double selection_min_of_tau_min
        double selection_max_of_tau_max
        double selection_delta_tau
        double * selection_tau_min
        double * selection_tau_max
        double * selection_tau
        double * selection_function
        double *** sources
        double * ln_tau
        int ln_tau_size
        double *** late_sources
        double *** ddlate_sources
        int * index_k_output_values
        char scalar_titles[8000]
        char vector_titles[8000]
        char tensor_titles[8000]
        int number_of_scalar_titles
        int number_of_vector_titles
        int number_of_tensor_titles
        double * scalar_perturbations_data[30]
        double * vector_perturbations_data[30]
        double * tensor_perturbations_data[30]
        int size_scalar_perturbation_data[30]
        int size_vector_perturbation_data[30]
        int size_tensor_perturbation_data[30]
        int * number_of_titles_class_format
        int * number_of_titles_camb_format
        int * data_size_class_format
        int * data_size_camb_format
        short perturbations_verbose
        ErrorMsg error_message
        short is_allocated

    # struct's from the primordial module
    cdef struct primordial:
        double k_pivot
        int has_k_max_for_primordial_pk
        double k_max_for_primordial_pk
        int primordial_spec_type
        double A_s
        double n_s
        double alpha_s
        double beta_s
        double r
        double n_t
        double alpha_t
        double r_v
        double n_v
        double alpha_v
        double f_bi
        double n_bi
        double alpha_bi
        double f_cdi
        double n_cdi
        double alpha_cdi
        double f_nid
        double n_nid
        double alpha_nid
        double f_niv
        double n_niv
        double alpha_niv
        double c_ad_bi
        double n_ad_bi
        double alpha_ad_bi
        double c_ad_cdi
        double n_ad_cdi
        double alpha_ad_cdi
        double c_ad_nid
        double n_ad_nid
        double alpha_ad_nid
        double c_ad_niv
        double n_ad_niv
        double alpha_ad_niv
        double c_bi_cdi
        double n_bi_cdi
        double alpha_bi_cdi
        double c_bi_nid
        double n_bi_nid
        double alpha_bi_nid
        double c_bi_niv
        double n_bi_niv
        double alpha_bi_niv
        double c_cdi_nid
        double n_cdi_nid
        double alpha_cdi_nid
        double c_cdi_niv
        double n_cdi_niv
        double alpha_cdi_niv
        double c_nid_niv
        double n_nid_niv
        double alpha_nid_niv
        int potential
        double V0
        double V1
        double V2
        double V3
        double V4
        double H0
        double H1
        double H2
        double H3
        double H4
        double phi_end
        int phi_pivot_method
        double phi_pivot_target
        int behavior
        char*  command
        double custom1
        double custom2
        double custom3
        double custom4
        double custom5
        double custom6
        double custom7
        double custom8
        double custom9
        double custom10
        int md_size
        int * ic_size
        int * ic_ic_size
        int lnk_size
        double * lnk
        double ** lnpk
        double ** ddlnpk
        short ** is_non_zero
        double ** amplitude
        double ** tilt
        double ** running
        int index_in_a
        int index_in_phi
        int index_in_dphi
        int index_in_ksi_re
        int index_in_ksi_im
        int index_in_dksi_re
        int index_in_dksi_im
        int index_in_ah_re
        int index_in_ah_im
        int index_in_dah_re
        int index_in_dah_im
        int in_bg_size
        int in_size
        double phi_pivot
        double phi_min
        double phi_max
        double phi_stop
        short primordial_verbose
        int number_of_titles
        int data_size
        ErrorMsg error_message
        short is_allocated

    # struct's from the fourier module
    cdef struct fourier:
        int method
        int extrapolation_method
        int feedback
        int hm_version
        double c_min
        double eta_0
        double z_infinity
        short has_pk_eq
        int nk_wiggle
        double log10T_heat_hmcode
        short has_pk_analytic_nowiggle
        short has_pk_numerical_nowiggle
        int index_md_scalars
        int ic_size
        int ic_ic_size
        short * is_non_zero
        short has_pk_m
        short has_pk_cb
        int index_pk_m
        int index_pk_cb
        int index_pk_total
        int index_pk_cluster
        int pk_size
        short has_pk_matter
        int k_size
        int k_size_pk
        double * k
        double * ln_k
        double * ln_tau
        int ln_tau_size
        int ln_tau_size_nl
        double ** ln_pk_ic_l
        double ** ddln_pk_ic_l
        double ** ln_pk_l
        double ** ddln_pk_l
        double ** ln_pk_nl
        double ** ddln_pk_nl
        double * sigma8
        int k_size_extra
        double ** ln_pk_l_extra
        double ** ddln_pk_l_extra
        double * ln_pk_l_an_extra
        double * ddln_pk_l_an_extra
        int * pk_l_nw_index
        double * ln_pk_l_nw_extra
        double * ddln_pk_l_nw_extra
        int tau_size
        double * tau
        double ** nl_corr_density
        double ** k_nl
        int index_tau_min_nl
        int index_pk_eq_w
        int index_pk_eq_Omega_m
        int pk_eq_size
        int pk_eq_tau_size
        double * pk_eq_tau
        double * pk_eq_w_and_Omega
        double * pk_eq_ddw_and_ddOmega
        short fourier_verbose
        ErrorMsg error_message
        short is_allocated

    # struct's from the transfer module
    cdef struct transfer:
        double lcmb_rescale
        double lcmb_tilt
        double lcmb_pivot
        double selection_bias[100]
        double selection_magnification_bias[100]
        short has_nz_file
        short has_nz_analytic
        int nz_size
        double * nz_z
        double * nz_nz
        double * nz_ddnz
        short has_nz_evo_file
        short has_nz_evo_analytic
        int nz_evo_size
        double * nz_evo_z
        double * nz_evo_nz
        double * nz_evo_dlog_nz
        double * nz_evo_dd_dlog_nz
        int selection_file_z_size
        double * selection_file_z
        double * selection_file_dNdz
        double * selection_file_dddNdz
        double selection_z_min[100]
        double selection_z_max[100]
        short has_cls
        int md_size
        int index_tt_t0
        int index_tt_t1
        int index_tt_t2
        int index_tt_e
        int index_tt_b
        int index_tt_lcmb
        int index_tt_density
        int index_tt_lensing
        int index_tt_rsd
        int index_tt_d0
        int index_tt_d1
        int index_tt_nc_lens
        int index_tt_nc_g1
        int index_tt_nc_g2
        int index_tt_nc_g3
        int index_tt_nc_g4
        int index_tt_nc_g5
        int index_tt_vector_t1
        int index_tt_vector_b
        int * tt_size
        int ** tp_of_tt
        int ** bin_of_tt
        int ** window_type
        double ** k_power
        double ** k_pivot
        double ** l_limber
        double ** delta_k_neglect
        double ** l_half_neglect
        short ** has_late_source_cut
        short ** has_full_limber
        int * ts_size
        int ** ts_of_tt
        int ** tau_size_ts
        int tau_size_max
        double *** tau0_minus_tau
        double *** w_trapz
        int *** index_tau_pt
        double *** weight_tau_pt
        double ** q_max_sampled
        double *** window
        double selection_tau_min[100]
        double selection_tau_mean[100]
        double selection_tau_max[100]
        int ** l_size_tt
        int * l_size
        int l_size_max
        int * l
        double angular_rescaling
        double * q
        double ** k
        int index_q_flat_approximation
        short do_lcmb_full_limber
        double * q_limber
        double ** k_limber
        double ** transfer
        double ** transfer_limber
        short transfer_verbose
        ErrorMsg error_message
        short is_allocated

    # struct's from the harmonic module
    cdef struct harmonic:
        int non_diag
        int md_size
        int index_md_scalars
        int * ic_size
        int * ic_ic_size
        short ** is_non_zero
        int has_tt
        int has_ee
        int has_te
        int has_bb
        int has_pp
        int has_tp
        int has_ep
        int has_dd
        int has_td
        int has_pd
        int has_ll
        int has_tl
        int has_dl
        int index_ct_tt
        int index_ct_ee
        int index_ct_te
        int index_ct_bb
        int index_ct_pp
        int index_ct_tp
        int index_ct_ep
        int index_ct_dd
        int index_ct_td
        int index_ct_pd
        int index_ct_ll
        int index_ct_tl
        int index_ct_dl
        int d_size
        int ct_size
        int * ic_ic_ct_size
        int * l_size
        int l_size_max
        double * l
        int ** l_max_ct
        int * l_max
        int l_max_tot
        double ** cl
        double ** ddcl
        short harmonic_verbose
        ErrorMsg error_message
        short is_allocated

    # struct's from the lensing module
    cdef struct lensing:
        short has_lensed_cls
        int has_tt
        int has_ee
        int has_te
        int has_bb
        int has_pp
        int has_tp
        int has_dd
        int has_td
        int has_ll
        int has_tl
        int index_lt_tt
        int index_lt_ee
        int index_lt_te
        int index_lt_bb
        int index_lt_pp
        int index_lt_tp
        int index_lt_dd
        int index_lt_td
        int index_lt_ll
        int index_lt_tl
        int lt_size
        int l_unlensed_max
        int l_lensed_max
        int l_size
        int * l_max_lt
        double * l
        double * cl_lens
        double * ddcl_lens
        short lensing_verbose
        ErrorMsg error_message
        short is_allocated

    # struct's from the distortions module
    cdef struct distortions:
        int sd_branching_approx
        int sd_PCA_size
        double sd_detector_nu_min
        double sd_detector_nu_max
        double sd_detector_nu_delta
        int sd_detector_bin_number
        double sd_detector_delta_Ic
        int sd_reio_type
        double sd_add_y
        double sd_add_mu
        double z_muy
        double z_th
        double z_min
        double z_max
        int z_size
        double z_delta
        double * z
        double * z_weights
        double x_min
        double x_max
        double x_delta
        int x_size
        double * x
        double * x_weights
        double x_to_nu
        double DI_units
        char sd_detector_noise_file[2*256+1000+100+512]
        double ** br_table
        double * sd_parameter_table
        double ** sd_shape_table
        double ** sd_table
        int index_type_g
        int index_type_mu
        int index_type_y
        int index_type_PCA
        int type_size
        double epsilon
        double * dQrho_dz_tot
        double Drho_over_rho
        double * DI
        double * br_exact_z
        int br_exact_Nz
        double * f_g_exact
        double * ddf_g_exact
        double * f_y_exact
        double * ddf_y_exact
        double * f_mu_exact
        double * ddf_mu_exact
        double * E_vec
        double * ddE_vec
        int E_vec_size
        double * PCA_nu
        int PCA_Nnu
        double * PCA_G_T
        double * ddPCA_G_T
        double * PCA_Y_SZ
        double * ddPCA_Y_SZ
        double * PCA_M_mu
        double * ddPCA_M_mu
        double * S_vec
        double * ddS_vec
        int S_vec_size
        double * delta_Ic_array
        int has_distortions
        int has_user_defined_detector
        int has_user_defined_name
        int has_detector_file
        int has_SZ_effect
        int include_only_exotic
        int include_g_distortion
        int has_noninjected
        short distortions_verbose
        ErrorMsg error_message
        short is_allocated

    # struct's from the output module
    cdef struct output:
        char root[256-32]
        int z_pk_num
        double z_pk[100]
        short write_header
        int output_format
        short write_background
        short write_thermodynamics
        short write_perturbations
        short write_primordial
        short write_exotic_injection
        short write_noninjection
        short write_distortions
        short output_verbose
        ErrorMsg error_message

    # struct's from the parser module
    cdef struct file_content:
        char * filename
        int size
        FileArg * name
        FileArg * value
        short * read

    # struct's from the common module
    cdef struct precision:
        double a_ini_over_a_today_default
        int background_Nloga
        int background_evolver
        double tol_background_integration
        double background_integration_stepsize
        double tol_initial_Omega_r
        double tol_M_ncdm
        double tol_ncdm
        double tol_ncdm_synchronous
        double tol_ncdm_newtonian
        double tol_ncdm_bg
        double tol_ncdm_initial_w
        double tol_tau_eq
        double Omega0_cdm_min_synchronous
        double tol_shooting_deltax
        double tol_shooting_deltaF
        double tol_shooting_deltax_rel
        double tol_fraction_accuracy
        double M_nfsm_threshold
        char sBBN_file[256]
        double thermo_z_initial
        double thermo_z_initial_if_idm
        double thermo_z_linear
        int thermo_Nz_lin
        int thermo_Nz_log
        int thermo_evolver
        double tol_thermo_integration
        double thermo_integration_stepsize
        int thermo_rate_smoothing_radius
        double z_end_reco_test
        int primordial_black_hole_Nz
        int noninjection_Nz_log
        int noninjection_Nk_acc_diss
        double k_min_acc_diss
        double k_max_acc_diss
        double z_wkb_acc_diss
        int recfast_Heswitch
        double recfast_fudge_He
        int recfast_Hswitch
        double recfast_fudge_H
        double recfast_delta_fudge_H
        double recfast_AGauss1
        double recfast_AGauss2
        double recfast_zGauss1
        double recfast_zGauss2
        double recfast_wGauss1
        double recfast_wGauss2
        double recfast_z_He_1
        double recfast_delta_z_He_1
        double recfast_z_He_2
        double recfast_delta_z_He_2
        double recfast_z_He_3
        double recfast_delta_z_He_3
        double recfast_z_early_H_recombination
        double recfast_delta_z_early_H_recombination
        double recfast_z_full_H_recombination
        double recfast_delta_z_full_H_recombination
        double recfast_delta_z_reio
        double recfast_x_He0_trigger
        double recfast_x_He0_trigger2
        double recfast_x_He0_trigger_delta
        double recfast_x_H0_trigger
        double recfast_x_H0_trigger2
        double recfast_x_H0_trigger_delta
        double recfast_z_switch_late
        char hyrec_path[256]
        double reionization_z_start_max
        double reionization_sampling
        double reionization_optical_depth_tol
        double reionization_start_factor
        char chi_z_Galli[256]
        double z_start_chi_approx
        double k_min_tau0
        double k_max_tau0_over_l_max
        double k_max_tau0_above_l_max
        double k_step_sub
        double k_step_super
        double k_step_transition
        double k_step_super_reduction
        double k_per_decade_for_pk
        double idmdr_boost_k_per_decade_for_pk
        double k_per_decade_for_bao
        double k_bao_center
        double k_bao_width
        double start_small_k_at_tau_c_over_tau_h
        double start_large_k_at_tau_h_over_tau_k
        double start_vectors_at_omega_tau
        double start_isocurvature_at_omega_tau
        double tight_coupling_trigger_tau_c_over_tau_h
        double tight_coupling_trigger_tau_c_over_tau_k
        double tight_coupling_trigger_tau_c_over_tau_h_ten
        double tight_coupling_trigger_tau_c_over_tau_k_ten
        double tight_coupling_trigger_tau_c_over_tau_h_vec
        double tight_coupling_trigger_tau_c_over_tau_k_vec
        double tight_coupling_trigger_tau_c_over_tau_dmu_idm_g
        double tight_coupling_trigger_tau_c_over_tau_R_idm_b
        double start_sources_at_tau_c_over_tau_h
        int tight_coupling_approximation
        double idm_dr_tight_coupling_trigger_tau_c_over_tau_k
        double idm_dr_tight_coupling_trigger_tau_c_over_tau_h
        int l_max_g
        int l_max_pol_g
        int l_max_dr
        int l_max_ur
        int l_max_idr
        int l_max_ncdm
        int l_max_g_vec
        int l_max_pol_g_vec
        int l_max_ur_vec
        int l_max_g_ten
        int l_max_pol_g_ten
        int l_max_ur_ten
        double curvature_ini
        double entropy_ini
        double gw_ini
        double perturbations_integration_stepsize
        double perturbations_sampling_stepsize
        double perturbations_sampling_boost_above_age_fraction
        double tol_perturbations_integration
        double c_gamma_k_H_square_max
        double tol_tau_approx
        int radiation_streaming_approximation
        double radiation_streaming_trigger_tau_over_tau_k
        double radiation_streaming_trigger_tau_c_over_tau
        int idr_streaming_approximation
        double idr_streaming_trigger_tau_over_tau_k
        double idr_streaming_trigger_tau_c_over_tau
        int ur_fluid_approximation
        double ur_fluid_trigger_tau_over_tau_k
        int ncdm_fluid_approximation
        double ncdm_fluid_trigger_tau_over_tau_k
        double neglect_CMB_sources_below_visibility
        int evolver
        double k_per_decade_primordial
        double primordial_inflation_ratio_min
        double primordial_inflation_ratio_max
        int primordial_inflation_phi_ini_maxit
        double primordial_inflation_pt_stepsize
        double primordial_inflation_bg_stepsize
        double primordial_inflation_tol_integration
        double primordial_inflation_attractor_precision_pivot
        double primordial_inflation_attractor_precision_initial
        int primordial_inflation_attractor_maxit
        double primordial_inflation_tol_curvature
        double primordial_inflation_aH_ini_target
        double primordial_inflation_end_dphi
        double primordial_inflation_end_logstep
        double primordial_inflation_small_epsilon
        double primordial_inflation_small_epsilon_tol
        double primordial_inflation_extra_efolds
        int l_linstep
        double l_logstep
        double hyper_x_min
        double hyper_sampling_flat
        double hyper_sampling_curved_low_nu
        double hyper_sampling_curved_high_nu
        double hyper_nu_sampling_step
        double hyper_phi_min_abs
        double hyper_x_tol
        double hyper_flat_approximation_nu
        double q_linstep
        double q_logstep_spline
        double q_logstep_open
        double q_logstep_trapzd
        double q_numstep_transition
        double q_logstep_limber
        double k_max_limber_over_l_max_scalars
        double transfer_neglect_delta_k_S_t0
        double transfer_neglect_delta_k_S_t1
        double transfer_neglect_delta_k_S_t2
        double transfer_neglect_delta_k_S_e
        double transfer_neglect_l_half_S_t0
        double transfer_neglect_l_half_S_t1
        double transfer_neglect_l_half_S_t2
        double transfer_neglect_l_half_S_e
        double transfer_neglect_delta_k_V_t1
        double transfer_neglect_delta_k_V_t2
        double transfer_neglect_delta_k_V_e
        double transfer_neglect_delta_k_V_b
        double transfer_neglect_delta_k_T_t2
        double transfer_neglect_delta_k_T_e
        double transfer_neglect_delta_k_T_b
        double transfer_neglect_late_source
        double l_switch_limber
        double l_switch_limber_for_nc_local_over_z
        double l_switch_limber_for_nc_los_over_z
        double selection_cut_at_sigma
        double selection_sampling
        double selection_sampling_bessel
        double selection_sampling_bessel_los
        double selection_sampling_bessel_min
        double selection_tophat_edge
        double cmb_lensing_sampling_factor
        double cmb_lensing_sampling_fraction
        double sigma_k_per_decade
        double nonlinear_min_k_max
        double k_max_for_pk_sigma8_min
        double k_max_for_pk_sigma8_max
        double halofit_min_k_nonlinear
        double halofit_k_per_decade
        double halofit_sigma_precision
        double halofit_tol_sigma
        double pk_eq_z_max
        int pk_eq_Nzlog
        double pk_eq_tol
        double hmcode_max_k_extra
        double hmcode_tol_sigma
        int n_hmcode_tables
        double rmin_for_sigtab
        double rmax_for_sigtab
        double ainit_for_growtab
        double amax_for_growtab
        int nsteps_for_p1h_integral
        double mmin_for_p1h_integral
        double mmax_for_p1h_integral
        int accurate_lensing
        int num_mu_minus_lmax
        int delta_l_max
        double tol_gauss_legendre
        int non_accurate_lensing_boundary
        int lensing_C0_order
        int lensing_C2_order
        double sd_z_min
        double sd_z_max
        int sd_z_size
        double sd_x_min
        double sd_x_max
        int sd_x_size
        double tol_sd_detector
        char sd_external_path[256]
        double smallest_allowed_variation
        char base_path[1000]
        ErrorMsg error_message



    # external functions from the background module
    int background_at_z ( void *pba, double a_rel, int return_format, int inter_mode, int * last_index, double * pvecback )
    int background_at_tau ( void *pba, double tau, int return_format, int inter_mode, int * last_index, double * pvecback )
    int background_tau_of_z ( void *pba, double z, double * tau )
    int background_z_of_tau ( void *pba, double tau, double * z )
    int background_functions ( void *pba, double a_rel, double * pvecback_B, int return_format, double * pvecback )
    int background_w_fld ( void * pba, double a, double * w_fld, double * dw_over_da_fld, double * integral_fld)
    int background_varconst_of_z ( void* pba, double z, double* alpha, double* me )
    int background_output_titles (void * pba, char titles[8000] )
    int background_output_data ( void *pba, double *data)
    int background_init ( void *ppr, void *pba )

    # external functions from the thermodynamics module
    int thermodynamics_at_z (void * pba, void * pth, double z, int inter_mode, int * last_index, double * pvecback, double * pvecthermo)
    int thermodynamics_output_titles (void * pba, void *pth, char titles[8000])
    int thermodynamics_output_data (void * pba, void *pth, double *data)
    int thermodynamics_init (void * ppr, void * pba, void * pth)

    # external functions from the perturbations module
    int perturbations_sources_at_tau ( void * ppt, int index_md, int index_ic, int index_tp, double tau, double * psource_at_tau )
    int perturbations_sources_at_z ( void * pba, void * ppt, int index_md, int index_ic, int index_tp, double z, double * psource_at_z )
    int perturbations_sources_at_k_and_z ( void * pba, void * ppt, int index_md, int index_ic, int index_tp, double k, double z, double * psource_at_k_and_z )
    int perturbations_output_titles_class_format ( void *pba, void *ppt, int index_md, char titles[8000] )
    int perturbations_output_titles_camb_format ( void *pba, void *ppt, int index_md, char titles[8000] )
    int perturbations_output_data_at_index_tau_class_format ( void * pba, void * ppt, int index_md, int index_tau, double *data )
    int perturbations_output_data_at_index_tau_camb_format ( void * pba, void * ppt, int index_md, int index_tau, double *data )
    int perturbations_output_data_at_z_class_format ( void * pba, void * ppt, int index_md, double z, double *data )
    int perturbations_output_data_at_z_camb_format ( void * pba, void * ppt, int index_md, double z, double *data )
    int perturbations_output_firstline_and_ic_suffix ( void *ppt, int index_md, int index_ic, char first_line[1024], char ic_suffix[4] )
    int perturbations_init ( void * ppr, void * pba, void * pth, void * ppt )

    # external functions from the primordial module
    int primordial_spectrum_at_k ( void * ppm, int index_md, int mode, double k, double * pk )
    int primordial_output_titles (void * ppt, void * ppm, char titles[8000] )
    int primordial_output_data (void * ppt, void * ppm, double *data)
    int primordial_init ( void  * ppr, void   * ppt, void * ppm )

    # external functions from the fourier module
    int fourier_pk_at_z ( void * pba, void *pfo, int mode, int pk_output, double z, int index_pk, double * out_pk, double * out_pk_ic )
    int fourier_pks_at_z ( void * pba, void *pfo, int mode, int pk_output, double z, double * out_pk, double * out_pk_ic, double * out_pk_cb, double * out_pk_cb_ic )
    int fourier_pk_at_k_and_z ( void * pba, void * ppm, void *pfo, int pk_output, double k, double z, int index_pk, double * out_pk, double * out_pk_ic )
    int fourier_pks_at_k_and_z ( void * pba, void * ppm, void *pfo, int pk_output, double k, double z, double * out_pk, double * out_pk_ic, double * out_pk_cb, double * out_pk_cb_ic )
    int fourier_pks_at_kvec_and_zvec ( void * pba, void * pfo, int pk_output, double * kvec, int kvec_size, double * zvec, int zvec_size, double * out_pk, double * out_pk_cb )
    int fourier_sigmas_at_z ( void * ppr, void * pba, void * pfo, double R, double z, int index_pk, int sigma_output, double * result )
    int fourier_pk_tilt_at_k_and_z ( void * pba, void * ppm, void * pfo, int pk_output, double k, double z, int index_pk, double * pk_tilt )
    int fourier_k_nl_at_z ( void *pba, void * pfo, double z, double * k_nl, double * k_nl_cb )
    int fourier_init ( void *ppr, void *pba, void *pth, void *ppt, void *ppm, void *pfo )

    # external functions from the transfer module
    int transfer_functions_at_q ( void * ptr, int index_md, int index_ic, int index_type, int index_l, double q, double * ptransfer_local )
    int transfer_init ( void * ppr, void * pba, void * pth, void * ppt, void * pfo, void * ptr )

    # external functions from the harmonic module
    int harmonic_cl_at_l ( void * phr, double l, double * cl, double ** cl_md, double ** cl_md_ic )
    int harmonic_cl_table ( void * phr, int lmax, double * cl_tot_table )
    int harmonic_fast_pk_at_kvec_and_zvec ( void * pba, void * phr, double * kvec, int kvec_size, double * zvec, int zvec_size, double * pk_tot_out, double * pk_cb_tot_out, int nonlinear)
    int harmonic_init ( void * ppr, void * pba, void * ppt, void * ppm, void *pfo, void * ptr, void * phr )

    # external functions from the lensing module
    int lensing_cl_at_l ( void * ple, int l, double * cl_lensed )
    int lensing_cl_table ( void * ple, int lmax, double * cl_tot_table )
    int lensing_init ( void * ppr, void * ppt, void * phr, void * pfo, void * ple )

    # external functions from the distortions module
    int distortions_init (void * ppr, void * pba, void * pth, void * ppt, void * ppm, void * psd)

    # external functions from the output module
    int output_init ( void * pba, void * pth, void * ppt, void * ppm, void * ptr, void * phr, void * pfo, void * ple, void * psd, void * pop )

    # external functions from the parser module
    int parser_init (void * pfc, int size, char * filename, ErrorMsg errmsg)

    # external functions from the common module

