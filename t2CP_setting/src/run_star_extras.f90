! ***********************************************************************
!
!   Copyright (C) 2010-2019  The MESA Team
!
!   this file is part of mesa.
!
!   mesa is free software; you can redistribute it and/or modify
!   it under the terms of the gnu general library public license as published
!   by the free software foundation; either version 2 of the license, or
!   (at your option) any later version.
!
!   mesa is distributed in the hope that it will be useful, 
!   but without any warranty; without even the implied warranty of
!   merchantability or fitness for a particular purpose.  see the
!   gnu library general public license for more details.
!
!   you should have received a copy of the gnu library general public license
!   along with this software; if not, write to the free software
!   foundation, inc., 59 temple place, suite 330, boston, ma 02111-1307 usa
!
! ***********************************************************************
 
      module run_star_extras

      use star_lib
      use star_def
      use const_def
      use math_lib
      use auto_diff
      use chem_def
      use utils_lib
      use rates_def, only: i_rate
      use gyre_mesa_m


      use interp_1d_def, only: pm_work_size
      use interp_1d_lib, only: interp_pm, interp_values, interp_value

      implicit none
      
      include "test_suite_extras_def.inc"
      include 'run_star_extras_TDC_pulsation_defs.inc'

      logical :: dbg = .false.

      !!!!!!!!!!!!!!!!!!!!!!!!!
      ! These variables are loaded up from x_ctrl, x_integer_ctrl and x_logical_ctrl
      ! values specified on inlist_common, inlist_pulses
      !!!!!!!!!!!!!!!!!!!!!!!!!


      logical :: in_inlist_pulses, remesh_for_envelope_model, turn_off_remesh, remove_core
      integer :: kick_model_number, timestep_drop_model_number, turn_off_remesh_model_number
      integer :: initial_model_number
      real(dp) :: max_dt_before_pulse, max_dt_during_pulse, core_T_for_cut

      real(dp), save :: dp_eps_ctrl = 0d0
      real(dp), save :: dp_ne_res_ctrl = 0d0
      real(dp), save :: dp_rhoDP_ctrl = 0d0
      real(dp), save :: dp_vDM_ctrl = 0d0
      real(dp), save :: dp_heat_cap_ctrl = 0d0
      real(dp), save :: dp_grad_floor_ctrl = 1d-30
      real(dp), save :: dp_LZ_factor_ctrl = 3.141592653589793d0
      real(dp), save :: dp_cool_ctrl = 0d0

      real(dp), save :: last_L_cool = 0d0
      real(dp), save :: last_max_extra_heat = 0d0
      real(dp), save :: last_L_extra = 0d0
      real(dp), save :: last_extra_heat_shell_mass = 0d0
      real(dp), save :: last_PLZ = 0d0
      real(dp), save :: last_r_res = 0d0
      real(dp), save :: last_ne_res_model = 0d0
      integer, save :: last_k_res = -1
      real(dp), save :: last_L_conv = 0d0

      real(dp), save :: saved_delta_lgTeff_limit = -1d0
      real(dp), save :: saved_delta_lgTeff_hard_limit = -1d0



      contains

      include "test_suite_extras.inc"
      include 'run_star_extras_TDC_pulsation.inc'
      

      
      subroutine extras_controls(id, ierr)
         integer, intent(in) :: id
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         
         s% extras_startup => extras_startup
         s% extras_start_step => extras_start_step
         s% extras_check_model => extras_check_model
         s% extras_finish_step => extras_finish_step
         s% extras_after_evolve => extras_after_evolve
         s% how_many_extra_history_columns => how_many_extra_history_columns
         s% data_for_extra_history_columns => data_for_extra_history_columns
         s% how_many_extra_profile_columns => how_many_extra_profile_columns
         s% data_for_extra_profile_columns => data_for_extra_profile_columns

         ! pulsation info
         s% other_photo_write => photo_write
         s% other_photo_read => photo_read

         s% how_many_other_mesh_fcns => how_many_other_mesh_fcns
         s% other_mesh_fcn_data => RSP_mesh

         ! this is optional
         s% other_wind => brott_wind
         s% other_adjust_mdot => my_adjust_mdot
         s% other_before_struct_burn_mix => my_before_struct_burn_mix
         s% other_kap_get => my_other_kap_get

         ! store user provided options from the inlist

         in_inlist_pulses = s% x_logical_ctrl(22)
         max_dt_before_pulse = s% x_ctrl(17)
         max_dt_during_pulse = s% x_ctrl(18)
         remesh_for_envelope_model = s% x_logical_ctrl(23)
         turn_off_remesh = s% x_logical_ctrl(24)
         kick_model_number = s% x_ctrl(11)
         timestep_drop_model_number = s% x_ctrl(13)
         turn_off_remesh_model_number = s% x_ctrl(12)
         remove_core = s% x_logical_ctrl(25)
         core_T_for_cut = s% x_ctrl(14)

         s% extras_startup => extras_startup
         s% extras_check_model => extras_check_model
         s% extras_start_step => extras_start_step
         s% extras_finish_step => extras_finish_step
         s% extras_after_evolve => extras_after_evolve
         s% how_many_extra_history_columns => how_many_extra_history_columns
         s% data_for_extra_history_columns => data_for_extra_history_columns
         s% how_many_extra_profile_columns => how_many_extra_profile_columns
         s% data_for_extra_profile_columns => data_for_extra_profile_columns

         dp_eps_ctrl        = s% x_ctrl(51)
         dp_ne_res_ctrl     = s% x_ctrl(52)
         dp_rhoDP_ctrl      = s% x_ctrl(53)
         dp_vDM_ctrl        = s% x_ctrl(54)
         dp_heat_cap_ctrl   = s% x_ctrl(55)
         dp_grad_floor_ctrl = s% x_ctrl(56)
         dp_LZ_factor_ctrl  = s% x_ctrl(57)
         !dp_cool_ctrl       = s% x_ctrl(58)   ! dark photon cooling scale (0 = off)

         s% other_energy => cepheid_dark_photon_LZ_heating

      end subroutine extras_controls

      subroutine brott_wind(id, Lsurf, Msurf, Rsurf, Tsurf, X, Y, Z, w, ierr)
         use star_def
         integer, intent(in) :: id
         real(dp), intent(in) :: Lsurf, Msurf, Rsurf, Tsurf, X, Y, Z ! surface values (cgs)
         ! NOTE: surface is outermost cell. not necessarily at photosphere.
         ! NOTE: don't assume that vars are set at this point.
         ! so if you want values other than those given as args,
         ! you should use values from s% xh(:,:) and s% xa(:,:) only.
         ! rather than things like s% Teff or s% lnT(:) which have not been set yet.
         real(dp), intent(out) :: w ! wind in units of Msun/year (value is >= 0)
         integer, intent(out) :: ierr

         integer :: h1, he4
         real(dp) :: Xs, Ys, Z_div_Z_solar, Teff_jump, alfa, L1, M1, R1, T1, &
            vink_wind, nieu_wind, hamann_wind
         type (star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

         L1 = Lsurf
         M1 = Msurf
         R1 = Rsurf
         T1 = Tsurf

         h1 = s% net_iso(ih1)
         he4 = s% net_iso(ihe4)
         Xs = s% xa(h1,1)
         Ys = s% xa(he4,1)
         ! Z=0.0142 is Z from Asplund et al. 2009
         Z_div_Z_solar = s% kap_rq% Zbase/0.0142d0
         ! use Vink et al 2001, eqns 14 and 15 to set "jump" temperature
         Teff_jump = 1d3*(61.2d0 + 2.59d0*(-13.636d0 + 0.889d0*log10(Z_div_Z_solar)))

         vink_wind = 0d0
         nieu_wind = 0d0
         hamann_wind = 0d0
         w = 0

         call eval_Vink_wind(vink_wind)
         call eval_Nieuwenhuijzen_wind(nieu_wind)
         call eval_Hamann_wind(hamann_wind)

         ! use 1/10 hamann
         hamann_wind = hamann_wind/10d0

         if (T1 < Teff_jump) then
            ! low T wind
            w = max(vink_wind, nieu_wind)
         else
            ! high T wind
            alfa = 0d0
            if (Xs > 0.7d0) then
               alfa = 1d0
            else if (Xs > 0.4d0 .and. Xs < 0.7d0) then
               alfa = (Xs - 0.4d0)/0.3d0
            end if
            w = alfa * vink_wind + (1d0-alfa) * hamann_wind
         end if

         ierr = 0

         contains

         subroutine eval_Vink_wind(w)
            real(dp), intent(inout) :: w
            real(dp) :: alfa, w1, w2, logMdot, dT, vinf_div_vesc

            ! alfa = 1 for hot side, = 0 for cool side
            if (T1 > 27500d0) then
               alfa = 1
            else if (T1 < 22500d0) then
               alfa = 0
            else
               dT = 100d0
               if (T1 > Teff_jump + dT) then
                  alfa = 1
               else if (T1 < Teff_jump - dT) then
                  alfa = 0
               else
                  alfa = (T1 - (Teff_jump - dT)) / (2*dT)
               end if
            end if
            
            if (alfa > 0) then ! eval hot side wind (eqn 24)
               vinf_div_vesc = 2.6d0 ! this is the hot side galactic value
               vinf_div_vesc = vinf_div_vesc*pow(Z_div_Z_solar,0.13d0) ! corrected for Z
               logMdot = &
                  - 6.697d0 &
                  + 2.194d0*log10(L1/Lsun/1d5) &
                  - 1.313d0*log10(M1/Msun/30) &
                  - 1.226d0*log10(vinf_div_vesc/2d0) &
                  + 0.933d0*log10(T1/4d4) &
                  - 10.92d0*pow2(log10(T1/4d4)) &
                  + 0.85d0*log10(Z_div_Z_solar)
               w1 = exp10(logMdot)
            else
               w1 = 0
            end if
            
            if (alfa < 1) then ! eval cool side wind (eqn 25)
               vinf_div_vesc = 1.3d0 ! this is the cool side galactic value
               vinf_div_vesc = vinf_div_vesc*pow(Z_div_Z_solar,0.13d0) ! corrected for Z
               logMdot = &
                  - 6.688d0 &
                  + 2.210d0*log10(L1/Lsun/1d5) &
                  - 1.339d0*log10(M1/Msun/30) &
                  - 1.601d0*log10(vinf_div_vesc/2d0) &
                  + 1.07d0*log10(T1/2d4) &
                  + 0.85d0*log10(Z_div_Z_solar)
               w2 = exp10(logMdot)
            else
               w2 = 0
            end if
            
            w = alfa*w1 + (1 - alfa)*w2
            
         end subroutine eval_Vink_wind

         subroutine eval_Nieuwenhuijzen_wind(w)
            ! Nieuwenhuijzen, H.; de Jager, C. 1990, A&A, 231, 134 (eqn 2)
            real(dp), intent(out) :: w
            real(dp) :: log10w
            include 'formats'
            log10w = -14.02d0 &
                     +1.24d0*log10(L1/Lsun) &
                     +0.16d0*log10(M1/Msun) &
                     +0.81d0*log10(R1/Rsun) &
                     +0.85d0*log10(Z_div_Z_solar)
            w = exp10(log10w)
         end subroutine eval_Nieuwenhuijzen_wind

         subroutine eval_Hamann_wind(w)
            ! Hamann, W.-R.; Koesterke, L.; Wessolowski, U. 1995, A&A, 299, 151
            real(dp), intent(out) :: w
            real(dp) :: log10w
            include 'formats'
            log10w = -11.95d0 &
                     +1.5d0*log10(L1/Lsun) &
                     -2.85d0*Xs &
                     + 0.85d0*log10(Z_div_Z_solar)
            w = exp10(log10w)
         end subroutine eval_Hamann_wind

      end subroutine brott_wind
      
      subroutine my_adjust_mdot(id, ierr)
         use star_def
         integer, intent(in) :: id
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         real(dp) :: Lrad_div_Ledd
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         if (s% generations > 2) then
            write(*,*) "check mdots", s% mstar_dot, s% mstar_dot_old
            if (abs(s% mstar_dot) > 1.05d0*abs(s% mstar_dot_old)) then
               s% mstar_dot = 1.05d0*s% mstar_dot_old
            else if (abs(s% mstar_dot) < 0.95d0*abs(s% mstar_dot_old)) then
               s% mstar_dot = 0.95d0*s% mstar_dot_old
            end if
         end if
      end subroutine my_adjust_mdot


      subroutine my_other_kap_get( &
            id, k, handle, species, chem_id, net_iso, xa, &
            log10_rho, log10_T, &
            lnfree_e, d_lnfree_e_dlnRho, d_lnfree_e_dlnT, &
            eta, d_eta_dlnRho, d_eta_dlnT, &
            kap_fracs, kap, dln_kap_dlnRho, dln_kap_dlnT, dln_kap_dxa, ierr)

         use kap_def, only: num_kap_fracs
         use kap_lib
 
         ! INPUT
         integer, intent(in) :: id ! star id if available; 0 otherwise
         integer, intent(in) :: k ! cell number or 0 if not for a particular cell         
         integer, intent(in) :: handle ! from alloc_kap_handle
         integer, intent(in) :: species
         integer, pointer :: chem_id(:) ! maps species to chem id
            ! index from 1 to species
            ! value is between 1 and num_chem_isos         
         integer, pointer :: net_iso(:) ! maps chem id to species number
            ! index from 1 to num_chem_isos (defined in chem_def)
            ! value is 0 if the iso is not in the current net
            ! else is value between 1 and number of species in current net
         real(dp), intent(in) :: xa(:) ! mass fractions
         real(dp), intent(in) :: log10_rho ! density
         real(dp), intent(in) :: log10_T ! temperature
         real(dp), intent(in) :: lnfree_e, d_lnfree_e_dlnRho, d_lnfree_e_dlnT
            ! free_e := total combined number per nucleon of free electrons and positrons
         real(dp), intent(in) :: eta, d_eta_dlnRho, d_eta_dlnT
            ! eta := electron degeneracy parameter

         ! OUTPUT
         real(dp), intent(out) :: kap_fracs(num_kap_fracs)
         real(dp), intent(out) :: kap ! opacity
         real(dp), intent(out) :: dln_kap_dlnRho ! partial derivative at constant T
         real(dp), intent(out) :: dln_kap_dlnT   ! partial derivative at constant Rho
         real(dp), intent(out) :: dln_kap_dxa(:) ! partial derivative w.r.t. to species
         integer, intent(out) :: ierr ! 0 means AOK.

         type (star_info), pointer :: s
         real(dp) :: velocity
         real(dp) :: radius, logR
         real(dp) :: logT_alt, inv_diff
         real(dp) :: log_kap, alpha

         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
                  
         kap = 0; dln_kap_dlnRho = 0; dln_kap_dlnT = 0; dln_kap_dxa = 0
         velocity = 0
         radius = 0

         !if (k==1 .and. s% u_flag .and. .not. is_nan(s% lnR_start(1))) then !very surface cell can go mad, things are more stable if we fix opacity
         !   if (s% xh_start(s% i_u,1)>sqrt(2*s% cgrav(1)*s% m(1)/exp(s% lnR_start(1)))) then
         if (k==1 .and. s% u_flag) then !very surface cell can go mad, things are more stable if we fix opacity
            ! this is to support restarts, as xh_start and r_start are
            ! not properly set when model loads
            if (s% solver_iter > 0) then
               velocity = s% xh_start(s% i_u,1)
               radius = s% r_start(1)
            else
               velocity = s% xh(s% i_u,1)
               radius = s% r(1)
            end if
            if (velocity>sqrt(2*s% cgrav(1)*s% m(1)/radius)) then
               kap = 0.2d0*(1 + s% X(1))
               dln_kap_dlnRho = 0d0
               dln_kap_dlnT = 0d0
               return
            else
               call kap_get( &
                  s% kap_handle, species, chem_id, net_iso, xa, &
                  log10_rho, log10_T, lnfree_e, d_lnfree_e_dlnRho, d_lnfree_e_dlnT, &
                  eta, d_eta_dlnRho, d_eta_dlnT, &
                  kap_fracs, kap, dln_kap_dlnRho, dln_kap_dlnT, dln_kap_dxa, ierr)
            end if
         else
            call kap_get( &
               s% kap_handle, species, chem_id, net_iso, xa, &
               log10_rho, log10_T, lnfree_e, d_lnfree_e_dlnRho, d_lnfree_e_dlnT, &
               eta, d_eta_dlnRho, d_eta_dlnT, &
               kap_fracs, kap, dln_kap_dlnRho, dln_kap_dlnT, dln_kap_dxa, ierr)
         end if


      end subroutine my_other_kap_get

      subroutine extras_startup(id, restart, ierr)
         integer, intent(in) :: id
         logical, intent(in) :: restart
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         include 'formats'
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         call test_suite_startup(s, restart, ierr)
         call TDC_pulsation_extras_startup(id, restart, ierr)

         ! interestingly, if you do this instead of remove_center_by_temperature
         ! in the starjob section of the inlist, then the tau relaxation happens
         ! before the cut. Not sure which is better, but leaving like this for now
         if (.not. restart .and. in_inlist_pulses .and. remove_core) then
            call star_remove_center_by_temperature(id, core_T_for_cut, ierr)
          end if

         ! Initialize GYRE

         call init('gyre.in')

         ! Set constants

         call set_constant('G_GRAVITY', standard_cgrav)
         call set_constant('C_LIGHT', clight)
         call set_constant('A_RADIATION', crad)

         call set_constant('M_SUN', Msun)
         call set_constant('R_SUN', Rsun)
         call set_constant('L_SUN', Lsun)

         call set_constant('GYRE_DIR', TRIM(mesa_dir)//'/gyre/gyre')

        !if (.not. restart .and. in_inlist_pulses) then
        !    initial_model_number = s% model_number
        !end if
        initial_model_number = 0 ! since we are setting model # to 0 in inlist_pulses


         ! for rsp style mesh
         if (.not. restart .and. in_inlist_pulses .and. remesh_for_envelope_model) then
            call remesh_for_TDC_pulsation(id, ierr)
         end if
      end subroutine extras_startup
      
      
      subroutine extras_after_evolve(id, ierr)
         integer, intent(in) :: id
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         real(dp) :: dt
         character (len=strlen) :: test
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         call test_suite_after_evolve(s, ierr)

         if (.not. s% x_logical_ctrl(37)) return
         call final()
      end subroutine extras_after_evolve
      

      ! returns either keep_going, retry, or terminate.
      integer function extras_check_model(id)
         integer, intent(in) :: id
         integer :: ierr, k
         real(dp) :: max_v
         type (star_info), pointer :: s
         include 'formats'
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         extras_check_model = keep_going         


      end function extras_check_model


      integer function how_many_extra_history_columns(id)
         integer, intent(in) :: id
         integer :: ierr
         type (star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         how_many_extra_history_columns = TDC_pulsation_how_many_extra_history_columns(id)
      end function how_many_extra_history_columns
      
      
      subroutine data_for_extra_history_columns(id, n, names, vals, ierr)
         integer, intent(in) :: id, n
         character (len=maxlen_history_column_name) :: names(n)
         real(dp) :: vals(n), v_esc
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         integer :: k, k0
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         call TDC_pulsation_data_for_extra_history_columns(id, n, names, vals, ierr)
      end subroutine data_for_extra_history_columns

      
      integer function how_many_extra_profile_columns(id)
         use star_def, only: star_info
         integer, intent(in) :: id
         integer :: ierr
         type (star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         how_many_extra_profile_columns = TDC_pulsation_how_many_extra_profile_columns(id)

      end function how_many_extra_profile_columns
      
      
      subroutine data_for_extra_profile_columns(id, n, nz, names, vals, ierr)
         use star_def, only: star_info, maxlen_profile_column_name
         use const_def, only: dp
         integer, intent(in) :: id, n, nz
         character (len=maxlen_profile_column_name) :: names(n)
         real(dp) :: vals(nz,n)
         integer, intent(out) :: ierr
         type (star_info), pointer :: s
         integer :: k
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         call TDC_pulsation_data_for_extra_profile_columns(id, n, nz, names, vals, ierr)

      end subroutine data_for_extra_profile_columns
      

      integer function extras_start_step(id)
         integer, intent(in) :: id
         integer :: ierr
         type (star_info), pointer :: s
         include 'formats'
         extras_start_step = terminate
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

         !this is used to ensure we read the right inlist options
         s% use_other_before_struct_burn_mix = .true.

         ! we want to ignore T gradient equation for a few steps after remesh
!         if (s% model_number < initial_model_number + 10 .and. in_inlist_pulses) then
!            s% convergence_ignore_equL_residuals = .true.
!         else if (in_inlist_pulses) then
!            s% convergence_ignore_equL_residuals = .false.
!         end if

         if (s% model_number == kick_model_number .and. in_inlist_pulses &
            .and. s% x_logical_ctrl(5))then

            ! if v= 0, turn on v so we can kick
            if (.not. s% v_flag .or. .not. s% u_flag) then
               call star_set_v_flag(id, .true., ierr)
            end if

            call gyre_in_mesa_extras_set_velocities(s,.false.,ierr)
            write(*,*) 'kick'
            write(*,*) 'kick'
            write(*,*) 'kick'
            write(*,*) 'kick'
            write(*,*) 'kick'

         end if

         call my_before_struct_burn_mix(s% id, s% dt, extras_start_step)

         ! add stopping condition for testing.
         !if ((.not. in_inlist_pulses) .and. s% center_he4 < 2d-1) then
            !s% Teff_lower_limit = exp10(3.75d0)
         !else
            !s% Teff_lower_limit = -1d99
         !end if

         if (saved_delta_lgTeff_limit < 0d0) then
            saved_delta_lgTeff_limit      = s% delta_lgTeff_limit
            saved_delta_lgTeff_hard_limit = s% delta_lgTeff_hard_limit
         end if
         ! add stopping condition for testing.
         if ((.not. in_inlist_pulses) .and. s% center_he4 < 2d-1) then
            s% Teff_lower_limit = exp10(3.765445d0)

            ! Fine Teff steps ONLY in a narrow band just above the stop,
            ! so the model lands reproducibly. Restore the inlist value
            ! everywhere else so the rest of evolution runs at full speed.
            if (s% Teff < exp10(3.78d0)) then        ! ~0.01 dex above stop (5754 K)
               s% delta_lgTeff_limit      = 1d-3     ! ~13 K landing precision
               s% delta_lgTeff_hard_limit = 3d-3
            else
               s% delta_lgTeff_limit      = saved_delta_lgTeff_limit
               s% delta_lgTeff_hard_limit = saved_delta_lgTeff_hard_limit
            end if
         else
            s% Teff_lower_limit = -1d99
            s% delta_lgTeff_limit      = saved_delta_lgTeff_limit
            s% delta_lgTeff_hard_limit = saved_delta_lgTeff_hard_limit
         end if


         extras_start_step = keep_going
      end function extras_start_step
   
      subroutine my_before_struct_burn_mix(id, dt, res)
         use const_def, only: dp
         use star_def
         integer, intent(in) :: id
         real(dp), intent(in) :: dt
         integer, intent(out) :: res ! keep_going, redo, retry, terminate
         real(dp) :: power_photo, v_esc
         integer :: ierr, k
         type (star_info), pointer :: s
         include 'formats'
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

!            !s% use_atm_PT_at_center_of_surface_cell = .false.
!            s% use_momentum_outer_BC = .false. ! offset_P_to_center_cell = .true.
!            s% use_compression_outer_BC = .false. ! offset_P_to_center_cell = .true.
!            s% use_zero_Pgas_outer_BC = .true.
!            s% atm_option = 'T_tau'
!            s% atm_T_tau_relation = 'Eddington'
!            s% atm_T_tau_opacity = 'fixed'
!            s% tau_factor = 1d-3
!            s% Pextra_factor = 1d0
!            s% force_tau_factor = 1d-3
!            s% delta_lgL_limit = 0.25d0
!            !s% delta_lgTeff_limit = 1d-2!0.25d0
!            s% delta_lgL_limit_L_min = 1d99!-100
!            s% delta_lgL_limit_L_min = 1d99!-100
!
!            !s% atm_T_tau_errtol = 1d-12
!            !s% atm_T_tau_max_iters = 500
  
         if (in_inlist_pulses) then
            if (s% model_number > timestep_drop_model_number )then
                 s% max_timestep = max_dt_during_pulse
            else
                 s% max_timestep = max_dt_before_pulse
            end if

            ! time step control on pulsations
            if (period > 0d0 .and. period/s% max_timestep < 600 .and. &
            s% model_number > timestep_drop_model_number) then
                s% max_timestep = period/600d0
            end if

            if (s% model_number > turn_off_remesh_model_number .and. turn_off_remesh )then
               s% okay_to_remesh = .false.
         !               if ((s% model_number == turn_off_remesh_model_number + 1) &
         !                     .and. .not. remesh_for_envelope_model )then
         !                  do k =1,s%nz
         !                     if (s%lnT(k) >= log(2d6)) then
         !                        exit
         !                     end if
         !                  end do
         !                  s% mesh_min_k_old_for_split = k
         !               end if
         !               write (*,*) 's% mesh_min_k_old_for_split', s% mesh_min_k_old_for_split
            end if
         end if

         ! reading inlists can turn this flag off for some reason
         s% use_other_before_struct_burn_mix = .true.

         res = keep_going
      end subroutine my_before_struct_burn_mix
      
      subroutine null_binary_controls(id, binary_id, ierr)
         integer, intent(in) :: id, binary_id
         integer, intent(out) :: ierr
         ierr = 0
      end subroutine null_binary_controls

      ! returns either keep_going or terminate.
      integer function extras_finish_step(id)
         use run_star_support
         use math_lib
         integer, intent(in) :: id
         integer :: ierr,k
         real(dp) :: max_vel_inside, vesc_for_cell, vesc_surf !check_avg_v_div_vesc
         type (star_info), pointer :: s
         include 'formats'
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

         extras_finish_step = keep_going
         extras_finish_step = TDC_pulsation_extras_finish_step(id)

!         if (.not. s% x_logical_ctrl(37)) return
!         extras_finish_step = gyre_in_mesa_extras_finish_step(id)

         if (extras_finish_step == terminate) s% termination_code = t_extras_finish_step

      end function extras_finish_step




      ! here is an example that adds a mesh function for log(opacity)
      subroutine how_many_other_mesh_fcns(id, n)
         integer, intent(in) :: id
         integer, intent(out) :: n
         n = 1
      end subroutine how_many_other_mesh_fcns


      subroutine RSP_mesh( &
         id, nfcns, names, gval_is_xa_function, vals1, ierr)
         use star_def
         use math_lib
         use const_def
         integer, intent(in) :: id
         integer, intent(in) :: nfcns
         character(len=*) :: names(:)
         logical, intent(out) :: gval_is_xa_function(:)  ! (nfcns)
         real(dp), pointer :: vals1(:)  ! =(nz, nfcns)
         integer, intent(out) :: ierr
         integer :: nz, k
         real(dp), pointer :: vals(:, :)
         real(dp) :: weight1 = 1d6!1d4
         real(dp) :: weight2 = 8d5!1d4
         real(dp) :: weight3 = 0d0
         real(dp) :: logT_anchor1, logT_anchor2, logT_anchor3, lmid, delta, ell
         integer :: k_anchor1, k_anchor2

         type(star_info), pointer :: s
         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return
         names(1) = 'RSP_function'
         gval_is_xa_function(1) = .false.
         nz = s%nz
         vals(1:nz, 1:nfcns) => vals1(1:nz*nfcns)

         logT_anchor1 = log(11d3)!log(11d3)
         logT_anchor2 = log(20d3)!log(11d3)
         logT_anchor3 = log(30d3)

         lmid  = 0.5d0*(logT_anchor2+logT_anchor3)
         delta = (logT_anchor3 - logT_anchor2)

         k_anchor1 = 0
         k_anchor2 = 0

      !         do k = 1, nz
      !            if (s% lnT(k) < logT_anchor1) then
      !               vals(k, 1) = weight1*(s% m(1) - s% m(k))/Msun
      !               k_anchor = k
      !               !write (*,*) "k", k ,"dm", vals(k, 1)
      !            else if (s% lnT(k) < logT_anchor2 .and. s% lnT(k) >= logT_anchor1) then
      !               vals(k, 1) = weight2*(s% m(k_anchor) - s% m(k))/Msun
      !               !write (*,*) "k", k ,"dm", vals(k, 1)
      !            else
      !               vals(k, 1) = weight3*(s% m(1)/Msun - s% m(k)/Msun)
      !            end if
      !         end do


         do k = 1, nz
            ell = s%lnT(k)
            if (s% lnT(k) <= logT_anchor1) then
               vals(k,1) = weight1*(s%m(1) - s%m(k))/Msun
               k_anchor1 = k
            else if (s% lnT(k) <= logT_anchor2 .and. s% lnT(k) >= logT_anchor1) then
               vals(k,1) = weight2*(s%m(1) - s%m(k))/Msun
               k_anchor2 = k
            else if (s% lnT(k) < logT_anchor3) then
               ! smooth taper doqn to 0.
!               vals(k,1) = vals(k-1,1)/2d0
               vals(k,1) = (0.5d0*weight2*(1d0 - tanh( (ell - lmid)/delta )) &
                  ) * ( (s%m(k_anchor2) - s%m(k)) / Msun )
            end if
         end do

      end subroutine RSP_mesh


      subroutine photo_write(id, iounit)
         integer, intent(in) :: id, iounit
         call TDC_pulsation_photo_write(id, iounit)
      end subroutine photo_write


      subroutine photo_read(id, iounit, ierr)
         integer, intent(in) :: id, iounit
         integer, intent(out) :: ierr
         call TDC_pulsation_photo_read(id, iounit, ierr)
      end subroutine photo_read

      subroutine cepheid_dark_photon_LZ_heating(id, ierr)
         use star_lib, only: star_ptr
         use star_def, only: star_info
         use chem_lib, only: basic_composition_info
         use const_def, only: dp, amu, pi
         use auto_diff

         integer, intent(in) :: id
         integer, intent(out) :: ierr

         type(star_info), pointer :: s
         integer :: k, k_res, i_mu
         integer, parameter :: n_mu = 128
        
         real(dp) :: mu, tau_pair, p_heat_mu, p_heat_avg
         real(dp) :: eps_mix, ne_res, rhoDP_GeV_cm3, rhoDP_erg_cm3
         real(dp) :: vDM, vnorm, heat_cap, grad_floor, LZ_factor
         real(dp) :: cool_scale, T_eV, omega_pl2_eV2, Q_cool_nat, Q_cool_cgs, cool_specific
         real(dp) :: X, Y, Z, abar, zbar, z2bar, z53bar, ye
         real(dp) :: mass_correction, sumx
         real(dp) :: mA_eV, mA_s, grad_ln_ne, tau_LZ, P_LZ
         real(dp) :: r_res, L_conv, eps_shell
         real(dp) :: logdiff, best_logdiff, dr
         real(dp), allocatable :: ne(:), lnne(:), dlnne_dr(:)

         real(dp), parameter :: omega_p_coeff_eV = 3.713d-11
         real(dp), parameter :: hbar_eVs = 6.582119569d-16
         real(dp), parameter :: hbarc_eVcm = 1.973269804d-5
         real(dp), parameter :: erg_per_eV = 1.602176634d-12
         real(dp), parameter :: kB_eV_per_K = 8.617333262d-5
         real(dp), parameter :: erg_per_GeV = 1.602176634d-3
         real(dp), parameter :: tiny_val = 1d-99
         ! 1 eV^5 (energy/volume/time, natural units) in erg cm^-3 s^-1
         real(dp), parameter :: eV5_to_cgs = &
            erg_per_eV / (hbarc_eVcm**3 * hbar_eVs)

         ierr = 0
         call star_ptr(id, s, ierr)
         if (ierr /= 0) return

         eps_mix       = dp_eps_ctrl
         ne_res        = dp_ne_res_ctrl
         rhoDP_GeV_cm3 = dp_rhoDP_ctrl
         vDM           = dp_vDM_ctrl
         heat_cap      = dp_heat_cap_ctrl
         grad_floor    = max(dp_grad_floor_ctrl, 1d-99)
         LZ_factor     = dp_LZ_factor_ctrl
         cool_scale    = 1.0


         do k = 1, s% nz
            s% extra_heat(k) = 0d0
         end do

         last_max_extra_heat = 0d0
         last_L_cool = 0d0
         last_L_extra = 0d0
         last_extra_heat_shell_mass = 0d0
         last_PLZ = 0d0
         last_r_res = 0d0
         last_ne_res_model = 0d0
         last_k_res = -1
         last_L_conv = 0d0

         if (eps_mix /= eps_mix .or. ne_res /= ne_res .or. &
            rhoDP_GeV_cm3 /= rhoDP_GeV_cm3 .or. vDM /= vDM .or. &
            heat_cap /= heat_cap .or. grad_floor /= grad_floor .or. &
            LZ_factor /= LZ_factor) then
            write(*,*) 'WARNING: NaN in dark photon heating controls, skipping injection'
            return
         end if

         ! Both heating and cooling require a valid eps and ne_res
         ! (ne_res sets the dark photon mass). Without these, nothing to do.
         if (eps_mix <= 0d0 .or. ne_res <= 0d0) return

         allocate(ne(s% nz), lnne(s% nz), dlnne_dr(s% nz))

         ne(:) = 0d0
         lnne(:) = 0d0
         dlnne_dr(:) = 0d0

         ! ------------------------------------------------------------
         ! 1 Compute ne in each MESA zone.
         ! ------------------------------------------------------------
         do k = 1, s% nz
            call basic_composition_info( &
               s% species, s% chem_id, s% xa(1:s% species, k), &
               X, Y, Z, abar, zbar, z2bar, z53bar, ye, mass_correction, sumx)

            ne(k) = s% rho(k) * exp(s% lnfree_e(k)) / amu
            lnne(k) = log(max(ne(k), tiny_val))
         end do

         ! ------------------------------------------------------------
         ! 1b Dark photon thermal COOLING (volumetric energy sink).
         !     Cooling rate per volume (natural units, eV^5):
         !        Q = eps^2 * m^2 * T * omega_pl^2 / (4 pi)
         !     with m = mA_eV (set by ne_res), T and omega_pl local.
         !     Applied to every cell as a sink; independent of the
         !     resonant heating below. Disabled if cool_scale <= 0.
         ! ------------------------------------------------------------
         mA_eV = omega_p_coeff_eV * sqrt(ne_res)   ! dark photon mass (eV)

         if (cool_scale > 0d0) then
            last_L_cool = 0d0
            do k = 1, s% nz
               T_eV = kB_eV_per_K * s% T(k)                      ! eV
               omega_pl2_eV2 = omega_p_coeff_eV**2 * ne(k)       ! eV^2
               ! Q in natural units (eV^5)
               Q_cool_nat = eps_mix**2 * mA_eV**2 * T_eV * omega_pl2_eV2 / (4d0*pi)
               ! convert to erg cm^-3 s^-1, then to specific rate erg g^-1 s^-1
               Q_cool_cgs = Q_cool_nat * eV5_to_cgs
               cool_specific = cool_scale * Q_cool_cgs / max(s% rho(k), tiny_val)
               ! cooling is a sink: subtract from extra_heat
               s% extra_heat(k) = s% extra_heat(k) - cool_specific
               last_L_cool = last_L_cool + cool_specific * s% dm(k)
            end do
         end if

         ! Heating (resonant DM->photon conversion) additionally needs
         ! rhoDP and vDM. If either is zero, skip heating but keep the
         ! cooling already applied above.
         if (rhoDP_GeV_cm3 <= 0d0 .or. vDM <= 0d0) then
            deallocate(ne, lnne, dlnne_dr)
            return
         end if

         ! ------------------------------------------------------------
         ! 2 Check that the requested resonance density exists.
         ! ------------------------------------------------------------
         if (ne_res < minval(ne) .or. ne_res > maxval(ne)) then
            deallocate(ne, lnne, dlnne_dr)
            write(*,*) 'WARNING: no resonance matching, skipping injection'
            return
         end if

         ! ------------------------------------------------------------
         ! 3 Compute d ln ne / dr.
         !    MESA k=1 is usually outermost; use absolute gradient later.
         ! ------------------------------------------------------------
         if (s% nz >= 2) then
            dr = s% r(2) - s% r(1)
            if (abs(dr) > 0d0) dlnne_dr(1) = (lnne(2) - lnne(1)) / dr

            dr = s% r(s% nz) - s% r(s% nz-1)
            if (abs(dr) > 0d0) dlnne_dr(s% nz) = &
               (lnne(s% nz) - lnne(s% nz-1)) / dr
         end if

         do k = 2, s% nz-1
            dr = s% r(k+1) - s% r(k-1)
            if (abs(dr) > 0d0) dlnne_dr(k) = (lnne(k+1) - lnne(k-1)) / dr
         end do

         ! ------------------------------------------------------------
         ! 4 Choose the single MESA mass shell closest to ne_res.
         ! ------------------------------------------------------------
         k_res = 1
         best_logdiff = abs(log(max(ne(1), tiny_val)/ne_res))

         do k = 2, s% nz
            logdiff = abs(log(max(ne(k), tiny_val)/ne_res))
            if (logdiff < best_logdiff) then
               best_logdiff = logdiff
               k_res = k
            end if
         end do

         ! ------------------------------------------------------------
         ! 5 mA already computed above (from ne_res); set decay-rate form.
         ! ------------------------------------------------------------
         mA_s  = mA_eV / hbar_eVs

         ! ------------------------------------------------------------
         ! 6 Landau-Zener probability at the selected shell.
         ! ------------------------------------------------------------
         vnorm = 0.5d0 * vDM

         grad_ln_ne = max(abs(dlnne_dr(k_res)), grad_floor)

         tau_LZ = LZ_factor * eps_mix**2 * mA_s / (vnorm * grad_ln_ne)

         if (tau_LZ < 1d-6) then
            P_LZ = tau_LZ
         else
            P_LZ = 1d0 - exp(-tau_LZ)
         end if

         P_LZ = min(max(P_LZ, 0d0), 1d0)

         ! ------------------------------------------------------------
         ! 7 Total converted luminosity through the resonant sphere.
         !    Isotropic DM velocity distribution: vnorm = vDM/2.
         ! ------------------------------------------------------------
         rhoDP_erg_cm3 = rhoDP_GeV_cm3 * erg_per_GeV
         r_res = s% r(k_res)
         ! ABSORPTIVE TWO-CROSSING MODEL, ANGLE AVERAGED.
         ! No gravitational focusing. Incident mono-speed isotropic DM:
         !   incident energy per second = pi*r_res**2*rhoDP*vDM
         ! and flux-weighted mu=abs(cos(theta)) has PDF 2*mu.
         ! The code defines tau_LZ for vnorm=vDM/2, hence the
         ! TWO-crossing optical depth on a ray is tau_LZ/mu.
         ! This presumes the produced photon is absorbed, not reconverted.
         p_heat_avg = 0d0
         do i_mu = 1, n_mu
            mu = (dble(i_mu) - 0.5d0) / dble(n_mu)
            tau_pair = tau_LZ / mu
            if (tau_pair < 1d-5) then
               ! Numerically stable 1-exp(-tau_pair) for small tau_pair.
               p_heat_mu = tau_pair * &
                    (1d0 - 0.5d0*tau_pair + tau_pair**2/6d0)
            else
               p_heat_mu = 1d0 - exp(-tau_pair)
            end if
            p_heat_avg = p_heat_avg + &
                 2d0*mu*p_heat_mu/dble(n_mu)
         end do
         p_heat_avg = min(max(p_heat_avg, 0d0), 1d0)
         L_conv = pi*r_res**2 * rhoDP_erg_cm3 * vDM * p_heat_avg
         !L_conv = 2d0*pi*r_res**2 * rhoDP_erg_cm3 * vnorm * P_LZ*(2d0-P_LZ)

         ! ------------------------------------------------------------
         ! 8 Deposit all converted luminosity into one MESA mass shell.
         ! ------------------------------------------------------------
         eps_shell = L_conv / max(s% dm(k_res), tiny_val)

         if (heat_cap > 0d0) eps_shell = min(eps_shell, heat_cap)

         s% extra_heat(k_res) = s% extra_heat(k_res) + eps_shell

         ! ------------------------------------------------------------
         ! 9 Diagnostics.
         ! ------------------------------------------------------------
         last_max_extra_heat = eps_shell
         last_L_extra = eps_shell * s% dm(k_res)
         last_extra_heat_shell_mass = s% dm(k_res)
         last_PLZ = P_LZ
         last_r_res = r_res
         last_ne_res_model = ne(k_res)
         last_k_res = k_res
         last_L_conv = L_conv
         if (last_max_extra_heat > 0.5d0 * heat_cap) then
            write(*,*) 'WARNING: extra_heat reached', last_max_extra_heat, &
                     ' which is half the cap. Consider increasing cap.'
         end if         

         deallocate(ne, lnne, dlnne_dr)

      end subroutine cepheid_dark_photon_LZ_heating

      end module run_star_extras
      
