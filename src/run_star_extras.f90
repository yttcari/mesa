!   Copyright (C) 2010-2025  Bill Paxton & The MESA Team
!
!   This program is free software: you can redistribute it and/or modify
!   it under the terms of the GNU Lesser General Public License
!   as published by the Free Software Foundation,
!   either version 3 of the License, or (at your option) any later version.
!
!   This program is distributed in the hope that it will be useful,
!   but WITHOUT ANY WARRANTY; without even the implied warranty of
!   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
!   See the GNU Lesser General Public License for more details.
!
!   You should have received a copy of the GNU Lesser General Public License
!   along with this program. If not, see <https://www.gnu.org/licenses/>.

! Heats a cooling white dwarf with N PBHs at its centre. Settings live in inlist_project.
!  - Hawking power from BlackHawk (Hazma) spectra on a PBH mass grid. Only the secondary
!    spectrum is deposited; the mass-loss rate uses every primary channel.
!  - PBH mass in s% xtra(1): dM/dt = -alpha(M)/M^2 + 4 pi lambda G^2 M^2 rho_c / c_s^3.
!    The heat is the energy released along M(t) over each step, divided by dt, so energy is
!    kept however far M moves in one step.
!  - Optional GYRE g-mode periods in a Teff window, written to LOGS/gyre_modes.data.

module run_star_extras

   use star_lib
   use star_def
   use const_def
   use math_lib
   use auto_diff
   use utils_lib, only: mkdir, folder_exists
   use gyre_mesa_m

   implicit none

   real(dp), parameter :: GEV_TO_ERG = 1d9*ev2erg
   real(dp), parameter :: m_e_GeV = 0.511d-3
   integer, parameter :: i_M = 1   ! s% xtra(i_M) = PBH mass [g]

   ! one BlackHawk mass
   type pbh_spectrum
      real(dp) :: M                               ! g
      real(dp) :: alpha                           ! M^2 |dM/dt|_Hawking [g^3/s]
      real(dp) :: L_phot, L_pos0, Ne_rate         ! GeV/s, GeV/s, 1/s
      real(dp), allocatable :: E(:), dNe_half(:)  ! half of the secondary e- spectrum goes to e+
   end type pbh_spectrum

   type(pbh_spectrum), allocatable :: spec(:)
   logical :: pbh_on = .false.
   real(dp) :: M_step = 0d0   ! PBH mass at the end of the step being taken
   character(len=strlen) :: gyre_file

contains

   subroutine pbh_other_energy(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      integer :: k, nz, k_out
      real(dp) :: E_F, E_int, acc, M, L_tot, M_heat, E

      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      nz = s% nz
      do k = 1, nz
         s% extra_heat(k) = 0d0
      end do
      M = s% xtra(i_M)
      if (.not. pbh_on .or. M <= 0d0) return

      call centre(s, E_F, E_int, acc)
      if (s% x_logical_ctrl(2)) then
         M_step = evolve_mass(M, s% dt, acc, heat_beta(E_F, E_int), s% x_ctrl(8), s% x_ctrl(10), E)
         L_tot = s% x_ctrl(2) * E / s% dt
      else
         L_tot = s% x_ctrl(2) * L_dep(M, acc, heat_beta(E_F, E_int), s% x_ctrl(8))
      end if

      ! spread evenly over the innermost x_ctrl(3) Msun (at least one zone)
      M_heat = 0d0
      k_out = nz
      do k = nz, 1, -1
         M_heat = M_heat + s% dm(k)
         k_out = k
         if (M_heat >= s% x_ctrl(3)*Msun) exit
      end do
      do k = k_out, nz
         s% extra_heat(k) = L_tot / M_heat
      end do
   end subroutine pbh_other_energy


   ! Fermi energy and mean sea-electron energy [GeV] at the centre, and the Bondi
   ! coefficient acc [1/(g s)] with dM/dt_acc = acc*M^2
   subroutine centre(s, E_F, E_int, acc)
      type(star_info), pointer :: s
      real(dp), intent(out) :: E_F, E_int, acc
      integer :: nz
      nz = s% nz
      E_F   = s% eta(nz) * kerg * s% T(nz) / GEV_TO_ERG
      E_int = elec_int_GeV(s% rho(nz), s% T(nz), s% ye(nz))
      acc   = 4d0*pi*s% x_ctrl(7)*standard_cgrav**2*s% rho(nz)/s% csound(nz)**3
   end subroutine centre


   ! L1*M^2 on the mass grid [erg g^2/s] for the local E_F, E_int
   function heat_beta(E_F, E_int) result(beta)
      real(dp), intent(in) :: E_F, E_int
      real(dp) :: beta(size(spec))
      integer :: i
      do i = 1, size(spec)
         beta(i) = L1_GeV(spec(i), E_F, E_int) * GEV_TO_ERG * spec(i)% M**2
      end do
   end function heat_beta


   ! Hawking power one PBH of mass M leaves in the star [erg/s]
   real(dp) function L_hawking(M, beta)
      real(dp), intent(in) :: M, beta(:)
      L_hawking = interp_logM(M, beta) / (M*M)
   end function L_hawking


   ! all heat one PBH leaves in the star [erg/s]: Hawking products + eps * accretion
   real(dp) function L_dep(M, acc, beta, eps)
      real(dp), intent(in) :: M, acc, beta(:), eps
      L_dep = L_hawking(M, beta) + eps*acc*M*M*clight*clight
   end function L_dep


   ! dM/dt of one PBH [g/s]
   real(dp) function mdot(M, acc)
      real(dp), intent(in) :: M, acc
      mdot = -interp_logM(M, spec(:)% alpha)/(M*M) + acc*M*M
   end function mdot


   ! RK4 for one PBH over dt [s], in sub-steps of at most 1% mass change: returns the new
   ! mass and the heat E [erg] left in the star; below M_end the PBH is gone
   real(dp) function evolve_mass(M0, dt, acc, beta, eps, M_end, E) result(M)
      real(dp), intent(in) :: M0, dt, acc, beta(:), eps, M_end
      real(dp), intent(out) :: E
      real(dp) :: t, h, k1, k2, k3, k4, Ma, Mb, Mc
      M = M0
      E = 0d0
      t = 0d0
      do while (t < dt .and. M > M_end)
         k1 = mdot(M, acc)
         h = dt - t
         if (abs(k1)*h > 1d-2*M) h = 1d-2*M/abs(k1)
         Ma = M + 0.5d0*h*k1
         k2 = mdot(Ma, acc)
         Mb = M + 0.5d0*h*k2
         k3 = mdot(Mb, acc)
         Mc = M + h*k3
         k4 = mdot(Mc, acc)
         E = E + h*(L_dep(M, acc, beta, eps) + 2d0*L_dep(Ma, acc, beta, eps) &
                  + 2d0*L_dep(Mb, acc, beta, eps) + L_dep(Mc, acc, beta, eps))/6d0
         M = M + h*(k1 + 2d0*k2 + 2d0*k3 + k4)/6d0
         t = t + h
      end do
      if (M <= M_end) M = 0d0
   end function evolve_mass


   ! linear in log M between grid masses, constant beyond the ends
   real(dp) function interp_logM(M, y) result(v)
      real(dp), intent(in) :: M, y(:)
      integer :: i, n
      real(dp) :: w
      n = size(spec)
      if (M <= spec(1)% M) then
         v = y(1)
      else if (M >= spec(n)% M) then
         v = y(n)
      else
         i = 1
         do while (spec(i+1)% M < M)
            i = i + 1
         end do
         w = log(M/spec(i)% M) / log(spec(i+1)% M/spec(i)% M)
         v = (1d0 - w)*y(i) + w*y(i+1)
      end if
   end function interp_logM


   ! power one PBH of a grid mass leaves in the star [GeV/s]
   real(dp) function L1_GeV(sp, E_fermi, E_el_int) result(L)
      type(pbh_spectrum), intent(in) :: sp
      real(dp), intent(in) :: E_fermi, E_el_int
      real(dp), allocatable :: Ek(:)
      logical, allocatable :: mask(:)

      L = sp% L_phot

      ! electrons below the Fermi sea are blocked; the rest give up E_kin - E_F
      Ek = sp% E - m_e_GeV
      mask = (Ek >= E_fermi)
      if (count(mask) >= 2) L = L + trapz(pack(sp% dNe_half*(Ek - E_fermi), mask), pack(sp% E, mask))

      ! each positron annihilates with an electron of the sea
      L = L + sp% L_pos0 + E_el_int*sp% Ne_rate
   end function L1_GeV


   ! mean energy per electron in GeV; MESA doesn't give the electron part alone
   real(dp) function elec_int_GeV(rho, T, ye) result(E_int)
      real(dp), intent(in) :: rho, T, ye
      real(dp) :: n, a, x0, theta, x, eps, A_c, gx, E_density

      n = rho / (mp / ye)
      a = 8d0*pi*me**3*clight**3 / (3d0*planck_h**3)
      x0 = pow(n/a, 1d0/3d0)
      theta = kerg*T / (me*clight*clight)

      if (theta > x0) then
         E_density = 1.5d0 * n * kerg * T
      else
         eps = pi*pi*theta*theta*(2d0*x0*x0 + 1d0) / (2d0*x0**4)
         x = x0 * (1d0 - eps/3d0)
         A_c = pi * me**4 * clight**5 / (3d0*planck_h**3)
         gx = g_fn(x)
         E_density = A_c * gx * (1d0 + 4d0*pi*pi*theta*theta * &
            ((3d0*x*x + 1d0)*sqrt(x*x + 1d0) - (2d0*x*x + 1d0)) / (x*gx))
      end if

      E_int = (E_density / n) / GEV_TO_ERG

   contains
      real(dp) function f_fn(xx)
         real(dp), intent(in) :: xx
         f_fn = xx*(2d0*xx*xx - 3d0)*sqrt(xx*xx + 1d0) + 3d0*asinh(xx)
      end function f_fn
      real(dp) function g_fn(xx)
         real(dp), intent(in) :: xx
         g_fn = 8d0*xx**3*(sqrt(xx*xx + 1d0) - 1d0) - f_fn(xx)
      end function g_fn
   end function elec_int_GeV


   ! x_character_ctrl(2) lists the grid: a count, then "mass folder" per line, ascending
   ! in mass, with folders under x_character_ctrl(1) (written by set_paths.sh)
   subroutine load_pbh_spectra(s, ierr)
      type(star_info), pointer :: s
      integer, intent(out) :: ierr
      character(len=strlen) :: dir, folder
      character(len=32), allocatable :: names(:)
      real(dp), allocatable :: tab(:,:)
      real(dp) :: P_GeV, T_H
      integer :: i, j, n, ncol, unit

      ierr = 0
      dir = s% x_character_ctrl(1)
      open(newunit=unit, file=trim(s% x_character_ctrl(2)), action='read')
      read(unit,*) n
      allocate(spec(n))
      do i = 1, n
         read(unit,*) spec(i)% M, folder

         ! every primary channel carries mass away
         call read_blackhawk_table(trim(dir)//'/'//trim(folder)//'/instantaneous_primary_spectra.txt', &
            names, tab, ncol, ierr)
         if (ierr /= 0) return
         P_GeV = 0d0
         do j = 2, ncol
            P_GeV = P_GeV + trapz(tab(:,j)*tab(:,1), tab(:,1))
         end do
         spec(i)% alpha = P_GeV*GEV_TO_ERG * spec(i)% M**2 / (clight*clight)

         ! only photons and e+- of the secondary spectrum stay in the star
         call read_blackhawk_table(trim(dir)//'/'//trim(folder)//'/instantaneous_secondary_spectra.txt', &
            names, tab, ncol, ierr)
         if (ierr /= 0) return
         spec(i)% E = tab(:,1)
         spec(i)% L_phot = trapz(tab(:,find_col(names, ncol, 'photon'))*spec(i)% E, spec(i)% E)
         spec(i)% dNe_half = 0.5d0*tab(:,find_col(names, ncol, 'electron'))
         spec(i)% L_pos0 = trapz(spec(i)% dNe_half*(spec(i)% E + m_e_GeV), spec(i)% E)
         spec(i)% Ne_rate = trapz(spec(i)% dNe_half, spec(i)% E)
      end do
      close(unit)

      write(*,'(a)') ' ------------------------------ PBH spectra grid ------------------------------'
      write(*,'(a,a)') ' spectra dir: ', trim(dir)
      write(*,'(a)') '      M [g]      T_H [K]  alpha [g^3/s]   f_Page   tau [yr]  L1(0,0) [erg/s]   L1/P'
      do i = 1, n
         T_H = (planck_h/(2d0*pi))*clight**3/(8d0*pi*standard_cgrav*spec(i)% M*kerg)
         write(*,'(1p,4e11.3,e11.3,e17.4,0p,f7.3)') spec(i)% M, T_H, spec(i)% alpha, spec(i)% alpha/5.34d25, &
            spec(i)% M**3/(3d0*spec(i)% alpha)/secyer, L1_GeV(spec(i), 0d0, 0d0)*GEV_TO_ERG, &
            L1_GeV(spec(i), 0d0, 0d0)*GEV_TO_ERG*spec(i)% M**2/(spec(i)% alpha*clight*clight)
      end do
      write(*,'(a)') ' ------------------------------------------------------------------------------'
   end subroutine load_pbh_spectra


   ! BlackHawk files: a title line, a line of column names, then numbers
   subroutine read_blackhawk_table(fname, names, tab, ncol, ierr)
      character(len=*), intent(in) :: fname
      character(len=32), allocatable, intent(out) :: names(:)
      real(dp), allocatable, intent(out) :: tab(:,:)
      integer, intent(out) :: ncol, ierr
      integer, parameter :: maxcol = 64
      character(len=8192) :: line
      character(len=32) :: tmp(maxcol)
      integer :: iounit, ios, nrow, i, p, q, L

      ierr = 0
      open(newunit=iounit, file=trim(fname), status='old', action='read', iostat=ios)
      if (ios /= 0) then
         write(*,*) 'PBH: cannot open spectrum file ', trim(fname)
         ierr = -1; return
      end if

      read(iounit,'(a)') line
      read(iounit,'(a)') line

      ncol = 0; p = 1; L = len_trim(line)
      do while (p <= L)
         do while (p <= L)
            if (line(p:p) /= ' ' .and. line(p:p) /= char(9)) exit
            p = p + 1
         end do
         if (p > L) exit
         q = p
         do while (q <= L)
            if (line(q:q) == ' ' .or. line(q:q) == char(9)) exit
            q = q + 1
         end do
         ncol = ncol + 1
         tmp(ncol) = line(p:q-1)
         p = q
      end do
      allocate(names(ncol)); names = tmp(1:ncol)

      nrow = 0
      do
         read(iounit,'(a)',iostat=ios) line
         if (ios /= 0) exit
         if (len_trim(line) > 0) nrow = nrow + 1
      end do

      allocate(tab(nrow, ncol))
      rewind(iounit)
      read(iounit,'(a)') line
      read(iounit,'(a)') line
      i = 0
      do while (i < nrow)
         read(iounit,'(a)') line
         if (len_trim(line) == 0) cycle
         i = i + 1
         read(line,*) tab(i,1:ncol)
      end do
      close(iounit)
   end subroutine read_blackhawk_table


   integer function find_col(names, ncol, nm)
      character(len=32), intent(in) :: names(:)
      integer, intent(in) :: ncol
      character(len=*), intent(in) :: nm
      integer :: j
      find_col = -1
      do j = 1, ncol
         if (trim(names(j)) == nm) then
            find_col = j; return
         end if
      end do
   end function find_col


   real(dp) function trapz(y, x)
      real(dp), intent(in) :: y(:), x(:)
      integer :: i
      trapz = 0d0
      do i = 1, size(x) - 1
         trapz = trapz + 0.5d0*(y(i) + y(i+1))*(x(i+1) - x(i))
      end do
   end function trapz


   ! ------------------------------------------------------------------ GYRE

   subroutine gyre_startup(s, restart)
      type(star_info), pointer :: s
      logical, intent(in) :: restart
      integer :: unit

      call init('gyre.in')
      call set_constant('G_GRAVITY', standard_cgrav)
      call set_constant('C_LIGHT', clight)
      call set_constant('A_RADIATION', crad)
      call set_constant('M_SUN', Msun)
      call set_constant('R_SUN', Rsun)
      call set_constant('L_SUN', Lsun)
      call set_constant('GYRE_DIR', trim(mesa_dir)//'/gyre/gyre')

      gyre_file = trim(s% log_directory)//'/gyre_modes.data'
      if (restart) return
      if (.not. folder_exists(trim(s% log_directory))) call mkdir(trim(s% log_directory))
      open(newunit=unit, file=trim(gyre_file), status='replace', action='write')
      write(unit,'(a8,3a20,2a6,a20)') 'model', 'star_age', 'cosmic_age', 'Teff', 'l', 'n_pg', 'period'
      close(unit)
   end subroutine gyre_startup


   ! all g modes of l = 1, 2 in the gyre.in frequency window, every x_integer_ctrl(1)
   ! models while Teff is inside [x_ctrl(12), x_ctrl(13)]
   subroutine gyre_modes(s)
      type(star_info), pointer :: s
      real(dp), allocatable :: global_data(:), point_data(:,:)
      integer :: ipar(2), ierr, l
      real(dp) :: rpar(1)

      if (s% Teff < s% x_ctrl(12) .or. s% Teff > s% x_ctrl(13)) return
      if (mod(s% model_number, s% x_integer_ctrl(1)) /= 0) return

      call star_get_pulse_data(s% id, 'GYRE', .false., .false., .false., global_data, point_data, ierr)
      call set_model(global_data, point_data, s% gyre_data_schema)
      do l = 1, 2
         ipar = [s% id, l]
         call get_modes(l, write_mode, ipar, rpar)
      end do
   end subroutine gyre_modes


   subroutine write_mode(md, ipar, rpar, retcode)
      type(mode_t), intent(in) :: md
      integer, intent(inout) :: ipar(:)
      real(dp), intent(inout) :: rpar(:)
      integer, intent(out) :: retcode
      type(star_info), pointer :: s
      integer :: ierr, unit

      call star_ptr(ipar(1), s, ierr)
      open(newunit=unit, file=trim(gyre_file), position='append', action='write')
      write(unit,'(i8,1p,3e20.12,0p,2i6,1p,e20.12)') s% model_number, s% star_age, &
         s% star_age + s% x_ctrl(6), s% Teff, ipar(2), md% n_pg, 1d0/real(md% freq('HZ'))
      close(unit)
      retcode = 0
   end subroutine write_mode


   ! ------------------------------------------------------------------ MESA hooks

   subroutine extras_controls(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type (star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      s% other_energy => pbh_other_energy

      s% extras_startup => extras_startup
      s% extras_start_step => extras_start_step
      s% extras_check_model => extras_check_model
      s% extras_finish_step => extras_finish_step
      s% extras_after_evolve => extras_after_evolve
      s% how_many_extra_history_columns => how_many_extra_history_columns
      s% data_for_extra_history_columns => data_for_extra_history_columns
      s% how_many_extra_profile_columns => how_many_extra_profile_columns
      s% data_for_extra_profile_columns => data_for_extra_profile_columns

      s% how_many_extra_history_header_items => how_many_extra_history_header_items
      s% data_for_extra_history_header_items => data_for_extra_history_header_items
      s% how_many_extra_profile_header_items => how_many_extra_profile_header_items
      s% data_for_extra_profile_header_items => data_for_extra_profile_header_items
   end subroutine extras_controls


   subroutine extras_startup(id, restart, ierr)
      integer, intent(in) :: id
      logical, intent(in) :: restart
      integer, intent(out) :: ierr
      type (star_info), pointer :: s
      real(dp) :: E_F, E_int, acc, M, E
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      if (s% x_logical_ctrl(3)) call gyre_startup(s, restart)

      pbh_on = s% use_other_energy .and. s% x_ctrl(2) > 0d0
      if (.not. pbh_on) then
         write(*,*) 'PBH: no PBH heating (use_other_energy = .false. or N = 0)'
         s% xtra(i_M) = 0d0
         return
      end if
      call load_pbh_spectra(s, ierr)
      if (ierr /= 0) return

      ! x_ctrl(1) is the PBH mass at formation; Hawking only until the WD is born
      ! at cosmic time x_ctrl(6) (accretion in the progenitor is neglected)
      call centre(s, E_F, E_int, acc)
      if (.not. restart) s% xtra(i_M) = evolve_mass(s% x_ctrl(1), s% x_ctrl(6)*secyer, 0d0, &
         heat_beta(E_F, E_int), 0d0, s% x_ctrl(10), E)
      M = s% xtra(i_M)
      write(*,'(a)')         ' ------------------------------ PBH energy source -----------------------------'
      write(*,'(a,1pe12.4)') ' number of PBHs N              : ', s% x_ctrl(2)
      write(*,'(a,1pe12.4)') ' mass at formation [g]         : ', s% x_ctrl(1)
      write(*,'(a,1pe12.4)') ' cosmic age at WD birth [yr]   : ', s% x_ctrl(6)
      write(*,'(a,1pe12.4)') ' mass now [g]                  : ', M
      write(*,'(a,l2)')      ' mass evolves                  : ', s% x_logical_ctrl(2)
      write(*,'(a,1p2e12.4)')' Bondi lambda, efficiency      : ', s% x_ctrl(7), s% x_ctrl(8)
      if (M > 0d0) then
         write(*,'(a,1pe12.4)') ' L_hawking, all PBHs [Lsun]    : ', &
            s% x_ctrl(2)*L_hawking(M, heat_beta(E_F, E_int))/Lsun
         write(*,'(a,1p2e12.4)')' dM/dt hawking, bondi [g/s]    : ', &
            -interp_logM(M, spec(:)% alpha)/(M*M), acc*M*M
      end if
      if (acc > 0d0) write(*,'(a,1pe12.4)') ' M where Hawking = Bondi [g]   : ', &
         pow(interp_logM(M, spec(:)% alpha)/acc, 0.25d0)
      write(*,'(a)')         ' ------------------------------------------------------------------------------'
   end subroutine extras_startup


   integer function extras_start_step(id)
      integer, intent(in) :: id
      extras_start_step = 0
   end function extras_start_step


   ! stop once the star shines no brighter than the PBHs heat it, or once the
   ! PBHs have swallowed x_ctrl(11) Msun (the star's mass is not reduced)
   integer function extras_check_model(id)
      integer, intent(in) :: id
      integer :: ierr
      type (star_info), pointer :: s
      real(dp) :: L_pbh
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      extras_check_model = keep_going
      if (.not. pbh_on) return

      if (s% x_logical_ctrl(2) .and. s% x_ctrl(2)*s% xtra(i_M) > s% x_ctrl(11)*Msun) then
         write(*,'(a,1pe12.4)') ' PBHs have swallowed [Msun]: ', s% x_ctrl(2)*s% xtra(i_M)/Msun
         termination_code_str(t_xtra2) = 'PBHs swallowed x_ctrl(11) Msun'
         s% termination_code = t_xtra2
         extras_check_model = terminate
         return
      end if

      if (.not. s% x_logical_ctrl(1)) return
      if (s% star_age < s% x_ctrl(4)) return
      L_pbh = dot_product(s% dm(1:s% nz), s% extra_heat(1:s% nz)% val)
      if (L_pbh > 0d0 .and. s% L(1) <= (1d0 + s% x_ctrl(5))*L_pbh) then
         write(*,'(a)') ' ================ PBH luminosity floor reached ================'
         write(*,'(a,1pe14.6)') ' age [yr]             : ', s% star_age
         write(*,'(a,1pe14.6)') ' L_surface [erg/s]    : ', s% L(1)
         write(*,'(a,1pe14.6)') ' L_pbh     [erg/s]    : ', L_pbh
         write(*,'(a)') ' =============================================================='
         termination_code_str(t_xtra1) = 'PBH luminosity floor reached'
         s% termination_code = t_xtra1
         extras_check_model = terminate
      end if
   end function extras_check_model


   ! take the PBH mass reached over the step (from pbh_other_energy) and cap the next step
   ! at a fractional mass change x_ctrl(9); then GYRE
   integer function extras_finish_step(id)
      integer, intent(in) :: id
      integer :: ierr
      type (star_info), pointer :: s
      real(dp) :: E_F, E_int, acc, M
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      extras_finish_step = keep_going

      if (pbh_on .and. s% x_logical_ctrl(2) .and. s% xtra(i_M) > 0d0) then
         M = M_step
         s% xtra(i_M) = M
         if (M > 0d0) then
            call centre(s, E_F, E_int, acc)
            s% dt_next = min(s% dt_next, s% x_ctrl(9)*M/abs(mdot(M, acc)))
         else
            write(*,'(a,1pe12.4)') ' PBHs evaporated at age [yr]: ', s% star_age
         end if
      end if

      if (s% x_logical_ctrl(3)) call gyre_modes(s)
   end function extras_finish_step


   integer function how_many_extra_history_columns(id)
      integer, intent(in) :: id
      ! MESA's own extra_L column gives the total PBH heating
      how_many_extra_history_columns = 7
   end function how_many_extra_history_columns


   subroutine data_for_extra_history_columns(id, n, names, vals, ierr)
      integer, intent(in) :: id, n
      character (len=maxlen_history_column_name) :: names(n)
      real(dp) :: vals(n)
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      real(dp) :: E_F, E_int, acc, M
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      names(1) = 'crystal_mass_frac'   ! boundary set by MESA's phase separation
      names(2) = 'pbh_mass'            ! g, one PBH
      names(3) = 'pbh_mdot_hawking'    ! g/s, one PBH (< 0)
      names(4) = 'pbh_mdot_acc'        ! g/s, one PBH
      names(5) = 'log_pbh_L_hawking'   ! Lsun, all PBHs
      names(6) = 'log_pbh_L_acc'       ! Lsun, all PBHs
      names(7) = 'cosmic_age'          ! yr
      vals = 0d0
      vals(1) = max(0d0, s% crystal_core_boundary_mass) / s% mstar
      vals(5) = -99d0
      vals(6) = -99d0
      vals(7) = s% star_age + s% x_ctrl(6)

      M = s% xtra(i_M)
      if (.not. pbh_on .or. M <= 0d0) return
      call centre(s, E_F, E_int, acc)
      vals(2) = M
      vals(3) = -interp_logM(M, spec(:)% alpha)/(M*M)
      vals(4) = acc*M*M
      vals(5) = safe_log10(s% x_ctrl(2)*L_hawking(M, heat_beta(E_F, E_int))/Lsun)
      vals(6) = safe_log10(s% x_ctrl(2)*s% x_ctrl(8)*acc*M*M*clight*clight/Lsun)
   end subroutine data_for_extra_history_columns


   integer function how_many_extra_profile_columns(id)
      integer, intent(in) :: id
      how_many_extra_profile_columns = 0
   end function how_many_extra_profile_columns


   subroutine data_for_extra_profile_columns(id, n, nz, names, vals, ierr)
      integer, intent(in) :: id, n, nz
      character (len=maxlen_profile_column_name) :: names(n)
      real(dp) :: vals(nz,n)
      integer, intent(out) :: ierr
      ierr = 0
   end subroutine data_for_extra_profile_columns


   integer function how_many_extra_history_header_items(id)
      integer, intent(in) :: id
      how_many_extra_history_header_items = 5
   end function how_many_extra_history_header_items


   subroutine data_for_extra_history_header_items(id, n, names, vals, ierr)
      integer, intent(in) :: id, n
      character (len=maxlen_history_column_name) :: names(n)
      real(dp) :: vals(n)
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      names(1) = 'pbh_number'
      vals(1)  = s% x_ctrl(2)
      names(2) = 'pbh_mass_formation_g'
      vals(2)  = s% x_ctrl(1)
      names(3) = 'cosmic_age_at_wd_birth_yr'
      vals(3)  = s% x_ctrl(6)
      names(4) = 'bondi_lambda'
      vals(4)  = s% x_ctrl(7)
      names(5) = 'accretion_efficiency'
      vals(5)  = s% x_ctrl(8)
   end subroutine data_for_extra_history_header_items


   integer function how_many_extra_profile_header_items(id)
      integer, intent(in) :: id
      how_many_extra_profile_header_items = 0
   end function how_many_extra_profile_header_items


   subroutine data_for_extra_profile_header_items(id, n, names, vals, ierr)
      integer, intent(in) :: id, n
      character (len=maxlen_profile_column_name) :: names(n)
      real(dp) :: vals(n)
      integer, intent(out) :: ierr
      ierr = 0
   end subroutine data_for_extra_profile_header_items


   subroutine extras_after_evolve(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type (star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      if (s% x_logical_ctrl(3)) call final()
   end subroutine extras_after_evolve

end module run_star_extras
