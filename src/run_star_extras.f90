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

! Heats a cooling white dwarf with PBHs sitting at its centre, following
! source.py. Settings live in inlist_project. The PBH mass is held fixed,
! so they never evaporate.

module run_star_extras

   use star_lib
   use star_def
   use const_def
   use math_lib
   use auto_diff

   implicit none

   real(dp), parameter :: GEV_TO_ERG = 1d9*ev2erg
   real(dp), parameter :: m_e_GeV = 0.511d-3

   ! set once from the spectra at startup
   logical :: spectra_loaded = .false.
   real(dp), allocatable :: E_sec(:), dNe_half(:)   ! half of the e- spectrum goes to e+
   real(dp) :: L_pri_GeV = 0d0, L_phot_GeV = 0d0, L_pos0_GeV = 0d0, Ne_rate = 0d0

contains

   ! spread the PBH power evenly over the innermost x_ctrl(3) Msun
   subroutine pbh_other_energy(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      integer :: k, nz, k_out
      real(dp) :: E_F, E_int, L_tot, M_target, M_heat, eps

      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      nz = s% nz
      do k = 1, nz
         s% extra_heat(k) = 0d0
      end do
      if (.not. spectra_loaded) return
      if (s% x_ctrl(2) <= 0d0) return

      ! Fermi energy straight from MESA's EOS
      E_F   = s% eta(nz) * kerg * s% T(nz) / GEV_TO_ERG
      E_int = elec_int_GeV(s% rho(nz), s% T(nz), s% ye(nz))

      L_tot = pbh_L_one(E_F, E_int) * s% x_ctrl(2)

      M_target = s% x_ctrl(3) * Msun
      M_heat = 0d0
      k_out = nz
      do k = nz, 1, -1
         M_heat = M_heat + s% dm(k)
         k_out = k
         if (M_heat >= M_target) exit
      end do

      eps = L_tot / M_heat
      do k = k_out, nz
         s% extra_heat(k) = eps
      end do
   end subroutine pbh_other_energy


   ! power one PBH leaves in the star, in erg/s
   real(dp) function pbh_L_one(E_fermi, E_el_int) result(L)
      real(dp), intent(in) :: E_fermi, E_el_int   ! GeV
      real(dp), allocatable :: Ek(:), x(:), y(:)
      logical, allocatable :: mask(:)
      real(dp) :: L_GeV

      L_GeV = L_pri_GeV + L_phot_GeV

      ! electrons below the Fermi sea are blocked; the rest give up E_kin - E_F
      Ek = E_sec - m_e_GeV
      mask = (Ek >= E_fermi)
      if (count(mask) >= 2) then
         x = pack(E_sec, mask)
         y = pack(dNe_half * (Ek - E_fermi), mask)
         L_GeV = L_GeV + trapz(y, x)
      end if

      ! each positron annihilates with an electron of the sea
      L_GeV = L_GeV + L_pos0_GeV + E_el_int * Ne_rate

      L = L_GeV * GEV_TO_ERG
   end function pbh_L_one


   ! mean energy per electron in GeV; MESA doesn't give the electron part alone
   real(dp) function elec_int_GeV(rho, T, ye) result(E_int)
      real(dp), intent(in) :: rho, T, ye
      real(dp) :: n, a, x0, theta, x, eps, A_c, gx, E_density

      E_int = 0d0
      n = rho / (mp / ye)
      if (n <= 0d0 .or. T <= 0d0) return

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


   subroutine load_pbh_spectra(s, ierr)
      type(star_info), pointer :: s
      integer, intent(out) :: ierr
      character(len=strlen) :: dir, f_pri, f_sec
      character(len=32) :: mstr
      character(len=32), allocatable :: names(:)
      real(dp), allocatable :: tab(:,:), E(:), dN(:)
      integer :: j, ncol
      real(dp) :: m

      ierr = 0
      call format_pbh_mass(s% x_ctrl(1), mstr)
      dir = trim(s% x_character_ctrl(1)) // '/M' // trim(mstr)
      f_pri = trim(dir) // '/instantaneous_primary_spectra.txt'
      f_sec = trim(dir) // '/instantaneous_secondary_spectra.txt'

      call read_blackhawk_table(f_pri, names, tab, ncol, ierr)
      if (ierr /= 0) return
      E = tab(:,1)
      L_pri_GeV = 0d0
      do j = 2, ncol
         select case (trim(names(j)))
         case ('graviton', 'DM', 'neutrinos')
            ! these escape
         case ('photon', 'electron')
            ! counted in the secondary spectrum
         case ('gluons', 'higgs', 'Z0')
            ! no antiparticle
            dN = tab(:,j)
            L_pri_GeV = L_pri_GeV + trapz(dN*E, E)
         case default
            ! particle plus antiparticle, as in source.py
            m = rest_mass_GeV(trim(names(j)), ierr)
            if (ierr /= 0) return
            dN = tab(:,j)
            L_pri_GeV = L_pri_GeV + trapz(dN*(2d0*E - m), E)
         end select
      end do


      call read_blackhawk_table(f_sec, names, tab, ncol, ierr)
      if (ierr /= 0) return
      E_sec = tab(:,1)

      j = find_col(names, ncol, 'photon')
      if (j < 0) then
         write(*,*) 'PBH: no photon column in ', trim(f_sec); ierr = -1; return
      end if
      L_phot_GeV = trapz(tab(:,j)*E_sec, E_sec)

      j = find_col(names, ncol, 'electron')
      if (j < 0) then
         write(*,*) 'PBH: no electron column in ', trim(f_sec); ierr = -1; return
      end if
      dNe_half = 0.5d0 * tab(:,j)
      L_pos0_GeV = trapz(dNe_half*(E_sec + m_e_GeV), E_sec)
      Ne_rate    = trapz(dNe_half, E_sec)

      spectra_loaded = .true.

      write(*,'(a)')        ' ------------------ PBH energy source ------------------'
      write(*,'(a,a)')      ' spectra dir             : ', trim(dir)
      write(*,'(a,1pe12.4)') ' PBH mass [g]            : ', s% x_ctrl(1)
      write(*,'(a,1pe12.4)') ' number of PBHs N        : ', s% x_ctrl(2)
      write(*,'(a,1pe12.4)') ' Hawking T [K]           : ', &
         (planck_h/(2d0*pi)) * clight**3 / (8d0*pi*standard_cgrav*s% x_ctrl(1)*kerg)
      write(*,'(a,1pe12.4)') ' L_primary   [erg/s/PBH] : ', L_pri_GeV*GEV_TO_ERG
      write(*,'(a,1pe12.4)') ' L_photon    [erg/s/PBH] : ', L_phot_GeV*GEV_TO_ERG
      write(*,'(a,1pe12.4)') ' L_e+(E_int=0)[erg/s/PBH]: ', L_pos0_GeV*GEV_TO_ERG
      write(*,'(a,1pe12.4)') ' L(E_F=0,E_int=0) [erg/s/PBH]: ', pbh_L_one(0d0, 0d0)
      write(*,'(a,1pe12.4)') ' deposition mass [Msun]  : ', s% x_ctrl(3)
      write(*,'(a)')        ' ------------------------------------------------------'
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
         write(*,*) 'PBH: compute it with BlackHawk first (or check x_ctrl(1) / x_character_ctrl(1))'
         ierr = -1; return
      end if

      read(iounit,'(a)',iostat=ios) line
      read(iounit,'(a)',iostat=ios) line
      if (ios /= 0) then
         ierr = -1; close(iounit); return
      end if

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
         if (ncol > maxcol) then
            write(*,*) 'PBH: too many columns in ', trim(fname); ierr = -1; close(iounit); return
         end if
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
      if (nrow < 2) then
         write(*,*) 'PBH: not enough rows in ', trim(fname); ierr = -1; close(iounit); return
      end if

      allocate(tab(nrow, ncol))
      rewind(iounit)
      read(iounit,'(a)') line
      read(iounit,'(a)') line
      i = 0
      do while (i < nrow)
         read(iounit,'(a)',iostat=ios) line
         if (ios /= 0) exit
         if (len_trim(line) == 0) cycle
         i = i + 1
         read(line,*,iostat=ios) tab(i,1:ncol)
         if (ios /= 0) then
            write(*,*) 'PBH: bad data line in ', trim(fname), ' row ', i
            ierr = -1; close(iounit); return
         end if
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


   ! rest masses in GeV, same as constants.py
   real(dp) function rest_mass_GeV(nm, ierr) result(m)
      character(len=*), intent(in) :: nm
      integer, intent(inout) :: ierr
      select case (nm)
      case ('higgs');    m = 125.2d0
      case ('W+-');      m = 80.3692d0
      case ('Z0');       m = 91.188d0
      case ('electron'); m = 0.511d-3
      case ('muon');     m = 105.66d-3
      case ('tau');      m = 1.77693d0
      case ('up');       m = 2.16d-3
      case ('down');     m = 4.7d-3
      case ('charm');    m = 1.273d0
      case ('top');      m = 172.57d0
      case ('strange');  m = 93.5d-3
      case ('bottom');   m = 4.183d0
      case ('gluons');   m = 0d0
      case default
         m = 0d0
         write(*,*) 'PBH: no rest mass for species "', nm, '"'
         ierr = -1
      end select
   end function rest_mass_GeV


   ! 5e14 -> '5e+14', to match BlackHawk's folder names
   subroutine format_pbh_mass(M, str)
      real(dp), intent(in) :: M
      character(len=*), intent(out) :: str
      integer :: ex, mant
      ex = floor(log10(M))
      mant = nint(M / 10d0**ex)
      if (mant >= 10) then
         mant = 1; ex = ex + 1
      end if
      if (ex >= 0) then
         write(str,'(i0,a,i2.2)') mant, 'e+', ex
      else
         write(str,'(i0,a,i2.2)') mant, 'e-', -ex
      end if
   end subroutine format_pbh_mass


   real(dp) function trapz(y, x)
      real(dp), intent(in) :: y(:), x(:)
      integer :: i
      trapz = 0d0
      do i = 1, size(x) - 1
         trapz = trapz + 0.5d0*(y(i) + y(i+1))*(x(i+1) - x(i))
      end do
   end function trapz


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
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      if (.not. s% use_other_energy) then
         write(*,*) 'PBH: use_other_energy = .false. -> no PBH heating'
         return
      end if
      if (s% x_ctrl(1) <= 0d0) then
         write(*,*) 'PBH: x_ctrl(1) (PBH mass in g) must be > 0'
         ierr = -1; return
      end if
      if (.not. spectra_loaded) call load_pbh_spectra(s, ierr)
   end subroutine extras_startup


   integer function extras_start_step(id)
      integer, intent(in) :: id
      integer :: ierr
      type (star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      extras_start_step = 0
   end function extras_start_step


   ! stop once the star shines no brighter than the PBHs heat it
   integer function extras_check_model(id)
      integer, intent(in) :: id
      integer :: ierr
      type (star_info), pointer :: s
      real(dp) :: ratio, L_pbh
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      extras_check_model = keep_going

      if (.not. s% x_logical_ctrl(1)) return
      if (s% star_age < s% x_ctrl(4)) return
      L_pbh = dot_product(s% dm(1:s% nz), s% extra_heat(1:s% nz)% val)
      if (L_pbh <= 0d0) return

      ratio = s% L(1) / L_pbh
      if (ratio <= 1d0 + s% x_ctrl(5)) then
         write(*,'(a)') ' ================ PBH luminosity floor reached ================'
         write(*,'(a,1pe14.6)') ' age [yr]             : ', s% star_age
         write(*,'(a,1pe14.6)') ' L_surface [erg/s]    : ', s% L(1)
         write(*,'(a,1pe14.6)') ' L_pbh     [erg/s]    : ', L_pbh
         write(*,'(a,0pf14.6)') ' log L_floor / Lsun   : ', safe_log10(s% L(1)/Lsun)
         write(*,'(a)') ' =============================================================='
         termination_code_str(t_xtra1) = 'PBH luminosity floor reached'
         s% termination_code = t_xtra1
         extras_check_model = terminate
      end if
   end function extras_check_model


   integer function how_many_extra_history_columns(id)
      integer, intent(in) :: id
      ! MESA's own extra_L column already gives the PBH power
      how_many_extra_history_columns = 0
   end function how_many_extra_history_columns


   subroutine data_for_extra_history_columns(id, n, names, vals, ierr)
      integer, intent(in) :: id, n
      character (len=maxlen_history_column_name) :: names(n)
      real(dp) :: vals(n)
      integer, intent(out) :: ierr
      ierr = 0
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
      how_many_extra_history_header_items = 2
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
      names(1) = 'pbh_mass_g'
      vals(1)  = s% x_ctrl(1)
      names(2) = 'pbh_number'
      vals(2)  = s% x_ctrl(2)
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


   integer function extras_finish_step(id)
      integer, intent(in) :: id
      integer :: ierr
      type (star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      extras_finish_step = keep_going
   end function extras_finish_step


   subroutine extras_after_evolve(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type (star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
   end subroutine extras_after_evolve

end module run_star_extras
