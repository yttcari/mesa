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

! Heats a cooling white dwarf with PBHs. Settings live in inlist_project.
!  - Hawking power from BlackHawk spectra on a PBH mass grid. Only the secondary
!    spectrum is deposited; the mass-loss rate uses every primary channel.
!  - The PBHs are populations p = (mass node i, location node j) with number N_p, mass M_p(t)
!    and enclosed-mass fraction q_j. Mass nodes are quadrature points of the formation mass
!    function, dense where PBHs evaporate during the run; location nodes are equal-number
!    quantiles of the spatial distribution.
!  - dM/dt = -alpha(M)/M^2 + 4 pi lambda G^2 M^2 rho/c_s^3 at the population's zone. The heat
!    is the energy released along M(t) over each step, divided by dt.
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

   ! one BlackHawk mass
   type pbh_spectrum
      real(dp) :: M                               ! g
      real(dp) :: alpha                           ! M^2 |dM/dt|_Hawking [g^3/s]
      real(dp) :: L_phot, L_pos0, Ne_rate         ! GeV/s, GeV/s, 1/s
      real(dp), allocatable :: E(:), dNe_half(:)  ! half of the secondary e- spectrum goes to e+
   end type pbh_spectrum

   type(pbh_spectrum), allocatable :: spec(:)
   logical :: pbh_on = .false.
   character(len=strlen) :: gyre_file, pop_file

   ! populations p = (i-1)*nloc + j; saved in photos
   integer :: nmass = 0, nloc = 0
   real(dp), allocatable :: M0(:)              ! formation mass of node i [g]
   real(dp), allocatable :: loc_q(:)           ! enclosed-mass fraction of node j
   real(dp), allocatable :: pop_N(:), pop_M(:) ! number, mass [g]
   real(dp), allocatable :: pop_Mnew(:), pop_L(:)   ! end-of-step mass, mean heat [erg/s] of the step
   real(dp) :: L_step = 0d0, L_prev = 0d0      ! total mean heat of this and the last accepted step
   real(dp) :: win_lo = 0d0, win_hi = 0d0      ! formation masses evaporating during the run

contains

   subroutine pbh_other_energy(id, ierr)
      integer, intent(in) :: id
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      integer :: i, j, p, k, kp, k1, k2
      real(dp) :: E_F, E_int, acc, E, H
      real(dp), allocatable :: beta(:)

      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      do k = 1, s% nz
         s% extra_heat(k) = 0d0
      end do
      L_step = 0d0
      if (.not. pbh_on) return

      do j = 1, nloc
         kp = zone_of(s, loc_q(j))
         call local(s, kp, E_F, E_int, acc)
         beta = heat_beta(E_F, E_int)
         H = 0d0
         do i = 1, nmass
            p = (i-1)*nloc + j
            pop_Mnew(p) = pop_M(p)
            pop_L(p) = 0d0
            if (pop_M(p) <= 0d0) cycle
            if (s% x_logical_ctrl(2)) then
               pop_Mnew(p) = evolve_mass(pop_M(p), s% dt, acc, beta, s% x_ctrl(8), s% x_ctrl(10), E)
               pop_L(p) = pop_N(p)*E/s% dt
            else
               pop_L(p) = pop_N(p)*L_dep(pop_M(p), acc, beta, s% x_ctrl(8))
            end if
            H = H + pop_L(p)
         end do
         L_step = L_step + H
         call heat_zones(s, loc_q(j), kp, k1, k2)
         do k = k1, k2
            s% extra_heat(k) = s% extra_heat(k) + H/sum(s% dm(k1:k2))
         end do
      end do
   end subroutine pbh_other_energy


   ! zone holding enclosed-mass fraction q (q = 0: the central zone)
   integer function zone_of(s, q) result(k)
      type(star_info), pointer :: s
      real(dp), intent(in) :: q
      k = s% nz
      do while (k > 1 .and. s% q(k) < q)
         k = k - 1
      end do
   end function zone_of


   ! zones k1 (outer) to k2 (inner) sharing the heat of a location: x_ctrl(3) Msun around it,
   ! starting at the centre when it is closer than half that
   subroutine heat_zones(s, q, kp, k1, k2)
      type(star_info), pointer :: s
      real(dp), intent(in) :: q
      integer, intent(in) :: kp
      integer, intent(out) :: k1, k2
      real(dp) :: m_lo, m_hi
      m_lo = max(0d0, q*s% mstar - 0.5d0*s% x_ctrl(3)*Msun)
      m_hi = m_lo + s% x_ctrl(3)*Msun
      k1 = kp
      do while (k1 > 1 .and. s% m(k1) < m_hi)
         k1 = k1 - 1
      end do
      k2 = kp
      do while (k2 < s% nz .and. s% m(k2+1) > m_lo)
         k2 = k2 + 1
      end do
   end subroutine heat_zones


   ! Fermi energy and mean sea-electron energy [GeV] in zone k, and the Bondi coefficient
   ! acc [1/(g s)] with dM/dt_acc = acc*M^2
   subroutine local(s, k, E_F, E_int, acc)
      type(star_info), pointer :: s
      integer, intent(in) :: k
      real(dp), intent(out) :: E_F, E_int, acc
      E_F   = s% eta(k) * kerg * s% T(k) / GEV_TO_ERG
      E_int = elec_int_GeV(s% rho(k), s% T(k), s% ye(k))
      acc   = 4d0*pi*s% x_ctrl(7)*standard_cgrav**2*s% rho(k)/s% csound(k)**3
   end subroutine local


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
   real(dp) function evolve_mass(M_start, dt, acc, beta, eps, M_end, E) result(M)
      real(dp), intent(in) :: M_start, dt, acc, beta(:), eps, M_end
      real(dp), intent(out) :: E
      real(dp) :: t, h, k1, k2, k3, k4, Ma, Mb, Mc
      M = M_start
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
      v = lin_interp(log(M), log(spec(:)% M), y)
   end function interp_logM


   ! linear interpolation in x (ascending), constant beyond the ends
   real(dp) function lin_interp(x, xs, ys) result(v)
      real(dp), intent(in) :: x, xs(:), ys(:)
      integer :: i, n
      n = size(xs)
      if (x <= xs(1)) then
         v = ys(1)
      else if (x >= xs(n)) then
         v = ys(n)
      else
         i = 1
         do while (xs(i+1) < x)
            i = i + 1
         end do
         v = ys(i) + (ys(i+1) - ys(i))*(x - xs(i))/(xs(i+1) - xs(i))
      end if
   end function lin_interp


   ! two-column text file; lines that do not read as two numbers are skipped
   subroutine read_two_columns(fname, tab)
      character(len=*), intent(in) :: fname
      real(dp), allocatable, intent(out) :: tab(:,:)
      real(dp) :: a, b
      real(dp), allocatable :: buf(:,:)
      integer :: unit, ios, n
      allocate(buf(2, 100000))
      n = 0
      open(newunit=unit, file=trim(fname), status='old', action='read')
      do
         read(unit, *, iostat=ios) a, b
         if (ios < 0) exit
         if (ios > 0) cycle
         n = n + 1
         buf(:, n) = [a, b]
      end do
      close(unit)
      tab = transpose(buf(:, 1:n))
   end subroutine read_two_columns


   ! ------------------------------------------------------------------ PBH populations

   ! Hawking lifetime of a PBH formed with mass M [s]: int_0^M m^2/alpha(m) dm
   real(dp) function tau_evap(M)
      real(dp), intent(in) :: M
      real(dp) :: lnm(400), f(400)
      integer :: i
      do i = 1, 400
         lnm(i) = log(1d8) + (log(M) - log(1d8))*(i - 1)/399d0
         f(i) = exp(3d0*lnm(i))/interp_logM(exp(lnm(i)), spec(:)% alpha)
      end do
      tau_evap = trapz(f, lnm)
   end function tau_evap


   ! formation mass that evaporates (Hawking only) at cosmic time t [s]
   real(dp) function M_evap(t)
      real(dp), intent(in) :: t
      real(dp) :: lo, hi, mid
      integer :: it
      lo = log(1d8)
      hi = log(1d22)
      do it = 1, 80
         mid = 0.5d0*(lo + hi)
         if (tau_evap(exp(mid)) < t) then
            lo = mid
         else
            hi = mid
         end if
      end do
      M_evap = exp(0.5d0*(lo + hi))
   end function M_evap


   ! formation mass function psi(M) (Carr's convention, proportional to dN/dlnM),
   ! x_integer_ctrl(2) = 1 log-normal (M_c = x_ctrl(1), sigma = x_ctrl(14));
   ! 2 power law M^(gamma-1) (gamma = x_ctrl(15)); 3 critical collapse M^2.85 exp(-(M/M_f)^2.85)
   ! (M_f = x_ctrl(1)); 4 table x_character_ctrl(3) (M [g], psi)
   real(dp) function psi(s, lnM, tab)
      type(star_info), pointer :: s
      real(dp), intent(in) :: lnM, tab(:,:)
      real(dp) :: x
      select case (s% x_integer_ctrl(2))
      case (1)
         x = (lnM - log(s% x_ctrl(1)))/s% x_ctrl(14)
         psi = exp(-lnM - 0.5d0*x*x)
      case (2)
         psi = exp((s% x_ctrl(15) - 1d0)*lnM)
      case (3)
         x = exp(lnM)/s% x_ctrl(1)
         psi = x**2.85d0*exp(-x**2.85d0)
      case default
         psi = lin_interp(lnM, log(tab(:,1)), tab(:,2))
      end select
   end function psi


   ! quadrature nodes M0(i), weights w(i) (sum 1) of the formation mass function in ln M:
   ! x_integer_ctrl(3) per decade, x_integer_ctrl(4) per decade for formation masses that
   ! evaporate between WD birth and max_age; Simpson's rule in each cell.
   ! x_integer_ctrl(2) = 0: one mass x_ctrl(1)
   subroutine mass_nodes(s, w)
      type(star_info), pointer :: s
      real(dp), allocatable, intent(out) :: w(:)
      real(dp), allocatable :: e(:), tab(:,:)
      real(dp) :: lo, hi, x, xn, d, w1, w2, a, b, m
      integer :: i

      if (s% x_integer_ctrl(2) == 0) then
         nmass = 1
         M0 = [s% x_ctrl(1)]
         w = [1d0]
         return
      end if

      allocate(tab(1, 2))
      select case (s% x_integer_ctrl(2))
      case (1)
         lo = log(s% x_ctrl(1)) - 5d0*s% x_ctrl(14)
         hi = log(s% x_ctrl(1)) + 5d0*s% x_ctrl(14)
      case (2)
         lo = log(s% x_ctrl(16))
         hi = log(s% x_ctrl(17))
      case (3)
         lo = log(s% x_ctrl(1)) - 3.5d0
         hi = log(s% x_ctrl(1)) + 1.2d0
      case default
         call read_two_columns(s% x_character_ctrl(3), tab)
         lo = log(tab(1,1))
         hi = log(tab(size(tab,1),1))
      end select

      win_lo = 0.9d0*M_evap(s% x_ctrl(6)*secyer)
      win_hi = 1.1d0*M_evap((s% x_ctrl(6) + s% max_age)*secyer)
      w1 = log(win_lo)
      w2 = log(win_hi)

      e = [lo]
      x = lo
      do while (x < hi)
         d = ln10/s% x_integer_ctrl(3)
         if (x >= w1 .and. x < w2) d = ln10/s% x_integer_ctrl(4)
         xn = min(x + d, hi)
         if (x < w1 .and. xn > w1) xn = w1
         if (x < w2 .and. xn > w2) xn = w2
         e = [e, xn]
         x = xn
      end do

      nmass = size(e) - 1
      allocate(M0(nmass), w(nmass))
      do i = 1, nmass
         a = e(i)
         b = e(i+1)
         m = 0.5d0*(a + b)
         M0(i) = exp(m)
         w(i) = (b - a)*(psi(s, a, tab) + 4d0*psi(s, m, tab) + psi(s, b, tab))/6d0
      end do
      w = w/sum(w)
   end subroutine mass_nodes


   ! x_integer_ctrl(6) equal-number quantiles (enclosed-mass fraction) of the spatial
   ! distribution x_integer_ctrl(5): 0 centre (one node); 1 per gram, q < x_ctrl(18);
   ! 2 per volume, r < x_ctrl(19) R; 3 per volume ~ exp(-r^2/r_c^2), r_c = x_ctrl(19) R;
   ! 4 table x_character_ctrl(4) (q, dN/dq)
   subroutine location_nodes(s)
      type(star_info), pointer :: s
      real(dp), allocatable :: F(:), tab(:,:)
      real(dp) :: q_in, r_in, R, target
      integer :: k, j, nz

      if (s% x_integer_ctrl(5) == 0) then
         nloc = 1
         loc_q = [0d0]
         return
      end if

      nz = s% nz
      R = s% r(1)
      if (s% x_integer_ctrl(5) == 4) call read_two_columns(s% x_character_ctrl(4), tab)
      allocate(F(nz+1))
      F(nz+1) = 0d0
      do k = nz, 1, -1
         q_in = 0d0
         r_in = 0d0
         if (k < nz) then
            q_in = s% q(k+1)
            r_in = s% r(k+1)
         end if
         select case (s% x_integer_ctrl(5))
         case (1)
            F(k) = merge(s% dm(k), 0d0, q_in < s% x_ctrl(18))
         case (2)
            F(k) = merge(s% dm(k)/s% rho(k), 0d0, r_in < s% x_ctrl(19)*R)
         case (3)
            F(k) = s% dm(k)/s% rho(k)*exp(-(0.5d0*(s% r(k) + r_in)/(s% x_ctrl(19)*R))**2)
         case default
            F(k) = lin_interp(0.5d0*(s% q(k) + q_in), tab(:,1), tab(:,2))*(s% q(k) - q_in)
         end select
         F(k) = F(k) + F(k+1)
      end do
      F = F/F(1)

      nloc = s% x_integer_ctrl(6)
      allocate(loc_q(nloc))
      do j = 1, nloc
         target = (j - 0.5d0)/nloc
         k = nz
         do while (F(k) < target)
            k = k - 1
         end do
         q_in = 0d0
         if (k < nz) q_in = s% q(k+1)
         loc_q(j) = q_in + (target - F(k+1))/(F(k) - F(k+1))*(s% q(k) - q_in)
      end do
   end subroutine location_nodes


   ! N = x_ctrl(2) PBHs at formation, shared by the mass weights and equally by the locations;
   ! each mass node evaporates (Hawking only) until the WD is born at cosmic time x_ctrl(6)
   subroutine build_populations(s)
      type(star_info), pointer :: s
      real(dp), allocatable :: w(:), beta(:)
      real(dp) :: Mb, E
      integer :: i, j, p

      call mass_nodes(s, w)
      call location_nodes(s)
      allocate(pop_N(nmass*nloc), pop_M(nmass*nloc), pop_Mnew(nmass*nloc), pop_L(nmass*nloc))
      beta = heat_beta(0d0, 0d0)
      do i = 1, nmass
         Mb = evolve_mass(M0(i), s% x_ctrl(6)*secyer, 0d0, beta, 0d0, s% x_ctrl(10), E)
         do j = 1, nloc
            p = (i-1)*nloc + j
            pop_N(p) = s% x_ctrl(2)*w(i)/nloc
            pop_M(p) = Mb
         end do
      end do
      pop_Mnew = pop_M
      pop_L = 0d0
   end subroutine build_populations


   subroutine report_populations(s)
      type(star_info), pointer :: s
      real(dp), allocatable :: beta(:)
      real(dp) :: E_F, E_int, acc, Na, NM, LH
      integer :: i, j, p
      Na = 0d0
      NM = 0d0
      LH = 0d0
      do j = 1, nloc
         call local(s, zone_of(s, loc_q(j)), E_F, E_int, acc)
         beta = heat_beta(E_F, E_int)
         do i = 1, nmass
            p = (i-1)*nloc + j
            if (pop_M(p) <= 0d0) cycle
            Na = Na + pop_N(p)
            NM = NM + pop_N(p)*pop_M(p)
            LH = LH + pop_N(p)*L_hawking(pop_M(p), beta)
         end do
      end do
      write(*,'(a)')          ' ------------------------------ PBH populations -------------------------------'
      write(*,'(a,1pe12.4)')  ' number at formation             : ', s% x_ctrl(2)
      write(*,'(a,i3,a,i6)')  ' mass function, mass nodes       : ', s% x_integer_ctrl(2), '  ', nmass
      write(*,'(a,1p2e12.4)') ' formation masses [g]            : ', minval(M0), maxval(M0)
      if (win_hi > 0d0) write(*,'(a,1p2e12.4)') ' dense nodes (evaporate in run)  : ', win_lo, win_hi
      write(*,'(a,i3,a,i6)')  ' location type, location nodes   : ', s% x_integer_ctrl(5), '  ', nloc
      write(*,'(a,99f7.4)')   ' location nodes q = m/M          : ', loc_q
      write(*,'(a,1pe12.4)')  ' cosmic age at WD birth [yr]     : ', s% x_ctrl(6)
      write(*,'(a,1pe12.4)')  ' alive now                       : ', Na
      if (Na > 0d0) write(*,'(a,1pe12.4)') ' mean mass now [g]               : ', NM/Na
      write(*,'(a,1pe12.4)')  ' L_hawking, all PBHs [Lsun]      : ', LH/Lsun
      write(*,'(a,l2)')       ' mass evolves                    : ', s% x_logical_ctrl(2)
      write(*,'(a,1p2e12.4)') ' Bondi lambda, efficiency        : ', s% x_ctrl(7), s% x_ctrl(8)
      write(*,'(a)')          ' ------------------------------------------------------------------------------'
   end subroutine report_populations


   subroutine pop_file_startup(s, restart)
      type(star_info), pointer :: s
      logical, intent(in) :: restart
      integer :: unit
      pop_file = trim(s% log_directory)//'/pbh_populations.data'
      if (restart) return
      if (.not. folder_exists(trim(s% log_directory))) call mkdir(trim(s% log_directory))
      open(newunit=unit, file=trim(pop_file), status='replace', action='write')
      write(unit,'(a8,2a20,3a8,5a20)') 'model', 'star_age', 'cosmic_age', 'p', 'i', 'j', &
         'M_form', 'M', 'N', 'q', 'L'
      close(unit)
   end subroutine pop_file_startup


   subroutine write_populations(s)
      type(star_info), pointer :: s
      integer :: unit, i, j, p
      open(newunit=unit, file=trim(pop_file), position='append', action='write')
      do i = 1, nmass
         do j = 1, nloc
            p = (i-1)*nloc + j
            write(unit,'(i8,1p,2e20.12,0p,3i8,1p,5e20.12)') s% model_number, s% star_age, &
               s% star_age + s% x_ctrl(6), p, i, j, M0(i), pop_M(p), pop_N(p), loc_q(j), pop_L(p)
         end do
      end do
      close(unit)
   end subroutine write_populations


   subroutine pbh_photo_write(id, iounit)
      integer, intent(in) :: id, iounit
      write(iounit) nmass, nloc
      if (nmass*nloc > 0) write(iounit) M0, loc_q, pop_N, pop_M, L_prev
   end subroutine pbh_photo_write


   subroutine pbh_photo_read(id, iounit, ierr)
      integer, intent(in) :: id, iounit
      integer, intent(out) :: ierr
      read(iounit, iostat=ierr) nmass, nloc
      if (ierr /= 0 .or. nmass*nloc == 0) return
      allocate(M0(nmass), loc_q(nloc), pop_N(nmass*nloc), pop_M(nmass*nloc), pop_L(nmass*nloc))
      read(iounit, iostat=ierr) M0, loc_q, pop_N, pop_M, L_prev
      pop_Mnew = pop_M
      pop_L = 0d0
   end subroutine pbh_photo_read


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
      s% other_photo_write => pbh_photo_write
      s% other_photo_read => pbh_photo_read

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

      if (s% x_logical_ctrl(3)) call gyre_startup(s, restart)

      pbh_on = s% use_other_energy .and. s% x_ctrl(2) > 0d0
      if (.not. pbh_on) then
         write(*,*) 'PBH: no PBH heating (use_other_energy = .false. or N = 0)'
         return
      end if
      call load_pbh_spectra(s, ierr)
      if (ierr /= 0) return
      if (.not. restart) call build_populations(s)
      if (s% x_integer_ctrl(7) > 0) call pop_file_startup(s, restart)
      call report_populations(s)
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

      if (s% x_logical_ctrl(2) .and. sum(pop_N*pop_Mnew) > s% x_ctrl(11)*Msun) then
         write(*,'(a,1pe12.4)') ' PBHs have swallowed [Msun]: ', sum(pop_N*pop_Mnew)/Msun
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


   ! take the masses reached over the step (from pbh_other_energy), cap the next step at a
   ! relative change x_ctrl(9) of the total PBH heat, write the populations; then GYRE
   integer function extras_finish_step(id)
      integer, intent(in) :: id
      integer :: ierr, n_alive
      type (star_info), pointer :: s
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      extras_finish_step = keep_going

      if (pbh_on .and. s% x_logical_ctrl(2)) then
         n_alive = count(pop_M > 0d0)
         pop_M = pop_Mnew
         if (count(pop_M > 0d0) < n_alive) write(*,'(a,i6,a,i6,a,1pe12.4)') ' PBH populations evaporated:', &
            n_alive - count(pop_M > 0d0), ', left:', count(pop_M > 0d0), ', age [yr]:', s% star_age
         if (L_prev > 0d0 .and. L_step > 0d0 .and. L_step /= L_prev) &
            s% dt_next = min(s% dt_next, s% x_ctrl(9)*s% dt*L_step/abs(L_step - L_prev))
         L_prev = L_step
      end if
      if (pbh_on .and. s% x_integer_ctrl(7) > 0) then
         if (mod(s% model_number, s% x_integer_ctrl(7)) == 0) call write_populations(s)
      end if

      if (s% x_logical_ctrl(3)) call gyre_modes(s)
   end function extras_finish_step


   integer function how_many_extra_history_columns(id)
      integer, intent(in) :: id
      ! MESA's own extra_L column gives the total PBH heating (mean over the step)
      how_many_extra_history_columns = 9
   end function how_many_extra_history_columns


   subroutine data_for_extra_history_columns(id, n, names, vals, ierr)
      integer, intent(in) :: id, n
      character (len=maxlen_history_column_name) :: names(n)
      real(dp) :: vals(n)
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      real(dp), allocatable :: beta(:)
      real(dp) :: E_F, E_int, acc, M, Na, NM, mh, ma, LH, LA
      integer :: i, j, p
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return

      names(1) = 'crystal_mass_frac'   ! boundary set by MESA's phase separation
      names(2) = 'pbh_mass'            ! g, number-weighted mean of the PBHs alive
      names(3) = 'pbh_mdot_hawking'    ! g/s, mean per PBH alive (< 0)
      names(4) = 'pbh_mdot_acc'        ! g/s, mean per PBH alive
      names(5) = 'log_pbh_L_hawking'   ! Lsun, all PBHs, at the end of the step
      names(6) = 'log_pbh_L_acc'       ! Lsun, all PBHs, at the end of the step
      names(7) = 'cosmic_age'          ! yr
      names(8) = 'pbh_number_alive'
      names(9) = 'pbh_total_mass'      ! Msun, all PBHs
      vals = 0d0
      vals(1) = max(0d0, s% crystal_core_boundary_mass) / s% mstar
      vals(5) = -99d0
      vals(6) = -99d0
      vals(7) = s% star_age + s% x_ctrl(6)
      if (.not. pbh_on) return

      Na = 0d0; NM = 0d0; mh = 0d0; ma = 0d0; LH = 0d0; LA = 0d0
      do j = 1, nloc
         call local(s, zone_of(s, loc_q(j)), E_F, E_int, acc)
         beta = heat_beta(E_F, E_int)
         do i = 1, nmass
            p = (i-1)*nloc + j
            M = pop_M(p)
            if (M <= 0d0) cycle
            Na = Na + pop_N(p)
            NM = NM + pop_N(p)*M
            mh = mh - pop_N(p)*interp_logM(M, spec(:)% alpha)/(M*M)
            ma = ma + pop_N(p)*acc*M*M
            LH = LH + pop_N(p)*L_hawking(M, beta)
            LA = LA + pop_N(p)*s% x_ctrl(8)*acc*M*M*clight*clight
         end do
      end do
      if (Na <= 0d0) return
      vals(2) = NM/Na
      vals(3) = mh/Na
      vals(4) = ma/Na
      vals(5) = safe_log10(LH/Lsun)
      vals(6) = safe_log10(LA/Lsun)
      vals(8) = Na
      vals(9) = NM/Msun
   end subroutine data_for_extra_history_columns


   integer function how_many_extra_profile_columns(id)
      integer, intent(in) :: id
      how_many_extra_profile_columns = 1
   end function how_many_extra_profile_columns


   subroutine data_for_extra_profile_columns(id, n, nz, names, vals, ierr)
      integer, intent(in) :: id, n, nz
      character (len=maxlen_profile_column_name) :: names(n)
      real(dp) :: vals(nz,n)
      integer, intent(out) :: ierr
      type(star_info), pointer :: s
      integer :: k
      ierr = 0
      call star_ptr(id, s, ierr)
      if (ierr /= 0) return
      names(1) = 'pbh_eps'   ! erg/g/s
      do k = 1, nz
         vals(k,1) = s% extra_heat(k)% val
      end do
   end subroutine data_for_extra_profile_columns


   integer function how_many_extra_history_header_items(id)
      integer, intent(in) :: id
      how_many_extra_history_header_items = 9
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
      names(6) = 'pbh_mass_function'
      vals(6)  = s% x_integer_ctrl(2)
      names(7) = 'pbh_location_type'
      vals(7)  = s% x_integer_ctrl(5)
      names(8) = 'pbh_mass_nodes'
      vals(8)  = nmass
      names(9) = 'pbh_location_nodes'
      vals(9)  = nloc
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
