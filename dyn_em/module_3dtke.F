! Cell-local horizontal 3D-TKE physics. The host supplies cell-centered
! strain rates (s^-1), lengths (m), dt (s) and the dimensionless terrain
! factor alpha (1 on flat terrain). It computes flux divergence on its
! own mesh using the returned momentum and scalar diffusivities (m^2/s).
MODULE module_3dtke
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: sms_horizontal_k, pthl, mynn_horizontal_k, mynn_tke, horizontal_deformation_sq

CONTAINS

  ! SMS local heat flux weight for grid length d and PBL depth h.
  ELEMENTAL REAL FUNCTION pthl(d,h)
    REAL, INTENT(IN) :: d,h
    REAL, PARAMETER :: a1 = 1.000, a2 = 0.870, a3 = -0.913, &
                       a4 = 1.000, a5 = 0.153, a6 = 0.278, a7 = 0.280
    REAL, PARAMETER :: b1 = 2.0, b2 = 0.5
    REAL :: doh, num, den

    IF (h /= 0.) THEN
      doh = d/h
      num = a1*doh**b1 + a2*doh**b2 + a3
      den = a4*doh**b1 + a5*doh**b2 + a6
      pthl = MIN(MAX(a7*num/den + (1.-a7), 0.), 1.)
    ELSE
      pthl = 1.
    END IF
    IF (d <= 100.) pthl = 0.0  ! LES
  END FUNCTION pthl

  ! SMS uses the square of the interpolated shear, not the mean square
  ! used in the shear production term below.
  ELEMENTAL SUBROUTINE sms_horizontal_k(d11, d22, d12, length, alpha, sqrt_tke, &
                                      c_s, c_k, pr, weight, km, kh)
    REAL, INTENT(IN) :: d11, d22, d12, length, alpha, sqrt_tke, c_s, c_k, pr, weight
    REAL, INTENT(OUT) :: km, kh
    REAL :: strain, km_s, km_t

    strain = SQRT(0.25 * ((d11-d22)*(d11-d22)) + d12*d12)
    km_s = MIN(c_s*c_s*length*length*strain, 10.*length)
    IF (strain > MAX(10./length, 1.e-3)) THEN
      km_s = km_s / (alpha*alpha)
    ELSE
      km_s = km_s / alpha
    END IF
    km_t = c_k * sqrt_tke * length
    km = weight * km_s + (1.0-weight) * km_t
    kh = weight * (km_s/pr) + (1.0-weight) * (km_t*(1./pr))
  END SUBROUTINE sms_horizontal_k

  ! alpha >= 1 is the terrain amplification of horizontal gradients.
  ! Bound the explicit diffusion number K*dt*alpha**2/area, not K itself
  ! divided by alpha: stable MYNN coefficients should be left unchanged.
  ELEMENTAL SUBROUTINE mynn_horizontal_k(dku3d_h, dku3d_e, dx, dy, alpha, dt, mix_upper_bound, km, kh)
    REAL, INTENT(IN) :: dku3d_h, dku3d_e, dx, dy, alpha, dt, mix_upper_bound
    REAL, INTENT(OUT) :: km, kh
    REAL :: kmax

    kmax = mix_upper_bound * dx * dy / dt / (alpha*alpha)
    km = MIN(MAX(dku3d_h, 0.0), kmax)
    kh = MIN(MAX(dku3d_e, 0.0), kmax)
  END SUBROUTINE mynn_horizontal_k

  ! d11 and d22 are twice the normal strain rates (s^-1). Production
  ! from horizontal deformation is km * def_2.
  ELEMENTAL REAL FUNCTION horizontal_deformation_sq(d11, d22, mean_d12_sq) RESULT(def_2)
    REAL, INTENT(IN) :: d11, d22, mean_d12_sq
    def_2 = 0.5 * (d11**2 + d22**2) + mean_d12_sq
  END FUNCTION horizontal_deformation_sq

  ELEMENTAL REAL FUNCTION mynn_tke(qke) RESULT(tke)
    REAL, INTENT(IN) :: qke
    tke = 0.5 * MAX(qke, 0.0)
  END FUNCTION mynn_tke

END MODULE module_3dtke
