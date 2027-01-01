! A module containing weir formula.

module unst_weir
    use physics_constants_mod, only : g_weir => gravitational_acceleration
    implicit none

    private
    public :: honma_weir

contains

!-------------------------------------------------------------------------------
! honma weir equation added by d.baba, supported by CJS
!   h_up: 越流頂または破堤敷高を基準とする上流側越流水深 (m) / The upstream head
!         above the weir crest or breach bed elevation
!   h_down: 越流頂または破堤敷高を基準とする下流側越流水深 (m) / The downstream
!           head above the weir crest or breach bed elevation
!   width: 越流幅 (m) / The overflow width
!   q: 越流量の絶対値 (m3/s) / The absolute value of the overflow discharge
!-------------------------------------------------------------------------------
pure elemental subroutine honma_weir(h_up, h_down, width, q)
    real(8), intent(in) :: h_up
    real(8), intent(in) :: h_down
    real(8), intent(in) :: width
    real(8), intent(out) :: q
    ! 完全越流の場合の流量係数
    real(8), parameter :: coef_free_flow = 0.35d0
    ! 潜り越流の場合の流量係数
    real(8), parameter :: coef_submerged = 0.91d0
    ! 上流と下流の水深の差
    real(8) :: dh

    if (h_down * 3.0d0 < h_up * 2.0d0) then
        ! 完全越流の場合
        q = coef_free_flow * width * h_up * sqrt(2.0d0 * g_weir * h_up)
    else
        ! 潜り越流の場合
        dh = h_up - h_down
        if (dh > 0.0d0) then
            q = coef_submerged * width * h_down * sqrt(2.0d0 * g_weir * dh)
        else
            ! 上流と下流の水深に差がない場合、
            ! もしくは下流の方が水深が高い場合、
            ! 越流量は 0 m3/s とします。
            q = 0.0d0
        endif
    endif

end subroutine honma_weir

end module unst_weir
