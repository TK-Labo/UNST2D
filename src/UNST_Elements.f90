! Element Models
! Coded by K.Kawaike and TK Labo
! Latest Update July 7th 2025

! ======================================================================
!  水田（田んぼダム）処理 補助モジュール
!  「UNST2D/RRI-UNST2D 水田（田んぼダム）処理について（案）」の課題対応
!    1. 畦処理    : 畦を線盛土として前処理で link に設定（paddyid 単位で畦を発生）
!    3. 堰排水    : 排水モード（畦高以上でも排水を止めない）の切替
!    4. 排水路遅延: dt2 によらず「秒」単位で遅延バッファを進めるためのシフト数
!  ※ UNST_Sub.f90 からは外部サブルーチン paddy_ridge_flux / paddy_update_clock
!     を call するだけで、このモジュールは use しない（コンパイル順に依存しない）
! ======================================================================
module unst_paddy_mod
    use unst_globals_mod
    implicit none

    !---------------------------------------------------------------
    ! 切替スイッチ（旧処理との比較用。必要なら入力ファイルから読込）
    !---------------------------------------------------------------
    ! 畦処理  0: 旧方式（inf=71 と非71 の境界のみ・不連続水面時のみ）
    !         1: 線盛土方式（paddyid 単位・水面の連続/不連続によらず適用）
    integer :: pd_ridge_mode = 1
    ! 畦の基準標高  0: 各メッシュ標高 baseo
    !               1: 水田（paddyid）ごとの面積加重平均標高
    integer :: pd_zref_mode = 1
    ! 堰排水  0: 旧方式（水田水位が畔高 lh 以上で排水停止）
    !         1: 排水を止めない（堰・オリフィスの水頭は畔高 lh で頭打ち）
    integer :: pd_weir_mode = 1

    !---------------------------------------------------------------
    ! 畦（線盛土）情報  ※ paddy_ridge_init で設定
    !---------------------------------------------------------------
    integer, allocatable :: pd_ridge(:)     ! (link) 1: 畦あり
    real(8), allocatable :: pd_zcrest(:)    ! (link) 畦天端標高 [m]
    real(8), allocatable :: pd_blen(:)      ! (link) link（格子境界）の長さ [m]
    real(8), allocatable :: pd_zmean(:)     ! (paddy) 水田の平均標高 [m]

    !---------------------------------------------------------------
    ! 排水路遅延（秒単位バッファ）
    !---------------------------------------------------------------
    integer :: pd_nshift = 1                ! 今ステップで進める秒数
    integer :: pd_last_sec = 0              ! 遅延バッファを進めた最終時刻 [s]
    logical :: pd_clock_init = .false.

contains

    !---------------------------------------------------------------
    ! 畦（線盛土）の前処理
    !   ・inf=71 同士 : paddyid が異なれば、高い方の水田標高 + lh に畦
    !   ・inf=71 と非71: 水田側の標高 + lh に畦
    !   ・天端は両格子の地盤高を下回らない
    !---------------------------------------------------------------
    subroutine paddy_ridge_init()
        implicit none
        integer me, k, li, m1, m2, id
        logical p1, p2
        real(8) zc
        real(8), allocatable :: area(:)

        if (allocated(pd_ridge))  deallocate(pd_ridge)
        if (allocated(pd_zcrest)) deallocate(pd_zcrest)
        if (allocated(pd_blen))   deallocate(pd_blen)
        if (allocated(pd_zmean))  deallocate(pd_zmean)
        allocate(pd_ridge(link), pd_zcrest(link), pd_blen(link))
        allocate(pd_zmean(paddy), area(paddy))
        pd_ridge  = 0
        pd_zcrest = 0.0d0
        pd_blen   = 0.0d0
        pd_zmean  = 0.0d0
        area      = 0.0d0

        ! 水田ごとの面積加重平均標高（畔高のばらつき対策）
        do me = 1, mesh
            id = paddyid(me)
            if (id > 0 .and. baseo(me) > -9999.0d0) then
                pd_zmean(id) = pd_zmean(id) + baseo(me) * smesh(me)
                area(id) = area(id) + smesh(me)
            endif
        enddo
        do id = 1, paddy
            if (area(id) > 0.0d0) pd_zmean(id) = pd_zmean(id) / area(id)
        enddo

        ! link の長さ（node_dx, node_dy は格子境界のベクトル成分）
        do me = 1, mesh
            do k = 1, ko(me)
                li = melink(k, me)
                if (li <= 0) cycle
                pd_blen(li) = sqrt(node_dx(k, me)**2 + node_dy(k, me)**2)
            enddo
        enddo

        ! 畦の設定
        do li = 1, link
            m1 = limesh(li, 1)
            m2 = limesh(li, 2)
            if (m2 == 0) cycle
            if (inf(m1) == 0 .or. inf(m2) == 0) cycle
            p1 = (inf(m1) == 71)
            p2 = (inf(m2) == 71)

            if (p1 .and. p2) then
                if (paddyid(m1) == paddyid(m2)) cycle      ! 同一水田内は畦なし
                zc = max(pd_zbase(m1), pd_zbase(m2)) + lh
            elseif (p1) then
                zc = pd_zbase(m1) + lh
            elseif (p2) then
                zc = pd_zbase(m2) + lh
            else
                cycle
            endif

            ! 天端は両格子の地盤高以上
            if (baseo(m1) > -9999.0d0) zc = max(zc, pd_zside(m1))
            if (baseo(m2) > -9999.0d0) zc = max(zc, pd_zside(m2))

            pd_ridge(li)  = 1
            pd_zcrest(li) = zc
        enddo

        deallocate(area)
        write(*,'(a,i0)') ' paddy ridge links : ', count(pd_ridge == 1)

    end subroutine paddy_ridge_init

    !---------------------------------------------------------------
    ! 畦の基準標高
    !---------------------------------------------------------------
    real(8) function pd_zbase(me)
        implicit none
        integer, intent(in) :: me
        pd_zbase = baseo(me)
        if (pd_zref_mode == 1) then
            if (paddyid(me) > 0) pd_zbase = pd_zmean(paddyid(me))
        endif
    end function pd_zbase

    ! 越流計算に用いる格子の基準標高（水田は pd_zbase, 非水田は baseo）
    real(8) function pd_zside(me)
        implicit none
        integer, intent(in) :: me
        pd_zside = baseo(me)
        if (inf(me) == 71) pd_zside = pd_zbase(me)
    end function pd_zside

    !---------------------------------------------------------------
    ! 排水路遅延：今ステップで経過した「秒」数を求める
    !   遅延バッファ dhp/dhj の 1 要素 = 1 秒
    !   同一時刻で複数回呼ばれても二重に進めない
    !---------------------------------------------------------------
    subroutine pd_update_clock(t_now, dt)
        implicit none
        real(8), intent(in) :: t_now, dt
        integer isec
        real(8), parameter :: eps = 1.0d-6

        if (.not. pd_clock_init) then
            pd_last_sec = int(t_now + eps)
            pd_clock_init = .true.
        endif
        isec = int(t_now + dt + eps)
        pd_nshift = max(isec - pd_last_sec, 0)
        pd_last_sec = max(pd_last_sec, isec)
    end subroutine pd_update_clock

end module unst_paddy_mod

! ----------------------------------------------------------------------
!  畦（線盛土）の越流フラックス
!   UNST_Sub.f90 (flux) から呼ばれる外部サブルーチン
!   （Makefile では UNST_Sub.f90 が先にコンパイルされるため、
!     UNST_Sub.f90 側では unst_paddy_mod を use しない）
!   lridge = .true. : 畦 link として um, vn を設定した
! ----------------------------------------------------------------------
subroutine paddy_ridge_flux(li, lime1, lime2, hhe, hhw, lridge)
    use unst_globals_mod
    use unst_paddy_mod
    use physics_constants_mod, only : gg => gravitational_acceleration
    implicit none
    integer, intent(in) :: li, lime1, lime2
    real(8), intent(in) :: hhe, hhw
    logical, intent(out) :: lridge
    real(8) zc, h1, h2, sgn, qrd, uvmn, vavl, wle, wlw, a1, a2

    lridge = .false.
    if (pd_ridge_mode /= 1) return
    if (.not. allocated(pd_ridge)) return
    if (pd_ridge(li) /= 1) return
    lridge = .true.

    zc = pd_zcrest(li)
    wle = pd_zside(lime2) + unsth(lime2)
    wlw = pd_zside(lime1) + unsth(lime1)
    h1 = max(wle, wlw) - zc
    h2 = min(wle, wlw) - zc
    sgn = sign(1.0d0, wle - wlw)

    if (h1 > th) then
        if (h2/h1 <= 2.0d0/3.0d0) then
            ! 完全越流
            qrd = 0.35d0 * h1 * sqrt(2.0d0*gg*h1)
        else
            ! もぐり越流
            qrd = 0.91d0 * h2 * sqrt(2.0d0*gg*(h1 - h2))
        endif
        um(li) = -sgn * qrd * ux(li)
        vn(li) = -sgn * qrd * uy(li)

        ! 上流側の天端より上の水量を超えて流出させない
        uvmn = sqrt(um(li)**2 + vn(li)**2) * pd_blen(li) * dt2
        vavl = huge(1.0d0)
        if (wlw > wle) then
            vavl = max(wlw - zc, 0.0d0) * smesh(lime1) * (1.0d0 - lambda(lime1))
        elseif (wle > wlw) then
            vavl = max(wle - zc, 0.0d0) * smesh(lime2) * (1.0d0 - lambda(lime2))
        endif
        ! もぐり越流時：1ステップで水位差を逆転させない（水位平衡に要する水量で制限）
        if (h2 > 0.0d0) then
            a1 = smesh(lime1) * (1.0d0 - lambda(lime1))
            a2 = smesh(lime2) * (1.0d0 - lambda(lime2))
            vavl = min(vavl, abs(wle - wlw) * a1*a2/(a1 + a2) / dble(max(ko(lime1), ko(lime2))))
        endif
        if (uvmn > vavl) then
            um(li) = um(li) * vavl/uvmn
            vn(li) = vn(li) * vavl/uvmn
        endif
    else
        um(li) = 0.0d0
        vn(li) = 0.0d0
    endif

end subroutine paddy_ridge_flux

! ----------------------------------------------------------------------
!  排水路遅延：今ステップで経過した秒数を求める
!   UNST_Sub.f90 (suisin) から呼ばれる外部サブルーチン
! ----------------------------------------------------------------------
subroutine paddy_update_clock(t_now, dt, nshift)
    use unst_paddy_mod
    implicit none
    real(8), intent(in) :: t_now, dt
    integer, intent(out) :: nshift

    call pd_update_clock(t_now, dt)
    nshift = pd_nshift

end subroutine paddy_update_clock

! =================
!  paddy field dam
! =================
! -----------------
!  Initialize
! -----------------
subroutine paddyinitiald()
    use unst_globals_mod
    use unst_paddy_mod
    use math_constants_mod, only : pi
    use physics_constants_mod, only : gg => gravitational_acceleration
    implicit none
    integer i, pa, k, ii
    integer paid  ! v1.0.5.1
    real(8), allocatable :: hpa(:), gradp(:), speedp(:)
    real(8), allocatable :: ttpA(:), ttpB(:)

    allocate(hpa(mesh), gradp(mesh), speedp(mesh))
    allocate(ttpA(mesh), ttpB(mesh))
    allocate(paddycount_num(paddy))

    ! initialize
    totalqp = 0.0d0
    pqh = 0.0d0
    if (allocated(dhp)) dhp = 0.0d0   ! 排水路遅延バッファ（allocate のみで未初期化だった）

    ! area / paddy field & paddycount_num
    allocate(psmesh(paddy))
    max_paddycount_num = 0
    paddycount_num = 0
    psmesh = 0.0d0
    do i = 1, mesh
        paid = paddyid(i)  ! v1.0.5.1
        if (paid > 0) then
            psmesh(paid) = psmesh(paid) + smesh(i)
            paddycount_num(paid) = paddycount_num(paid) + 1
            max_paddycount_num = max(max_paddycount_num, paddycount_num(paid))
        endif
    enddo

    ! paddyid2mesh
    allocate(paddyid2mesh(paddy, max_paddycount_num))
    paddyid2mesh = 0
    do i = 1, mesh
        paid = paddyid(i)  ! v1.0.5.1
        if (paid > 0) then
            do k = 1, paddycount_num(paid)
                if (paddyid2mesh(paid, k) == 0) then
                    paddyid2mesh(paid, k) = i
                    exit
                endif
            enddo
        endif
    enddo

    !depth of submergence
    etp = (etp / 86400.0d0 / 1000)

    ! calculate distance from paddy field to waterway
    hpa = 0.0d0
    !$omp parallel do default(shared),private(pa)
    do pa = 1, paddy
        if (min_dist(pa) > 0.001d0) then
            ! elevation difference btw paddy field and nearest waterway
            hpa(pa) = abs(baseo(pqout_idx(pa)) - baseo(min_pmeshid(pa)))
            ! gradient
            gradp(pa) = hpa(pa) / min_dist(pa)
            ! calculated velocity（クラーヘン式の洪水伝播速度）
            if (gradp(pa) >= 0.01d0) speedp(pa) = 3.5d0                             ! 1/100 <= gradient
            if (0.01d0 > gradp(pa) .and. gradp(pa) >= 0.005d0) speedp(pa) = 3.0d0   ! 1/100 ~ 1/200 gradient
            if (gradp(pa) < 0.005d0) speedp(pa) = 2.1d0
            ttpA(pa) = min_dist(pa) / speedp(pa)
        else
            ttpA(pa) = 0.0d0
        endif
        !　elevation difference btw nearest waterway and draining point
        hpa(pa) = abs(baseo(pqout_idx(pa)) - baseo(pdrain(pa)))
        ! gradient
        gradp(pa) = hpa(pa) / dr_dist(pa)
        ! velocity
        if (gradp(pa) >= 0.01d0) speedp(pa) = 3.5d0                             ! 1/100 <= gradient
        if (0.01d0 > gradp(pa) .and. gradp(pa) >= 0.005d0) speedp(pa) = 3.0d0   ! 1/100 ~ 1/200 gradient
        if (gradp(pa) < 0.005d0) speedp(pa) = 2.1d0
        ttpB(pa) = dr_dist(pa) / speedp(pa)
        ttp(pa) = int(ttpA(pa) + ttpB(pa))
    enddo
    !$omp end parallel do

    ! drain_meshid for paddynumber
    allocate(drain2phidx(paddy))
    drain2phidx = 0
    do pa = 1, paddy
        do ii = 1, nhp
            if (phid(ii) == pdrain(pa)) then
                drain2phidx(pa) = ii
                exit  ! 見つかったら内側のループを抜ける
            endif
        enddo
        if(drain2phidx(pa) == 0) then
            print *, "error: please enter pdrain", pdrain(pa)
            read(*,*)
        endif
    enddo

    outa = (((p_data * 0.5d0) ** 2.0d0) * pi)  ! multiplication v1.0.5.1

    ! 畦（線盛土）の前処理  改良版
    if (pd_ridge_mode == 1) call paddy_ridge_init()

    deallocate(hpa, gradp, speedp, ttpA, ttpB)

end subroutine paddyinitiald

! ------------------------------------
! paddy field dam outflow calculation
! ------------------------------------
subroutine timedelay_paddyflow()
    use unst_globals_mod
    use unst_paddy_mod
    implicit none
    integer j, k, idx, nb, ns
    real(8) temp_qin, qrel

    ! 改良: 経過秒数 pd_nshift だけバッファを進める（dt2 によらず秒単位で遅延）
    nb = size(dhp, 1)
    ns = min(pd_nshift, nb)
    if (ns <= 0) return

    ! add time delay
    !$omp parallel do default(shared) private(k, idx, temp_qin, qrel)
    do k = 1, nhp
        idx = phid(k)
        qrel = sum(dhp(1:ns, k))
        temp_qin = qrel / smesh(idx)
        unsth(idx) = max(unsth(idx) + temp_qin, 0.0d0)
        if(unsth(idx)/=0.0d0) qr_sum(idx) = qr_sum(idx) + qrel
    enddo
    !$omp end parallel do
    do j = 1, nhp
        dhp(1:nb-ns, j) = dhp(1+ns:nb, j)
        dhp(nb-ns+1:nb, j) = 0.0d0
    enddo

end subroutine timedelay_paddyflow


subroutine paddyflow()
    use unst_globals_mod
    use unst_paddy_mod
    use math_constants_mod, only : pi
    use physics_constants_mod, only : gg => gravitational_acceleration
    implicit none
    integer pa, ii, ilt, k, j
    real(8) qp1, qp2, qp3, qp, total_depth, hhp, hhp_all
    logical ldrain

    !$omp parallel do default(shared) &
    !$omp private(pa, ii, ilt, k, j, ldrain) &
    !$omp private(qp1, qp2, qp3, qp, total_depth, hhp, hhp_all)
    do pa = 1, paddy
        hhp_all = paddy_q(pa) / psmesh(pa)   ! 水田平均水深
        pqh(pa) = hhp_all

        ! 堰排水の可否と堰・オリフィス計算に用いる水深
        !   pd_weir_mode=0: 旧方式（畔高 lh 以上で排水停止）
        !   pd_weir_mode=1: 排水を止めない。水深は畔高 lh で頭打ち
        !                   （lh を超える分は 2D 側の畦越流で扱う）
        if (pd_weir_mode == 0) then
            hhp = hhp_all
            ldrain = (wh1 < hhp .and. hhp < lh)
        else
            hhp = min(hhp_all, lh)
            ldrain = (wh1 < hhp)
        endif

        qp1 = 0.0d0
        qp2 = 0.0d0
        if (ldrain) then
            ! device=0(not paddy field dam)
            if (device(pa) == 0) then
                qp1 = &
                    0.40d0 * sqrt(2.0d0 * gg) * ww1 * ((hhp - wh1) ** (1.50d0))  ! multiplication v1.0.5.1
                    ! 0.6d0 * (2.0d0 / 3.0d0) * sqrt(2.0d0 * gg) * ww1 * ((hhp - wh1) ** (3.0d0 / 2.0d0))
            ! device=1(機能一体型)  修正: 三角堰は tan(θ/2)（ca は頂角の全角 [度]）
            elseif (device(pa) == 1) then
                if (hhp <= (wh1 + wh2)) then
                    if (wtyp == 1) then
                        qp1 = &
                            0.40d0 * sqrt(2.0d0 * gg) * ww2 * ((hhp - wh1) ** (1.50d0))  ! multiplication v1.0.5.1
                            ! 0.6d0 * (2.0d0 / 3.0d0) * sqrt(2.0d0 * gg) * ww2 * ((hhp - wh1) ** (3.0d0 / 2.0d0))
                    elseif (wtyp == 2) then
                        qp1 = 0.320d0 * tan(0.5d0 * (ca * pi) / 180.0d0) * sqrt(2.0d0 * gg) &  ! multiplication v1.0.5.1
                                * ((hhp - wh1) ** (2.50d0))
                        ! qp1 = 0.6d0 * (8.0d0 / 15.0d0) * tan((ca * pi) / 180.0d0) * sqrt(2.0d0 * gg) &
                        !         * ((hhp - wh1) ** (5.0d0 / 2.0d0))
                    endif
                elseif (hhp > (wh1 + wh2)) then
                    if (wtyp == 1) then
                        qp1 = 0.40d0 * sqrt(2.0d0 * gg) * ww2 * (wh2 ** (1.50d0)) + &  ! multiplication v1.0.5.1
                            0.40d0 * sqrt(2.0d0 * gg) * ww1 * ((hhp - (wh1 + wh2)) ** (1.50d0))
                        ! qp1 = 0.6d0 * (2.0d0 / 3.0d0) * sqrt(2.0d0 * gg) * ww2 * (wh2 ** (3.0d0 / 2.0d0)) + &
                        !     0.6d0 * (2.0d0 / 3.0d0) * sqrt(2.0d0 * gg) * ww1 * ((hhp - (wh1 + wh2)) ** (3.0d0 / 2.0d0))
                    elseif (wtyp == 2) then
                        qp1 = 0.32d0 * tan(0.5d0 * (ca * pi) / 180.0d0) * sqrt(2.0d0 * gg) * (wh2 ** (2.50d0)) + &  ! multiplication v1.0.5.1
                            0.40d0 * sqrt(2.0d0 * gg) * ww1 * ((hhp - (wh1 + wh2)) ** (1.50d0))
                        ! qp1 = 0.6d0 * (8.0d0 / 15.0d0) * tan((ca * pi) / 180.0d0) * sqrt(2.0d0 * gg) * (wh2 ** (5.0d0 / 2.0d0)) + &
                        !     0.6d0 * (2.0d0 / 3.0d0) * sqrt(2.0d0 * gg) * ww1 * ((hhp - (wh1 + wh2)) ** (3.0d0 / 2.0d0))
                    end if
                endif
            ! device=2(機能分離型)
            elseif (device(pa) == 2) then
                if (hhp <= (lh - dld)) then
                    qp1 = &
                        0.40d0 * sqrt(2.0d0 * gg) * ww1 * ((hhp - wh1) ** (1.50d0))  ! multiplication v1.0.5.1
                        ! 0.6d0 * (2.0d0 / 3.0d0) * sqrt(2.0d0 * gg) * ww1 * ((hhp - wh1) ** (3.0d0 / 2.0d0))
                    qp2 = 0.6d0 * (((dd / 2.0d0) ** 2.0d0) * pi) * sqrt(2.0d0 * gg * (hhp + unstdh))
                    qp1 = min(qp1, qp2)
                elseif (hhp >= (lh - dld)) then
                    qp1 = 0.6d0 * (((dd / 2.0d0) ** 2.0d0) * pi) * sqrt(2.0d0 * gg * (hhp + unstdh)) + &  ! multiplication v1.0.5.1
                    0.40d0 * sqrt(2.0d0 * gg) * ww1 * ((hhp - (lh - dld)) ** (1.50d0))
                    ! 0.6d0 * (2.0d0 / 3.0d0) * sqrt(2.0d0 * gg) * ww1 * ((hhp - (lh - dld)) ** (3.0d0 / 2.0d0))
                end if
            else
                print *, "error: please enter device"
                read(*,*)
            endif
            ! Orifice outflow
            qp3 = 0.6d0 * outa * sqrt(2.0d0 * gg * (hhp + ph))
            qp = min(qp1, qp3)
            totalqp(pa) = (qp * dt2) * orifice_num(pa)
            total_depth = (paddy_q(pa) - totalqp(pa)) / psmesh(pa)
            pqh(pa) =  max(total_depth, 0.0d0)
            if(pqh(pa) == 0.0d0) totalqp(pa) = paddy_q(pa)

            ! time delay（s）
            ! 改良: 遅延0秒でも排水量を失わないよう 1 以上、バッファ長以下に制限
            ilt = min(max(ttp(pa), 1), size(dhp, 1))
            ii = drain2phidx(pa)
            !$omp atomic
            dhp(ilt, ii) = dhp(ilt, ii) + totalqp(pa)
        else
            totalqp(pa) = 0.0d0
        end if

        ! update paddy field water depth
        do k = 1, paddycount_num(pa)
            j = paddyid2mesh(pa, k)
            unsth(j) = pqh(pa)
            qr_sum(j) = qr_sum(j) + ((unsth(j) - ho(j)) * smesh(j))
        enddo
    enddo
    !$omp end parallel do

end subroutine paddyflow

! =========================
!  sewerage and fields are
! =========================
! -----------------
!  Initialize
! -----------------
subroutine draininitiald()
    use unst_globals_mod
    use math_constants_mod, only : pi
    use physics_constants_mod, only : gg => gravitational_acceleration
    implicit none

    integer me
    real(8), allocatable :: heightA(:), heightB(:), distanceA(:), distanceB(:)
    real(8), allocatable :: gradA(:), gradB(:), speedA(:), speedB(:)
    real(8), allocatable :: tripA(:), tripB(:)
    !

    allocate(heightA(mesh), heightB(mesh), distanceA(mesh), distanceB(mesh))
    allocate(gradA(mesh), gradB(mesh), speedA(mesh), speedB(mesh))
    allocate(tripA(mesh), tripB(mesh))

    if (allocated(dhj)) dhj = 0.0d0   ! 遅延バッファ（allocate のみで未初期化だった）

    ! distance from area to drp
    !$omp parallel do default(shared),private(me)
    do me = 1, mesh
        vol_dr(me) = 0.0d0
        if (inf_dr(me) > 0) then

            vol_dr(me) = drr(inf_dr(me))*1.0d-3*smesh(me) / 3600.0d0

            distanceA(me) = 0.0d0
            distanceB(me) = 0.0d0

            distanceA(me) = sqrt((xmesh(me) - xmesh(drc(inf_dr(me))))**2 &
                                + (ymesh(me) - ymesh(drc(inf_dr(me))))**2)
            ! current mesh to drc
            distanceB(me) = drr_dist(inf_dr(me))
            ! drc to drp
            ! height
            heightA(me)= 0.0d0
            heightB(me)= 0.0d0
            heightA(me) = abs(baseo(me) - baseo(drc(inf_dr(me))))
            heightB(me) = abs(baseo(drc(inf_dr(me))) - baseo(drp(inf_dr(me))))

            ! gradient
            if(heightA(me) == 0.0d0) then
                gradA(me) = 0.0d0
            else
                gradA(me) = heightA(me) / distanceA(me)
            endif
            if(heightB(me) == 0.0d0) then
                gradB(me) = 0.0d0
            else
                gradB(me) = heightB(me) / distanceB(me)
            endif
            ! velocity
            if (gradA(me) >= 0.01d0) speedA(me) = 3.5d0                             ! 1/100 <= gradient
            if (0.01d0 > gradA(me) .and. gradA(me) >= 0.005d0) speedA(me) = 3.0d0   ! 1/100 ~ 1/200 gradient
            if (gradA(me) < 0.005d0) speedA(me) = 2.1d0

            if (gradB(me) >= 0.01d0) speedB(me) = 3.5d0
            if (0.01d0 > gradB(me) .and. gradB(me) >= 0.005d0) speedB(me) = 3.0d0
            if (gradB(me) < 0.005d0) speedB(me) = 2.1d0

            ! time delay
            tripA(me) = distanceA(me) / speedA(me)
            tripB(me) = distanceB(me) / speedB(me)

            ! time delay = tripA + tripB
            tripTime(me) = int(tripA(me) + tripB(me))
        else
            tripTime(me) = 0
        endif
    enddo
    !$omp end parallel do

    deallocate(drc)
    deallocate(heightA, heightB, distanceA, distanceB)
    deallocate(gradA, gradB, speedA, speedB)
    deallocate(tripA, tripB)

end subroutine draininitiald

! ---------------------------
!  drain outflow calculation
! ---------------------------
subroutine drainflow()
    use unst_globals_mod
    use unst_paddy_mod
    implicit none
    integer(8) nn, idx, j
    integer nb, ns
    real(8) temp_qin, qrel

    ! 改良: 経過秒数 pd_nshift だけバッファを進める（dt2 によらず秒単位で遅延）
    nb = size(dhj, 1)
    ns = min(pd_nshift, nb)
    if (ns <= 0) return

    ! add time delay
    !$omp parallel do default(shared) private(nn, idx, temp_qin, qrel)
    do nn = 1, dr_no
        idx = drp(nn)
        qrel = sum(dhj(1:ns, nn))
        temp_qin = qrel / smesh(idx)
        unsth(idx) = max(unsth(idx) + temp_qin, 0.0d0)
        if(unsth(idx)/=0.0d0) qr_sum(idx) = qr_sum(idx) + qrel
    enddo
    !$omp end parallel do
    ! time delay set
    do j = 1, dr_no
        dhj(1:nb-ns, j) = dhj(1+ns:nb, j)
        dhj(nb-ns+1:nb, j) = 0.0d0
    enddo
!
end subroutine drainflow

