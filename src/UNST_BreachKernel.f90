! A module containing procedures to calculate levee breaches.

!-------------------------------------------------------------------------------
! 破堤に関する計算手続きを格納したモジュールです。
!-------------------------------------------------------------------------------

module d1riv_breach_kernel
    use unst_sort_util, only : sort_intervals
    implicit none
    private

    public :: breach_armed, breach_waiting, breach_growing, breach_final
    public :: breach_duration_default
    public :: breach_width_final, breach_width_at, breach_width_now, breach_bed_elev
    public :: breach_discharge, breach_advance
    public :: breach_river_ranges, breach_check_sections, breach_section_bounds
    public :: breach_interval_overlap, breach_union, breach_section_widths
    public :: breach_message_len
    public :: breach_state_type, breach_config_type

    ! 状態定数
    ! 未破堤または監視中
    integer, parameter :: breach_armed = 0
    ! 遅延計時中
    integer, parameter :: breach_waiting = 1
    ! 拡幅中
    integer, parameter :: breach_growing = 2
    ! 最終破堤幅
    integer, parameter :: breach_final = 3

    ! 破堤開始から最終破堤幅に達するまでの時間 (s)
    real(8), parameter :: breach_duration_default = 3600.0d0

    ! breach_check_sections が返す診断メッセージの長さ
    integer, parameter :: breach_message_len = 256

    !-------------------------------------------------------------------------------
    ! 破堤の進行状態を管理する派生型です。
    !   state: 現在の状態。breach_armed / breach_waiting / breach_growing / breach_final のいずれか
    !   t_armed: 破堤高に到達した時刻 (s)
    !   t0: 拡幅を開始した時刻 (s)
    !-------------------------------------------------------------------------------
    type :: breach_state_type
        integer :: state = breach_armed
        real(8) :: t_armed = 0.0d0
        real(8) :: t0 = 0.0d0
    end type breach_state_type

    !-------------------------------------------------------------------------------
    ! 破堤計算の設定を保持する派生型です。
    !   h_trigger: 破堤高 (m)
    !   delay: 破堤高到達から拡幅開始までの遅延時間 (s)
    !   width_final: 最終破堤幅 (m)
    !   z_bed: 破堤敷高 (m)
    !   duration: 拡幅開始から最終破堤幅に達するまでの時間 (s)
    !-------------------------------------------------------------------------------
    type :: breach_config_type
        real(8) :: h_trigger = huge(1.0d0)
        real(8) :: delay = 0.0d0
        real(8) :: width_final = 0.0d0
        real(8) :: z_bed = 0.0d0
        real(8) :: duration = breach_duration_default
    end type breach_config_type

contains

!-------------------------------------------------------------------------------
! 川幅 (m) に対応する最終破堤幅 (m) を返します。
! 川幅が 1 m 以上の場合は、『洪水浸水想定区域図作成マニュアル (第 4 版)』の
! 式 (3.16) で求めます。川幅が 1 m 未満の場合は、川幅 1 m の場合の最終破堤幅を
! 返します。
!   channel_width: 川幅 (m) / The channel width
!-------------------------------------------------------------------------------
pure elemental function breach_width_final(channel_width) result(width_final)
    real(8), intent(in) :: channel_width
    ! 川幅から求めた最終破堤幅 (m)
    real(8) :: width_final

    ! 最終破堤幅の算定に使う川幅 (m)
    real(8) :: width_for_formula

    ! 算定に使う川幅を決めます。
    ! NOTE: 川幅が 1 m 未満の場合は、log10() の値が負になり、(負の数)**3.8 が実数の
    !       範囲で定義できません。そこで、川幅が 1 m 未満の場合は、川幅 1 m として
    !       最終破堤幅を求めます。
    width_for_formula = max(channel_width, 1.0d0)

    ! 式 (3.16) で最終破堤幅を求めます。
    width_final = 1.6d0 * (log10(width_for_formula))**3.8d0 + 62.0d0

end function breach_width_final

!-------------------------------------------------------------------------------
! 指定の時刻における破堤幅 (m) を返します。
!   width_final: 最終破堤幅 (m) / The breach width
!   t_elapsed: 破堤開始からの経過時間 (s) / The time elapsed from the start of breaching.
!   breach_duration: 破堤開始から最終破堤幅に達するまでの時間 (s) / The time from
!                    the start of breaching to reaching the final breach width
!-------------------------------------------------------------------------------
pure elemental function breach_width_at(width_final, t_elapsed, breach_duration) result(width_current)
    real(8), intent(in) :: width_final, t_elapsed, breach_duration
    ! 破堤幅 (m)
    real(8) :: width_current

    if (t_elapsed < 0.0d0) then
        ! 破堤が始まっていない場合は 0 を返します。
        width_current = 0.0d0
    elseif (breach_duration <= 0.0d0) then
        ! 最終破堤幅に達するまでの時間が正の値で指定されていない場合、
        ! 瞬時に最終破堤幅に達するものとします。
        width_current = width_final
    elseif (t_elapsed >= breach_duration) then
        ! 最終破堤幅に達した後は、常に最終破堤幅を返します。
        width_current = width_final
    else
        ! 破堤幅が拡幅している場合の破堤幅を返します。
        ! NOTE: 最終破堤幅まで線型に破堤幅が拡幅することを仮定しています。
        width_current = 0.5d0 * width_final + (0.5d0 * width_final / breach_duration) * t_elapsed
    endif

end function breach_width_at

!-------------------------------------------------------------------------------
! 指定の時刻における破堤幅 (m) を、破堤の進行状態を考慮して返します。
! 破堤が始まっていない場合は 0 を返します。
!   state: 破堤の進行状態 / Breach state
!   config: 破堤計算の設定 / Breach configuration
!   time: 現在時刻 (s) / Current time
!-------------------------------------------------------------------------------
pure elemental function breach_width_now(state, config, time) result(width)
    type(breach_state_type), intent(in) :: state
    type(breach_config_type), intent(in) :: config
    real(8), intent(in) :: time
    ! 破堤幅 (m)
    real(8) :: width
    ! 破堤開始からの経過時間 (s)
    real(8) :: t_elapsed

    if (state%state < breach_growing) then
        ! 破堤幅の拡幅が始まっていない場合は、破堤幅を 0 とします。
        width = 0.0d0
    elseif (state%state == breach_final) then
        ! 最終破堤幅に達した後は、経過時間に依らず最終破堤幅を返します。
        width = config%width_final
    else
        ! 破堤開始からの経過時間を計算します。
        t_elapsed = time - state%t0
        width = breach_width_at(config%width_final, t_elapsed, config%duration)
    endif

end function breach_width_now

!-------------------------------------------------------------------------------
! 堤防位置における破堤敷高 (m) を返します。
!   z_inland: 堤防位置における堤内地盤高 (m) / The inland ground elevation at
!             the levee position
!   z_hwbed: 堤防位置における河道高水敷高 (m) / The high-water bed elevation
!            at the levee position
!-------------------------------------------------------------------------------
pure elemental function breach_bed_elev(z_inland, z_hwbed) result(bed_elev)
    real(8), intent(in) :: z_inland, z_hwbed
    ! 破堤敷高 (m)
    real(8) :: bed_elev

    bed_elev = max(z_inland, z_hwbed)

end function breach_bed_elev

!-------------------------------------------------------------------------------
! 破堤流量の絶対値を返します。wl_hi >= wl_lo を仮定しています。
!   wl_hi: 高い方の水位 (m) / The higher water level
!   wl_lo: 低い方の水位 (m) / The lower water level
!   z_bed: 破堤敷高 (m) / The breach bed elevation
!   width: その時点での破堤幅 (m) / The breach width at that time
!-------------------------------------------------------------------------------
pure elemental function breach_discharge(wl_hi, wl_lo, z_bed, width) result(q)
    use unst_weir, only : honma_weir
    real(8), intent(in) :: wl_hi, wl_lo, z_bed, width
    ! 破堤流量の絶対値 (m3/s)
    real(8) :: q
    ! 破堤敷高を基準にした上流側および下流側の水深 (m)
    real(8) :: depth_hi, depth_lo

    ! 破堤敷高を基準にした水深を求めます。
    ! NOTE: 水位が破堤敷高以下の場合は、水深を 0 m とします。
    depth_hi = max(wl_hi - z_bed, 0.0d0)
    depth_lo = max(wl_lo - z_bed, 0.0d0)

    ! 本間公式で破堤流量を求めます。
    call honma_weir(depth_hi, depth_lo, width, q)

end function breach_discharge

!-------------------------------------------------------------------------------
! 破堤の進行状態を 1 ステップ進めます。
!   state: 破堤の進行状態 / Breach state
!   config: 破堤計算の設定 / Breach configuration
!   wl: 河川水位 (m) / River water level
!   time: 現在時刻 (s) / Current time
!-------------------------------------------------------------------------------
pure elemental subroutine breach_advance(state, config, wl, time)
    type(breach_state_type), intent(inout) :: state
    type(breach_config_type), intent(in) :: config
    real(8), intent(in) :: wl, time

    ! 監視中の処理です。
    ! 破堤高に到達したら、拡幅開始までの計時を開始します。
    if (state%state == breach_armed) then
        if (wl >= config%h_trigger) then
            state%t_armed = time
            state%state = breach_waiting
        endif
    endif

    ! 拡幅開始までの計時中の処理です。
    ! 一定時間が経過したら破堤開始時刻を確定します。
    if (state%state == breach_waiting) then
        if (time >= state%t_armed + config%delay) then
            state%t0 = state%t_armed + config%delay
            state%state = breach_growing
        endif
    endif

    ! 拡幅中の処理です。
    ! 一定時間を過ぎたら最終破堤幅に到達します。
    if (state%state == breach_growing) then
        if (time >= state%t0 + config%duration) state%state = breach_final
    endif

    ! 最終破堤幅に達した場合は、計算終了まで破堤幅は変化しないものとします。

end subroutine breach_advance

!-------------------------------------------------------------------------------
! 各河川の下流端と上流端の断面番号を、河川ごとの断面数から求めます。
! 断面番号は河川の順に続き、各河川の中では下流端から上流端へ順に並びます。
!   riv_ndan: 河川ごとの断面数 / The number of cross-sections in each river
!   downstream_end: 各河川の下流端の断面番号 / The downstream-end
!                   cross-section number of each river
!   upstream_end: 各河川の上流端の断面番号 / The upstream-end
!                 cross-section number of each river
!-------------------------------------------------------------------------------
pure subroutine breach_river_ranges(riv_ndan, downstream_end, upstream_end)
    integer, intent(in) :: riv_ndan(:)
    integer, intent(out) :: downstream_end(size(riv_ndan))
    integer, intent(out) :: upstream_end(size(riv_ndan))

    ! 直前の河川までの断面数の合計
    integer :: n_before
    ! 河川のループ変数
    integer :: i_river

    ! 河川の順に断面数を足し合わせ、各河川の断面番号の範囲を求めます。
    n_before = 0
    do i_river = 1, size(riv_ndan)
        downstream_end(i_river) = n_before + 1
        upstream_end(i_river) = n_before + riv_ndan(i_river)
        n_before = upstream_end(i_river)
    enddo

end subroutine breach_river_ranges

!-------------------------------------------------------------------------------
! 破堤区間の計算の前提を確かめます。全断面で、断面に割り当てる区間の幅が正である
! ことと、河川ごとに、距離標が断面番号とともに増えることを確かめます。
!   kp: 各断面の距離標 (m) / Kilo-post of each cross-section
!   weir_dx: 各断面に割り当てる区間の幅 (m) / Width of the levee section of each
!            cross-section
!   downstream_end: 各河川の下流端の断面番号 / The downstream-end cross-section
!                   numbers of each river
!   upstream_end: 各河川の上流端の断面番号 / The upstream-end cross-section
!                 numbers of each river
!   ios: 条件を満たさない断面があれば 1、そうでなければ 0 / 1 if a cross-section
!        violates the conditions, 0 otherwise
!   message: 条件を満たさない最初の断面の番号と違反内容 / Description of the first
!            violating cross-section
!-------------------------------------------------------------------------------
pure subroutine breach_check_sections(kp, weir_dx, downstream_end, upstream_end, ios, message)
    real(8), intent(in) :: kp(:), weir_dx(:)
    integer, intent(in) :: downstream_end(:)
    integer, intent(in) :: upstream_end(:)
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 断面に割り当てる区間の幅が正であることを確かめます。
    call breach_check_widths(weir_dx, downstream_end, upstream_end, ios, message)
    if (ios /= 0) return

    ! 河川ごとに、距離標が下流端から上流端へ向かって増えることを確かめます。
    call breach_check_kp_order(kp, downstream_end, upstream_end, ios, message)

end subroutine breach_check_sections

!-------------------------------------------------------------------------------
! 全断面で、断面に割り当てる区間の幅が正であることを確かめます。
!   weir_dx: 各断面に割り当てる区間の幅 (m) / Width of the levee section of each
!            cross-section
!   downstream_end: 各河川の下流端の断面番号 / The downstream-end cross-section
!                   numbers of each river
!   upstream_end: 各河川の上流端の断面番号 / The upstream-end cross-section
!                 numbers of each river
!   ios: 区間の幅が正でない断面があれば 1、そうでなければ 0 / 1 if the width of
!        a levee section is not positive, 0 otherwise
!   message: 区間の幅が正でない最初の断面の番号と区間の幅 / Description of the
!            first violating cross-section
!-------------------------------------------------------------------------------
pure subroutine breach_check_widths(weir_dx, downstream_end, upstream_end, ios, message)
    real(8), intent(in) :: weir_dx(:)
    integer, intent(in) :: downstream_end(:)
    integer, intent(in) :: upstream_end(:)
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 河川のループ変数
    integer :: i_river
    ! 断面番号のループ変数
    integer :: n

    ios = 0
    message = ''

    do i_river = 1, size(downstream_end)
        do n = downstream_end(i_river), upstream_end(i_river)
            if (weir_dx(n) > 0.0d0) cycle
            ios = 1
            write(message, '(a,i0,a,es12.4,a)') 'cross-section ', n, &
                ': the width of its levee section (weir_dx_1d = ', weir_dx(n), &
                ' m) is not positive.'
            return
        enddo
    enddo

end subroutine breach_check_widths

!-------------------------------------------------------------------------------
! 各河川について、距離標の値が下流端から上流端に向かって単調増加しているかを検証します。
! 異なる河川に属する断面間 (上流端断面と次河川の下流端断面) は検証対象外です。
!   kp: 各断面の距離標 (m) / Kilo-post of each cross-section
!   downstream_end: 各河川の下流端の断面番号 / The downstream-end cross-section
!                   numbers of each river
!   upstream_end: 各河川の上流端の断面番号 / The upstream-end cross-section
!                 numbers of each river
!   ios: 距離標が増えない断面があれば 1、そうでなければ 0 / 1 if kp does not
!        increase within a river, 0 otherwise
!   message: 距離標が増えない最初の断面の組の番号 / Description of the first
!            violating pair of cross-sections
!-------------------------------------------------------------------------------
pure subroutine breach_check_kp_order(kp, downstream_end, upstream_end, ios, message)
    real(8), intent(in) :: kp(:)
    integer, intent(in) :: downstream_end(:)
    integer, intent(in) :: upstream_end(:)
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 河川のループ変数
    integer :: i_river
    ! 断面番号のループ変数
    integer :: n

    ios = 0
    message = ''

    do i_river = 1, size(downstream_end)
        do n = downstream_end(i_river), upstream_end(i_river) - 1
            if (kp(n+1) > kp(n)) cycle
            ios = 1
            write(message, '(a,i0,a,i0,a)') 'cross-sections ', n, ' and ', n + 1, &
                ': kp does not increase toward upstream within a river.'
            return
        enddo
    enddo

end subroutine breach_check_kp_order

!-------------------------------------------------------------------------------
! 各断面に割り当てる区間の下流端と上流端の距離標 (m) を返します。
! 区間の上流端は、次の断面との中点とします。ただし、河川の上流端の断面には次の断面が
! ないので、その断面の距離標とします。区間の下流端は、区間の上流端から区間の幅だけ
! 下流の点とします。
!   kp: 各断面の距離標 (m) / Kilo-post of each cross-section
!   weir_dx: 各断面に割り当てる区間の幅 (m) / Width of the levee section of each
!            cross-section
!   next_in_same_river: 次の断面が同じ河川に属する場合は .true.、そうでなければ
!                       .false. / .true. if the next cross-section belongs to
!                       the same river
!   s_lo, s_hi: 各断面に割り当てる区間の下流端と上流端の距離標 (m) / Kilo-posts
!               of the downstream and upstream ends of each levee section
!-------------------------------------------------------------------------------
pure subroutine breach_section_bounds(kp, weir_dx, next_in_same_river, s_lo, s_hi)
    real(8), intent(in) :: kp(:), weir_dx(:)
    logical, intent(in) :: next_in_same_river(:)
    real(8), intent(out) :: s_lo(size(kp)), s_hi(size(kp))

    ! 断面番号のループ変数
    integer :: n

    do concurrent (n = 1:size(kp))
        ! 区間の上流端の距離標を求めます。
        if (next_in_same_river(n)) then
            ! 河川の上流端以外の断面では、次の断面との中点とします。
            s_hi(n) = 0.5d0 * (kp(n) + kp(n+1))
        else
            ! 河川の上流端の断面では、その断面の距離標とします。
            ! NOTE: next_in_same_river が .false. になるのは、河川の上流端の断面だけです。
            s_hi(n) = kp(n)
        endif

        ! 区間の下流端の距離標を求めます。
        s_lo(n) = s_hi(n) - weir_dx(n)
    enddo

end subroutine breach_section_bounds

!-------------------------------------------------------------------------------
! 2 つの区間 [a_lo, a_hi] と [b_lo, b_hi] の共通部分の幅 (m) を返します。共通部分がなければ 0 m を返します。
!   a_lo, a_hi: 1 つ目の区間の下流端と上流端 (m) / Ends of the first interval
!   b_lo, b_hi: 2 つ目の区間の下流端と上流端 (m) / Ends of the second interval
!-------------------------------------------------------------------------------
pure elemental function breach_interval_overlap(a_lo, a_hi, b_lo, b_hi) result(overlap)
    real(8), intent(in) :: a_lo, a_hi, b_lo, b_hi
    ! 共通部分の幅 (m)
    real(8) :: overlap

    ! 2 つの区間の上流端のうち、下流側の端 (m)
    real(8) :: upper
    ! 2 つの区間の下流端のうち、上流側の端 (m)
    real(8) :: lower
    ! upper から lower を引いた長さ (m)。共通部分がない場合は、一方の区間の上流端が
    ! もう一方の区間の下流端より下流 (または同じ位置) にあるので、0 以下になります。
    real(8) :: length

    upper = min(a_hi, b_hi)
    lower = max(a_lo, b_lo)
    length = upper - lower
    overlap = max(length, 0.0d0)

end function breach_interval_overlap

!-------------------------------------------------------------------------------
! 破堤区間の和集合を、互いに重ならない区間の列として返します。
! 同じ河川の同じ岸にある破堤地点だけを渡してください。
! 戻り値となる各破堤区間は、破堤地点を中心とし、幅が破堤幅に等しい区間です。この区間が
! s_min から s_max の範囲からはみ出す場合は、はみ出した部分を切り捨てます。
!   s_min: 最も下流の断面に割り当てる区間の下流端の距離標 (m) / Kilo-post of the
!          downstream end of the most downstream levee section
!   s_max: 最も上流の断面に割り当てる区間の上流端の距離標 (m) / Kilo-post of the
!          upstream end of the most upstream levee section
!   point_kp: 破堤地点の距離標 (m)。下流から上流の順に並べます。 / Kilo-posts of
!             the breach points, in order from downstream to upstream
!   point_width: 破堤地点ごとの破堤幅 (m) / Breach width of each breach point
!   union_lo, union_hi: 和集合を構成する区間の下流端と上流端の距離標 (m)。下流から
!                       上流の順に並びます。大きさは point_kp 以上とします。 / Ends
!                       of the intervals forming the union, from downstream to
!                       upstream
!   n_union: 和集合を構成する区間の数 / The number of intervals forming the union
!-------------------------------------------------------------------------------
pure subroutine breach_union(s_min, s_max, point_kp, point_width, union_lo, union_hi, n_union)
    real(8), intent(in) :: s_min, s_max
    real(8), intent(in) :: point_kp(:), point_width(:)
    real(8), intent(out) :: union_lo(:), union_hi(:)
    integer, intent(out) :: n_union

    ! 破堤区間の下流端と上流端 (m)
    real(8) :: lo(size(point_kp)), hi(size(point_kp))
    ! 破堤区間の数
    integer :: n_breaches
    ! 破堤区間の添字
    integer :: i_breach

    n_breaches = size(point_kp)
    n_union = 0
    if (n_breaches == 0) return

    ! 各破堤区間の下流端と上流端を求めます。
    ! NOTE: s_min から s_max の範囲の外には、堤防がないとみなします。そのため、point_kp
    !       を中心とする幅 point_width の区間のうち、範囲からはみ出した部分は切り捨てます。
    !       河川の端の近くでは、破堤区間の幅が point_width より小さくなり、破堤流量も
    !       その分少なくなります。
    do concurrent (i_breach = 1:n_breaches)
        lo(i_breach) = max(point_kp(i_breach) - 0.5d0 * point_width(i_breach), s_min)
        hi(i_breach) = min(point_kp(i_breach) + 0.5d0 * point_width(i_breach), s_max)
    enddo

    ! 破堤区間を、下流端の順に並べます。
    call sort_intervals(lo, hi)

    ! 共通部分を持つ区間を 1 つの区間にまとめます。
    ! NOTE: 端点だけを共有する (接する) 2 つの区間も、共通部分を持つものとして扱います。
    n_union = 1
    union_lo(1) = lo(1)
    union_hi(1) = hi(1)
    do i_breach = 2, n_breaches
        if (lo(i_breach) <= union_hi(n_union)) then
            ! 区間 [lo(i_breach), hi(i_breach)] と区間 [union_lo(n_union), union_hi(n_union)]
            ! が共通部分を持つ場合は、2 つの区間の和集合を
            ! [union_lo(n_union), union_hi(n_union)] とします。
            union_hi(n_union) = max(union_hi(n_union), hi(i_breach))
        else
            ! 共通部分を持たない場合は、区間 [lo(i_breach), hi(i_breach)] を
            ! 新しい区間 [union_lo(n_union+1), union_hi(n_union+1)] とします。
            n_union = n_union + 1
            union_lo(n_union) = lo(i_breach)
            union_hi(n_union) = hi(i_breach)
        endif
    enddo

end subroutine breach_union

!-------------------------------------------------------------------------------
! 各断面に割り当てる区間に含まれる破堤幅 (m) を返します。
! これは、断面に割り当てる区間と、破堤区間の和集合との共通部分の幅です。
! 1 本の河川の断面と、その河川の 1 つの岸について breach_union が返した和集合を
! 渡します。
!   s_lo, s_hi: 各断面に割り当てる区間の下流端と上流端の距離標 (m)。下流から上流の
!               順に並べます / Ends of the levee sections, from downstream to upstream
!   union_lo, union_hi: breach_union が返した、和集合を構成する区間の下流端と
!                       上流端の距離標 (m) / Ends of the intervals forming the
!                       union, returned by breach_union
!   n_union: breach_union が返した、和集合を構成する区間の数 / The number of
!            intervals forming the union, returned by breach_union
!   b_dx: 各断面に割り当てる区間に含まれる破堤幅 (m) / Breach width contained in
!         each levee section
!-------------------------------------------------------------------------------
pure subroutine breach_section_widths(s_lo, s_hi, union_lo, union_hi, n_union, b_dx)
    real(8), intent(in) :: s_lo(:), s_hi(:)
    real(8), intent(in) :: union_lo(:), union_hi(:)
    integer, intent(in) :: n_union
    real(8), intent(out) :: b_dx(size(s_lo))

    ! 断面の数
    integer :: n_sections
    ! 断面の添字
    integer :: n
    ! 和集合を構成する区間の添字
    integer :: i_union

    n_sections = size(s_lo)
    b_dx(:) = 0.0d0

    ! 断面に割り当てる区間と、和集合を構成する区間を、それぞれ下流側から順にたどり、
    ! 共通部分の幅を各断面の破堤幅に足し込みます。
    n = 1
    i_union = 1
    do while (n <= n_sections .and. i_union <= n_union)
        b_dx(n) = b_dx(n) + breach_interval_overlap(s_lo(n), s_hi(n), &
                                                    union_lo(i_union), union_hi(i_union))

        ! 2 つの区間のうち、上流端の距離標が小さい方の区間は、相手の列のこれより上流の
        ! 区間とは共通部分を持たないので、その区間の添字を進めます。
        if (s_hi(n) < union_hi(i_union)) then
            n = n + 1
        else
            i_union = i_union + 1
        endif
    enddo

end subroutine breach_section_widths

end module d1riv_breach_kernel
