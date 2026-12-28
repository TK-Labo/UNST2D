! A module that integrates the levee breach calculation into the 1D river solver.

!-------------------------------------------------------------------------------
! 破堤計算を 1 次元河道の計算に組み込むためのモジュールです。
!-------------------------------------------------------------------------------

module d1riv_breach
    use d1riv_breach_kernel, only : breach_state_type, breach_config_type, &
        breach_growing, breach_width_now, breach_bed_elev, breach_width_final, &
        breach_discharge, breach_advance, breach_river_ranges, breach_check_sections, &
        breach_section_bounds, breach_union, breach_section_widths
    use d1riv_breach_read, only : breach_point_type, breach_unset, breach_mode_len, &
        breach_mode_crown, breach_mode_elev, breach_read_control, breach_read_points
    use d1riv_breach_write, only : breach_unit_none, &
        breach_write_open, breach_write_header, breach_write_close, breach_write_step
    use unst_restart_write, only : restart_write_active, restart_write_open_series
    use river_bank_mod, only : left_bank, right_bank, nbank
    use string_length_mod, only : path_len, message_len
    implicit none
    private

    public :: breach_initialize, breach_update, breach_output, breach_finalize
    public :: breach_is_enabled, breach_get_state, breach_set_state
    public :: breach_apply_points, breach_limit_ratio

    ! 貯留量制限の割合。この割合を超える流出は許容しません。
    real(8), parameter :: breach_storage_limit_frac = 0.8d0
    ! 流出量がこの値未満の場合はゼロ割を避けるため制限を行いません。
    real(8), parameter :: breach_negligible_flow = 1.0d-10

    ! 実行時状態 (第 1 インデックスは岸を表し、第 2 インデックスは断面を表します)
    type(breach_state_type), allocatable :: breach_state(:,:)
    type(breach_config_type), allocatable :: breach_config(:,:)

    ! 河川ごとの下流端と上流端の断面番号 (サイズは nriv)
    integer, allocatable :: river_downstream_end(:), river_upstream_end(:)
    ! 各断面に割り当てる区間の下流端と上流端の距離標 (m) (サイズは ndan)
    real(8), allocatable :: section_lo(:), section_hi(:)
    ! 接続 2D メッシュのない断面と破堤区間が重なったことを警告済みなら .true.、
    ! そうでなければ .false.
    logical :: warned_no_connection = .false.

    ! 破堤計算を行う場合は .true.、そうでなければ .false.
    logical :: breach_enabled = .false.
    ! 破堤計算結果を出力するファイルの装置番号
    integer :: breach_out_unit = breach_unit_none
    ! 未破堤地点の情報も出力する場合は .true.、破堤地点の情報のみ出力する場合は .false.
    logical :: breach_out_all = .false.

contains

!-------------------------------------------------------------------------------
! 破堤計算モジュールを初期化します。
! 破堤計算を行う場合は、破堤区間の計算の前提条件として、下記を確かめます。
! - 河川ごとに、断面番号が大きいほど距離標が大きい。
! - 断面に割り当てる区間の幅が正である。
! 次の場合は ios に 0 以外を返し、破堤計算を行わない状態にします。
! - 制御ファイルの破堤ブロック (BREAK= の行と、それに続く破堤諸元ファイルのパスの行)
!   を読み込めない場合
! - 破堤諸元ファイルを読み込めない場合
! - 破堤区間の計算の前提条件を満たさない場合
!   cntl_file: 1 次元河道の制御ファイルのパス / Path to the control file for the
!              1D river calculation
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine breach_initialize(cntl_file, ios, message)
    use d1riv_globals_mod, only : ndan
    character(len=*), intent(in) :: cntl_file
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 破堤計算を行う場合は .true.、そうでなければ .false. (制御ファイルの BREAK= の値)
    logical :: enabled
    ! 破堤諸元ファイルのパス
    character(len=path_len) :: nml_file
    ! 破堤時系列の出力先パス
    character(len=path_len) :: output_file
    ! 未破堤の地点も出力する場合は .true.、そうでなければ .false.
    logical :: output_all
    ! 読み込みの診断メッセージ
    character(len=message_len) :: read_message
    ! 読み込みのステータス コード
    integer :: read_ios
    ! 河川の下流端の断面なら .true.、そうでなければ .false. (サイズは ndan)
    logical, allocatable :: is_downstream(:)

    ios = 0
    message = ''

    ! 1 次元計算の cntl ファイルを読み込み、
    ! 破堤計算用のネームリスト ファイルのパスを取得します。
    call breach_read_control(cntl_file, enabled, nml_file, read_ios, read_message)
    if (read_ios /= 0) then
        ios = read_ios
        message = 'failed to read the breach control block: ' // trim(read_message)
        breach_enabled = .false.
        return
    endif

    ! 破堤計算を行わない場合は処理を終了します。
    breach_enabled = enabled
    if (.not. breach_enabled) return

    ! 河川ごとの断面の範囲と、各断面に割り当てる区間を求めます。
    call breach_setup_sections(is_downstream, ios, message)
    if (ios /= 0) then
        breach_enabled = .false.
        return
    endif
    warned_no_connection = .false.

    ! 破堤諸元ファイルを読み込み、(岸, 断面) ごとの破堤の設定を求めます。
    call breach_load_config(nml_file, is_downstream, output_file, output_all, read_ios, read_message)
    deallocate(is_downstream)
    if (read_ios /= 0) then
        ios = read_ios
        message = 'failed to read the breach settings file "' // trim(nml_file) // '": ' // &
                  trim(read_message)
        breach_enabled = .false.
        deallocate(river_downstream_end, river_upstream_end, section_lo, section_hi)
        return
    endif

    ! 破堤計算の条件を標準出力に表示します。
    ! NOTE: 'crown' を選ぶと破堤高が入力ファイルに現れないため、断面ごとに確定した
    !       これらの値を運用者が確認できるように表示します。
    call breach_echo(breach_config, ndan)

    ! 破堤計算の出力ファイルを開きます。
    call breach_open_output(output_file, output_all)

end subroutine breach_initialize

!-------------------------------------------------------------------------------
! 河川ごとの断面の範囲を求め、破堤区間の計算の前提条件を確かめます。
! そのうえで、各断面に割り当てる区間の端点 (section_lo、section_hi) を求めます。
! 前提条件を満たさない場合は ios に 0 以外を返し、確保した配列を解放します。
!   is_downstream: 河川の下流端の断面なら .true.、そうでなければ .false. (サイズは
!                  ndan) / Whether each cross-section is the downstream end of a river
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine breach_setup_sections(is_downstream, ios, message)
    use d1riv_globals_mod, only : ndan, nriv, riv_ndan, kp_1d, weir_dx_1d
    logical, allocatable, intent(out) :: is_downstream(:)
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 次のインデックスの断面が同じ河川に属するなら .true.、そうでなければ .false.
    ! (サイズは ndan)
    logical, allocatable :: next_in_same_river(:)
    ! 河川のループ変数
    integer :: i_river

    ! 河川ごとの断面の範囲を求め、破堤区間の計算の前提を確かめます。
    allocate(river_downstream_end(nriv), river_upstream_end(nriv))
    call breach_river_ranges(riv_ndan, river_downstream_end, river_upstream_end)
    call breach_check_sections(kp_1d, weir_dx_1d, river_downstream_end, river_upstream_end, ios, message)
    if (ios /= 0) then
        message = 'the breach calculation cannot be performed for the 1D river data: ' // trim(message)
        deallocate(river_downstream_end, river_upstream_end)
        return
    endif

    ! 各河川の下流端断面を識別するとともに、上流端断面の次の断面が
    ! 同じ河川に属さないことを next_in_same_river で表します。
    allocate(is_downstream(ndan), next_in_same_river(ndan))
    is_downstream(:) = .false.
    next_in_same_river(:) = .true.
    do i_river = 1, nriv
        is_downstream(river_downstream_end(i_river)) = .true.
        next_in_same_river(river_upstream_end(i_river)) = .false.
    enddo

    ! 各断面に割り当てる区間の端点を求めます。
    allocate(section_lo(ndan), section_hi(ndan))
    call breach_section_bounds(kp_1d, weir_dx_1d, next_in_same_river, section_lo, section_hi)

end subroutine breach_setup_sections

!-------------------------------------------------------------------------------
! 破堤諸元ファイルを読み込み、(岸, 断面) ごとの破堤の設定 (breach_config) を求めます。
! また、破堤の進行状態 (breach_state) を確保し、すべての (岸, 断面) を未破堤の状態に
! します。
! 読み込みに失敗した場合は、ios に 0 以外を返し、その理由を message に格納します。
! このとき、breach_config と breach_state は確保しません。
!   nml_file: 破堤諸元ファイルのパス / Path to the breach settings file
!   is_downstream: 河川の下流端の断面なら .true.、そうでなければ .false. (サイズは
!                  ndan) / Whether each cross-section is the downstream end of a river
!   output_file: 破堤時系列の出力先パス / Path of the breach time series output
!   output_all: 未破堤の地点も出力する場合は .true.、そうでなければ .false. /
!               Whether to write points not yet breaching
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine breach_load_config(nml_file, is_downstream, output_file, output_all, ios, message)
    use d1riv_globals_mod, only : ndan, crown_1d, inland_1d, rbed_1d, kp_1d, ncnct_1d2d, &
        h_table, b_table, n_tbl
    character(len=*), intent(in) :: nml_file
    logical, intent(in) :: is_downstream(:)
    character(len=*), intent(out) :: output_file
    logical, intent(out) :: output_all
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 読み込みの診断メッセージ
    character(len=message_len) :: read_message
    ! kp 照合の許容誤差 (m)
    real(8) :: kp_tolerance
    ! &breach_default の内容
    type(breach_point_type) :: defaults
    ! &breach_point の個別レコード
    type(breach_point_type), allocatable :: points(:)
    ! points の有効件数
    integer :: npoint
    ! points の確保サイズ (nbank * ndan)
    integer :: nmax
    ! idan が範囲外で不採用にした件数
    integer :: nreject
    ! 下流端の断面を指すため不採用にした件数
    integer :: nreject_down
    ! channel_width 未指定時にフォールバックする川幅 (サイズは (nbank, ndan))
    real(8), allocatable :: width_ref(:,:)
    ! 断面番号のループ変数
    integer :: n
    ! 岸番号のループ変数
    integer :: bank

    ! 断面ごとに左右岸の破堤を考慮するため、
    ! 破堤候補地点数 nmax は 2 * 断面数 (ndan) になります。
    nmax = nbank * ndan
    allocate(points(nmax))

    ! 破堤計算に関する設定を読み込みます。
    call breach_read_points(nml_file, output_file, output_all, kp_tolerance, &
                            defaults, points, npoint, nmax, ios, read_message)
    message = ''
    if (ios /= 0) then
        message = read_message
        return
    endif
    if (len_trim(read_message) > 0) then
        write(*, *) 'UNST2D - WARNING (breach settings): ', trim(read_message)
    endif

    ! KP を参照して、破堤候補地点の設定が正しく行われているか確認します。
    call breach_check_kp(points, npoint, kp_1d, kp_tolerance)

    ! 破堤の進行状態を初期値 (未破堤) にします。
    allocate(breach_state(nbank,ndan))
    allocate(breach_config(nbank,ndan))
    breach_state(:,:) = breach_state_type()

    ! channel_width が未指定の断面では、
    ! 川幅を b_table と crown_1d を用いて内挿して求めます。
    allocate(width_ref(nbank,ndan))
    do concurrent (n = 1:ndan, bank = left_bank:right_bank)
        width_ref(bank,n) = breach_width_at_elevation(crown_1d(bank,n), &
            h_table(:,n), b_table(:,n), n_tbl(n))
    enddo

    ! 読み込んだ破堤計算の設定値を、破堤設定オブジェクトに格納します。
    call breach_apply_points(points, npoint, defaults, ndan, &
                             crown_1d, inland_1d, rbed_1d, ncnct_1d2d, is_downstream, width_ref, &
                             breach_config, nreject, nreject_down)

    ! 不採用にしたレコードがあれば、件数を標準出力に表示します。
    if (nreject > 0) then
        write(*, '(a,i0,a)') ' UNST2D - WARNING: ', nreject, &
            ' breach point record(s) referred to an out-of-range cross-section (idan) and were ignored.'
    endif
    if (nreject_down > 0) then
        write(*, '(a,i0,a)') ' UNST2D - WARNING: ', nreject_down, &
            ' breach point record(s) referred to the downstream end of a river and were ignored.'
    endif

end subroutine breach_load_config

!-------------------------------------------------------------------------------
! 破堤計算の出力ファイルを開き、必要なら見出し行を書き出します。
! リスタート機能で再開する場合は、元の出力ファイルを再開時刻までに切り詰めて
! 追記モードで開きます (新規に作った場合のみ、見出し行を書き出します)。
! 開けなかった場合は、警告を標準出力に表示します。
!   output_file: 破堤時系列の出力先パス / Path of the breach time series output
!   output_all: 未破堤の地点も出力する場合は .true.、そうでなければ .false. /
!               Whether to write points not yet breaching
!-------------------------------------------------------------------------------
subroutine breach_open_output(output_file, output_all)
    character(len=*), intent(in) :: output_file
    logical, intent(in) :: output_all

    ! 破堤時系列の出力ファイルに見出し行を書き出す必要があれば .true.、そうでなければ
    ! .false. (リスタート機能で再開する場合のみ使用)
    logical :: header_needed
    ! ステータス コード
    integer :: ios
    ! 診断メッセージ
    character(len=message_len) :: message

    breach_out_all = output_all
    if (restart_write_active()) then
        call restart_write_open_series(breach_out_unit, output_file, header_needed, ios, message)
        if (ios == 0 .and. header_needed) call breach_write_header(breach_out_unit)
        if (ios /= 0) breach_out_unit = breach_unit_none
    else
        call breach_write_open(output_file, breach_out_unit, ios, message)
    endif
    if (ios /= 0) then
        write(*, *) 'UNST2D - WARNING: failed to open the breach output file "', &
            trim(output_file), '": ', trim(message)
    endif

end subroutine breach_open_output

!-------------------------------------------------------------------------------
! 1 タイムステップ分の破堤の状態遷移と流量計算を行います。
! 岸ごと、河川ごとに破堤区間の和集合を求め、各断面に割り当てる区間に含まれる
! 破堤幅を breach_dx_1d に格納します。越流は、区間の幅からこの破堤幅を除いた幅に
! もとづいて計算されます。流量の向きは、2D から 1D へ流れる向きを正とします。
!   time: 1 次元河道側の現在時刻 (s) / Current time on the 1D river side
!-------------------------------------------------------------------------------
subroutine breach_update(time)
    use d1riv_globals_mod, only : ndan, h_1d, breach_dx_1d, breakq_1d, breakq_l_1d, breakq_r_1d
    real(8), intent(in) :: time

    ! 断面番号のループ変数
    integer :: n

    if (.not. breach_enabled) return

    ! 流量の値と、断面ごとの破堤幅を初期化します。
    breakq_1d(:) = 0.0d0
    breakq_l_1d(:) = 0.0d0
    breakq_r_1d(:) = 0.0d0
    breach_dx_1d(:,:) = 0.0d0

    ! 破堤進行状態を遷移させます。
    call breach_advance(breach_state, breach_config, spread(h_1d, 1, nbank), time)

    ! 各断面に割り当てる区間に含まれる破堤幅を求めます。
    call breach_update_widths(time)

    ! 断面ごとに破堤流量を求め、2D メッシュへの流量に反映します。
    do n = 1, ndan
        ! 左右岸の破堤流量を求めます。
        call breach_section_discharge(left_bank, n, breakq_l_1d(n))
        call breach_section_discharge(right_bank, n, breakq_r_1d(n))
        breakq_1d(n) = breakq_l_1d(n) + breakq_r_1d(n)

        ! 流出量が貯留量の上限を超えないように制限します。
        call breach_limit_outflow(n)

        ! 破堤流量を 2D メッシュへの流量に反映します。
        call breach_add_to_mesh(n)
    enddo

end subroutine breach_update

!-------------------------------------------------------------------------------
! 岸ごと、河川ごとに破堤区間の和集合を求め、各断面に割り当てる区間に含まれる
! 破堤幅を breach_dx_1d に格納します。
!   time: 1 次元河道側の現在時刻 (s) / Current time on the 1D river side
!-------------------------------------------------------------------------------
subroutine breach_update_widths(time)
    use d1riv_globals_mod, only : ndan, nriv, kp_1d, weir_dx_1d, breach_dx_1d
    real(8), intent(in) :: time

    ! 河川の下流端と上流端の断面番号
    integer :: n_down, n_up
    ! 河川の中で破堤している破堤地点の数
    integer :: n_breaches
    ! 破堤区間の和集合を構成する区間の数
    integer :: n_union
    ! 破堤地点の距離標 (m) と破堤幅 (m)。断面番号の順 (下流から上流の順) に並べます。
    real(8), allocatable :: point_kp(:), point_width(:)
    ! 破堤区間の和集合を構成する区間の下流端と上流端 (m)
    real(8), allocatable :: union_lo(:), union_hi(:)
    ! 岸番号のループ変数
    integer :: bank
    ! 河川のループ変数
    integer :: i_river
    ! 断面番号のループ変数
    integer :: n

    ! 破堤区間の和集合は、同じ河川の同じ岸の破堤地点どうしでのみ求めます。
    allocate(point_kp(ndan), point_width(ndan), union_lo(ndan), union_hi(ndan))
    do bank = left_bank, right_bank
        do i_river = 1, nriv
            n_down = river_downstream_end(i_river)
            n_up = river_upstream_end(i_river)

            ! 破堤している破堤地点を、断面番号の順に集めます。
            n_breaches = 0
            do n = n_down, n_up
                if (breach_state(bank,n)%state < breach_growing) cycle
                n_breaches = n_breaches + 1
                point_kp(n_breaches) = kp_1d(n)
                point_width(n_breaches) = breach_width_now(breach_state(bank,n), breach_config(bank,n), time)
            enddo
            if (n_breaches == 0) cycle

            ! 破堤区間の和集合を求め、各断面に割り当てる区間との共通部分の幅を求めます。
            call breach_union(section_lo(n_down), section_hi(n_up), point_kp(1:n_breaches), &
                              point_width(1:n_breaches), union_lo, union_hi, n_union)
            call breach_section_widths(section_lo(n_down:n_up), section_hi(n_down:n_up), &
                                       union_lo, union_hi, n_union, breach_dx_1d(bank,n_down:n_up))

            ! 越水幅 (区間の幅 - 破堤幅) が負にならないように、区間の幅で抑えます。
            ! NOTE: 区間の端点の計算の丸め誤差で、区間の幅をわずかに超えることがあります。
            do concurrent (n = n_down:n_up)
                breach_dx_1d(bank,n) = min(breach_dx_1d(bank,n), weir_dx_1d(n))
            enddo
        enddo
    enddo
    deallocate(point_kp, point_width, union_lo, union_hi)

end subroutine breach_update_widths

!-------------------------------------------------------------------------------
! 断面の片方の岸の破堤流量 (m3/s) を求めます。2D から 1D へ流れる向きを正とします。
! 次の場合は、破堤流量を 0 m3/s とします。
! - 断面に割り当てる区間に破堤区間が重ならない場合
! - 河川の下流端の断面の場合。水位が境界条件で決まり、1D 側から水を引けないためです。
! - 接続する 2D メッシュがない場合。最初の 1 回だけ警告を表示します。
!   bank: 岸番号 (1: 左岸、2: 右岸) / Bank number (1: left, 2: right)
!   n: 断面番号 / Cross-section number
!   q: 破堤流量 (m3/s) / Breach discharge
!-------------------------------------------------------------------------------
subroutine breach_section_discharge(bank, n, q)
    use d1riv_globals_mod, only : h_1d, breach_dx_1d, ncnct_1d2d, cnct_1d2d_idx
    integer, intent(in) :: bank
    integer, intent(in) :: n
    real(8), intent(out) :: q

    ! 2D 側の平均水位 (m)
    real(8) :: inlandh
    ! 先頭の接続メッシュの通し番号。接続メッシュがない場合は 0
    integer :: first_mesh

    q = 0.0d0

    ! 破堤区間と重ならない断面は飛ばします。
    if (breach_dx_1d(bank,n) <= 0.0d0) return
    ! 下流端の断面は飛ばします。
    if (is_downstream_end_section(n)) return
    ! 流出先が存在しない場合は飛ばします。
    first_mesh = cnct_1d2d_idx(bank,1,n)
    if (ncnct_1d2d(bank,n) == 0 .or. first_mesh == 0) then
        if (.not. warned_no_connection) then
            write(*, '(a,i0,a,i0,a)') ' UNST2D - WARNING: a breach section reached idan=', n, &
                ' side=', bank, ', which has no connected 2D mesh. No breach discharge is applied there.'
            warned_no_connection = .true.
        endif
        return
    endif

    ! 接続する 2D メッシュの平均水位を求めます。
    inlandh = breach_inland_level(bank, n)

    ! 流向と流量を決定します。
    if (inlandh > h_1d(n)) then
        ! 2D から 1D へ流れる場合です。
        q = breach_discharge(inlandh, h_1d(n), breach_config(bank,n)%z_bed, breach_dx_1d(bank,n))
    else
        ! 1D から 2D へ流れる場合です。
        q = -breach_discharge(h_1d(n), inlandh, breach_config(bank,n)%z_bed, breach_dx_1d(bank,n))
    endif

end subroutine breach_section_discharge

!-------------------------------------------------------------------------------
! 断面の片方の岸に接続する 2D メッシュの平均水位 (m) を返します。
! 接続する 2D メッシュが 1 つ以上あることを前提とします。
!   bank: 岸番号 (1: 左岸、2: 右岸) / Bank number (1: left, 2: right)
!   n: 断面番号 / Cross-section number
!-------------------------------------------------------------------------------
function breach_inland_level(bank, n) result(inlandh)
    use d1riv_globals_mod, only : ncnct_1d2d, cnct_1d2d_idx
    use unst_globals_mod, only : unsth, baseo
    integer, intent(in) :: bank
    integer, intent(in) :: n
    ! 2D 側の平均水位 (m)
    real(8) :: inlandh

    ! 接続メッシュのループ変数
    integer :: i

    ! 接続する 2D メッシュの水位 (水深 + 地盤高) を合計し、メッシュ数で割ります。
    inlandh = 0.0d0
    do i = 1, ncnct_1d2d(bank,n)
        inlandh = inlandh + unsth(cnct_1d2d_idx(bank,i,n)) + baseo(cnct_1d2d_idx(bank,i,n))
    enddo
    inlandh = inlandh / ncnct_1d2d(bank,n)

end function breach_inland_level

!-------------------------------------------------------------------------------
! 断面の破堤による流出量が貯留量の上限を超えないように、左右岸の破堤流量を
! 同じ率で縮小します。
! NOTE: weir_equation サブルーチンと同様の方式です。
!   n: 断面番号 / Cross-section number
!-------------------------------------------------------------------------------
subroutine breach_limit_outflow(n)
    use d1riv_globals_mod, only : a_1d, weir_dx_1d, rivdt, breakq_1d, breakq_l_1d, breakq_r_1d
    integer, intent(in) :: n

    ! 制限前の流出量 (m3)
    real(8) :: total_out_vol
    ! 流出してよい上限の量 (m3)
    real(8) :: available_vol
    ! 貯留量制限の縮小率
    real(8) :: ratio

    ! 流出していない場合は制限しません。
    if (breakq_1d(n) >= 0.0d0) return

    ! 総流出量 (m3) を求めます。
    total_out_vol = abs(breakq_1d(n)) * rivdt

    ! この断面に対応する区間 (上下流の断面との中点まで) で利用可能な水量 (m3) を求め、
    ! 利用可能量と総流出量の比を求めます。
    ! 利用可能量の算出の際は、区間の長さとして越流の幅と同じ weir_dx_1d を用います。
    ! NOTE: dx_1d は最下流の断面で 0 m になり、利用可能量が 0 m3 になるため、
    !       区間の長さとして採用しません。
    available_vol = max(a_1d(n), 0.0d0) * weir_dx_1d(n) * breach_storage_limit_frac
    ratio = breach_limit_ratio(total_out_vol, available_vol)

    ! 利用可能量よりも総流出量の方が多ければ、総流出量を制限します。
    if (ratio < 1.0d0) then
        breakq_l_1d(n) = breakq_l_1d(n) * ratio
        breakq_r_1d(n) = breakq_r_1d(n) * ratio
        breakq_1d(n) = breakq_1d(n) * ratio
    endif

end subroutine breach_limit_outflow

!-------------------------------------------------------------------------------
! 断面の破堤流量を、1D 河川からの流出量 riv_eq に加えます。越流量と同じく、
! 破堤流量の全量を先頭の接続メッシュに加えます。左右岸は同一の条件式で判定します。
!   n: 断面番号 / Cross-section number
!-------------------------------------------------------------------------------
subroutine breach_add_to_mesh(n)
    use d1riv_globals_mod, only : breakq_l_1d, breakq_r_1d, cnct_1d2d_idx
    use unst_globals_mod, only : riv_eq
    integer, intent(in) :: n

    ! 破堤流量 (m3/s)
    real(8) :: q
    ! 先頭の接続メッシュの通し番号。破堤流量はこのメッシュに反映します。
    integer :: first_mesh
    ! 岸番号のループ変数
    integer :: bank

    do bank = left_bank, right_bank
        ! 岸に対応する破堤流量を取り出します。
        if (bank == left_bank) then
            q = breakq_l_1d(n)
        else
            q = breakq_r_1d(n)
        endif

        ! 破堤流量がない場合は飛ばします。
        if (q == 0.0d0) cycle

        ! 先頭の接続メッシュの流量に反映します。riv_eq は 1D から 2D へ流れる向きを
        ! 正とするため、2D から 1D へ流れる向きを正とする破堤流量は、符号を反転して加えます。
        first_mesh = cnct_1d2d_idx(bank,1,n)
        riv_eq(first_mesh) = riv_eq(first_mesh) - q
    enddo

end subroutine breach_add_to_mesh

!-------------------------------------------------------------------------------
! 指定の断面が河川の下流端の断面なら .true.、そうでなければ .false. を返します。
!   n: 断面番号 / Cross-section number
!-------------------------------------------------------------------------------
pure function is_downstream_end_section(n) result(is_downstream_end)
    integer, intent(in) :: n
    ! 河川の下流端の断面なら .true.、そうでなければ .false.
    logical :: is_downstream_end

    is_downstream_end = any(river_downstream_end == n)

end function is_downstream_end_section

!-------------------------------------------------------------------------------
! 破堤時系列を出力します。
!   time: 2D 側の現在時刻 (s) / Current time on the 2D side
!-------------------------------------------------------------------------------
subroutine breach_output(time)
    use d1riv_globals_mod, only : ndan, kp_1d, breach_dx_1d, breakq_l_1d, breakq_r_1d
    real(8), intent(in) :: time

    ! 各断面の左右岸の破堤幅 (m) (サイズは (nbank, ndan))
    real(8), allocatable :: width(:,:)
    ! 各断面の左右岸の破堤流量 (m3/s) (サイズは (nbank, ndan))
    real(8), allocatable :: q(:,:)
    ! 岸番号のループ変数
    integer :: bank
    ! 断面番号のループ変数
    integer :: n

    if (.not. breach_enabled) return

    ! 各断面の左右岸の破堤幅を計算します。
    allocate(width(nbank,ndan))
    do concurrent (n = 1:ndan, bank = left_bank:right_bank)
        width(bank,n) = breach_width_now(breach_state(bank,n), breach_config(bank,n), time)
    enddo

    ! 左右岸の破堤流量を 1 つの配列にまとめます。
    allocate(q(nbank,ndan))
    q(left_bank,:) = breakq_l_1d(:)
    q(right_bank,:) = breakq_r_1d(:)

    ! この時刻における破堤進行状態を出力します。
    call breach_write_step(breach_out_unit, time, ndan, kp_1d, breach_state, breach_config, &
                           width, q, breach_dx_1d, breach_out_all)

    ! 出力のためだけに使った配列を解放します。
    deallocate(width, q)

end subroutine breach_output

!-------------------------------------------------------------------------------
! 破堤時系列の出力を閉じ、状態配列を解放します。
!-------------------------------------------------------------------------------
subroutine breach_finalize()

    if (.not. breach_enabled) return

    ! 出力ファイルを閉じ、モジュール変数を初期化前の状態に戻します。
    call breach_write_close(breach_out_unit)
    deallocate(breach_state, breach_config)
    deallocate(river_downstream_end, river_upstream_end, section_lo, section_hi)
    breach_out_unit = breach_unit_none
    breach_enabled = .false.

end subroutine breach_finalize

!-------------------------------------------------------------------------------
! 破堤計算を行う場合は .true.、そうでなければ .false. を返します。
!-------------------------------------------------------------------------------
function breach_is_enabled() result(is_enabled)
    ! 破堤計算を行う場合は .true.、そうでなければ .false.
    logical :: is_enabled

    is_enabled = breach_enabled

end function breach_is_enabled

! NOTE: リスタートのチェックポイントへ保存する破堤状態を取得するためのサブルーチンです。
!       破堤流量は 1 次元河道の breakq_l_1d と breakq_r_1d に保持されているため、
!       このサブルーチンでは値を返しません。
!-------------------------------------------------------------------------------
! 破堤の進行状態を返します。破堤計算を行わない場合は何もしません。
!   state_out: 各断面の左右岸の破堤の進行状態 (サイズは (nbank, ndan)) / The breach state
!-------------------------------------------------------------------------------
subroutine breach_get_state(state_out)
    type(breach_state_type), intent(out) :: state_out(:,:)

    if (.not. breach_enabled) return

    state_out(:,:) = breach_state(:,:)

end subroutine breach_get_state

! NOTE: リスタートで、チェックポイントから読み込んだ破堤状態を復元するために使います。
!-------------------------------------------------------------------------------
! 破堤の進行状態を設定します。破堤計算を行わない場合は何もしません。
!   state_in: 各断面の左右岸の破堤の進行状態 (サイズは (nbank, ndan)) / The breach state
!-------------------------------------------------------------------------------
subroutine breach_set_state(state_in)
    type(breach_state_type), intent(in) :: state_in(:,:)

    if (.not. breach_enabled) return

    breach_state(:,:) = state_in(:,:)

end subroutine breach_set_state

!-------------------------------------------------------------------------------
! 個別レコードに kp が指定されている場合、断面の距離標 kp_1d(idan) と比較し、
! 許容誤差を超えていれば標準出力に警告を表示します。
!   points: 個別レコード / Individual records
!   npoint: points の有効件数 / The valid record count in points
!   kp_1d: 断面ごとの距離標 (m) / Kilo-post for each cross-section
!   kp_tolerance: 許容誤差 (m) / Allowable difference
!-------------------------------------------------------------------------------
subroutine breach_check_kp(points, npoint, kp_1d, kp_tolerance)
    type(breach_point_type), intent(in) :: points(:)
    integer, intent(in) :: npoint
    real(8), intent(in) :: kp_1d(:)
    real(8), intent(in) :: kp_tolerance

    ! points のループ変数
    integer :: i

    ! 個別レコードを 1 件ずつ調べます。
    do i = 1, npoint
        ! kp が設定されていない場合は飛ばします。
        if (points(i)%kp == breach_unset) cycle

        ! 断面インデックスが不正な場合は飛ばします。
        if (points(i)%idan < 1 .or. points(i)%idan > size(kp_1d)) cycle

        ! 破堤情報として入力された kp と、1D 河川の情報として入力された kp が
        ! 大きく乖離している場合、標準出力に警告を表示します。
        if (abs(points(i)%kp - kp_1d(points(i)%idan)) > kp_tolerance) then
            write(*, '(a,i0,a,i0,a,f0.3,a,f0.3)') &
                ' UNST2D - WARNING: breach point idan=', points(i)%idan, &
                ' side=', points(i)%side, ' kp mismatch: file(m)=', points(i)%kp, &
                ' kp_1d(m)=', kp_1d(points(i)%idan)
        endif
    enddo

end subroutine breach_check_kp

!-------------------------------------------------------------------------------
! trigger_mode /= 'none' の (岸, 断面) について、確定した破堤高、破堤敷高、
! 最終破堤幅を標準出力へ書き出します。
!   config: 確定済みの設定 (サイズは (nbank, ndan)) / The resolved breach configuration
!   ndan: 断面数 / The number of cross-sections
!-------------------------------------------------------------------------------
subroutine breach_echo(config, ndan)
    integer, intent(in) :: ndan
    type(breach_config_type), intent(in) :: config(nbank,ndan)

    ! 断面番号のループ変数
    integer :: n
    ! 岸番号のループ変数
    integer :: bank

    ! 見出しに続けて、破堤対象の (岸, 断面) ごとに 1 行ずつ書き出します。
    write(*, *) 'UNST2D - breach: resolved values (idan, side, h_trigger, z_bed, width_final)'
    do n = 1, ndan
        do bank = left_bank, right_bank
            ! 破堤対象から外した (岸, 断面) は飛ばします。
            if (config(bank,n)%h_trigger >= huge(1.0d0)) cycle
            write(*, '(a,i6,a,i2,a,f10.3,a,f10.3,a,f10.3)') &
                '   idan=', n, ' side=', bank, &
                ' h_trigger=', config(bank,n)%h_trigger, &
                ' z_bed=', config(bank,n)%z_bed, &
                ' width_final=', config(bank,n)%width_final
        enddo
    enddo

end subroutine breach_echo

!-------------------------------------------------------------------------------
! 水位テーブル (h_table, b_table) を用いて、与えた標高 z における川幅を区分線型
! 内挿によって求めます。
! z がテーブルの範囲外の場合は、外挿は行わず端の値 (上限または下限) に固定します。
!   z: 内挿する標高 (m) / Elevation at which to interpolate
!   h_col: 断面の水位テーブル (昇順、n_valid 個が有効) / Water level table for
!          the cross-section
!   b_col: 対応する川幅テーブル / The corresponding channel width table
!   n_valid: テーブルの有効行数 / The number of valid table rows
!-------------------------------------------------------------------------------
pure function breach_width_at_elevation(z, h_col, b_col, n_valid) result(width)
    real(8), intent(in) :: z
    real(8), intent(in) :: h_col(:), b_col(:)
    integer, intent(in) :: n_valid
    ! 内挿で求めた川幅 (m)
    real(8) :: width

    ! h_col の探索用ループ変数
    integer :: i

    if (n_valid <= 1) then
        ! テーブルの有効行が 1 行以下の場合は、先頭の川幅を返します。
        width = b_col(1)
    elseif (z <= h_col(1)) then
        ! z がテーブルの下限以下の場合は、下限の川幅を返します。
        width = b_col(1)
    elseif (z >= h_col(n_valid)) then
        ! z がテーブルの上限以上の場合は、上限の川幅を返します。
        width = b_col(n_valid)
    else
        ! z を挟む 2 行を探し、その間で線型内挿します。
        width = b_col(n_valid)
        do i = 2, n_valid
            if (z >= h_col(i)) cycle
            width = b_col(i-1) + (b_col(i) - b_col(i-1)) * &
                    (z - h_col(i-1)) / (h_col(i) - h_col(i-1))
            exit
        enddo
    endif

end function breach_width_at_elevation

!-------------------------------------------------------------------------------
! namelist のレコードを (nbank,ndan) の破堤計算設定オブジェクトの配列に格納します。
! 未指定項目については、自動的に算出した値をセットします。
!   points: 個別レコード (未指定項目は breach_unset か空文字) / Individual records
!   npoint: points のうち有効な件数 / The valid record count in points
!   defaults: &breach_default の内容。channel_width、z_hwbed、width_final は
!             未指定 (breach_unset) のことがあります。
!             / The contents of &breach_default
!   ndan: 断面数 / The number of cross-sections
!   crown: 断面ごとの天端高 (サイズは (nbank, ndan)) / The crown elevation for each
!          cross-section
!   inland: 断面ごとの堤内地盤高 (サイズは (nbank, ndan))。接続 2D メッシュのない
!           (bank,n) では未初期化のことがあるため、ncnct(bank,n)==0 のときは
!           参照しません。
!           / The inland ground elevation for each cross-section
!   rbed: 断面ごとの河床高 (サイズは ndan)。z_hwbed が未指定の場合は、この値を
!         z_hwbed として使います。
!         / The riverbed elevation for each cross-section, used as z_hwbed
!           when z_hwbed is unspecified
!   ncnct: 断面ごとの接続メッシュ数 (サイズは (nbank, ndan))。0 の (bank,n) は
!          破堤対象から外します。
!          / The number of connected 2D meshes for each cross-section
!   is_downstream: 河川の下流端の断面なら .true. (サイズは ndan)。下流端の断面は、
!                  水位が境界条件で決まり 1D 側から水を引けないため、破堤対象から
!                  外します。
!                  / .true. for the downstream-end cross-section of a river
!   width_ref: channel_width が未指定の場合に、channel_width の代わりに使う川幅。
!              サイズは (nbank, ndan) です。
!              / The channel width used instead of channel_width when
!                channel_width is unspecified
!   config: 確定済みの設定 (サイズは (nbank, ndan)) / The resolved breach configuration
!   nreject: idan が範囲外で不採用にした件数
!            / The number of records rejected for an out-of-range idan
!   nreject_down: 下流端の断面を指すため不採用にした件数
!                 / The number of records rejected for referring to a
!                   downstream-end cross-section
!-------------------------------------------------------------------------------
pure subroutine breach_apply_points(points, npoint, defaults, ndan, &
                                    crown, inland, rbed, ncnct, is_downstream, width_ref, &
                                    config, nreject, nreject_down)
    type(breach_point_type), intent(in) :: points(:)
    integer, intent(in) :: npoint
    type(breach_point_type), intent(in) :: defaults
    integer, intent(in) :: ndan
    real(8), intent(in) :: crown(nbank,ndan), inland(nbank,ndan)
    real(8), intent(in) :: rbed(ndan)
    integer, intent(in) :: ncnct(nbank,ndan)
    logical, intent(in) :: is_downstream(ndan)
    real(8), intent(in) :: width_ref(nbank,ndan)
    type(breach_config_type), intent(out) :: config(nbank,ndan)
    integer, intent(out) :: nreject
    integer, intent(out) :: nreject_down

    ! trigger_mode の解決値 (既定値または個別レコードの値)
    character(len=breach_mode_len) :: mode
    ! 'crown' のときの天端高からの差 (m)
    real(8) :: h_offset
    ! 代表川幅 (m)
    real(8) :: channel_width
    ! 河道高水敷高 (m)
    real(8) :: z_hwbed
    ! z_hwbed 未指定時に rbed で代用した後の値 (m)
    real(8) :: z_hwbed_resolved
    ! 対応する個別レコードの points 内の位置 (0 なら該当なし)
    integer :: match
    ! points のループ変数
    integer :: i
    ! 断面番号のループ変数
    integer :: n
    ! 岸番号のループ変数
    integer :: bank

    ! idan が断面数の範囲外のレコード数を数えます。
    ! 下流端の断面を指すレコード数も数えます。
    nreject = 0
    nreject_down = 0
    do i = 1, npoint
        if (points(i)%idan < 1 .or. points(i)%idan > ndan) then
            nreject = nreject + 1
        elseif (is_downstream(points(i)%idan)) then
            nreject_down = nreject_down + 1
        endif
    enddo

    ! (岸, 断面) ごとに、既定値と個別レコードから設定を確定します。
    do n = 1, ndan
        do bank = left_bank, right_bank
            ! 既定値を取得します。
            mode = defaults%trigger_mode
            h_offset = defaults%h_offset
            channel_width = defaults%channel_width
            z_hwbed = defaults%z_hwbed
            config(bank,n) = defaults%config

            ! 対応する個別レコードがあれば、指定された項目だけ上書きします。
            ! 同じ (idan, side) のレコードが複数あれば、ファイルの後ろに記述されたレコードを
            ! 優先します。
            match = 0
            do i = 1, npoint
                if (points(i)%idan == n .and. points(i)%side == bank) match = i
            enddo
            if (match > 0) then
                if (len_trim(points(match)%trigger_mode) /= 0) mode = points(match)%trigger_mode
                if (points(match)%h_offset /= breach_unset) h_offset = points(match)%h_offset
                if (points(match)%channel_width /= breach_unset) channel_width = points(match)%channel_width
                if (points(match)%z_hwbed /= breach_unset) z_hwbed = points(match)%z_hwbed
                if (points(match)%config%h_trigger /= breach_unset) &
                    config(bank,n)%h_trigger = points(match)%config%h_trigger
                if (points(match)%config%delay /= breach_unset) &
                    config(bank,n)%delay = points(match)%config%delay
                if (points(match)%config%duration /= breach_unset) &
                    config(bank,n)%duration = points(match)%config%duration
                if (points(match)%config%width_final /= breach_unset) &
                    config(bank,n)%width_final = points(match)%config%width_final
            endif

            ! 接続 2D メッシュのない (bank, n) は破堤対象から外します。
            ! NOTE: このとき inland(bank,n) は初期化されていない場合があります。後続の
            !       破堤敷高の計算で inland(bank,n) を参照しないように、ここで cycle します。
            if (ncnct(bank,n) == 0) then
                config(bank,n)%h_trigger = huge(1.0d0)
                cycle
            endif

            ! 河川の下流端の断面は破堤対象から外します。
            if (is_downstream(n)) then
                config(bank,n)%h_trigger = huge(1.0d0)
                cycle
            endif

            ! trigger_mode に応じて h_trigger を決定します。'elev' の場合は、既に
            ! 確定した値 (個別レコードの値、もしくは &breach_default の値=huge)
            ! を使うため、ここでは何もしません。
            if (trim(mode) == breach_mode_crown) then
                config(bank,n)%h_trigger = crown(bank,n) + h_offset
            elseif (trim(mode) /= breach_mode_elev) then
                config(bank,n)%h_trigger = huge(1.0d0)
            endif

            ! z_hwbed が未指定なら河床高で代用し、破堤敷高を確定します。
            if (z_hwbed /= breach_unset) then
                z_hwbed_resolved = z_hwbed
            else
                z_hwbed_resolved = rbed(n)
            endif
            config(bank,n)%z_bed = breach_bed_elev(inland(bank,n), z_hwbed_resolved)

            ! width_final が未指定なら、channel_width から最終破堤幅を求めます。
            ! channel_width も未指定の場合は、channel_width の代わりに width_ref を用いて
            ! 最終破堤幅を求めます。
            if (config(bank,n)%width_final == breach_unset) then
                if (channel_width /= breach_unset) then
                    config(bank,n)%width_final = breach_width_final(channel_width)
                else
                    config(bank,n)%width_final = breach_width_final(width_ref(bank,n))
                endif
            endif

        enddo
    enddo

end subroutine breach_apply_points

!-------------------------------------------------------------------------------
! 流出量が貯留量の上限を超える場合に用いる縮小率を返します。
! 上限を超えない場合は 1.0 を返します。
!   q_out_total: 制限前の流出量 (m3) / The outflow volume before limiting
!   storage_vol: 流出してよい上限の量 (m3) / The upper limit of the allowable
!                outflow volume
!-------------------------------------------------------------------------------
pure function breach_limit_ratio(q_out_total, storage_vol) result(ratio)
    real(8), intent(in) :: q_out_total, storage_vol
    ! 貯留量制限の縮小率
    real(8) :: ratio

    if (q_out_total <= breach_negligible_flow) then
        ! ゼロ割防止のための処理です。流出量が無視できるほど小さい場合は制限しません。
        ratio = 1.0d0
    elseif (q_out_total <= storage_vol) then
        ! 流出量の上限に満たない場合の処理です。
        ratio = 1.0d0
    else
        ! 流出量の上限を超える場合の処理です。
        ratio = storage_vol / q_out_total
    endif

end function breach_limit_ratio

end module d1riv_breach
