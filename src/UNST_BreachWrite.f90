! A module to write the levee breach time series.

!-------------------------------------------------------------------------------
! 破堤状態の時系列を出力するモジュールです。
!
! 出力例は以下の通りです。
!   idan     kp(m) side  state   width(m)   zbed(m)      q(m3/s)    bdx(m)
!       3600.0  time(sec)
!     11  3300.000    1      0      0.000    84.120     -14.2017     6.000
!     12  3400.000    1      2    112.000    84.100    -237.5340   100.000
!     13  3500.000    1      0      0.000    84.080     -14.1022     6.000
!
! - state は d1riv_breach_kernel に定義された状態定数です。
! - width はその断面を破堤地点とする破堤区間の破堤幅、bdx はその断面に割り当てる
!   区間に含まれる破堤幅です。
! - q はその断面を通る破堤流量で、bdx から計算します。破堤地点でない断面も、
!   破堤区間と重なっていれば (bdx > 0) 出力します。q の符号は 2D から 1D への
!   流れの向きを正とします。
!-------------------------------------------------------------------------------

module d1riv_breach_write
    use d1riv_breach_kernel, only : breach_state_type, breach_config_type, breach_growing
    use river_bank_mod, only : left_bank, right_bank, nbank
    implicit none
    private

    public :: breach_record_len, breach_unit_none
    public :: breach_write_open, breach_write_header, breach_write_close
    public :: breach_format_record, breach_write_step

    ! 出力先を開いていないことを表す装置番号 / The unit value meaning "not opened"
    ! NOTE: Fortran の規格では newunit= が -1 を返さないことを保証しているため、
    !       -1 を未設定値として使います。
    integer, parameter :: breach_unit_none = -1

    ! 見出し行です。breach_format_record の書式の桁数に合わせています。
    character(len=*), parameter :: header_line = &
        '  idan     kp(m) side  state   width(m)   zbed(m)      q(m3/s)    bdx(m)'

    ! 1 地点 1 行分の文字列長です。見出し行と同じ長さにします。
    ! NOTE: breach_format_record の書式の桁数の合計 (72) と一致します。
    integer, parameter :: breach_record_len = len(header_line)

contains

!-------------------------------------------------------------------------------
! 破堤時系列の出力先を開き、見出し行を書き出します。
!   path: 出力先のパス / Path of the output file
!   unit: 開いた装置番号。失敗した場合は breach_unit_none / The opened unit, or
!         breach_unit_none on failure
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine breach_write_open(path, unit, ios, message)
    character(len=*), intent(in) :: path
    integer, intent(out) :: unit
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    message = ''

    ! ファイルを開きます。
    open(newunit=unit, file=path, status='replace', action='write', &
         iostat=ios, iomsg=message)
    if (ios /= 0) then
        unit = breach_unit_none
        return
    endif

    ! 見出し行を書き出します。
    call breach_write_header(unit)

end subroutine breach_write_open

! NOTE: breach_write_open 以外の経路 (リスタートで別の手順で出力先を開いた場合)
!       からも見出し行を書き出せるように、独立した手続きにしています。
!-------------------------------------------------------------------------------
! 破堤時系列の出力先に、見出し行を書き出します。
! 出力先を開いていない場合は何もしません。
!   unit: 装置番号 / The unit to write
!-------------------------------------------------------------------------------
subroutine breach_write_header(unit)
    integer, intent(in) :: unit

    if (unit == breach_unit_none) return
    write(unit, '(a)') header_line

end subroutine breach_write_header

!-------------------------------------------------------------------------------
! 破堤時系列の出力先を閉じます。
! 開いていない装置番号を渡された場合は何もしません。
!   unit: 装置番号 / The unit to close
!-------------------------------------------------------------------------------
subroutine breach_write_close(unit)
    integer, intent(in) :: unit

    if (unit == breach_unit_none) return
    close(unit)

end subroutine breach_write_close

!-------------------------------------------------------------------------------
! 1 地点 1 行分の文字列を組み立てます。
!   idan: 断面番号 / Cross-section number
!   kp: 距離標 (m) / Kilo-post
!   side: 岸番号 (1: 左岸、2: 右岸) / Bank number (1: left, 2: right)
!   state: 破堤の進行状態 / Breach state
!   width: その時刻の破堤幅 (m) / Breach width at the time
!   z_bed: 破堤敷高 (m) / Breach bed elevation
!   q: 破堤流量 (m3/s)。2D から 1D への流れの向きを正の向きとします。/ breach discharge
!   b_dx: 断面に割り当てる区間に含まれる破堤幅 (m) / Breach width contained in
!         the levee section of the cross-section
!-------------------------------------------------------------------------------
pure function breach_format_record(idan, kp, side, state, width, z_bed, q, b_dx) result(line)
    integer, intent(in) :: idan, side, state
    real(8), intent(in) :: kp, width, z_bed, q, b_dx
    ! 出力書式
    character(len=*), parameter :: output_format = '(i6, f10.3, i5, i7, f11.3, f10.3, f13.4, f10.3)'
    ! 組み立てた 1 行分の文字列
    character(len=breach_record_len) :: line

    ! 書式に従って、1 行分の文字列を組み立てます。
    line = ''
    write(line, output_format) idan, kp, side, state, width, z_bed, q, b_dx

end function breach_format_record

!-------------------------------------------------------------------------------
! 1 時刻分の破堤の状態をファイルに書き出します。
!   unit: 装置番号 / The unit to write
!   time: 現在時刻 (s) / Current time
!   ndan: 断面数 / The number of cross-sections
!   kp: 距離標 (m) / Kilo-post
!   state: 破堤の進行状態 / Breach state
!   config: 破堤計算の設定。破堤敷高をここから取る / Breach configuration
!   width: その時刻の破堤幅 (m) / Breach width at the time
!   q: 破堤流量 (m3/s) / Breach discharge
!   b_dx: 断面に割り当てる区間に含まれる破堤幅 (m) / Breach width contained in
!         each levee section
!   output_all: .true. なら未破堤の地点も書き出します / Whether to write points not yet
!               breaching
!-------------------------------------------------------------------------------
subroutine breach_write_step(unit, time, ndan, kp, state, config, width, q, b_dx, output_all)
    integer, intent(in) :: unit, ndan
    real(8), intent(in) :: time
    real(8), intent(in) :: kp(ndan)
    type(breach_state_type), intent(in) :: state(nbank,ndan)
    type(breach_config_type), intent(in) :: config(nbank,ndan)
    real(8), intent(in) :: width(nbank,ndan), q(nbank,ndan), b_dx(nbank,ndan)
    logical, intent(in) :: output_all
    ! 時刻欄の出力書式
    character(len=*), parameter :: output_format = "(f12.1, '  time(sec)')"

    ! 断面番号のループ変数
    integer :: n
    ! 岸番号のループ変数
    integer :: bank

    if (unit == breach_unit_none) return

    ! 時刻行を書き出します。
    write(unit, output_format) time

    ! 断面と岸ごとに、1 地点 1 行で書き出します。
    do n = 1, ndan
        do bank = left_bank, right_bank
            ! 破堤しておらず、断面に割り当てる区間がどの破堤区間とも重ならない地点は、
            ! output_all が .true. の場合のみ出力します。
            if (.not. output_all .and. state(bank,n)%state < breach_growing &
                .and. b_dx(bank,n) <= 0.0d0) cycle

            write(unit, '(a)') trim(breach_format_record(n, kp(n), bank, &
                state(bank,n)%state, width(bank,n), config(bank,n)%z_bed, q(bank,n), &
                b_dx(bank,n)))
        enddo
    enddo

end subroutine breach_write_step

end module d1riv_breach_write
