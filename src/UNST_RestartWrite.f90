! A module to handle the output files when a calculation is resumed.

!-------------------------------------------------------------------------------
! チェックポイントから計算を再開するときに、出力ファイルを開く処理を担うモジュールです。
!
! 再開時の出力には、次の 2 つのモードがあります。
!   追記継続モード (output_dir が空):
!     元の出力ファイルを、再開時刻 t_restart 以下の内容に切り詰めたうえで、
!     追記モードで開き直します。
!   新規ディレクトリ モード (output_dir を指定):
!     output_dir の下に出力ファイルを作ります。copy_history が .true. の場合は、元の出力
!     ファイルの t_restart 以下の内容を複製してから、追記モードで開きます。.false. の
!     場合は、空の新規ファイルとして開きます。
!
! 出力ファイルは、次の書式の時刻行で区切られた「ブロック」の並びとして扱います。
!   2D の出力と田んぼの出力: ' time=' に続く f8.0 と '(s)'
!   1D の出力と破堤の出力: f12.1 に続く '  time(sec)'
!   RRI2UNST2D の境界流入量の出力: ' time = ' に続く f8.1
! 再開時に元の出力を残す場合は、時刻が t_restart を超える最初のブロックより前までを残します。
! 最初の時刻行より前の行 (見出し行など) は常に残します。
!-------------------------------------------------------------------------------

module unst_restart_write
    use unst_file_util, only : make_directory, path_directory, delete_file, read_line
    use string_length_mod, only : path_len
    implicit none
    private

    public :: restart_write_set, restart_write_reset, restart_write_active
    public :: restart_write_new_directory
    public :: restart_write_resolve
    public :: restart_write_open_series, restart_write_open_fresh
    public :: restart_write_copy_until

    ! 時刻の比較に用いる許容誤差 (s) です。
    ! NOTE: 出力の時刻は、出力間隔の倍数に丸められて書き出されます。
    real(8), parameter :: time_tolerance = 1.0d-6
    ! ファイル全体を複製する場合に、残す時刻の上限として渡す値です。
    real(8), parameter :: time_unlimited = huge(1.0d0)
    ! 追記継続モードで、元の出力ファイルから再開時刻より後の部分を削除するときに使う
    ! 一時ファイルの拡張子です。
    character(len=*), parameter :: temp_suffix = '.restart_tmp'

    ! 時刻行の書式です (先頭の文字列と時刻の欄の幅)。
    ! 2D の出力と田んぼの出力: 先頭の文字列と、それに続く時刻の欄の幅です。
    character(len=*), parameter :: header_2d = ' time='
    integer, parameter :: width_2d = 8
    ! RRI2UNST2D の境界流入量の出力: 先頭の文字列と、それに続く時刻の欄の幅です。
    character(len=*), parameter :: header_boundary_inflow = ' time = '
    integer, parameter :: width_boundary_inflow = 8
    ! 1D の出力と破堤の出力: 行の先頭にある時刻の欄の幅と、その後ろに続く文字列です。
    integer, parameter :: width_1d = 12
    character(len=*), parameter :: label_1d = 'time(sec)'

    ! 再開時の出力の設定を済ませた場合は .true.、そうでなければ .false.
    ! (restart_write_set で .true. になります)
    logical :: active = .false.
    ! 新規ディレクトリ モードの出力先。空なら追記継続モード
    character(len=path_len) :: output_dir = ''
    ! 新規ディレクトリ モードで、再開時刻までの出力を複製する場合は .true.、
    ! そうでなければ .false.
    logical :: copy_history = .true.
    ! 再開時刻 (s)。これ以下の出力のみを残します。
    real(8) :: t_restart = 0.0d0

contains

!-------------------------------------------------------------------------------
! 再開時の出力の設定 (出力のモード、複製の有無、再開時刻) を行います。
!   dir: 新規ディレクトリ モードの出力先。空なら追記継続モード / Output directory
!   copy: 新規ディレクトリ モードで、再開時刻までの出力を複製する場合は .true.、
!         そうでなければ .false. / Whether to copy the output up to the restart time
!   t: 再開時刻 (s) / The restart time
!-------------------------------------------------------------------------------
subroutine restart_write_set(dir, copy, t)
    character(len=*), intent(in) :: dir
    logical, intent(in) :: copy
    real(8), intent(in) :: t

    active = .true.
    output_dir = dir
    copy_history = copy
    t_restart = t

end subroutine restart_write_set

!-------------------------------------------------------------------------------
! 再開時の出力の設定を取り消し、初期値に戻します。
!-------------------------------------------------------------------------------
subroutine restart_write_reset()

    active = .false.
    output_dir = ''
    copy_history = .true.
    t_restart = 0.0d0

end subroutine restart_write_reset

!-------------------------------------------------------------------------------
! 再開時の出力の設定を済ませていれば .true.、そうでなければ .false. を返します。
!-------------------------------------------------------------------------------
function restart_write_active() result(is_active)
    ! 設定を済ませていれば .true.、そうでなければ .false.
    logical :: is_active

    is_active = active

end function restart_write_active

!-------------------------------------------------------------------------------
! 新規ディレクトリ モードで再開する場合は .true.、そうでなければ .false. を返します。
!-------------------------------------------------------------------------------
function restart_write_new_directory() result(is_new_directory)
    ! 新規ディレクトリ モードで再開する場合は .true.、そうでなければ .false.
    logical :: is_new_directory

    is_new_directory = active .and. len_trim(output_dir) > 0

end function restart_write_new_directory

!-------------------------------------------------------------------------------
! 出力ファイルの実際のパスを返します。新規ディレクトリ モードの場合は、
! output_dir の下のパスになります。
!   path: cntl.dat 等に記述された出力ファイルのパス / The path in the control file
!-------------------------------------------------------------------------------
function restart_write_resolve(path) result(resolved)
    character(len=*), intent(in) :: path
    ! 実際のパス
    character(len=path_len) :: resolved

    if (len_trim(output_dir) == 0) then
        ! 追記継続モードでは、元のパスをそのまま使います。
        resolved = trim(path)
    else
        ! 新規ディレクトリ モードでは、output_dir の下のパスにします。
        resolved = trim(output_dir) // '/' // trim(path)
    endif

end function restart_write_resolve

!-------------------------------------------------------------------------------
! 時系列の出力ファイルを、リスタート機能で再開する場合の方法で開きます。
!   unit: 開いた装置番号 / The opened unit
!   path: cntl.dat 等に記述された出力ファイルのパス / The path in the control file
!   header_needed: 見出し行を書き出す必要があれば .true.、そうでなければ .false. /
!                  Whether the caller needs to write the header line
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine restart_write_open_series(unit, path, header_needed, ios, message)
    integer, intent(out) :: unit
    character(len=*), intent(in) :: path
    logical, intent(out) :: header_needed
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 実際に開くファイルのパス
    character(len=path_len) :: target_path
    ! 再開時刻より後の部分を削除するときに使う一時ファイルのパス
    character(len=path_len) :: temp_path

    header_needed = .false.
    ios = 0
    message = ''
    unit = -1

    ! 実際に開くファイルのパスを求めます。
    target_path = restart_write_resolve(path)

    if (len_trim(output_dir) == 0) then
        ! 追記継続モードです。再開時刻までのブロックを一時ファイルへ複製し、
        ! 元のファイルへ書き戻します。
        temp_path = trim(target_path) // temp_suffix
        call restart_write_copy_until(path, temp_path, t_restart, ios, message)
        if (ios /= 0) return
        call restart_write_copy_until(temp_path, target_path, time_unlimited, ios, message)
        if (ios /= 0) return
        call delete_file(temp_path)
    else
        ! 新規ディレクトリ モードです。出力先のディレクトリを作成します。
        call make_directory(path_directory(target_path))
        if (copy_history) then
            ! 新規ディレクトリ モードで、再開時刻までの出力を複製します。
            call restart_write_copy_until(path, target_path, t_restart, ios, message)
            if (ios /= 0) return
        else
            ! 新規ディレクトリ モードで、空の新規ファイルとして開きます。
            open(newunit=unit, file=target_path, status='replace', action='write', &
                 iostat=ios, iomsg=message)
            header_needed = .true.
            return
        endif
    endif

    ! 切り詰めた (または複製した) ファイルを、追記モードで開きます。
    open(newunit=unit, file=target_path, status='old', position='append', action='write', &
         iostat=ios, iomsg=message)

end subroutine restart_write_open_series

!-------------------------------------------------------------------------------
! 最大値の出力ファイルを、リスタート機能で再開する場合の方法で開きます。
! 最大値の出力は計算の最後にまとめて書き出されるため、常に新規のファイルとして開きます。
!   unit: 開いた装置番号 / The opened unit
!   path: cntl.dat 等に記述された出力ファイルのパス / The path in the control file
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine restart_write_open_fresh(unit, path, ios, message)
    integer, intent(out) :: unit
    character(len=*), intent(in) :: path
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 実際に開くファイルのパス
    character(len=path_len) :: target_path

    ios = 0
    message = ''
    unit = -1

    ! 実際に開くファイルのパスを求め、新規ディレクトリ モードでは出力先の
    ! ディレクトリを作成します。
    target_path = restart_write_resolve(path)
    if (len_trim(output_dir) /= 0) then
        call make_directory(path_directory(target_path))
    endif

    ! 新規のファイルとして開きます。
    open(newunit=unit, file=target_path, status='replace', action='write', &
         iostat=ios, iomsg=message)

end subroutine restart_write_open_fresh

!-------------------------------------------------------------------------------
! 出力ファイルを、指定の時刻以下のブロックまでに切り詰めて複製します。
!   src: 複製元のパス / The source path
!   dst: 複製先のパス / The destination path
!   t_limit: 残す時刻の上限 (s) / The upper limit of the time to keep
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine restart_write_copy_until(src, dst, t_limit, ios, message)
    character(len=*), intent(in) :: src, dst
    real(8), intent(in) :: t_limit
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 複製元と複製先の装置番号
    integer :: unit_src, unit_dst
    ! 読み込んだ 1 行
    character(len=:), allocatable :: line
    ! 時刻行の時刻 (s)
    real(8) :: t
    ! 時刻行であれば .true.、そうでなければ .false.
    logical :: is_header
    ! 読み込みの iostat
    integer :: ios_read

    ios = 0
    message = ''

    ! 複製元と複製先のファイルを開きます。
    open(newunit=unit_src, file=src, status='old', action='read', &
         iostat=ios, iomsg=message)
    if (ios /= 0) then
        message = '元の出力ファイル "' // trim(src) // '" を開けません: ' // trim(message)
        return
    endif

    open(newunit=unit_dst, file=dst, status='replace', action='write', &
         iostat=ios, iomsg=message)
    if (ios /= 0) then
        message = '出力ファイル "' // trim(dst) // '" を作れません: ' // trim(message)
        close(unit_src)
        return
    endif

    ! 1 行ずつ読み込んで、複製先に書き出します。
    do
        call read_line(unit_src, line, ios_read)
        if (ios_read /= 0) exit

        ! 時刻が上限を超える最初のブロックで、複製を終えます。
        call parse_time_header(line, t, is_header)
        if (is_header) then
            if (t > t_limit + time_tolerance) exit
        endif

        write(unit_dst, '(a)') line
    enddo

    close(unit_src)
    close(unit_dst)

end subroutine restart_write_copy_until

!-------------------------------------------------------------------------------
! 行が時刻行であれば、その時刻を返します。UNST2D 自身の出力書式
! (' time='、'time(sec)'、' time = ') に固有の解析です。
!   line: 判定する行 / The line to test
!   t: 時刻 (s)。時刻行でなければ 0 / The time
!   is_header: 時刻行であれば .true.、そうでなければ .false. / Whether the line is
!              a time header
!-------------------------------------------------------------------------------
subroutine parse_time_header(line, t, is_header)
    character(len=*), intent(in) :: line
    real(8), intent(out) :: t
    logical, intent(out) :: is_header

    t = 0.0d0
    is_header = .false.

    if (len(line) >= len(header_2d) + width_2d) then
        if (line(1:len(header_2d)) == header_2d) then
            ! 2D の出力と田んぼの出力の時刻行です。
            call read_time_field(line(len(header_2d) + 1:len(header_2d) + width_2d), t, is_header)
            return
        endif
    endif

    if (len(line) >= len(header_boundary_inflow) + width_boundary_inflow) then
        if (line(1:len(header_boundary_inflow)) == header_boundary_inflow) then
            ! RRI2UNST2D の境界流入量の出力の時刻行です。
            call read_time_field(line(len(header_boundary_inflow) + 1:len(header_boundary_inflow) + width_boundary_inflow), &
                                 t, is_header)
            return
        endif
    endif

    if (len(line) >= width_1d + len(label_1d)) then
        if (index(line, label_1d) > 0) then
            ! 1D の出力と破堤の出力の時刻行です。
            call read_time_field(line(1:width_1d), t, is_header)
        endif
    endif

end subroutine parse_time_header

!-------------------------------------------------------------------------------
! 時刻行の時刻の欄を、実数として読み取ります。
! NOTE: 出力の時刻には小数点が書かれているため、書式の小数部の桁数は読み取りの結果に
!       影響しません。そこで、欄の幅だけを合わせた書式で読み取ります。
!   field: 時刻の欄 / The time field
!   t: 時刻 (s) / The time
!   is_read: 読み取れた場合は .true.、そうでなければ .false. / Whether the field
!            was read
!-------------------------------------------------------------------------------
subroutine read_time_field(field, t, is_read)
    character(len=*), intent(in) :: field
    real(8), intent(out) :: t
    logical, intent(out) :: is_read

    ! 読み込みの書式です。
    character(len=16) :: fmt
    ! 読み込みの iostat
    integer :: ios

    write(fmt, '(a,i0,a)') '(f', len(field), '.0)'
    read(field, fmt, iostat=ios) t
    is_read = (ios == 0)
    if (.not. is_read) t = 0.0d0

end subroutine read_time_field

end module unst_restart_write
