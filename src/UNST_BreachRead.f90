! A module to read the levee breach settings.

!-------------------------------------------------------------------------------
! 破堤計算の設定を読み込むモジュールです。
!
! 本モジュールでは、距離標 kp と、その照合の許容誤差 kp_tolerance は、単位を m に
! 換算して返します。
!-------------------------------------------------------------------------------

module d1riv_breach_read
    use d1riv_breach_kernel, only : breach_config_type, breach_duration_default
    use unst_string_util, only : to_lower, strip_comment
    use river_bank_mod, only : left_bank, right_bank
    use string_length_mod, only : path_len
    implicit none
    private

    public :: breach_unset, breach_unset_int, breach_mode_len
    public :: breach_mode_none, breach_mode_crown, breach_mode_elev
    public :: breach_err_missing_group, breach_err_bad_mode
    public :: breach_err_too_many, breach_err_record_count, breach_err_bad_control
    public :: breach_point_type
    public :: breach_read_control, breach_read_points
    public :: breach_normalize_mode

    ! 未指定を表す値 / Sentinel for an unspecified value
    real(8), parameter :: breach_unset = -9999.0d0
    integer, parameter :: breach_unset_int = -huge(1)

    ! trigger_mode の文字列長 / Length of the trigger_mode string
    integer, parameter :: breach_mode_len = 16

    ! trigger_mode の取りうる値 / The accepted trigger_mode values
    !   none : 破堤しません (既定)。
    !   crown: 天端高 crown_1d(side,n) + h_offset を破堤高とします。
    !   elev : 与えた絶対標高 h_trigger を破堤高とします。
    character(len=*), parameter :: breach_mode_none = 'none'
    character(len=*), parameter :: breach_mode_crown = 'crown'
    character(len=*), parameter :: breach_mode_elev = 'elev'

    ! エラー コードです。
    ! NOTE: 処理系が返す iostat の値とは離れた 100 番台を割り当てています。
    ! 必須グループ (&breach_control、&breach_default) が見つからないか、namelist として
    ! 読み込めないことを表します。
    integer, parameter :: breach_err_missing_group = 101
    ! trigger_mode が未知の値であることを表します。
    integer, parameter :: breach_err_bad_mode = 102
    ! &breach_point の件数が nmax を超えていることを表します。
    integer, parameter :: breach_err_too_many = 103
    ! &breach_point の、ファイル上の出現回数 (nscan) と namelist として読み込めた
    ! 件数 (nread) が一致しないことを表します。
    integer, parameter :: breach_err_record_count = 104
    ! 制御ファイルの破堤ブロック (BREAK= の行と、それに続く破堤諸元ファイルのパスの行)
    ! の記述が不正であることを表します。BREAK= の値が整数でない場合と、BREAK= 1 であるのに
    ! 破堤諸元ファイルのパスの行がない場合が該当します。
    integer, parameter :: breach_err_bad_control = 105

    ! 制御ファイルや諸元ファイルの 1 行を格納する文字列の長さです。
    ! NOTE: パスを記述した行も収まるように、パスの長さに合わせます。
    integer, parameter :: line_len = path_len

    ! 制御ファイルで、破堤計算を行うかどうかを指定する行のキーワードです。
    ! 小文字で保持します。
    character(len=*), parameter :: break_key = 'break='
    ! 破堤地点グループの綴りです。小文字で保持します。
    character(len=*), parameter :: point_group_key = '&breach_point'

    ! km から m への換算係数です。
    real(8), parameter :: km_to_m = 1000.0d0
    ! kp 照合の許容誤差の既定値 (km) です。1 m に相当します。
    real(8), parameter :: kp_tolerance_default_km = 0.001d0
    ! 破堤時系列の出力先の既定値です。
    character(len=*), parameter :: output_file_default = 'out/1d_break.dat'

!-------------------------------------------------------------------------------
! namelist の &breach_point 1 レコード分を表す派生型です。 / One &breach_point record
!   idan: 断面番号 / Cross-section number
!   side: 岸番号 (1: 左岸、2: 右岸) / Bank number (1: left, 2: right)
!   kp: 距離標 (m)。照合専用 / Kilo-post, for cross-checking only
!   trigger_mode: 破堤高の決め方 / How the trigger elevation is determined
!   h_offset: 'crown' のときの天端高からの差 (m) / Offset from the crown elevation
!   config: 破堤計算の設定 / Breach configuration
!   channel_width: 代表川幅 (m) / Representative channel width
!   z_hwbed: 河道高水敷高 (m) / High-water bed elevation
!
! 未指定の項目には未設定値 breach_unset が入ります。
!-------------------------------------------------------------------------------
type :: breach_point_type
    integer :: idan = 0
    integer :: side = 0
    real(8) :: kp = breach_unset
    character(len=breach_mode_len) :: trigger_mode = ''
    real(8) :: h_offset = breach_unset
    type(breach_config_type) :: config
    real(8) :: channel_width = breach_unset
    real(8) :: z_hwbed = breach_unset
end type breach_point_type

contains

!-------------------------------------------------------------------------------
! 1 次元河道の制御ファイル末尾の破堤ブロックを読み込みます。
! BREAK= 行がないファイルは「破堤なし」として正常復帰します。
!   cntl_file: 制御ファイルのパス / Path to the control file
!   enabled: 破堤計算を行う場合は .true.、そうでなければ .false. / Whether the
!            breach calculation is enabled
!   nml_file: 破堤諸元ファイルのパス / Path to the breach settings file
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 警告またはエラー メッセージ / Diagnostics
!-------------------------------------------------------------------------------
subroutine breach_read_control(cntl_file, enabled, nml_file, ios, message)
    character(len=*), intent(in) :: cntl_file
    logical, intent(out) :: enabled
    character(len=*), intent(out) :: nml_file
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 装置番号
    integer :: unit
    ! read/open の iostat
    integer :: ios_read
    ! BREAK= の値
    integer :: break_value
    ! BREAK= 行が見つかった場合は .true.、そうでなければ .false.
    logical :: found
    ! 読み込んだ 1 行
    character(len=line_len) :: line
    ! コメントを除き前処理した行の内容
    character(len=line_len) :: body

    enabled = .false.
    nml_file = ''
    ios = 0
    message = ''

    ! 制御ファイルを開きます。開けない場合は、破堤しない設定で正常復帰します。
    open(newunit=unit, file=cntl_file, status='old', action='read', &
         iostat=ios_read, iomsg=message)
    if (ios_read /= 0) return

    ! BREAK= で始まる行を探します。
    found = .false.
    do
        read(unit, '(a)', iostat=ios_read) line

        ! エラーもしくはファイル末尾まで読み込んだら、読み込みを終了します。
        if (ios_read /= 0) exit

        ! コメントを除いて小文字にそろえ、BREAK= から始まらない行は飛ばします。
        body = adjustl(to_lower(strip_comment(line)))
        if (len_trim(body) < len(break_key)) cycle
        if (body(1:len(break_key)) /= break_key) cycle

        found = .true.
        exit
    enddo

    ! BREAK= 行のない制御ファイルであれば、破堤なしとします。
    if (.not. found) then
        close(unit)
        return
    endif

    ! = の後ろを整数として読み込みます。
    read(body(len(break_key)+1:), *, iostat=ios_read) break_value
    if (ios_read /= 0) then
        ios = breach_err_bad_control
        call append_message(message, 'BREAK= の値を整数として読み込めません: ' // trim(adjustl(line)))
        close(unit)
        return
    endif
    enabled = (break_value == 1)

    ! 次の非空行を破堤諸元ファイルのパスとします。
    do
        read(unit, '(a)', iostat=ios_read) line
        if (ios_read /= 0) exit

        ! 破堤諸元ファイルのパスを取得します。空行は飛ばします。
        body = adjustl(strip_comment(line))
        if (len_trim(body) == 0) cycle

        ! 破堤諸元ファイルのパスを格納します。
        nml_file = trim(body)
        exit
    enddo
    close(unit)

    ! 破堤計算を行うのにパスがない場合はエラーとします。
    if (enabled .and. len_trim(nml_file) == 0) then
        ios = breach_err_bad_control
        call append_message(message, 'BREAK= 1 ですが破堤諸元ファイルのパスがありません')
    endif

end subroutine breach_read_control

!-------------------------------------------------------------------------------
! 破堤諸元ファイル (namelist) を読み込みます。
!   nml_file: 破堤諸元ファイルのパス / Path to the breach settings file
!   output_file: 破堤時系列の出力先 / Path of the breach time series output
!   output_all: 未破堤の地点も出力する場合は .true.、そうでなければ .false. /
!               Whether to write points not yet breaching
!   kp_tolerance: kp 照合の許容誤差 (m) / Tolerance of the kp cross-check
!   defaults: &breach_default の内容 / The default record
!   points: &breach_point の内容 / The point records
!   npoint: 検証を通り points に格納した件数 / The number of validated records stored in points
!   nmax: points の要素数 / The size of points
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine breach_read_points(nml_file, output_file, output_all, kp_tolerance, &
                              defaults, points, npoint, nmax, ios, message)
    character(len=*), intent(in) :: nml_file
    character(len=*), intent(out) :: output_file
    logical, intent(out) :: output_all
    real(8), intent(out) :: kp_tolerance
    type(breach_point_type), intent(out) :: defaults
    integer, intent(in) :: nmax
    type(breach_point_type), intent(out) :: points(nmax)
    integer, intent(out) :: npoint
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 装置番号
    integer :: unit

    ! namelist として読み込めたレコード数 (不採用も含む)
    integer :: nread
    ! ファイルを 1 行ずつ走査して数えた、&breach_point という綴りの出現回数
    integer :: nscan

    ! I/O メッセージを格納する文字列
    character(len=line_len) :: iomsg_text

    ! 変数を初期化します。
    output_file = output_file_default
    output_all = .false.
    kp_tolerance = kp_tolerance_default_km * km_to_m
    npoint = 0
    ios = 0
    message = ''

    ! 破堤諸元ファイルを開きます。
    open(newunit=unit, file=nml_file, status='old', action='read', &
         iostat=ios, iomsg=iomsg_text)
    if (ios /= 0) then
        message = trim(iomsg_text)
        return
    endif

    ! &breach_control を読み込みます。
    call read_control_group(unit, output_file, output_all, kp_tolerance, ios, message)
    if (ios /= 0) then
        close(unit)
        return
    endif

    ! &breach_default と &breach_point を、この順番で読み込みます。
    call read_point_groups(unit, defaults, points, npoint, nmax, nread, ios, message)
    if (ios /= 0) then
        close(unit)
        return
    endif

    ! ファイルを 1 行ずつ走査し、&breach_point の出現回数 (nscan) を数えます。
    ! 出現回数と、namelist として読み込めた件数 (nread) が一致しない場合は、
    ! エラー (breach_err_record_count) とします。
    ! NOTE: 次の場合は、namelist の読み込みでエラーにならないまま、一部の
    !       &breach_point が読み込まれません。件数の比較は、これを検出するためのものです。
    !       - &breach_point が &breach_default より前に記述されている場合
    !         (gfortran、ifx とも、読み飛ばされます)
    !       - 最後の &breach_point に閉じの / がない場合 (gfortran)
    !       - 途中の &breach_point に閉じの / がない場合 (ifx。そのグループは次の
    !         &breach_point の手前までの内容で読み込まれ、次のグループは読み飛ばされます)
    call count_point_groups(unit, nscan)
    if (nscan /= nread) then
        ios = breach_err_record_count
        call append_message(message, '&breach_point の記述が ' // trim(int_text(nscan)) // &
                            ' 個ありますが、namelist として読み込めたのは ' // &
                            trim(int_text(nread)) // ' 個でした。閉じの / がない &breach_point ' // &
                            'がないか、&breach_point が &breach_default より前に記述されて' // &
                            'いないかを確認してください。')
    endif

    close(unit)

end subroutine breach_read_points

!-------------------------------------------------------------------------------
! 指定の namelist ファイルから &breach_control グループを読み込みます。
! ファイルの読み込み位置が先頭であることを仮定しています。
!   unit: 対象のファイルを開いている装置番号 / The opened unit
!   out_file: 破堤時系列の出力先 / Path of the breach time series output
!   out_all: 未破堤の地点も出力する場合は .true.、そうでなければ .false. /
!            Whether to write points not yet breaching
!   kp_tol: KP 照合の許容誤差 (m) / Tolerance of the kp cross-check
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断 / Diagnostics
!-------------------------------------------------------------------------------
subroutine read_control_group(unit, out_file, out_all, kp_tol, ios, message)
    integer, intent(in) :: unit
    character(len=*), intent(inout) :: out_file
    logical, intent(inout) :: out_all
    real(8), intent(inout) :: kp_tol
    integer, intent(out) :: ios
    character(len=*), intent(inout) :: message

    ! namelist の項目名は変数名がそのまま使われるため、ファイル上の綴りと
    ! 同じ名前の局所変数を宣言します。
    ! 破堤時系列の出力先 (namelist の output_file に対応)
    character(len=path_len) :: output_file
    ! 未破堤の地点も出力する場合は .true.、そうでなければ .false.
    logical :: output_all
    ! KP 照合の許容誤差 (km 単位)
    real(8) :: kp_tolerance
    ! I/O メッセージ
    character(len=line_len) :: iomsg_text
    namelist /breach_control/ output_file, output_all, kp_tolerance

    ! 未指定の項目は読み込み前の値のまま残るので、既定値を入れてから読み込みます。
    output_file = output_file_default
    output_all = .false.
    kp_tolerance = kp_tolerance_default_km

    ! &breach_control を読み込みます。
    read(unit, nml=breach_control, iostat=ios, iomsg=iomsg_text)
    if (ios /= 0) then
        call append_message(message, '必須グループ &breach_control が見つからないか、namelist として' // &
                            '読み込めませんでした。グループ名や変数名の綴り、閉じの / の有無、' // &
                            '&breach_control が諸元ファイルの最初のグループになっているかを' // &
                            '確認してください。詳細: ' // trim(iomsg_text))
        ios = breach_err_missing_group
        return
    endif

    ! 読み込んだ値を返します。
    out_file = trim(output_file)
    out_all = output_all

    ! 許容誤差は km で記述されているため、m へ換算します。
    kp_tol = kp_tolerance * km_to_m

end subroutine read_control_group

!-------------------------------------------------------------------------------
! 指定の namelist ファイルから、&breach_default と &breach_point を読み込みます。
! &breach_control グループを読み込んだ直後に、呼び出されることを仮定しています。
!   unit: 対象のファイルを開いている装置番号 / The opened unit
!   defaults: &breach_default の内容 / The default record
!   points: &breach_point の内容 / The point records
!   npoint: 検証を通り points に格納した件数 (nread 以下) / The number of validated records stored in points
!   nmax: points の要素数 / The size of points
!   nread: namelist として読み込めたレコード数 (不採用レコードを含みます)。
!          npoint 以上の値である必要があります。
!          / The number of records successfully parsed as namelist groups, including rejected ones
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断 / Diagnostics
!-------------------------------------------------------------------------------
subroutine read_point_groups(unit, defaults, points, npoint, nmax, nread, ios, message)
    integer, intent(in) :: unit
    type(breach_point_type), intent(out) :: defaults
    integer, intent(in) :: nmax
    type(breach_point_type), intent(out) :: points(nmax)
    integer, intent(out) :: npoint
    integer, intent(out) :: nread
    integer, intent(out) :: ios
    character(len=*), intent(inout) :: message

    ! namelist の項目名は変数名がそのまま使われるため、ファイル上の綴りと
    ! 同じ名前の局所変数を宣言します。
    integer :: idan, side
    real(8) :: kp, h_offset, h_trigger, delay, duration
    real(8) :: channel_width, z_hwbed, width_final
    character(len=breach_mode_len) :: trigger_mode
    ! I/O メッセージ
    character(len=line_len) :: iomsg_text
    ! trigger_mode を正規化した値
    character(len=breach_mode_len) :: mode
    ! 検査と単位換算を行う前のレコード
    type(breach_point_type) :: raw
    ! raw を採用する場合は .true.、そうでなければ .false.
    logical :: accepted

    ! ネームリストから読み込む変数を定義します。
    namelist /breach_default/ trigger_mode, h_offset, h_trigger, delay, duration, &
                              channel_width, z_hwbed, width_final
    namelist /breach_point/ idan, side, kp, trigger_mode, h_offset, h_trigger, delay, &
                            duration, channel_width, z_hwbed, width_final

    npoint = 0
    nread = 0
    ios = 0

    ! &breach_default の値を未設定値で埋めます。
    idan = breach_unset_int
    side = breach_unset_int
    kp = breach_unset
    trigger_mode = ''
    h_offset = breach_unset
    h_trigger = breach_unset
    delay = breach_unset
    duration = breach_unset
    channel_width = breach_unset
    z_hwbed = breach_unset
    width_final = breach_unset

    ! &breach_default を読み込みます。このグループは必須です。
    read(unit, nml=breach_default, iostat=ios, iomsg=iomsg_text)
    if (ios /= 0) then
        call append_message(message, '必須グループ &breach_default が見つからないか、namelist として' // &
                            '読み込めませんでした。グループ名や変数名の綴り、閉じの / の有無、' // &
                            '&breach_control の直後に &breach_default が続いているかを' // &
                            '確認してください。詳細: ' // trim(iomsg_text))
        ios = breach_err_missing_group
        return
    endif

    ! &breach_default の trigger_mode を確かめます。未指定の場合は 'none' とします。
    mode = breach_normalize_mode(trigger_mode)
    if (len_trim(mode) == 0) mode = breach_mode_none
    if (.not. is_valid_mode(mode)) then
        ios = breach_err_bad_mode
        call append_message(message, '&breach_default の trigger_mode が不正です: ' // &
                            trim(trigger_mode))
        return
    endif

    ! &breach_default で指定されなかった項目の値を既定値に設定します。
    defaults = breach_point_type()
    defaults%trigger_mode = mode
    defaults%h_offset = resolve_real(h_offset, 0.0d0)
    defaults%config%h_trigger = resolve_real(h_trigger, huge(1.0d0))
    defaults%config%delay = resolve_real(delay, 0.0d0)
    defaults%config%duration = resolve_real(duration, breach_duration_default)
    defaults%config%width_final = width_final
    defaults%config%z_bed = breach_unset
    defaults%channel_width = channel_width
    defaults%z_hwbed = z_hwbed

    ! &breach_point を EOF まで繰り返し読み込みます。
    do
        ! 指定されなかった変数は前のレコードの値のままになるため、
        ! 1 グループ読み込むごとに、全ての変数を未設定値にリセットします。
        idan = breach_unset_int
        side = breach_unset_int
        kp = breach_unset
        trigger_mode = ''
        h_offset = breach_unset
        h_trigger = breach_unset
        delay = breach_unset
        duration = breach_unset
        channel_width = breach_unset
        z_hwbed = breach_unset
        width_final = breach_unset

        read(unit, nml=breach_point, iostat=ios, iomsg=iomsg_text)
        if (ios < 0) then
            ! レコードの終わりです。
            ! 正常に終了したかは、後続の件数の突き合わせをもとに判定します。
            ios = 0
            exit
        elseif (ios > 0) then
            call append_message(message, '&breach_point の ' // trim(int_text(nread + 1)) // &
                                ' 件目で構文エラーです: ' // trim(iomsg_text))
            return
        endif
        nread = nread + 1

        ! 読み込んだ値を、バリデーションと単位換算のために breach_point_type 型に格納します。
        ! kp は km のまま、trigger_mode は未正規化のままとします (breach_finalize_point にて行います)。
        raw%idan = idan
        raw%side = side
        raw%kp = kp
        raw%trigger_mode = trigger_mode
        raw%h_offset = h_offset
        raw%config%h_trigger = h_trigger
        raw%config%delay = delay
        raw%config%duration = duration
        raw%config%width_final = width_final
        raw%config%z_bed = breach_unset
        raw%channel_width = channel_width
        raw%z_hwbed = z_hwbed

        ! バリデーションを行い、不正なレコードは採用しません。
        call breach_check_point(raw, nread, accepted, message)
        if (.not. accepted) cycle

        ! 単位換算と正規化を行ったレコードを points に格納します。
        if (npoint >= nmax) then
            ios = breach_err_too_many
            call append_message(message, '&breach_point の件数が上限 ' // &
                                trim(int_text(nmax)) // ' 件を超えています')
            return
        endif
        npoint = npoint + 1
        points(npoint) = breach_finalize_point(raw)
    enddo

end subroutine read_point_groups

!-------------------------------------------------------------------------------
! 指定の &breach_point レコードのバリデーションを行います。
! 不正なレコードの場合は、理由を message に記録します。
!   raw: 単位換算と正規化を行う前のレコード / The record before unit conversion and normalization
!   index: &breach_point の何件目か (診断メッセージ用) / The 1-based record index, for the message
!   accepted: 採用する場合は .true.、そうでなければ .false. / Whether to accept
!             the record
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine breach_check_point(raw, index, accepted, message)
    type(breach_point_type), intent(in) :: raw
    integer, intent(in) :: index
    logical, intent(out) :: accepted
    character(len=*), intent(inout) :: message

    ! 正規化した trigger_mode
    character(len=breach_mode_len) :: mode
    ! 警告メッセージのラベル
    character(len=line_len) :: label

    accepted = .false.
    label = '&breach_point の ' // trim(int_text(index)) // ' 件目'
    mode = breach_normalize_mode(raw%trigger_mode)

    ! 断面番号 idan が指定されていて、正の値であることを確かめます。
    if (raw%idan == breach_unset_int .or. raw%idan <= 0) then
        call append_message(message, trim(label) // ' は idan が不正であるため採用しません')
        return
    endif

    ! 岸 side が左岸か右岸であることを確かめます。
    if (raw%side /= left_bank .and. raw%side /= right_bank) then
        call append_message(message, trim(label) // ' は side が 1 でも 2 でもないので採用しません')
        return
    endif

    ! trigger_mode が指定されている場合は、受け付ける値であることを確かめます。
    if (len_trim(raw%trigger_mode) /= 0 .and. .not. is_valid_mode(mode)) then
        call append_message(message, trim(label) // ' は trigger_mode が不正なので採用しません: ' // &
                            trim(raw%trigger_mode))
        return
    endif

    ! duration が指定されている場合は、負でないことを確かめます。
    if (raw%config%duration /= breach_unset .and. raw%config%duration < 0.0d0) then
        call append_message(message, trim(label) // ' は duration が負なので採用しません')
        return
    endif

    ! h_trigger 未指定の場合は、既定値を用いて処理を継続することが可能なので、
    ! 不正レコード (accepted = .false.) としては扱いません。
    ! ユーザーに h_trigger 未指定を通知するためのメッセージは作成します。
    if (mode == breach_mode_elev .and. raw%config%h_trigger == breach_unset) then
        call append_message(message, trim(label) // ' は trigger_mode=elev ですが h_trigger がありません')
    endif

    accepted = .true.

end subroutine breach_check_point

!-------------------------------------------------------------------------------
! 採用したレコードに、KP の単位換算 (km から m) と trigger_mode の正規化を行います。
! 未指定の項目は未設定値のままとします。
!   raw: 変換前のレコード / The record before unit conversion and normalization
!-------------------------------------------------------------------------------
pure function breach_finalize_point(raw) result(point)
    type(breach_point_type), intent(in) :: raw
    ! kp の単位換算と trigger_mode の正規化を行ったオブジェクト
    type(breach_point_type) :: point

    point = raw

    ! KP の単位を m に変換します。
    if (raw%kp /= breach_unset) then
        point%kp = raw%kp * km_to_m
    endif

    ! 破堤条件の文字列を正規化します。
    point%trigger_mode = breach_normalize_mode(raw%trigger_mode)

end function breach_finalize_point

!-------------------------------------------------------------------------------
! ファイルを 1 行ずつ走査し、&breach_point の出現回数を数えます。
!   unit: 対象のファイルを開いている装置番号 / The opened unit
!   nscan: 出現回数 / The number of occurrences
!-------------------------------------------------------------------------------
subroutine count_point_groups(unit, nscan)
    integer, intent(in) :: unit
    integer, intent(out) :: nscan

    ! read 文の iostat
    integer :: ios_read
    ! '&breach_point' の文字列長
    integer :: key_len
    ! 読み込んだ行を格納する文字列
    character(len=line_len) :: line
    ! line を正規化した文字列を格納する変数
    character(len=line_len) :: body

    nscan = 0
    key_len = len(point_group_key)

    ! ファイルの先頭に戻り、1 行ずつ調べます。
    rewind(unit)
    do
        ! 1 行読み込みます。
        read(unit, '(a)', iostat=ios_read) line
        if (ios_read /= 0) exit
        body = adjustl(to_lower(line))

        ! &breach_point に一致する文字列でなければ飛ばします。
        ! body は固定長 (line_len) の文字列なので、len(body) は常に line_len です。
        ! 実際の内容の長さを得るため len_trim を使います。
        if (len_trim(body) < key_len) cycle
        if (body(1:key_len) /= point_group_key) cycle

        ! 上記の判定では、&breach_pointer のような別名のグループがあっても
        ! "&breach_point" の前方一致としてヒットしてしまいます。
        ! このような別名を数えないように、一致した直後の 1 文字が名前に使える文字
        ! (英数字、アンダースコア) であれば数えません。
        if (len_trim(body) > key_len) then
            if (is_name_char(body(key_len+1:key_len+1))) cycle
        endif
        nscan = nscan + 1
    enddo

end subroutine count_point_groups

!-------------------------------------------------------------------------------
! 指定の文字列を trigger_mode として受け付ける文字列と比較できるように正規化します。
!   mode: 整える前の文字列 / The raw string
!-------------------------------------------------------------------------------
pure function breach_normalize_mode(mode) result(normalized)
    character(len=*), intent(in) :: mode
    ! 正規化した文字列
    character(len=breach_mode_len) :: normalized

    normalized = to_lower(trim(adjustl(mode)))

end function breach_normalize_mode

!-------------------------------------------------------------------------------
! trigger_mode が受け付ける文字列のいずれかであれば .true. を返し、
! そうでなければ .false. を返します。
!   mode: 小文字に畳んだ文字列 / The normalized string
!-------------------------------------------------------------------------------
pure function is_valid_mode(mode) result(is_valid)
    character(len=*), intent(in) :: mode
    ! trigger_mode が受け付ける値であれば .true.、そうでなければ .false.
    logical :: is_valid

    is_valid = (trim(mode) == breach_mode_none) .or. &
               (trim(mode) == breach_mode_crown) .or. &
               (trim(mode) == breach_mode_elev)

end function is_valid_mode

!-------------------------------------------------------------------------------
! 未設定値であれば既定値を、そうでなければ読み込んだ値を返します。
!   value: 読み込んだ値 / The value read
!   default_value: 既定値 / The default value
!-------------------------------------------------------------------------------
pure function resolve_real(value, default_value) result(resolved)
    real(8), intent(in) :: value
    real(8), intent(in) :: default_value
    ! 既定値または読み込んだ値
    real(8) :: resolved

    if (value == breach_unset) then
        resolved = default_value
    else
        resolved = value
    endif

end function resolve_real

!-------------------------------------------------------------------------------
! 指定の文字が、グループの名前を構成する文字であれば .true.、
! そうでなければ .false. を返します。
!   ch: 判定する 1 文字 / The character to test
!-------------------------------------------------------------------------------
pure function is_name_char(ch) result(is_name)
    character, intent(in) :: ch
    ! グループの名前を構成する文字であれば .true.、そうでなければ .false.
    logical :: is_name

    is_name = (ch >= 'a' .and. ch <= 'z') .or. (ch >= 'A' .and. ch <= 'Z') .or. &
              (ch >= '0' .and. ch <= '9') .or. (ch == '_')

end function is_name_char

!-------------------------------------------------------------------------------
! 整数を左詰めの文字列にします。
!   value: 整数 / The integer value
!-------------------------------------------------------------------------------
pure function int_text(value) result(text)
    integer, intent(in) :: value
    ! 左詰めにした文字列を格納する変数
    character(len=12) :: text

    write(text, '(i0)') value

end function int_text

!-------------------------------------------------------------------------------
! 診断メッセージを message に追加します。
! 追加する診断メッセージが message に収まらない場合は何もしません。
!   message: メッセージを格納する文字列 / The message buffer
!   text: 追加するメッセージ / The text to append
!-------------------------------------------------------------------------------
subroutine append_message(message, text)
    character(len=*), intent(inout) :: message
    ! 追加するメッセージ
    character(len=*), intent(in) :: text

    ! メッセージの区切り '; ' の長さ
    integer, parameter :: len_delimiter = 2
    ! 現在のメッセージの長さ
    integer :: used

    ! メッセージの長さを取得します。
    used = len_trim(message)

    if (used == 0) then
        ! メッセージが空であれば、そのまま格納します。
        message = text
    elseif (used + len_delimiter + len_trim(text) <= len(message)) then
        ! 新規メッセージを格納する余裕があれば、メッセージに追加します。
        message = message(1:used) // '; ' // trim(text)
    endif

end subroutine append_message

end module d1riv_breach_read
