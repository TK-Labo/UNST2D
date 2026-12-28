! A module to read the restart settings.

!-------------------------------------------------------------------------------
! リスタート機能の設定を読み込むモジュールです。
!
! 主制御ファイル cntl.dat の末尾に置く RESTART= ブロックと、その次の行に記述された
! 諸元ファイル (namelist) を読み込みます。cntl.dat の既存の項目は行の位置で
! 読み込まれるため、RESTART= ブロックは、既存の項目の後 (ファイルの末尾) に追記して
! ください。
!
! cntl.dat の記述例は以下の通りです。
!   RESTART=         1         ! 0: 通常実行  1: リスタート機能を使用
!   restart.nml
!
! 諸元ファイル (restart.nml) の記述例は以下の通りです。
!   &restart_control
!       save_enabled      = .true.
!       save_interval     = 1800.0
!       save_dir          = 'restart'
!       save_keep_history = .true.
!       load_enabled      = .false.
!       load_path         = ''
!       output_dir        = ''
!       copy_history      = .true.
!   /
!-------------------------------------------------------------------------------

module unst_restart_read
    use unst_string_util, only : to_lower, strip_comment
    use string_length_mod, only : path_len
    implicit none
    private

    public :: restart_config_type
    public :: restart_err_bad_control, restart_err_bad_settings
    public :: restart_read_control, restart_read_config

    ! エラー コードです。
    ! NOTE: 処理系が返す iostat の値とは離れた 200 番台を割り当てています。
    ! 制御ファイルの RESTART= ブロック (RESTART= の行と、それに続く諸元ファイルの
    ! パスの行) の記述が不正であることを表します。RESTART= の値が整数でない場合と、
    ! RESTART= 1 なのに諸元ファイルのパスの行がない場合が該当します。
    integer, parameter :: restart_err_bad_control = 201
    ! 諸元ファイルの内容が不正であることを表します。
    integer, parameter :: restart_err_bad_settings = 202

    ! 制御ファイルや諸元ファイルの 1 行を格納する文字列の長さです。
    ! NOTE: パスを記述した行も収まるように、パスの長さに合わせます。
    integer, parameter :: line_len = path_len

    ! 制御ファイルで、リスタート機能を使うかどうかを指定する行のキーワードです。
    ! 小文字で保持します。
    character(len=*), parameter :: restart_key = 'restart='

!-------------------------------------------------------------------------------
! リスタート機能の設定を表す派生型です。 / The restart settings
!   save_enabled: チェックポイントを保存する場合は .true.、そうでなければ .false. /
!                 Whether to save checkpoints
!   save_interval: 保存の間隔。計算時刻 (s) で指定します。 / Save interval in
!                  simulated seconds
!   save_dir: チェックポイントの保存先ディレクトリ / Directory of the checkpoints
!   save_keep_history: .true. ならチェックポイントごとに別ファイルとします。.false. なら
!                      1 つのファイルを上書きします。 / Whether to keep every checkpoint
!   load_enabled: チェックポイントを読み込んで再開する場合は .true.、そうでなければ
!                 .false. / Whether to resume from a checkpoint
!   load_path: 読み込むチェックポイントのパス / Path of the checkpoint to load
!   output_dir: 空なら元の出力ファイルへ追記して継続します (追記継続モード)。指定が
!               あれば、そのディレクトリに出力します (新規ディレクトリ モード)。
!               / Output directory. Blank means continuing in place.
!   copy_history: 新規ディレクトリ モードで、再開時刻までの出力を新規ディレクトリへ
!                 複製する場合は .true.、そうでなければ .false. / Whether to copy
!                 the output up to the restart time
!-------------------------------------------------------------------------------
type :: restart_config_type
    logical :: save_enabled = .false.
    real(8) :: save_interval = 0.0d0
    character(len=path_len) :: save_dir = 'restart'
    logical :: save_keep_history = .true.
    logical :: load_enabled = .false.
    character(len=path_len) :: load_path = ''
    character(len=path_len) :: output_dir = ''
    logical :: copy_history = .true.
end type restart_config_type

contains

!-------------------------------------------------------------------------------
! 主制御ファイルの RESTART= ブロックを読み込みます。
! RESTART= 行がないファイルは「リスタート機能を使わない」として正常復帰します。
!   cntl_file: 主制御ファイルのパス / Path to the main control file
!   enabled: リスタート機能を使う場合は .true.、そうでなければ .false. / Whether
!            the restart feature is enabled
!   nml_file: 諸元ファイルのパス / Path to the restart settings file
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 警告またはエラー メッセージ / Diagnostics
!-------------------------------------------------------------------------------
subroutine restart_read_control(cntl_file, enabled, nml_file, ios, message)
    character(len=*), intent(in) :: cntl_file
    logical, intent(out) :: enabled
    character(len=*), intent(out) :: nml_file
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 装置番号
    integer :: unit
    ! read/open の iostat
    integer :: ios_read
    ! RESTART= の値
    integer :: restart_value
    ! RESTART= 行が見つかった場合は .true.、そうでなければ .false.
    logical :: found
    ! 読み込んだ 1 行
    character(len=line_len) :: line
    ! コメントを除き前処理した行の内容
    character(len=line_len) :: body

    enabled = .false.
    nml_file = ''
    ios = 0
    message = ''

    ! 主制御ファイルを開きます。開けない場合は、リスタート機能を使わない設定で
    ! 正常復帰します。
    open(newunit=unit, file=cntl_file, status='old', action='read', &
         iostat=ios_read)
    if (ios_read /= 0) return

    ! RESTART= で始まる行を探します。
    found = .false.
    do
        read(unit, '(a)', iostat=ios_read) line

        ! エラーもしくはファイル末尾まで読み込んだら、読み込みを終了します。
        if (ios_read /= 0) exit

        ! コメントを除いて小文字にそろえ、RESTART= から始まらない行は飛ばします。
        body = adjustl(to_lower(strip_comment(line)))
        if (len_trim(body) < len(restart_key)) cycle
        if (body(1:len(restart_key)) /= restart_key) cycle

        found = .true.
        exit
    enddo

    ! RESTART= 行のない制御ファイルであれば、リスタート機能を使いません。
    if (.not. found) then
        close(unit)
        return
    endif

    ! = の後ろを整数として読み込みます。
    read(body(len(restart_key)+1:), *, iostat=ios_read) restart_value
    if (ios_read /= 0) then
        ios = restart_err_bad_control
        message = 'RESTART= の値を整数として読み込めません: ' // trim(adjustl(line))
        close(unit)
        return
    endif
    enabled = (restart_value == 1)

    ! 次の非空行を諸元ファイルのパスとします。
    do
        read(unit, '(a)', iostat=ios_read) line
        if (ios_read /= 0) exit

        ! 諸元ファイルのパスを取得します。空行は飛ばします。
        body = adjustl(strip_comment(line))
        if (len_trim(body) == 0) cycle

        nml_file = trim(body)
        exit
    enddo
    close(unit)

    ! リスタート機能を使うのにパスがない場合はエラーとします。
    if (enabled .and. len_trim(nml_file) == 0) then
        ios = restart_err_bad_control
        message = 'RESTART= 1 ですがリスタート諸元ファイルのパスがありません'
    endif

end subroutine restart_read_control

!-------------------------------------------------------------------------------
! リスタート諸元ファイル (namelist) の &restart_control グループを読み込み、値を
! 検証します。
!   nml_file: 諸元ファイルのパス / Path to the restart settings file
!   config: 読み込んだ設定。未指定の項目は既定値になります。 / The restart settings
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine restart_read_config(nml_file, config, ios, message)
    character(len=*), intent(in) :: nml_file
    type(restart_config_type), intent(out) :: config
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 装置番号
    integer :: unit
    ! I/O メッセージを格納する文字列
    character(len=line_len) :: iomsg_text

    ! namelist の項目名は変数名がそのまま使われるため、ファイル上の綴りと
    ! 同じ名前の局所変数を宣言します。
    logical :: save_enabled
    real(8) :: save_interval
    character(len=path_len) :: save_dir
    logical :: save_keep_history
    logical :: load_enabled
    character(len=path_len) :: load_path
    character(len=path_len) :: output_dir
    logical :: copy_history
    namelist /restart_control/ save_enabled, save_interval, save_dir, &
        save_keep_history, load_enabled, load_path, output_dir, copy_history

    ios = 0
    message = ''

    ! 未指定の項目は読み込み前の値のまま残るので、既定値を入れてから読み込みます。
    config = restart_config_type()
    save_enabled = config%save_enabled
    save_interval = config%save_interval
    save_dir = config%save_dir
    save_keep_history = config%save_keep_history
    load_enabled = config%load_enabled
    load_path = config%load_path
    output_dir = config%output_dir
    copy_history = config%copy_history

    ! 諸元ファイルを開きます。
    open(newunit=unit, file=nml_file, status='old', action='read', &
         iostat=ios, iomsg=iomsg_text)
    if (ios /= 0) then
        message = trim(iomsg_text)
        return
    endif

    ! &restart_control を読み込みます。
    read(unit, nml=restart_control, iostat=ios, iomsg=iomsg_text)
    close(unit)
    if (ios /= 0) then
        message = '&restart_control が見つからないか、namelist として読み込めませんでした。' // &
                  'グループ名や変数名の綴り、閉じの / の有無を確認してください。詳細: ' // &
                  trim(iomsg_text)
        return
    endif

    ! 読み込んだ値を設定に格納し、組み合わせを検証します。
    config%save_enabled = save_enabled
    config%save_interval = save_interval
    config%save_dir = save_dir
    config%save_keep_history = save_keep_history
    config%load_enabled = load_enabled
    config%load_path = load_path
    config%output_dir = output_dir
    config%copy_history = copy_history

    call validate_config(config, ios, message)

end subroutine restart_read_config

!-------------------------------------------------------------------------------
! 読み込んだ設定の組み合わせが不正でないかを検証します。
!   config: 検証する設定 / The restart settings to validate
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine validate_config(config, ios, message)
    type(restart_config_type), intent(in) :: config
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ios = 0
    message = ''

    ! 保存の時間間隔が正でない場合は、エラーとします。
    if (config%save_enabled .and. config%save_interval <= 0.0d0) then
        ios = restart_err_bad_settings
        message = 'save_enabled = .true. の場合、save_interval は正の値 (s) を指定してください'
        return
    endif

    ! 保存先のディレクトリが指定されていない場合は、エラーとします。
    if (config%save_enabled .and. len_trim(config%save_dir) == 0) then
        ios = restart_err_bad_settings
        message = 'save_enabled = .true. の場合、save_dir を指定してください'
        return
    endif

    ! 読み込むチェックポイント ファイルのパスが指定されていない場合は、エラーとします。
    if (config%load_enabled .and. len_trim(config%load_path) == 0) then
        ios = restart_err_bad_settings
        message = 'load_enabled = .true. の場合、load_path を指定してください'
        return
    endif

end subroutine validate_config

end module unst_restart_read
