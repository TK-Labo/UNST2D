! A module that saves and restores the calculation state for the restart feature.

!-------------------------------------------------------------------------------
! リスタート機能のうち、計算状態 (物理状態) の保存と読み込みを担うモジュールです。
!
! 時間積分の途中の計算状態を、チェックポイント ファイルとして保存します。別のプロセスで
! このファイルを読み込むと、保存した時刻から計算を再開できます。
!
! チェックポイントに含めるもの:
!   時刻と時間刻みの制御量、2D のメッシュとリンクの状態、浸透と診断の累積量、
!   田んぼと排水の遅延バッファ、1D 河道の状態、破堤の進行状態。
!
! チェックポイントに含めないもの:
!   格子や断面などの静的な入力データ (起動時に入力ファイルから再現します)。
!   時間積分の各ステップの先頭で、他の量から再計算される作業用の量 (um_n, q_n_1d など)。
!
! ファイル形式:
!   unformatted stream の 1 ファイルです。先頭に、識別文字列 'UNSTCKPT'、版番号、
!   保存時刻と、入力データとの照合に使う値 (以下、照合値) を書き出します。照合値は、
!   配列の大きさ (メッシュ数、リンク数、節点数、断面数) と、機能の有無を表すフラグ
!   (d1riv、paddydam、drainarea と、破堤計算の有無) です。続いて各項目を
!   「名前 (16 文字)、大きさ、値」の順に書き出し、末尾にフッター 'UNSTCKPT_END' を
!   書き出します。読み込み時は、照合値と、各項目の名前と大きさを現在の入力と照合し、
!   一致しない場合は呼び出し元に異常を知らせます。
!   同一の処理系と同一の環境で保存したファイルを読み込むことを前提としています。
!
! 追加の状態:
!   UNST の外にある状態 (結合する他のモデルの状態など) も、同じチェックポイントに
!   含められます。保存と読み込みの手続きに、restart_extra_transfer の形の手続きを
!   extra 引数として渡してください。この手続きは、UNST の各項目の後、フッターの前で
!   呼ばれます。手続きの中では、公開している io_* 手続きで各項目を書き出し、
!   読み込んでください。
!-------------------------------------------------------------------------------

module unst_restart
    use unst_globals_mod
    use d1riv_globals_mod
    use d1riv_breach_kernel, only : breach_state_type
    use d1riv_breach, only : breach_is_enabled, breach_get_state, breach_set_state
    use river_bank_mod, only : nbank
    use unst_restart_read, only : restart_config_type, restart_read_control, &
        restart_read_config
    use unst_restart_write, only : restart_write_set, restart_write_active
    use unst_file_util, only : make_directory
    use string_length_mod, only : path_len, message_len
    implicit none
    private

    public :: restart_err_bad_file
    public :: restart_initialize, restart_is_loading, restart_verify, restart_load
    public :: restart_save_if_due, restart_save, restart_load_file, restart_peek_time
    public :: restart_reset, restart_resume_time
    public :: restart_extra_transfer
    public :: io_real, io_int, io_logical, io_real_1d, io_real_2d, io_int_1d, io_int_2d

    ! エラー コードです。
    ! チェックポイント ファイルが壊れている、または現在の入力と整合しないことを表します。
    integer, parameter :: restart_err_bad_file = 203

    ! 識別文字列とフッターです。
    ! NOTE: フッターは、項目名と同じく tag_len 文字になるように空白を詰めて書き出します。
    character(len=*), parameter :: magic = 'UNSTCKPT'
    character(len=*), parameter :: footer_tag = 'UNSTCKPT_END'
    ! ファイル形式の版番号です。
    integer, parameter :: format_version = 1
    ! 項目名の長さです。
    integer, parameter :: tag_len = 16
    ! ヘッダーに書き出す照合値の個数です。
    integer, parameter :: header_count = 8

    ! 読み込みか書き出しかを表す値です。transfer_* 手続き群の mode 引数に渡します。
    ! 読み込みモードを表します。
    integer, parameter :: mode_read = 0
    ! 書き出しモードを表します。
    integer, parameter :: mode_write = 1

    ! リスタート機能の設定オブジェクト
    type(restart_config_type) :: cfg
    ! リスタート機能を使う場合は .true.、そうでなければ .false.
    logical :: enabled = .false.
    ! チェックポイントから再開する場合は .true.、そうでなければ .false.
    logical :: loading = .false.
    ! 次にチェックポイントを保存する計算時刻 (s)
    real(8) :: next_checkpoint_t = 0.0d0
    ! 再開時刻 (s)。チェックポイントから再開しない場合は 0
    real(8) :: resume_time = 0.0d0
    ! 保存先ディレクトリを作成済みの場合は .true.、そうでなければ .false.
    logical :: save_dir_made = .false.

    ! 読み込みと書き出しの状態です。一度 0 以外になると、以降はチェックポイントの
    ! 読み込みと書き出しを行いません。
    integer :: io_status = 0
    ! 読み込みまたは書き出しに失敗した理由を格納する文字列変数です。
    character(len=message_len) :: io_message = ''

    !---------------------------------------------------------------------------
    ! UNST の外にある状態を、チェックポイントに書き出す、または読み込む手続きの
    ! 形です。
    !   unit: 装置番号 / The unit
    !   mode: io_* 手続きに渡す、書き出しまたは読み込みのフラグ /
    !         The flag for writing or reading, passed to the io_* procedures
    !---------------------------------------------------------------------------
    abstract interface
        subroutine restart_extra_transfer(unit, mode)
            integer, intent(in) :: unit
            integer, intent(in) :: mode
        end subroutine restart_extra_transfer
    end interface

contains

!-------------------------------------------------------------------------------
! リスタート機能を初期化します。主制御ファイルの RESTART= ブロックと諸元ファイルを
! 読み込み、チェックポイントから再開する場合は、保存時刻を取得して出力ファイルの
! 開き方を設定します。unst_rdat を呼び出した後、出力ファイルを開く前に呼んでください。
! 失敗した場合は ios を 0 以外にして返します。
!   cntl_file: 主制御ファイルのパス / Path to the main control file
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine restart_initialize(cntl_file, ios, message)
    character(len=*), intent(in) :: cntl_file
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! リスタート機能を使う場合は .true.、そうでなければ .false. (制御ファイルの RESTART= の値)
    logical :: use_restart
    ! 諸元ファイルのパス
    character(len=path_len) :: nml_file
    ! 再開時刻 (s)
    real(8) :: t_start

    ! モジュールの状態を初期値に戻します。
    ios = 0
    message = ''
    enabled = .false.
    loading = .false.
    io_status = 0
    save_dir_made = .false.
    resume_time = 0.0d0
    cfg = restart_config_type()

    ! 主制御ファイルを読み込み、リスタート諸元ファイルのパスを取得します。
    call restart_read_control(cntl_file, use_restart, nml_file, ios, message)
    if (ios /= 0) then
        message = 'failed to read the restart control block: ' // trim(message)
        return
    endif

    ! リスタート機能を使わない場合は処理を終了します。
    if (.not. use_restart) return

    ! リスタート機能の設定を読み込みます。
    call restart_read_config(nml_file, cfg, ios, message)
    if (ios /= 0) then
        message = 'failed to read the restart settings file "' // trim(nml_file) // &
                   '": ' // trim(message)
        return
    endif
    enabled = .true.

    t_start = 0.0d0
    if (cfg%load_enabled) then
        ! チェックポイントの保存時刻を取得します。
        call restart_peek_time(cfg%load_path, t_start, ios, message)
        if (ios /= 0) then
            message = 'failed to read the checkpoint "' // trim(cfg%load_path) // &
                       '": ' // trim(message)
            return
        endif
        loading = .true.
        resume_time = t_start

        ! 出力ファイルを、再開時刻までに切り詰めて追記するのか、新規ディレクトリへ
        ! 出力するのかを設定します。
        call restart_write_set(cfg%output_dir, cfg%copy_history, t_start)

        ! 再開の設定を標準出力に表示します。
        write(*, *)
        write(*, *) '== Restart =='
        write(*, '(a,a)') ' - Resume from : ', trim(cfg%load_path)
        write(*, '(a,f12.1,a)') ' - Restart time : ', t_start, ' (s)'
        if (len_trim(cfg%output_dir) == 0) then
            write(*, *) ' - Output mode  : continue the existing output files'
        else
            write(*, '(a,a)') ' - Output mode  : new directory ', trim(cfg%output_dir)
        endif
    endif

    ! 次にチェックポイントを保存する時刻を設定します。
    if (cfg%save_enabled) then
        next_checkpoint_t = t_start + cfg%save_interval
        write(*, '(a,f12.1,a,a)') ' - Checkpoint interval : ', cfg%save_interval, &
            ' (s), directory ', trim(cfg%save_dir)
    endif

end subroutine restart_initialize

!-------------------------------------------------------------------------------
! チェックポイントから再開する場合は .true.、そうでなければ .false. を返します。
!-------------------------------------------------------------------------------
function restart_is_loading() result(is_loading)
    ! チェックポイントから再開する場合は .true.、そうでなければ .false.
    logical :: is_loading

    is_loading = loading

end function restart_is_loading

!-------------------------------------------------------------------------------
! 再開時刻 (チェックポイントの保存時刻) を返します。チェックポイントから再開しない
! 場合は 0 を返します。
!-------------------------------------------------------------------------------
function restart_resume_time() result(t)
    ! 再開時刻 (s)
    real(8) :: t

    t = resume_time

end function restart_resume_time

! NOTE: 単体テストで、独立したシナリオを作るために使います。
!-------------------------------------------------------------------------------
! 設定した状態を初期値に戻します。
!-------------------------------------------------------------------------------
subroutine restart_reset()

    cfg = restart_config_type()
    enabled = .false.
    loading = .false.
    next_checkpoint_t = 0.0d0
    resume_time = 0.0d0
    save_dir_made = .false.
    io_status = 0
    io_message = ''

end subroutine restart_reset

!-------------------------------------------------------------------------------
! 読み込むチェックポイントが、現在の入力と整合しており、末尾まで揃っているかを
! 確認します。出力ファイルを開く前 (元の出力ファイルを切り詰める前) に呼んで
! ください。失敗した場合は ios を 0 以外にして返します。
! NOTE: 破堤の有無の照合は、破堤の初期化の後でないとできないため、restart_load で
!       行います。このサブルーチンでは、それ以外の照合値と、末尾のフッターを確認します。
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine restart_verify(ios, message)
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 装置番号
    integer :: unit
    ! ファイルの大きさ (バイト数)
    integer :: nbytes
    ! 読み込んだフッター
    character(len=tag_len) :: found
    ! 固定長にそろえたフッター
    character(len=tag_len) :: padded

    ios = 0
    message = ''
    if (.not. loading) return

    io_status = 0
    io_message = ''

    ! チェックポイント ファイルを開きます。
    open(newunit=unit, file=cfg%load_path, status='old', action='read', &
         form='unformatted', access='stream', iostat=ios, iomsg=message)
    if (ios /= 0) then
        message = 'failed to open the checkpoint "' // trim(cfg%load_path) // &
                   '": ' // trim(message)
        return
    endif

    ! ヘッダーを読み込み、破堤の有無以外の照合値を現在の入力と照合します。
    call transfer_header(unit, mode_read, skip_breach=.true.)

    ! 末尾のフッターが揃っているかを確認します。
    if (io_status == 0) then
        inquire(unit=unit, size=nbytes)
        padded = footer_tag
        if (nbytes < tag_len) then
            call record_error('ファイルが短すぎます')
        else
            read(unit, pos=nbytes - tag_len + 1, iostat=ios) found
            if (ios /= 0 .or. found /= padded) then
                call record_error('末尾のフッターがありません。チェックポイントの保存が途中で切れています')
            endif
        endif
    endif
    close(unit)

    ! 照合または確認に失敗した場合は、その理由を返します。
    if (io_status /= 0) then
        ios = io_status
        message = 'the checkpoint "' // trim(cfg%load_path) // '" cannot be used: ' // &
                   trim(io_message)
    endif

end subroutine restart_verify

!-------------------------------------------------------------------------------
! 設定したチェックポイント ファイルを読み込み、計算状態を復元します。
! 全ての初期化 (入力ファイルの読み込みを含む) の後に呼んでください。失敗した場合は
! ios を 0 以外にして返します。
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!   extra: UNST の外にある状態を読み込む手続き (省略可) / The procedure to read the
!          state outside UNST (optional)
!-------------------------------------------------------------------------------
subroutine restart_load(ios, message, extra)
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message
    procedure(restart_extra_transfer), optional :: extra

    ios = 0
    message = ''
    if (.not. loading) return

    ! チェックポイント ファイルを読み込み、計算状態を復元します。
    call restart_load_file(cfg%load_path, ios, message, extra)
    if (ios /= 0) then
        message = 'failed to restore the checkpoint "' // trim(cfg%load_path) // &
                   '": ' // trim(message)
        return
    endif

    write(*, '(a,f12.1,a)') ' UNST2D - restart: resumed at unsttime=', unsttime, ' (s)'

end subroutine restart_load

!-------------------------------------------------------------------------------
! 計算時刻が次の保存時刻に達していれば、チェックポイントを保存します。
! チェックポイントを保存する設定でなければ何もしません。保存の有無は
! 計算結果に影響しません。
!   t: 現在の計算時刻 (s) / The current simulation time
!   extra: UNST の外にある状態を書き出す手続き (省略可) / The procedure to write the
!          state outside UNST (optional)
!-------------------------------------------------------------------------------
subroutine restart_save_if_due(t, extra)
    real(8), intent(in) :: t
    procedure(restart_extra_transfer), optional :: extra

    ! 保存先のパス
    character(len=path_len) :: path
    ! 診断メッセージ
    character(len=message_len) :: message
    ! 書き出しのエラーコード
    integer :: ios

    ! 保存する設定でない場合と、保存時刻に達していない場合は何もしません。
    if (.not. enabled) return
    if (.not. cfg%save_enabled) return
    if (t < next_checkpoint_t) return

    ! 保存先のディレクトリを作成します (最初の 1 回のみ)。
    if (.not. save_dir_made) then
        call make_directory(cfg%save_dir)
        save_dir_made = .true.
    endif

    ! 保存先のパスを決めます。履歴を残す場合は保存時刻を含むファイル名とし、
    ! 残さない場合は常に同じファイル名で上書きします。
    if (cfg%save_keep_history) then
        write(path, '(a,a,i8.8,a)') trim(cfg%save_dir), '/ckpt_', nint(t), '.bin'
    else
        path = trim(cfg%save_dir) // '/ckpt_latest.bin'
    endif

    ! チェックポイントを保存し、結果を標準出力に表示します。
    ! NOTE: 保存に失敗しても計算は続けます。警告を表示するだけです。
    call restart_save(path, ios, message, extra)
    if (ios /= 0) then
        write(*, *) 'UNST2D - WARNING: failed to save the checkpoint "', trim(path), &
            '": ', trim(message)
    else
        write(*, '(a,f12.1,a,a)') ' UNST2D - restart: saved a checkpoint at unsttime=', t, &
            ' (s) : ', trim(path)
    endif

    ! 次の保存時刻を、保存時刻より後になるまで進めます。
    do while (next_checkpoint_t <= t)
        next_checkpoint_t = next_checkpoint_t + cfg%save_interval
    enddo

end subroutine restart_save_if_due

!-------------------------------------------------------------------------------
! 現在の計算状態を、チェックポイント ファイルへ書き出します。
!   path: 書き出すファイルのパス / Path of the checkpoint file
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!   extra: UNST の外にある状態を書き出す手続き (省略可) / The procedure to write the
!          state outside UNST (optional)
!-------------------------------------------------------------------------------
subroutine restart_save(path, ios, message, extra)
    character(len=*), intent(in) :: path
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message
    procedure(restart_extra_transfer), optional :: extra

    ! 装置番号
    integer :: unit

    message = ''
    io_status = 0
    io_message = ''

    ! チェックポイント ファイルを開きます。
    open(newunit=unit, file=path, status='replace', action='write', &
         form='unformatted', access='stream', iostat=ios, iomsg=message)
    if (ios /= 0) return

    ! ヘッダー、各項目、フッターの順に書き出します。
    call transfer_header(unit, mode_write)
    call transfer_state(unit, mode_write)
    if (present(extra)) then
        if (io_status == 0) call extra(unit, mode_write)
    endif
    call transfer_tag(unit, footer_tag, mode_write)
    close(unit)

    ! 書き出しの途中で失敗した場合は、その理由を返します。
    ios = io_status
    if (ios /= 0) message = io_message

end subroutine restart_save

!-------------------------------------------------------------------------------
! チェックポイント ファイルを読み込み、計算状態を復元します。
!   path: 読み込むファイルのパス / Path of the checkpoint file
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!   extra: UNST の外にある状態を読み込む手続き (省略可) / The procedure to read the
!          state outside UNST (optional)
!-------------------------------------------------------------------------------
subroutine restart_load_file(path, ios, message, extra)
    character(len=*), intent(in) :: path
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message
    procedure(restart_extra_transfer), optional :: extra

    ! 装置番号
    integer :: unit

    message = ''
    io_status = 0
    io_message = ''

    ! チェックポイント ファイルを開きます。
    open(newunit=unit, file=path, status='old', action='read', &
         form='unformatted', access='stream', iostat=ios, iomsg=message)
    if (ios /= 0) return

    ! ヘッダー、各項目、フッターの順に読み込み、照合しながら計算状態を復元します。
    call transfer_header(unit, mode_read)
    call transfer_state(unit, mode_read)
    if (present(extra)) then
        if (io_status == 0) call extra(unit, mode_read)
    endif
    call transfer_tag(unit, footer_tag, mode_read)
    close(unit)

    ! 読み込みまたは照合の途中で失敗した場合は、その理由を返します。
    ios = io_status
    if (ios /= 0) message = io_message

end subroutine restart_load_file

!-------------------------------------------------------------------------------
! チェックポイント ファイルのヘッダーだけを読み込み、保存時刻を取得します。
!   path: チェックポイント ファイルのパス / Path of the checkpoint file
!   t: 保存時刻 (s) / The time when the checkpoint was saved
!   ios: ステータス コード (正常終了なら 0) / The status code (0 on success)
!   message: 診断メッセージ / Diagnostics message
!-------------------------------------------------------------------------------
subroutine restart_peek_time(path, t, ios, message)
    character(len=*), intent(in) :: path
    real(8), intent(out) :: t
    integer, intent(out) :: ios
    character(len=*), intent(out) :: message

    ! 装置番号
    integer :: unit
    ! 読み込んだ識別文字列
    character(len=len(magic)) :: magic_in
    ! 読み込んだ版番号
    integer :: version_in

    t = 0.0d0
    message = ''

    ! チェックポイント ファイルを開きます。
    open(newunit=unit, file=path, status='old', action='read', &
         form='unformatted', access='stream', iostat=ios, iomsg=message)
    if (ios /= 0) return

    ! 識別文字列、版番号、保存時刻を読み込みます。
    read(unit, iostat=ios) magic_in, version_in, t
    close(unit)

    ! 読み込んだ値が、この版のチェックポイント ファイルのものであることを確かめます。
    if (ios /= 0) then
        ios = restart_err_bad_file
        message = 'ファイルが短すぎます。チェックポイント ファイルではないか、途中で切れています'
        return
    endif
    if (magic_in /= magic) then
        ios = restart_err_bad_file
        message = 'チェックポイント ファイルではありません (先頭の識別文字列が一致しません)'
        return
    endif
    if (version_in /= format_version) then
        ios = restart_err_bad_file
        write(message, '(a,i0,a,i0)') 'ファイル形式の版が一致しません。ファイル: ', &
            version_in, ' / この版のプログラム: ', format_version
        return
    endif

end subroutine restart_peek_time

!-------------------------------------------------------------------------------
! ヘッダー (識別文字列、版番号、保存時刻、照合値) を書き出す、または読み込んで、
! 現在の入力と照合します。
!   unit: 装置番号 / The unit
!   mode: mode_write なら書き出し、mode_read なら読み込み / Whether to write or read
!   skip_breach: .true. であれば、破堤の有無の照合を行いません / True to skip checking
!                the breach flag
!-------------------------------------------------------------------------------
subroutine transfer_header(unit, mode, skip_breach)
    integer, intent(in) :: unit
    integer, intent(in) :: mode
    logical, intent(in), optional :: skip_breach

    ! 現在の入力から求めた照合値
    integer :: dims(header_count)
    ! ファイルから読み込んだ照合値
    integer :: dims_in(header_count)
    ! 読み込んだ識別文字列
    character(len=len(magic)) :: magic_in
    ! 読み込んだ版番号
    integer :: version_in
    ! 保存時刻 (s)
    real(8) :: t_in
    ! 入出力のエラーコード
    integer :: ios
    ! 破堤計算を行う場合は 1、そうでなければ 0
    integer :: breach_flag
    ! 照合値のループ変数
    integer :: i

    if (io_status /= 0) return

    ! 現在の入力から照合値を求めます。
    breach_flag = 0
    if (breach_is_enabled()) breach_flag = 1
    dims = [mesh, link, node, d1riv, ndan_or_zero(), paddydam, drainarea, breach_flag]

    ! 書き出す場合は、識別文字列、版番号、保存時刻、照合値を書き出して終了します。
    if (mode == mode_write) then
        write(unit, iostat=ios) magic, format_version, unsttime
        if (ios == 0) write(unit, iostat=ios) dims
        if (ios /= 0) call record_error('ヘッダーを書き出せません')
        return
    endif

    ! 読み込む場合は、識別文字列と版番号を読み込んで確かめます。
    read(unit, iostat=ios) magic_in, version_in, t_in
    if (ios /= 0) then
        call record_error('ヘッダーを読み込めません。チェックポイント ファイルではないか、途中で切れています')
        return
    endif
    if (magic_in /= magic) then
        call record_error('チェックポイント ファイルではありません (先頭の識別文字列が一致しません)')
        return
    endif
    if (version_in /= format_version) then
        call record_error('ファイル形式の版が一致しません')
        return
    endif

    ! 照合値を読み込み、現在の入力から求めた照合値と照合します。
    read(unit, iostat=ios) dims_in
    if (ios /= 0) then
        call record_error('ヘッダーの照合値を読み込めません')
        return
    endif
    do i = 1, header_count
        ! 破堤の有無 (最後の項目) の照合を省く場合は、飛ばします。
        if (present(skip_breach)) then
            if (skip_breach .and. i == header_count) cycle
        endif
        if (dims_in(i) /= dims(i)) then
            write(io_message, '(a,a,a,i0,a,i0)') '入力データとチェックポイントが整合しません: ', &
                trim(header_name(i)), ' (チェックポイント: ', dims_in(i), ' / 現在の入力: ', dims(i)
            io_message = trim(io_message) // ')'
            io_status = restart_err_bad_file
            return
        endif
    enddo

end subroutine transfer_header

!-------------------------------------------------------------------------------
! 断面数を返します。1D 河道を計算しない場合は 0 を返します。
!-------------------------------------------------------------------------------
function ndan_or_zero() result(n)
    ! 断面数。1D 河道を計算しない場合は 0
    integer :: n

    if (d1riv == 1) then
        n = ndan
    else
        n = 0
    endif

end function ndan_or_zero

!-------------------------------------------------------------------------------
! ヘッダーの i 番目の項目の名前を返します。
!   i: 項目の番号 / The index of the header item
!-------------------------------------------------------------------------------
function header_name(i) result(name)
    integer, intent(in) :: i
    ! 項目の名前
    character(len=16) :: name

    select case (i)
    case (1)
        name = 'mesh'
    case (2)
        name = 'link'
    case (3)
        name = 'node'
    case (4)
        name = 'd1riv'
    case (5)
        name = 'ndan'
    case (6)
        name = 'paddydam'
    case (7)
        name = 'drainarea'
    case default
        name = 'breach'
    end select

end function header_name

!-------------------------------------------------------------------------------
! チェックポイントに含める全ての状態を、書き出す、または読み込みます。
! 書き出しと読み込みで同じ手続きを共有し、項目の並びが食い違わないようにします。
!   unit: 装置番号 / The unit
!   mode: mode_write なら書き出し、mode_read なら読み込み / Whether to write or read
!-------------------------------------------------------------------------------
subroutine transfer_state(unit, mode)
    integer, intent(in) :: unit
    integer, intent(in) :: mode

    ! 時刻と時間刻みの制御量です。unstdt_adapt によって毎反復更新されます。
    call io_real(unit, 'unsttime', unsttime, mode)
    call io_real(unit, 'dt2', dt2, mode)
    call io_real(unit, 'next_disp_t', next_disp_t, mode)
    call io_real(unit, 'next_disk_t', next_disk_t, mode)
    call io_logical(unit, 'disp_flag', disp_flag, mode)
    call io_logical(unit, 'disk_flag', disk_flag, mode)
    call io_real(unit, 'dispdt', dispdt, mode)

    ! 2D のメッシュの状態です。
    call io_real_1d(unit, 'unsth', unsth, mode)
    call io_real_1d(unit, 'ho', ho, mode)
    call io_real_1d(unit, 'hmax', hmax, mode)
    call io_real_1d(unit, 'umm', umm, mode)
    call io_real_1d(unit, 'uum', uum, mode)
    call io_real_1d(unit, 'uummax', uummax, mode)
    call io_real_1d(unit, 'vnm', vnm, mode)
    call io_real_1d(unit, 'vvm', vvm, mode)
    call io_real_1d(unit, 'vvmmax', vvmmax, mode)
    call io_real_1d(unit, 'qr_sum', qr_sum, mode)

    ! 2D のリンクの状態です。umo, vno, lhano は、次の反復の flux が参照する前時刻の値です。
    call io_real_1d(unit, 'hl', hl, mode)
    call io_real_1d(unit, 'um', um, mode)
    call io_real_1d(unit, 'umo', umo, mode)
    call io_real_1d(unit, 'uu', uu, mode)
    call io_real_1d(unit, 'vn', vn, mode)
    call io_real_1d(unit, 'vno', vno, mode)
    call io_real_1d(unit, 'vv', vv, mode)
    call io_int_1d(unit, 'lhan', lhan, mode)
    call io_int_1d(unit, 'lhano', lhano, mode)

    ! 浸透と診断の累積量です。
    call io_real_1d(unit, 'unst_gampt_ff', unst_gampt_ff, mode)
    call io_real(unit, 'unst_error_v', unst_error_v, mode)
    call io_real(unit, 'unst_dis_v', unst_dis_v, mode)

    ! 田んぼと排水の遅延バッファです。
    if (paddydam == 1) then
        call io_real_2d(unit, 'dhp', dhp, mode)
        call io_real_1d(unit, 'pqh', pqh, mode)
        call io_real_1d(unit, 'totalqp', totalqp, mode)
        call io_real_1d(unit, 'paddy_q', paddy_q, mode)
    endif
    if (drainarea == 1) then
        call io_real_2d(unit, 'dhj', dhj, mode)
    endif

    ! 1D 河道の状態です。
    if (d1riv == 1) then
        call io_real_1d(unit, 'h_1d', h_1d, mode)
        call io_real_1d(unit, 'vv_1d', vv_1d, mode)
        call io_real_1d(unit, 'q_1d', q_1d, mode)
        call io_real_1d(unit, 'a_1d', a_1d, mode)
        call io_real_1d(unit, 'r_1d', r_1d, mode)
        call io_real_1d(unit, 'b_1d', b_1d, mode)
        call io_real_1d(unit, 'rn_1d', rn_1d, mode)
        call io_real_1d(unit, 'h_1dmax', h_1dmax, mode)
        call io_real_1d(unit, 'vv_1dmax', vv_1dmax, mode)
        call io_real_1d(unit, 'subq_all', subq_all, mode)
        call io_real_1d(unit, 'breakq_1d', breakq_1d, mode)
        call io_real_1d(unit, 'breakq_l_1d', breakq_l_1d, mode)
        call io_real_1d(unit, 'breakq_r_1d', breakq_r_1d, mode)
        call io_real_1d(unit, 'weirq_1d', weirq_1d, mode)
        call io_real_1d(unit, 'weirq_l_1d', weirq_l_1d, mode)
        call io_real_1d(unit, 'weirq_r_1d', weirq_r_1d, mode)
        call io_real_1d(unit, 'pumpq_1d', pumpq_1d, mode)
        call io_real_1d(unit, 'sluiceq_1d', sluiceq_1d, mode)
        call io_real_1d(unit, 'up_h_1d', up_h_1d, mode)
        call io_real_1d(unit, 'up_q_1d', up_q_1d, mode)

        ! 破堤の進行状態です。
        call transfer_breach(unit, mode)
    endif

end subroutine transfer_state

!-------------------------------------------------------------------------------
! 破堤の進行状態を、書き出す、または読み込みます。
! 破堤流量は、1 次元河道の breakq_l_1d と breakq_r_1d の項目で書き出し、読み込みます。
! 破堤計算を行わない場合は何もしません。
!   unit: 装置番号 / The unit
!   mode: mode_write なら書き出し、mode_read なら読み込み / Whether to write or read
!-------------------------------------------------------------------------------
subroutine transfer_breach(unit, mode)
    integer, intent(in) :: unit
    integer, intent(in) :: mode

    ! 破堤の進行状態 (サイズは (nbank, ndan))
    type(breach_state_type), allocatable :: state(:,:)
    ! 進行状態の区分 (サイズは (nbank, ndan))
    integer, allocatable :: phase(:,:)
    ! 破堤高への到達時刻と拡幅の開始時刻 (s) (サイズは (nbank, ndan))
    real(8), allocatable :: t_armed(:,:), t0(:,:)

    if (.not. breach_is_enabled()) return
    if (io_status /= 0) return

    ! 派生型の配列を、成分ごとの配列に分けて書き出し、読み込みます。
    allocate(state(nbank,ndan), phase(nbank,ndan), t_armed(nbank,ndan), t0(nbank,ndan))

    ! 書き出す場合は、破堤の進行状態を取得して成分ごとの配列に分けます。
    if (mode == mode_write) then
        call breach_get_state(state)
        phase = state%state
        t_armed = state%t_armed
        t0 = state%t0
    endif

    ! 成分ごとの配列を書き出す、または読み込みます。
    call io_int_2d(unit, 'breach_phase', phase, mode)
    call io_real_2d(unit, 'breach_t_armed', t_armed, mode)
    call io_real_2d(unit, 'breach_t0', t0, mode)

    ! 読み込んだ場合は、成分ごとの配列から破堤の進行状態を組み立てて設定します。
    if (mode == mode_read) then
        if (io_status == 0) then
            state%state = phase
            state%t_armed = t_armed
            state%t0 = t0
            call breach_set_state(state)
        endif
    endif

    deallocate(state, phase, t_armed, t0)

end subroutine transfer_breach

!-------------------------------------------------------------------------------
! 読み込みまたは書き出しの失敗を記録します。既に失敗している場合は、最初の理由を残します。
!   text: 失敗の理由 / The reason of the failure
!-------------------------------------------------------------------------------
subroutine record_error(text)
    character(len=*), intent(in) :: text

    if (io_status /= 0) return
    io_status = restart_err_bad_file
    io_message = text

end subroutine record_error

!-------------------------------------------------------------------------------
! 項目名を書き出す、または読み込んで、期待する名前と照合します。
!   unit: 装置番号 / The unit
!   tag: 項目名 / The name of the item
!   mode: mode_write なら書き出し、mode_read なら読み込み / Whether to write or read
!-------------------------------------------------------------------------------
subroutine transfer_tag(unit, tag, mode)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: tag
    integer, intent(in) :: mode

    ! 固定長にそろえた項目名
    character(len=tag_len) :: padded
    ! 読み込んだ項目名
    character(len=tag_len) :: found
    ! 入出力のエラーコード
    integer :: ios

    if (io_status /= 0) return

    ! 書き出す場合は、固定長にそろえた項目名を書き出します。
    padded = tag
    if (mode == mode_write) then
        write(unit, iostat=ios) padded
        if (ios /= 0) call record_error('項目名を書き出せません: ' // trim(tag))
        return
    endif

    ! 読み込む場合は、項目名を読み込んで、期待する名前と照合します。
    read(unit, iostat=ios) found
    if (ios /= 0) then
        call record_error('チェックポイントが途中で切れています (' // trim(tag) // ' を読み込めません)')
    elseif (found /= padded) then
        call record_error('項目名が一致しません。期待: ' // trim(tag) // ' / 実際: ' // trim(found))
    endif

end subroutine transfer_tag

!-------------------------------------------------------------------------------
! 実数のスカラーを書き出す、または読み込みます。
!   unit: 装置番号 / The unit
!   tag: 項目名 / The name of the item
!   value: 値 / The value
!   mode: mode_write なら書き出し、mode_read なら読み込み / Whether to write or read
!-------------------------------------------------------------------------------
subroutine io_real(unit, tag, value, mode)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: tag
    real(8), intent(inout) :: value
    integer, intent(in) :: mode

    ! 入出力のエラーコード
    integer :: ios

    ! 項目名を書き出す、または読み込んで照合します。
    call transfer_tag(unit, tag, mode)
    if (io_status /= 0) return

    ! 値を書き出す、または読み込みます。
    if (mode == mode_write) then
        write(unit, iostat=ios) value
    else
        read(unit, iostat=ios) value
    endif
    if (ios /= 0) call record_error('値の入出力に失敗しました: ' // trim(tag))

end subroutine io_real

!-------------------------------------------------------------------------------
! 整数のスカラーを書き出す、または読み込みます。
!   unit: 装置番号 / The unit
!   tag: 項目名 / The name of the item
!   value: 値 / The value
!   mode: mode_write なら書き出し、mode_read なら読み込み / Whether to write or read
!-------------------------------------------------------------------------------
subroutine io_int(unit, tag, value, mode)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: tag
    integer, intent(inout) :: value
    integer, intent(in) :: mode

    ! 入出力のエラーコード
    integer :: ios

    ! 項目名を書き出す、または読み込んで照合します。
    call transfer_tag(unit, tag, mode)
    if (io_status /= 0) return

    ! 値を書き出す、または読み込みます。
    if (mode == mode_write) then
        write(unit, iostat=ios) value
    else
        read(unit, iostat=ios) value
    endif
    if (ios /= 0) call record_error('値の入出力に失敗しました: ' // trim(tag))

end subroutine io_int

!-------------------------------------------------------------------------------
! 論理型のスカラーを書き出す、または読み込みます。整数 (0 と 1) として保存します。
!   unit: 装置番号 / The unit
!   tag: 項目名 / The name of the item
!   value: 値 / The value
!   mode: mode_write なら書き出し、mode_read なら読み込み / Whether to write or read
!-------------------------------------------------------------------------------
subroutine io_logical(unit, tag, value, mode)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: tag
    logical, intent(inout) :: value
    integer, intent(in) :: mode

    ! 整数表現
    integer :: code
    ! 入出力のエラーコード
    integer :: ios

    ! 項目名を書き出す、または読み込んで照合します。
    call transfer_tag(unit, tag, mode)
    if (io_status /= 0) return

    ! 値を書き出す、または読み込みます。
    if (mode == mode_write) then
        code = 0
        if (value) code = 1
        write(unit, iostat=ios) code
    else
        read(unit, iostat=ios) code
        value = (code == 1)
    endif
    if (ios /= 0) call record_error('値の入出力に失敗しました: ' // trim(tag))

end subroutine io_logical

!-------------------------------------------------------------------------------
! 1 次元の実数配列を書き出す、または読み込みます。確保されていない配列は、大きさ -1
! として扱い、読み込み時に現在の確保状態と一致するかを確認します。
!   unit: 装置番号 / The unit
!   tag: 項目名 / The name of the item
!   a: 配列 / The array
!   mode: mode_write なら書き出し、mode_read なら読み込み / Whether to write or read
!-------------------------------------------------------------------------------
subroutine io_real_1d(unit, tag, a, mode)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: tag
    real(8), allocatable, intent(inout) :: a(:)
    integer, intent(in) :: mode

    ! 現在の大きさ (未確保なら -1)
    integer :: n
    ! ファイルの大きさ
    integer :: n_in
    ! 入出力のエラーコード
    integer :: ios

    ! 項目名を書き出す、または読み込んで照合します。
    call transfer_tag(unit, tag, mode)
    if (io_status /= 0) return

    ! 現在の配列の大きさを求めます。
    n = -1
    if (allocated(a)) n = size(a)

    ! 書き出す場合は、大きさと値を書き出します。読み込む場合は、大きさを照合してから
    ! 値を読み込みます。
    if (mode == mode_write) then
        write(unit, iostat=ios) n
        if (ios == 0 .and. n > 0) write(unit, iostat=ios) a
    else
        read(unit, iostat=ios) n_in
        if (ios /= 0) then
            call record_error('大きさを読み込めません: ' // trim(tag))
            return
        endif
        if (n_in /= n) then
            write(io_message, '(a,a,a,i0,a,i0,a)') '配列の大きさが一致しません: ', trim(tag), &
                ' (チェックポイント: ', n_in, ' / 現在の入力: ', n, ')'
            io_status = restart_err_bad_file
            return
        endif
        if (n > 0) read(unit, iostat=ios) a
    endif
    if (ios /= 0) call record_error('配列の入出力に失敗しました: ' // trim(tag))

end subroutine io_real_1d

!-------------------------------------------------------------------------------
! 2 次元の実数配列を書き出す、または読み込みます。
!   unit: 装置番号 / The unit
!   tag: 項目名 / The name of the item
!   a: 配列 / The array
!   mode: mode_write なら書き出し、mode_read なら読み込み / Whether to write or read
!-------------------------------------------------------------------------------
subroutine io_real_2d(unit, tag, a, mode)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: tag
    real(8), allocatable, intent(inout) :: a(:,:)
    integer, intent(in) :: mode

    ! 現在の大きさ (未確保なら -1)
    integer :: n(2)
    ! ファイルの大きさ
    integer :: n_in(2)
    ! 入出力のエラーコード
    integer :: ios

    ! 項目名を書き出す、または読み込んで照合します。
    call transfer_tag(unit, tag, mode)
    if (io_status /= 0) return

    ! 現在の配列の大きさを求めます。
    n = -1
    if (allocated(a)) n = shape(a)

    ! 書き出す場合は、大きさと値を書き出します。読み込む場合は、大きさを照合してから
    ! 値を読み込みます。
    if (mode == mode_write) then
        write(unit, iostat=ios) n
        if (ios == 0 .and. all(n > 0)) write(unit, iostat=ios) a
    else
        read(unit, iostat=ios) n_in
        if (ios /= 0) then
            call record_error('大きさを読み込めません: ' // trim(tag))
            return
        endif
        if (any(n_in /= n)) then
            write(io_message, '(a,a,a,i0,a,i0,a,i0,a,i0,a)') '配列の大きさが一致しません: ', &
                trim(tag), ' (チェックポイント: ', n_in(1), 'x', n_in(2), ' / 現在の入力: ', &
                n(1), 'x', n(2), ')'
            io_status = restart_err_bad_file
            return
        endif
        if (all(n > 0)) read(unit, iostat=ios) a
    endif
    if (ios /= 0) call record_error('配列の入出力に失敗しました: ' // trim(tag))

end subroutine io_real_2d

!-------------------------------------------------------------------------------
! 1 次元の整数配列を書き出す、または読み込みます。
!   unit: 装置番号 / The unit
!   tag: 項目名 / The name of the item
!   a: 配列 / The array
!   mode: mode_write なら書き出し、mode_read なら読み込み / Whether to write or read
!-------------------------------------------------------------------------------
subroutine io_int_1d(unit, tag, a, mode)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: tag
    integer, allocatable, intent(inout) :: a(:)
    integer, intent(in) :: mode

    ! 現在の大きさ (未確保なら -1)
    integer :: n
    ! ファイルの大きさ
    integer :: n_in
    ! 入出力のエラーコード
    integer :: ios

    ! 項目名を書き出す、または読み込んで照合します。
    call transfer_tag(unit, tag, mode)
    if (io_status /= 0) return

    ! 現在の配列の大きさを求めます。
    n = -1
    if (allocated(a)) n = size(a)

    ! 書き出す場合は、大きさと値を書き出します。読み込む場合は、大きさを照合してから
    ! 値を読み込みます。
    if (mode == mode_write) then
        write(unit, iostat=ios) n
        if (ios == 0 .and. n > 0) write(unit, iostat=ios) a
    else
        read(unit, iostat=ios) n_in
        if (ios /= 0) then
            call record_error('大きさを読み込めません: ' // trim(tag))
            return
        endif
        if (n_in /= n) then
            write(io_message, '(a,a,a,i0,a,i0,a)') '配列の大きさが一致しません: ', trim(tag), &
                ' (チェックポイント: ', n_in, ' / 現在の入力: ', n, ')'
            io_status = restart_err_bad_file
            return
        endif
        if (n > 0) read(unit, iostat=ios) a
    endif
    if (ios /= 0) call record_error('配列の入出力に失敗しました: ' // trim(tag))

end subroutine io_int_1d

!-------------------------------------------------------------------------------
! 2 次元の整数配列を書き出す、または読み込みます。
!   unit: 装置番号 / The unit
!   tag: 項目名 / The name of the item
!   a: 配列 / The array
!   mode: mode_write なら書き出し、mode_read なら読み込み / Whether to write or read
!-------------------------------------------------------------------------------
subroutine io_int_2d(unit, tag, a, mode)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: tag
    integer, allocatable, intent(inout) :: a(:,:)
    integer, intent(in) :: mode

    ! 現在の大きさ (未確保なら -1)
    integer :: n(2)
    ! ファイルの大きさ
    integer :: n_in(2)
    ! 入出力のエラーコード
    integer :: ios

    ! 項目名を書き出す、または読み込んで照合します。
    call transfer_tag(unit, tag, mode)
    if (io_status /= 0) return

    ! 現在の配列の大きさを求めます。
    n = -1
    if (allocated(a)) n = shape(a)

    ! 書き出す場合は、大きさと値を書き出します。読み込む場合は、大きさを照合してから
    ! 値を読み込みます。
    if (mode == mode_write) then
        write(unit, iostat=ios) n
        if (ios == 0 .and. all(n > 0)) write(unit, iostat=ios) a
    else
        read(unit, iostat=ios) n_in
        if (ios /= 0) then
            call record_error('大きさを読み込めません: ' // trim(tag))
            return
        endif
        if (any(n_in /= n)) then
            write(io_message, '(a,a,a,i0,a,i0,a,i0,a,i0,a)') '配列の大きさが一致しません: ', &
                trim(tag), ' (チェックポイント: ', n_in(1), 'x', n_in(2), ' / 現在の入力: ', &
                n(1), 'x', n(2), ')'
            io_status = restart_err_bad_file
            return
        endif
        if (all(n > 0)) read(unit, iostat=ios) a
    endif
    if (ios /= 0) call record_error('配列の入出力に失敗しました: ' // trim(tag))

end subroutine io_int_2d

end module unst_restart
