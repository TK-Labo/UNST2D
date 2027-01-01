! A module containing general-purpose file utilities.

!-------------------------------------------------------------------------------
! ファイル操作をまとめたモジュールです。
!-------------------------------------------------------------------------------

module unst_file_util
    use, intrinsic :: iso_fortran_env, only : iostat_end, iostat_eor
    use string_length_mod, only : path_len
    implicit none
    private

    public :: make_directory, path_directory, delete_file, read_line

    ! 1 行を読み込む際に、1 回の read 文で読み込む文字数です。
    integer, parameter :: chunk_len = 512

contains

!-------------------------------------------------------------------------------
! ディレクトリを (途中のディレクトリも含めて) 作ります。既にある場合は何もしません。
!   path: 作成するディレクトリのパス / The directory to make
!-------------------------------------------------------------------------------
subroutine make_directory(path)
    character(len=*), intent(in) :: path

    ! 環境変数 OS の値
    character(len=32) :: os_name
    ! Windows 用に区切り文字を置き換えたパス
    character(len=path_len) :: native_path
    ! 環境変数の取得結果
    integer :: status
    ! 区切り文字のループ変数
    integer :: i

    ! パスが空の場合は何もしません。
    if (len_trim(path) == 0) return

    ! 環境変数 OS から、実行している OS を判定します。
    call get_environment_variable('OS', os_name, status=status)

    if (status == 0 .and. trim(os_name) == 'Windows_NT') then
        ! Windows の場合は、区切り文字を \ に置き換えてから mkdir を実行します。
        ! NOTE: Windows の mkdir は、拡張機能が有効であれば途中のディレクトリも作成します。
        native_path = trim(path)
        do i = 1, len_trim(native_path)
            if (native_path(i:i) == '/') native_path(i:i) = '\'
        enddo
        call execute_command_line('mkdir "' // trim(native_path) // '" 2>nul')
    else
        ! Windows 以外の場合は、mkdir -p で途中のディレクトリも含めて作成します。
        call execute_command_line('mkdir -p "' // trim(path) // '"')
    endif

end subroutine make_directory

!-------------------------------------------------------------------------------
! パスからディレクトリ部分を返します。ディレクトリ部分がなければ空文字を返します。
!   path: ファイルのパス / The file path
!-------------------------------------------------------------------------------
function path_directory(path) result(dir)
    character(len=*), intent(in) :: path
    ! ディレクトリ部分
    character(len=path_len) :: dir
    ! 最後の区切り文字の位置
    integer :: pos

    ! 最後の区切り文字 (/ または \) の位置を求めます。
    pos = max(index(trim(path), '/', back=.true.), index(trim(path), '\', back=.true.))

    ! 区切り文字より前の部分をディレクトリ部分とします。
    if (pos > 1) then
        dir = path(1:pos-1)
    else
        dir = ''
    endif

end function path_directory

!-------------------------------------------------------------------------------
! ファイルを削除します。ファイルがない場合は何もしません。
!   path: 削除するファイルのパス / The file to delete
!-------------------------------------------------------------------------------
subroutine delete_file(path)
    character(len=*), intent(in) :: path

    ! 装置番号
    integer :: unit
    ! open の iostat
    integer :: ios

    ! ファイルを開けた場合だけ、閉じると同時に削除します。
    open(newunit=unit, file=path, status='old', iostat=ios)
    if (ios == 0) close(unit, status='delete')

end subroutine delete_file

!-------------------------------------------------------------------------------
! 1 行を、長さの制限なく読み込みます。
!   unit: 装置番号 / The unit to read
!   line: 読み込んだ行 (改行を含まない) / The line read
!   ios: ステータス コード (正常終了なら 0、ファイル末尾なら 0 以外) / The status code
!        (0 on success)
!-------------------------------------------------------------------------------
subroutine read_line(unit, line, ios)
    integer, intent(in) :: unit
    character(len=:), allocatable, intent(out) :: line
    integer, intent(out) :: ios

    ! 1 回に読み込む文字列
    character(len=chunk_len) :: buffer
    ! 実際に読み込んだ文字数
    integer :: nread

    ! 行末に達するまで、chunk_len 文字ずつ読み込んで line に連結します。
    line = ''
    do
        nread = 0
        read(unit, '(a)', advance='no', iostat=ios, size=nread) buffer
        line = line // buffer(1:nread)

        if (ios == iostat_eor) then
            ! 行末まで読んだ場合です。
            ios = 0
            return
        elseif (ios == iostat_end .and. len(line) > 0) then
            ! 改行のない最終行です。次回の読み込みでファイル末尾になります。
            ios = 0
            return
        elseif (ios /= 0) then
            return
        endif
    enddo

end subroutine read_line

end module unst_file_util
