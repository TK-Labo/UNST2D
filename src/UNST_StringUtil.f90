! A module containing general-purpose string utilities.

!-------------------------------------------------------------------------------
! 文字列操作の手続きを格納したモジュールです。
!-------------------------------------------------------------------------------

module unst_string_util
    implicit none
    private

    public :: to_lower, strip_comment

contains

!-------------------------------------------------------------------------------
! 文字列を小文字に変換します。
!   text: 元の文字列 / The original text
!-------------------------------------------------------------------------------
pure function to_lower(text) result(lowered)
    character(len=*), intent(in) :: text
    ! 小文字に変換した文字列
    character(len=len(text)) :: lowered
    ! 文字の ASCII コード
    integer :: code
    ! ループ カウンター
    integer :: i

    ! 1 文字ずつ調べ、英大文字であれば対応する英小文字に置き換えます。
    do i = 1, len(text)
        code = iachar(text(i:i))
        if (code >= iachar('A') .and. code <= iachar('Z')) then
            lowered(i:i) = achar(code + (iachar('a') - iachar('A')))
        else
            lowered(i:i) = text(i:i)
        endif
    enddo

end function to_lower

!-------------------------------------------------------------------------------
! 行から ! 以降のコメントを取り除きます。
!   text: 元の行 / The original line
!-------------------------------------------------------------------------------
pure function strip_comment(text) result(body)
    character(len=*), intent(in) :: text
    ! コメントを除いた文字列
    character(len=len(text)) :: body
    ! 文字列中の文字の位置インデックス
    integer :: pos

    ! 最初の ! より前の部分を残します。! がなければ、行全体を残します。
    pos = index(text, '!')
    if (pos > 0) then
        body = text(1:pos-1)
    else
        body = text
    endif

end function strip_comment

end module unst_string_util
