! A module containing general-purpose sorting utilities.

!-------------------------------------------------------------------------------
! 並べ替えの手続きをまとめたモジュールです。
!-------------------------------------------------------------------------------

module unst_sort_util
    implicit none
    private

    public :: sort_intervals

contains

!-------------------------------------------------------------------------------
! 区間の列を、下端の昇順に並べ替えます。上端は、対応する下端と組にして動かします。
! 下端が等しい区間どうしは、並べ替えの前の順序を保ちます。
! NOTE: 挿入ソートを用いています。
!   lo: 各区間の下端 / Lower ends of the intervals
!   hi: 各区間の上端 / Upper ends of the intervals
!-------------------------------------------------------------------------------
pure subroutine sort_intervals(lo, hi)
    real(8), intent(inout) :: lo(:), hi(:)

    ! 取り出した区間の下端と上端
    real(8) :: key_lo, key_hi
    ! 区間のループ変数
    integer :: i, j

    do i = 2, size(lo)
        ! i 番目の区間の下端と上端を取り出します。
        key_lo = lo(i)
        key_hi = hi(i)

        ! 1 番目から i-1 番目までは、下端の昇順に並んでいます。取り出した区間より
        ! 下端が大きい区間を、後ろから順に 1 つずつ後ろへずらします。
        ! NOTE: lo(j) <= key_lo で抜けるため、下端が等しい区間の順序は入れ替わりません。
        j = i - 1
        do while (j >= 1)
            if (lo(j) <= key_lo) exit
            lo(j+1) = lo(j)
            hi(j+1) = hi(j)
            j = j - 1
        enddo

        ! 空いた位置に、取り出した区間を入れます。
        lo(j+1) = key_lo
        hi(j+1) = key_hi
    enddo

end subroutine sort_intervals

end module unst_sort_util
