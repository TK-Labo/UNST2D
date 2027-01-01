! A module containing mathematical constants.

module math_constants_mod
    implicit none

    ! 円周率 / The ratio of a circle's circumference to its diameter.
    real(8), parameter :: pi = 3.14d0

end module math_constants_mod


! A module containing physical constants.

module physics_constants_mod
    implicit none

    ! 重力加速度 (m/s2) / Gravitational acceleration
    real(8), parameter :: gravitational_acceleration = 9.8d0

end module physics_constants_mod


! A module containing the indices of the river banks.

module river_bank_mod
    implicit none

    ! 左岸と右岸を表す添字です。
    ! 2D メッシュの辺の向きを表す値とは別のものです。
    integer, parameter :: left_bank = 1
    integer, parameter :: right_bank = 2
    ! 岸の数です (左岸と右岸の合計 2 つ)。
    integer, parameter :: nbank = 2

end module river_bank_mod


! A module containing the lengths of character variables.

module string_length_mod
    implicit none

    ! ファイルのパスを格納する文字列の長さ (バイト数) です。
    ! NOTE: 日本語を含むパスも収まるように、長めにとっています。UTF-8 では日本語 1 文字が
    !       3 バイトになるため、日本語だけのパスでも約 340 文字まで収まります。
    integer, parameter :: path_len = 1024
    ! ファイルのパスを含む診断メッセージを格納する文字列の長さ (バイト数) です。
    integer, parameter :: message_len = 2048

end module string_length_mod
