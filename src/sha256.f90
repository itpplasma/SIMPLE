module sha256
    !> SHA-256 (FIPS 180-4) of a file. 64-bit words hold the 32-bit words of the
    !> standard, because Fortran leaves the overflow of an integer undefined.
    use, intrinsic :: iso_fortran_env, only: int8, int64
    implicit none
    private

    public :: sha256_of_file

    integer, parameter :: BLOCK_BYTES = 64, CHUNK_BYTES = 4096*BLOCK_BYTES
    integer(int64), parameter :: MASK = int(z'ffffffff', int64)
    integer(int64), parameter :: INITIAL(8) = [ &
                                 int(z'6a09e667', int64), int(z'bb67ae85', int64), &
                                 int(z'3c6ef372', int64), int(z'a54ff53a', int64), &
                                 int(z'510e527f', int64), int(z'9b05688c', int64), &
                                 int(z'1f83d9ab', int64), int(z'5be0cd19', int64)]
    character(512), parameter :: ROUND_WORDS = &
                  '428a2f9871374491b5c0fbcfe9b5dba53956c25b59f111f1923f82a4ab1c5ed5'// &
                  'd807aa9812835b01243185be550c7dc372be5d7480deb1fe9bdc06a7c19bf174'// &
                  'e49b69c1efbe47860fc19dc6240ca1cc2de92c6f4a7484aa5cb0a9dc76f988da'// &
                  '983e5152a831c66db00327c8bf597fc7c6e00bf3d5a7914706ca635114292967'// &
                  '27b70a852e1b21384d2c6dfc53380d13650a7354766a0abb81c2c92e92722c85'// &
                  'a2bfe8a1a81a664bc24b8b70c76c51a3d192e819d6990624f40e3585106aa070'// &
                  '19a4c1161e376c082748774c34b0bcb5391c0cb34ed8aa4a5b9cca4f682e6ff3'// &
                      '748f82ee78a5636f84c878148cc7020890befffaa4506cebbef9a3f7c67178f2'

contains

    !> The checksum in hexadecimal digits, blank if the file cannot be read.
    function sha256_of_file(filename) result(digest)
        character(*), intent(in) :: filename
        character(64) :: digest
        integer(int8) :: chunk(CHUNK_BYTES + 2*BLOCK_BYTES)
        character(512) :: digits
        integer(int64) :: state(8), round_word(64), length, done
        integer :: unit, status, bytes, padded, i

        digest = ''
        open (newunit=unit, file=filename, access='stream', form='unformatted', &
              status='old', action='read', iostat=status)
        if (status /= 0) return
        inquire (unit=unit, size=length)
        if (length < 0) then
            close (unit)
            return
        end if
        digits = ROUND_WORDS
        read (digits, '(64z8)') round_word
        state = INITIAL
        done = 0
        do
            bytes = int(min(int(CHUNK_BYTES, int64), length - done))
            read (unit, iostat=status) chunk(1:bytes)
            if (status /= 0) then
                close (unit)
                return
            end if
            done = done + bytes
            padded = bytes
            if (bytes < CHUNK_BYTES) then
                ! A one bit, zeros and the length in bits fill the last block.
                padded = ((bytes + 8)/BLOCK_BYTES + 1)*BLOCK_BYTES
                chunk(bytes + 1:padded) = 0_int8
                chunk(bytes + 1) = byte_of(128_int64)
                do i = 0, 7
                    chunk(padded - i) = byte_of(ibits(8*length, 8*i, 8))
                end do
            end if
            do i = 1, padded, BLOCK_BYTES
                call add_block(state, chunk(i:i + BLOCK_BYTES - 1), round_word)
            end do
            if (bytes < CHUNK_BYTES) exit
        end do
        close (unit)
        write (digest, '(8z8.8)') state
        do i = 1, len(digest)
            if (digest(i:i) >= 'A' .and. digest(i:i) <= 'F') &
                digest(i:i) = achar(iachar(digest(i:i)) + 32)
        end do
    end function sha256_of_file

    pure integer(int8) function byte_of(value)
        integer(int64), intent(in) :: value

        byte_of = int(merge(value - 256, value, value > 127), int8)
    end function byte_of

    pure subroutine add_block(state, block, round_word)
        integer(int64), intent(inout) :: state(8)
        integer(int8), intent(in) :: block(BLOCK_BYTES)
        integer(int64), intent(in) :: round_word(64)
        integer(int64) :: w(64), v(8), t1, t2
        integer :: i, j

        do i = 1, 16
            w(i) = 0
            do j = 4*i - 3, 4*i
                w(i) = ior(ishft(w(i), 8), iand(int(block(j), int64), 255_int64))
            end do
        end do
        do i = 17, 64
            t1 = ieor(ieor(turn(w(i - 15), 7), turn(w(i - 15), 18)), &
                      ishft(w(i - 15), -3))
            t2 = ieor(ieor(turn(w(i - 2), 17), turn(w(i - 2), 19)), &
                      ishft(w(i - 2), -10))
            w(i) = iand(w(i - 16) + t1 + w(i - 7) + t2, MASK)
        end do
        v = state
        do i = 1, 64
            t1 = v(8) + round_word(i) + w(i) + ieor(iand(v(5), v(6)), &
                                                    iand(not(v(5)), v(7))) + &
                 ieor(ieor(turn(v(5), 6), turn(v(5), 11)), turn(v(5), 25))
            t2 = ieor(ieor(turn(v(1), 2), turn(v(1), 13)), turn(v(1), 22)) + &
                 ieor(ieor(iand(v(1), v(2)), iand(v(1), v(3))), iand(v(2), v(3)))
            v(8) = v(7)
            v(7) = v(6)
            v(6) = v(5)
            v(5) = iand(v(4) + t1, MASK)
            v(4) = v(3)
            v(3) = v(2)
            v(2) = v(1)
            v(1) = iand(t1 + t2, MASK)
        end do
        state = iand(state + v, MASK)
    end subroutine add_block

    !> A 32-bit word turned to the right.
    pure integer(int64) function turn(word, bits)
        integer(int64), intent(in) :: word
        integer, intent(in) :: bits

        turn = iand(ior(ishft(word, -bits), ishft(word, 32 - bits)), MASK)
    end function turn

end module sha256
