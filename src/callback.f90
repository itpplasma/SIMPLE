module callback

implicit none

logical :: output_error = .False.
logical :: output_orbits_macrostep = .False.

public :: get_output_orbits_macrostep

contains

logical function get_output_orbits_macrostep()
    get_output_orbits_macrostep = output_orbits_macrostep
end function get_output_orbits_macrostep

end module callback
