module version
    !> Revisions of SIMPLE and its libraries. Every CMake build asks git for them
    !> (cmake/write_versions.cmake), other builds such as fpm report "unknown".
    !> They are functions, so that a new commit recompiles this file alone.
    !>
    !> Format: <tag>-<commits>-g<hash>[-dirty] for SIMPLE, <hash>[-dirty] for the
    !> libraries, where -dirty marks uncommitted changes.
    implicit none
#ifdef SIMPLE_HAS_VERSIONS
#include "simple_versions.h"
#else
#define SIMPLE_VERSION_STRING "unknown"
#define DEPENDENCY_VERSIONS "unknown"
#endif

contains

    function simple_version() result(revision)
        character(:), allocatable :: revision
        revision = SIMPLE_VERSION_STRING
    end function simple_version

    function dependency_versions() result(revisions)
        character(:), allocatable :: revisions
        revisions = DEPENDENCY_VERSIONS
    end function dependency_versions

end module version
