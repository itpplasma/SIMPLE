# Writes the revisions of SIMPLE and its libraries into OUTPUT if they changed:
# cmake -DOUTPUT=... -DSIMPLE_DIR=... -DLIBRARIES=name=dir,... -P write_versions.cmake
function(revision_of directory result)
    set(revision unknown)
    # A library without its own repository must not report the enclosing one.
    execute_process(COMMAND git -C ${directory} rev-parse --show-prefix
        OUTPUT_VARIABLE prefix RESULT_VARIABLE status
        OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(status EQUAL 0 AND prefix STREQUAL "")
        execute_process(COMMAND git -C ${directory} describe --always --dirty ${ARGN}
            OUTPUT_VARIABLE described OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
        if(described)
            set(revision ${described})
        endif()
    endif()
    set(${result} ${revision} PARENT_SCOPE)
endfunction()

revision_of(${SIMPLE_DIR} simple --tags)
set(revisions "")
string(REPLACE "," ";" LIBRARIES "${LIBRARIES}")
foreach(library IN LISTS LIBRARIES)
    string(REPLACE "=" ";" library "${library}")
    list(GET library 0 name)
    list(GET library 1 directory)
    # Twelve digits keep the line below the length limit of Fortran.
    revision_of(${directory} revision --abbrev=12 --exclude=*)
    list(APPEND revisions "${name} ${revision}")
endforeach()
list(JOIN revisions ", " revisions)
file(CONFIGURE OUTPUT ${OUTPUT} CONTENT
"#define SIMPLE_VERSION_STRING \"@simple@\"
#define DEPENDENCY_VERSIONS \"@revisions@\"
" @ONLY)
