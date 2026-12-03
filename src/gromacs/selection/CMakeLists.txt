#
# This file is part of the GROMACS molecular simulation package.
#
# Copyright 2010- The GROMACS Authors
# and the project initiators Erik Lindahl, Berk Hess and David van der Spoel.
# Consult the AUTHORS/COPYING files and https://www.gromacs.org for details.
#
# GROMACS is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public License
# as published by the Free Software Foundation; either version 2.1
# of the License, or (at your option) any later version.
#
# GROMACS is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with GROMACS; if not, see
# https://www.gnu.org/licenses, or write to the Free Software Foundation,
# Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA.
#
# If you want to redistribute modifications to GROMACS, please
# consider that scientific software is very special. Version
# control is crucial - bugs must be traceable. We will be happy to
# consider code for inclusion in the official distribution, but
# derived work must not be called official GROMACS. Details are found
# in the README & COPYING files - if they are missing, get the
# official version at https://www.gromacs.org.
#
# To help us fund GROMACS development, we humbly ask that you cite
# the research papers on the package. Check out https://www.gromacs.org.

# Set up the module library
add_library(selection INTERFACE)

set(SELECTION_SOURCES
    centerofmass.cpp
    compiler.cpp
    evaluate.cpp
    indexutil.cpp
    mempool.cpp
    nbsearch.cpp
    params.cpp
    parsetree.cpp
    poscalc.cpp
    position.cpp
    scanner_internal.cpp
    selection.cpp
    selectioncollection.cpp
    selectionoption.cpp
    selectionoptionbehavior.cpp
    selectionoptionmanager.cpp
    selelem.cpp
    selhelp.cpp
    selmethod.cpp
    selvalue.cpp
    sm_compare.cpp
    sm_distance.cpp
    sm_insolidangle.cpp
    sm_keywords.cpp
    sm_merge.cpp
    sm_permute.cpp
    sm_position.cpp
    sm_same.cpp
    sm_simple.cpp
    symrec.cpp
    )
set(SCANNER_SOURCES scanner.cpp parser.cpp)
# Add the non-generated sources to libgromacs, so that they have only the normal warning suppressions
target_sources(libgromacs PRIVATE ${SELECTION_SOURCES})

add_library(scanner OBJECT ${SCANNER_SOURCES})
gmx_target_compile_options(scanner)
target_compile_definitions(scanner PRIVATE HAVE_CONFIG_H)
# Compilers give lots of warnings on these generated files.  These
# are awkward to suppress inline, so we do it in the compilation
# command (after testing that the compiler supports the
# suppressions).
if (MSVC)
    gmx_target_warning_suppression(scanner /wd4101 HAS_NO_MSVC_UNUSED)
    gmx_target_warning_suppression(scanner /wd4244 HAS_NO_MSVC_LOSSY_CONVERSION)
    gmx_target_warning_suppression(scanner /wd4267 HAS_NO_MSVC_LOSSY_CONVERSION_SIZE_T_TO_INT)
else()
    gmx_target_warning_suppression(scanner -Wno-unused HAS_NO_UNUSED)
    gmx_target_warning_suppression(scanner -Wno-unused-parameter HAS_NO_UNUSED_PARAMETER)
    gmx_target_warning_suppression(scanner -Wno-missing-declarations HAS_NO_MISSING_DECLARATIONS)
    gmx_target_warning_suppression(scanner -Wno-null-conversion HAS_NO_NULL_CONVERSIONS)
endif()
target_link_libraries(scanner PRIVATE legacy_api)
# TODO: Remove `legacy_modules` once specific modules are explicitly linked.
target_link_libraries(scanner PRIVATE legacy_modules)
target_link_libraries(scanner PRIVATE utility)

list(APPEND libgromacs_object_library_dependencies scanner)
set(libgromacs_object_library_dependencies ${libgromacs_object_library_dependencies} PARENT_SCOPE)

# Source files have the following dependencies on library infrastructure.
#target_link_libraries(selection PRIVATE
#                      common
#                      legacy_modules
#)

# Public interface for modules, including dependencies and interfaces
#target_include_directories(selection PUBLIC
#                           $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)
#target_link_libraries(selection PUBLIC
target_link_libraries(selection INTERFACE
                      legacy_api
                      )

# TODO: when selection is an OBJECT target
#target_link_libraries(selection PUBLIC legacy_api)
#target_link_libraries(selection PRIVATE common)

# Source files have the following private module dependencies.
#target_link_libraries(selection PRIVATE NOTHING)
# TODO: Explicitly link specific modules.
#target_link_libraries(selection PRIVATE legacy_modules)

# We do not want to lint generated code
set_source_files_properties(parser.cpp PROPERTIES
    SKIP_LINTING ON
)
# We do not want to lint generated code
set_source_files_properties(scanner.cpp PROPERTIES
    SKIP_LINTING ON
)

# Headers that are installed as part of the legacy API. The module owns its
# part of the installed include tree and installs it through a target file set.
target_include_directories(selection INTERFACE
                           $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>)

target_sources(selection
    INTERFACE
        FILE_SET public_headers
        TYPE HEADERS
        BASE_DIRS ${CMAKE_CURRENT_SOURCE_DIR}/include
        FILES
            include/gromacs/selection/indexutil.h
            include/gromacs/selection/nbsearch.h
            include/gromacs/selection/position.h
            include/gromacs/selection/selection.h
            include/gromacs/selection/selectioncollection.h
            include/gromacs/selection/selectionenums.h
            include/gromacs/selection/selectionoption.h
            include/gromacs/selection/selectionoptionbehavior.h
            include/gromacs/selection/selectionoptionmanager.h
)

if(GMX_INSTALL_LEGACY_API)
    install(TARGETS selection FILE_SET public_headers DESTINATION include)
endif()

if (BUILD_TESTING)
    add_subdirectory(tests)
endif()
