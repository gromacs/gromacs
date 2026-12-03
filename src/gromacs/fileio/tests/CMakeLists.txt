#
# This file is part of the GROMACS molecular simulation package.
#
# Copyright 2013- The GROMACS Authors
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

if (GMX_USE_TNG)
    set(tng_sources tngio.cpp)
endif()
gmx_add_unit_test(FileIOTests fileio-test
    CPP_SOURCE_FILES
        checkpoint.cpp
        cifio.cpp
        cifio_trajectory.cpp
        conect.cpp
        confio.cpp
        filemd5.cpp
        filetypes.cpp
        matio.cpp
        mrcserializer.cpp
        mrcdensitymap.cpp
        mrcdensitymapheader.cpp
        readinp.cpp
        ${tng_sources}
        trxio.cpp
        xdr_serializer.cpp
        xtcio.cpp
        xvgio.cpp
    )
target_link_libraries(fileio-test PRIVATE
    fileio
    external_scope_guard
    legacy_api
    math)
