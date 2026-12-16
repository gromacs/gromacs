/*
 * This file is part of the GROMACS molecular simulation package.
 *
 * Copyright 2025- The GROMACS Authors
 * and the project initiators Erik Lindahl, Berk Hess and David van der Spoel.
 * Consult the AUTHORS/COPYING files and https://www.gromacs.org for details.
 *
 * GROMACS is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * as published by the Free Software Foundation; either version 2.1
 * of the License, or (at your option) any later version.
 *
 * GROMACS is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with GROMACS; if not, see
 * https://www.gnu.org/licenses, or write to the Free Software Foundation,
 * Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA.
 *
 * If you want to redistribute modifications to GROMACS, please
 * consider that scientific software is very special. Version
 * control is crucial - bugs must be traceable. We will be happy to
 * consider code for inclusion in the official distribution, but
 * derived work must not be called official GROMACS. Details are found
 * in the README & COPYING files - if they are missing, get the
 * official version at https://www.gromacs.org.
 *
 * To help us fund GROMACS development, we humbly ask that you cite
 * the research papers on the package. Check out https://www.gromacs.org.
 */
/*! \libinternal \file
 *
 * \brief Declares LINCS reordering method.
 *
 * \author Paul Bauer <paul.bauer.q@gmail.com>
 *
 * \ingroup module_mdlib
 * \inlibraryapi
 */
#ifndef GMX_MDLIB_LINCS_CONSTRAINT_GROUP_SIZE_H
#define GMX_MDLIB_LINCS_CONSTRAINT_GROUP_SIZE_H

#include <memory>


class InteractionDefinitions;

namespace gmx
{

template<typename>
class ArrayRef;

//! A pair of atoms indexes
struct AtomPair
{
    //! First atom
    int i;
    //! Second atom
    int j;
};

/*! \brief
 * Calculate constraint group sizes
 *
 * Allows reducing the number of contested atomics in LINCS GPU kernel.
 *
 * A group is a run of consecutive constraints that share their first atom.
 * For the first constraint of a group, \p constraintGroupSize is set to the
 * number of the other constraints in the group, and for those it is set to 0.
 * The entries of constraints that are not in a group are left unchanged, and
 * should be -1.
 *
 * The kernel updates the shared first atom of a group without atomics, so
 * constraints are only grouped when no constraint outside the group has that
 * atom. This excludes e.g. the C-H constraints of a carbon that is also
 * constrained to another heavy atom, as with all-bonds constraints.
 *
 * \param[in] numConstraints Number of constraints in system.
 * \param[in] constraintsHost The host constraint array to get sizes from.
 * \param[in,out] constraintGroupSize Number of constraints in a block.
 */
void findConstraintGroupSizes(int                      numConstraints,
                              ArrayRef<const AtomPair> constraintsHost,
                              ArrayRef<int>            constraintGroupSize);

} // namespace gmx

#endif
