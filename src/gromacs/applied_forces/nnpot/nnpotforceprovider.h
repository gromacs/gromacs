/*
 * This file is part of the GROMACS molecular simulation package.
 *
 * Copyright 2024- The GROMACS Authors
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
/*! \internal \file
 * \brief
 * Declares the NNPot Force Provider class
 *
 * \author Lukas Müllender <lukas.muellender@gmail.com>
 * \ingroup module_applied_forces
 */
#ifndef GMX_APPLIED_FORCES_NNPOTFORCEPROVIDER_H
#define GMX_APPLIED_FORCES_NNPOTFORCEPROVIDER_H

#include <string.h>

#include "gromacs/mdtypes/iforceprovider.h"
#include "gromacs/topology/atoms.h"

enum class PbcType;

namespace gmx
{

struct NNPotParameters;
class INNPotModel;
class MDLogger;
class MpiComm;
class LinkFrontierAtom;
struct MDModulesAtomsRedistributedSignal;
struct MDModulesPairlistConstructedSignal;

/*! For compatibility with pairlist data structure in MDModulesPairlistConstructedSignal.
 * Contains pairs like ((atom1, atom2), shiftIndex).
 */
using PairlistEntry = std::pair<std::pair<int, int>, int>;

/*! \brief \internal
 * NNPotForceProvider class
 *
 * Implements the IForceProvider interface for the NNPot force provider.
 */
class NNPotForceProvider final : public IForceProvider
{
public:
    NNPotForceProvider(const NNPotParameters& nnpotParameters, const MDLogger& logger, const MpiComm& mpiComm);

    //! Destroy force provider for NNPot
    ~NNPotForceProvider();

    /*! \brief Calculate forces of NNPot.
     *
     * Prepares the input for the neural network model triggers model inference.
     * \param[in] fInput input for force provider
     * \param[out] fOutput output for force provider
     */
    void calculateForces(const ForceProviderInput& fInput, ForceProviderOutput* fOutput) override;

    //! Gather atom numbers and indices. Triggered on AtomsRedistributed signal.
    void gatherAtomNumbersIndices(const MDModulesAtomsRedistributedSignal& signal);

    //! Gather atom positions for NN input.
    std::vector<RVec> gatherAtomPositions(ArrayRef<const RVec> positions) const;

    //! Gather link frontier information.
    std::vector<LinkFrontierAtom> constructLinkFrontier(const std::vector<LinkFrontierAtom>& linkFrontier,
                                                        ArrayRef<RVec> positions);

    /*! \brief Set pairlist from PlainPairlistRanges notification and filter non-input atom pairs.
     *
     * This gets the pairlist from the MDModulesPairlistConstructedSignal::excludedPairlist_,
     * which contains all pairs of atoms excluded from the short-range non-bonded interactions
     * in GROMACS (which is true for NNP atoms). The pairlist is filtered to contain only pairs of
     * atoms that are both part of the NNP region, and stored in filteredPairlist_.
     */
    void setPairlist(const MDModulesPairlistConstructedSignal& signal);

private:
    /*! \brief Prepare the pairlist for the NNP model.
     *
     * The pairlist saved in filteredPairlist_ by setPairlist() on pair-search steps
     * already contains only NNP atom pairs, but still has pairs that might lie beyond
     * the user-specified cutoff as we add a buffer to account for the pairlist lifetime.
     * This function has to be called at every step to prune the pairlist based on the
     * current atom positions and box vectors. Writes the pruned pairlist to
     * pairlistForModel_. The shift vectors written to shiftVectors_ are determined by
     * minimum image from \p positions, not taken from the pairlist, since the positions
     * passed to the model can differ by lattice vectors from those at pair search.
     */
    void preparePairlistInput(ArrayRef<const RVec> positions, const matrix& box);

    //! reference to NNPot parameters
    const NNPotParameters& params_;

    //! neural network model
    std::shared_ptr<INNPotModel> model_;

    //! vector storing all atomic numbers
    std::vector<int> atomNumbers_;

    //! lookup table to map model input indices [0...numInput) to local atom indices [0...numLocal)
    std::vector<int> inputToLocalIndex_;
    //! lookup table to map local atom indices [0...numLocal) to model input indices [0...numInput)
    std::vector<int> localToInputIndex_;
    //! lookup table to map model input indices [0...numInput) to global atom indices [0...numGlobal)
    std::vector<int> inputToGlobalIndex_;

    //! Filtered pairlist for NNPot model: contains only NNP atoms, within cutoff plus buffer
    std::vector<PairlistEntry> filteredPairlist_;
    //! Interacting pairs of NNP atoms only within user-provided cutoff, for NNP input
    std::vector<int> pairlistForModel_;
    //! Shift vectors indicating periodic shifts for each atom pair in pairlistForModel_
    std::vector<RVec> shiftVectors_;

    /*! \brief MDLogger during mdrun
     *
     * This is a pointer only because we need an "optional reference"
     * to a const MDLogger before the notification always provides the
     * actual reference. */
    const MDLogger& logger_;

    //! stores communication object
    const MpiComm& mpiComm_;
};

} // namespace gmx

#endif
