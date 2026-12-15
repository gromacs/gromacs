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
 * Implements the NNPot Force Provider class
 *
 * \author Lukas Müllender <lukas.muellender@gmail.com>
 * \ingroup module_applied_forces
 */
#include "gmxpre.h"

#include "nnpotforceprovider.h"

#include <filesystem>

#include "gromacs/domdec/localatomset.h"
#include "gromacs/gmxlib/network.h"
#include "gromacs/mdrunutility/mdmodulesnotifiers.h"
#include "gromacs/mdtypes/enerdata.h"
#include "gromacs/mdtypes/forceoutput.h"
#include "gromacs/pbcutil/ishift.h"
#include "gromacs/pbcutil/pbc.h"
#include "gromacs/topology/embedded_system_preprocessing.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/logger.h"
#include "gromacs/utility/mpicomm.h"
#include "gromacs/utility/vectypes.h"

#include "nnpotmodel.h"
#include "nnpotoptions.h"
#include "torchmodel.h"

/*! \internal Helper function to find the index of a value in a vector
 *
 * Returns an optional index of the first occurrence of \p val in \p vec, or nullopt if not found.
 * Can be used as an inversion for the index lookup tables.
 * \param[in] vec vector to search in
 * \param[in] val value to search for
 */
static std::optional<ptrdiff_t> indexOf(gmx::ArrayRef<const int> vec, const int val)
{
    auto it = std::find(vec.begin(), vec.end(), val);
    if (it == vec.end())
    {
        return std::nullopt;
    }
    return std::distance(vec.begin(), it);
}

namespace gmx
{

/*! \brief Helper function to gather the positions of the NNP atoms from the input.
 *
 * \param[in] mmAtoms set of MM atoms
 * \param[in] positions positions of all atoms
 * \param[in] charges charges of all atoms
 * \returns positions and charges of the MM atoms
 */
static std::tuple<std::vector<RVec>, std::vector<real>>
getMMPositionsAndCharges(const std::unique_ptr<LocalAtomSet>& mmAtoms,
                         ArrayRef<const RVec>                 positions,
                         ArrayRef<const real>                 charges)
{
    // collect MM atom positions and charges
    // can't use lookup table here, because we need all MM atoms
    size_t numMM = mmAtoms->numAtomsLocal();

    // resize positions and charges vectors
    std::vector<RVec> mmPositions(numMM);
    std::vector<real> mmCharges(numMM);

    for (size_t i = 0; i < numMM; i++)
    {
        mmPositions[i] = positions[mmAtoms->localIndex()[i]];
        mmCharges[i]   = charges[mmAtoms->localIndex()[i]];
    }
    return std::make_tuple(mmPositions, mmCharges);
}

/*! Center positions of NN and MM atoms in the box.
 *
 * For treatment of the NNP-MM interactions, we assume that the embedding model expects
 * all atom positions to be centered around the NNP region.
 */
static void centerAtomPositions(ArrayRef<RVec> nnPositions,
                                ArrayRef<RVec> mmPositions,
                                const matrix&  box,
                                const PbcType& pbcType)
{
    t_pbc pbc;
    set_pbc(&pbc, pbcType, box);

    // center atom positions in the box around the NNP region
    // compute center of the NNP region
    RVec nnpCenter{ 0.0, 0.0, 0.0 };
    RVec dx;
    for (const auto& pos : nnPositions)
    {
        pbc_dx(&pbc, pos, nnPositions[0], dx);
        nnpCenter += dx;
    }
    nnpCenter        = nnpCenter / nnPositions.size() + nnPositions[0];
    RVec translation = RVec(box[0]) + RVec(box[1]) + RVec(box[2]);
    translation /= 2.0;
    translation -= nnpCenter;

    // apply translation to NNP and MM positions
    for (auto& pos : nnPositions)
    {
        pos += translation;
    }
    for (auto& pos : mmPositions)
    {
        pos += translation;
    }
    // put all atoms into the central box (they might be shifted out of it because of the translation)
    put_atoms_in_box(pbcType, box, nnPositions);
    put_atoms_in_box(pbcType, box, mmPositions);
}

NNPotForceProvider::NNPotForceProvider(const NNPotParameters& nnpotParameters,
                                       const MDLogger&        logger,
                                       const MpiComm&         mpiComm) :
    params_(nnpotParameters), inputToLocalIndex_(params_.numAtoms_, -1), logger_(logger), mpiComm_(mpiComm)
{
    // for now, dom dec is disabled with pair list input
    if (mpiComm_.isParallel())
    {
        if (params_.pairCutoff_ > 0.0)
        {
            GMX_THROW(NotImplementedError(
                    "NNPot with pair list input does not support domain decomposition"));
        }
        if (params_.embeddingScheme_ == NNPotEmbedding::ElectrostaticModel)
        {
            GMX_THROW(
                    NotImplementedError("Electrostatic embedding scheme not yet implemented for "
                                        "domain decomposition."));
        }
    }

    // initialize the neural network model
    std::filesystem::path modelPath(params_.modelFileName_);
    if (!std::filesystem::exists(modelPath))
    {
        GMX_THROW(FileIOError("Model file does not exist: " + params_.modelFileName_));
    }
    else if (modelPath.extension() == ".pt")
    {
        model_ = std::make_shared<TorchModel>(
                params_.modelFileName_, params_.embeddingScheme_, logger_, mpiComm_);
    }
    else
    {
        GMX_THROW(FileIOError("Unrecognized extension for model file: " + params_.modelFileName_));
    }
}

NNPotForceProvider::~NNPotForceProvider() {}

void NNPotForceProvider::calculateForces(const ForceProviderInput& fInput, ForceProviderOutput* fOutput)
{
    // Make sure inputs are available. Positions and atomic numbers are assumed to be always
    // necessary, and we also always supply box and pbc info, as they are available at no extra
    // cost. Other inputs are prepared ad-hoc.
    std::vector<RVec>    positions = gatherAtomPositions(fInput.x_);
    std::vector<RVec>    mmPositions;
    std::vector<real>    mmCharges;
    std::vector<int32_t> mmIndices;
    matrix               box;
    copy_mat(fInput.box_, box);

    // for electrostatic embedding, also get MM atom positions and charges
    if (params_.embeddingScheme_ == NNPotEmbedding::ElectrostaticModel)
    {
        mmIndices.assign(params_.mmIndices_.begin(), params_.mmIndices_.end());
        std::tie(mmPositions, mmCharges) =
                getMMPositionsAndCharges(params_.mmAtoms_, fInput.x_, fInput.chargeA_);
        // center positions of NN and MM atoms in the box
        centerAtomPositions(positions, mmPositions, box, *(params_.pbcType_));
    }

    // get link atom info
    std::vector<LinkFrontierAtom> linkFrontier(constructLinkFrontier(params_.linkFrontier_, positions));

    // prepare pairlist input if requested (non-zero cutoff)
    if (params_.pairCutoff_ > 0.0)
    {
        preparePairlistInput(positions, box);
    }

    model_->evaluateModel(&(fOutput->enerd_),
                          &(fOutput->forceWithVirial_),
                          inputToLocalIndex_,
                          mmIndices,
                          positions,
                          atomNumbers_,
                          pairlistForModel_,
                          shiftVectors_,
                          mmPositions,
                          mmCharges,
                          params_.nnpCharge_,
                          linkFrontier,
                          box,
                          *(params_.pbcType_));
}

void NNPotForceProvider::gatherAtomNumbersIndices(const MDModulesAtomsRedistributedSignal& signal)
{
    // create lookup table for local atom indices needed for hybrid ML/MM
    // -1 is used as a flag for atoms that are not local / part of the NN input
    // used to distribute forces to correct local indices as the NN input tensor does not contain all atoms
    const int numInput = params_.nnpAtoms_->numAtomsGlobal();

    inputToLocalIndex_.assign(numInput, -1);
    inputToGlobalIndex_.assign(numInput, -1);
    atomNumbers_.assign(numInput, 0);

    if (mpiComm_.isParallel())
    {
        GMX_RELEASE_ASSERT(signal.globalAtomIndices_.has_value(),
                           "Global atom indices must be provided when using domain decomposition.");
        auto      globalAtomIndices = signal.globalAtomIndices_.value();
        const int numLocalPlusHalo  = globalAtomIndices.size(); // includes halo atoms
        const int numLocal          = signal.x_.size();         // only local atoms on this rank
        localToInputIndex_.assign(numLocalPlusHalo, -1);

        for (int i = 0; i < numLocalPlusHalo; i++)
        {
            int globalIdx = globalAtomIndices[i];
            for (int j = 0; j < numInput; j++)
            {
                if (params_.nnpAtoms_->globalIndex()[j] == globalIdx)
                {
                    // only map input indices for home atoms
                    if (i < numLocal)
                    {
                        inputToLocalIndex_[j]  = i;
                        inputToGlobalIndex_[j] = globalIdx;
                        atomNumbers_[j]        = params_.atoms_.atom[globalIdx].atomnumber;
                    }
                    localToInputIndex_[i] = j;
                    break;
                }
            }
        }
        mpiComm_.sumReduce(numInput, atomNumbers_.data());
    }
    else
    {
        localToInputIndex_.assign(params_.numAtoms_, -1);
        for (int i = 0; i < numInput; i++)
        {
            int localIndex = params_.nnpAtoms_->localIndex()[i];
            int globalIdx = params_.nnpAtoms_->globalIndex()[params_.nnpAtoms_->collectiveIndex()[i]];
            inputToLocalIndex_[i]          = localIndex;
            inputToGlobalIndex_[i]         = globalIdx;
            localToInputIndex_[localIndex] = i;
            atomNumbers_[i]                = params_.atoms_.atom[globalIdx].atomnumber;
        }
    }
    // sanity check: make sure all atom numbers have been set
    GMX_RELEASE_ASSERT(std::count(atomNumbers_.begin(), atomNumbers_.end(), 0) == 0,
                       "Some atom numbers have not been set correctly.");
}

std::vector<RVec> NNPotForceProvider::gatherAtomPositions(ArrayRef<const RVec> positions) const
{
    // collect atom positions
    // at this point, we already have the atom numbers and indices, so we can fill the positions
    size_t numInput = inputToLocalIndex_.size();

    // initialize NN atom positions vector and fill according to lookup table
    std::vector<RVec> nnPositions(numInput, RVec{ 0.0, 0.0, 0.0 });
    for (size_t i = 0; i < numInput; i++)
    {
        // if value in lookup table is -1, the atom is not local to this rank
        if (inputToLocalIndex_[i] != -1)
        {
            nnPositions[i] = positions[inputToLocalIndex_[i]];
        }
    }
    // in case of dom dec, distribute positions to all ranks
    if (mpiComm_.isParallel())
    {
        // TODO: this should use DIM or its successor, but using DIM here causes conflicts with torch
        mpiComm_.sumReduce(3 * numInput, nnPositions.data()->as_vec());
    }

    return nnPositions;
}

std::vector<LinkFrontierAtom>
NNPotForceProvider::constructLinkFrontier(const std::vector<LinkFrontierAtom>& inputLinkFrontier,
                                          ArrayRef<RVec>                       positions)
{
    std::vector<LinkFrontierAtom> linkFrontier;
    linkFrontier.reserve(inputLinkFrontier.size());
    // the MM atom of the link is part of the input
    // we replace it with the link atom
    for (auto& ilink : inputLinkFrontier)
    {
        const int        globalIdxMM  = ilink.getMMIndex();
        const int        globalIdxNNP = ilink.getEmbeddedIndex();
        LinkFrontierAtom link(globalIdxNNP, globalIdxMM);

        // save input indices for force redistribution later
        const std::optional<ptrdiff_t> inputIdxMM  = indexOf(inputToGlobalIndex_, globalIdxMM);
        const std::optional<ptrdiff_t> inputIdxNNP = indexOf(inputToGlobalIndex_, globalIdxNNP);
        GMX_RELEASE_ASSERT(inputIdxNNP.has_value() && inputIdxMM.has_value(),
                           "Link frontier atoms must be part of the NNPot atom set");
        link.setInputIndices(inputIdxNNP.value(), inputIdxMM.value());

        // calculate and set link atom position
        const RVec posMM  = positions[inputIdxMM.value()];
        const RVec posNNP = positions[inputIdxNNP.value()];
        link.setPositions(posNNP, posMM);
        // update position of MM atom to link atom position
        positions[inputIdxMM.value()] = link.getLinkPosition();
        // overwrite atomic number of MM atom
        atomNumbers_[inputIdxMM.value()] = ilink.linkAtomNumber();
        linkFrontier.push_back(link);
    }
    return linkFrontier;
}

void NNPotForceProvider::setPairlist(const MDModulesPairlistConstructedSignal& signal)
{
    // New pair list constructed. Indices in the pairlist correspond to local atom indices.
    // We're interested in the excluded pairlist here: all NNP atoms have been excluded from the
    // short-ranged non-bonded calculations. However, not all excluded pairs are necessarily
    // NNP-atom pairs, so we still have to filter it.
    // TODO: figure out dom.dec. case.
    const auto& pairlist = signal.excludedPairlist_;

    const int numPairs = gmx::ssize(pairlist);
    filteredPairlist_.clear();
    filteredPairlist_.reserve(pairlist.size());
    for (int i = 0; i < numPairs; i++)
    {
        const auto atomPair = pairlist[i].first;

        // we only want to add pairs where both atoms are part of the NNP input
        // if any of the two (or more commonly both) is not, we skip this pair
        GMX_RELEASE_ASSERT(atomPair.first >= 0 && atomPair.first < gmx::ssize(localToInputIndex_),
                           "Invalid atom index");
        GMX_RELEASE_ASSERT(atomPair.second >= 0 && atomPair.second < gmx::ssize(localToInputIndex_),
                           "Invalid atom index");
        const int inputIdxA = localToInputIndex_[atomPair.first];
        const int inputIdxB = localToInputIndex_[atomPair.second];
        if (inputIdxA >= 0 && inputIdxB >= 0)
        {
            filteredPairlist_.push_back(pairlist[i]);
        }
    }
}

void NNPotForceProvider::preparePairlistInput(ArrayRef<const RVec> positions, const matrix& box)
{
    // precompute shifts
    std::array<RVec, c_numShiftVectors> shiftVecs;
    calc_shifts(box, shiftVecs);

    // The shift indices in the pairlist refer to the positions at pair search, which can differ
    // by lattice vectors from the positions passed to the model (e.g. after centering for
    // electrostatic embedding). So, we only use the pairlist to select candidate pairs and
    // determine the shifts by minimum image from the current positions.
    t_pbc pbc;
    set_pbc(&pbc, *(params_.pbcType_), box);

    // Any model that needs the pairlist input will also need the positions,
    // but we might just have an empty domain.
    GMX_RELEASE_ASSERT(!positions.empty() || mpiComm_.isParallel(), "Position vector is empty");

    const int numPairs = gmx::ssize(filteredPairlist_);
    pairlistForModel_.clear();
    pairlistForModel_.reserve(2 * numPairs);
    shiftVectors_.clear();
    shiftVectors_.reserve(numPairs);

    const real cutoffSquared = params_.pairCutoff_ * params_.pairCutoff_;
    for (int i = 0; i < numPairs; i++)
    {
        const auto& atomPair  = filteredPairlist_[i].first;
        const int   inputIdxA = localToInputIndex_[atomPair.first];
        const int   inputIdxB = localToInputIndex_[atomPair.second];

        RVec      dx;
        const int shiftIndex = pbc_dx_aiuc(&pbc, positions[inputIdxA], positions[inputIdxB], dx);

        // filter out pairs that are not within the user-defined cutoff
        if (norm2(dx) <= cutoffSquared)
        {
            pairlistForModel_.push_back(inputIdxA);
            pairlistForModel_.push_back(inputIdxB);
            shiftVectors_.push_back(shiftVecs[shiftIndex]);
        }
    }
    // sanity check
    GMX_RELEASE_ASSERT(pairlistForModel_.size() == shiftVectors_.size() * 2,
                       "Inconsistent pairlist and shift vector sizes");
}

} // namespace gmx
