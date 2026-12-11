/*
 * This file is part of the GROMACS molecular simulation package.
 *
 * Copyright 2019- The GROMACS Authors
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
 * This file defines functions for setting up kernel benchmarks
 *
 * \author Berk Hess <hess@kth.se>
 * \ingroup module_nbnxm
 */

#include "gmxpre.h"

#include "bench_setup.h"

#include <cmath>
#include <cstdint>
#include <cstdio>

#include <algorithm>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "gromacs/fileio/readinp.h"
#include "gromacs/gmxlib/nrnb.h"
#include "gromacs/gpu_utils/binary_information.h"
#include "gromacs/gpu_utils/device_stream_manager.h"
#include "gromacs/gpu_utils/hostallocator.h"
#include "gromacs/hardware/device_management.h"
#include "gromacs/hardware/hw_info.h"
#include "gromacs/math/units.h"
#include "gromacs/mdlib/dispersioncorrection.h"
#include "gromacs/mdlib/force_flags.h"
#include "gromacs/mdlib/forcerec.h"
#include "gromacs/mdlib/gmx_omp_nthreads.h"
#include "gromacs/mdtypes/enerdata.h"
#include "gromacs/mdtypes/forcerec.h"
#include "gromacs/mdtypes/interaction_const.h"
#include "gromacs/mdtypes/locality.h"
#include "gromacs/mdtypes/md_enums.h"
#include "gromacs/mdtypes/simulation_workload.h"
#include "gromacs/nbnxm/atomdata.h"
#include "gromacs/nbnxm/gpu_data_mgmt.h"
#include "gromacs/nbnxm/nbnxm.h"
#include "gromacs/nbnxm/nbnxm_enums.h"
#include "gromacs/nbnxm/nbnxm_geometry.h"
#include "gromacs/nbnxm/nbnxm_gpu.h"
#include "gromacs/nbnxm/nbnxm_simd.h"
#include "gromacs/nbnxm/pairlistparams.h"
#include "gromacs/nbnxm/pairlistset.h"
#include "gromacs/nbnxm/pairlistsets.h"
#include "gromacs/nbnxm/pairsearch.h"
#include "gromacs/pbcutil/ishift.h"
#include "gromacs/pbcutil/pbc.h"
#include "gromacs/simd/simd.h"
#include "gromacs/timing/cyclecounter.h"
#include "gromacs/utility/arrayref.h"
#include "gromacs/utility/basedefinitions.h"
#include "gromacs/utility/enumerationhelpers.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/fatalerror.h"
#include "gromacs/utility/gmxassert.h"
#include "gromacs/utility/logger.h"
#include "gromacs/utility/range.h"
#include "gromacs/utility/stringutil.h"
#include "gromacs/utility/vec.h"
#include "gromacs/utility/vectypes.h"

#include "bench_system.h"

namespace gmx
{

//! Sanity checking for availability of compatible devices, don't run GPU kernels if not possible.
static std::optional<std::string> haveDeviceDetectionProblems(const gmx_hw_info_t& hwInfo)
{
    if (!isDeviceDetectionEnabled())
    {
        return "Device detection is not enabled";
    }

    std::string errorMessage;
    const bool  gpusCanBeDetected = isDeviceDetectionFunctional(&errorMessage);
    if (!gpusCanBeDetected)
    {
        return gmx::formatString("Detection of GPUs failed. The API reported:\n%s\n",
                                 errorMessage.c_str());
    }

    if (hwInfo.deviceInfoList.empty())
    {
        return "Detection of GPUs succeeded but no GPUs were found";
    }
    return {};
}

/*! \brief Returns the seconds per cycle, negative when not supported
 *
 * The calibration takes a second on some systems, so we only do it once.
 */
static double secondsPerCycle()
{
    static const double s_secondsPerCycle = gmx_cycles_calibrate(1.0);
    return s_secondsPerCycle;
}

/*! \brief Checks the kernel setup
 *
 * Returns an error string when the kernel is not available.
 */
static std::optional<std::string> checkKernelSetup(const NbnxmKernelBenchOptions& options,
                                                   const gmx_hw_info_t&           hwInfo)
{
    GMX_RELEASE_ASSERT(options.nbnxmBackend < NbnxmBenchMarkBackend::Count,
                       "Need a valid calculation backend");

    if (options.nbnxmBackend == NbnxmBenchMarkBackend::CPU)
    {

        GMX_RELEASE_ASSERT(options.nbnxmCpuSimd < NbnxmBenchMarkCpuKernels::Count
                                   && options.nbnxmCpuSimd != NbnxmBenchMarkCpuKernels::SimdAuto,
                           "We should have selected a valid SIMD kernel type at this point");
        // Check SIMD support
        if ((options.nbnxmCpuSimd != NbnxmBenchMarkCpuKernels::SimdNo && !GMX_SIMD)
#if !GMX_HAVE_NBNXM_SIMD_4XM
            || options.nbnxmCpuSimd == NbnxmBenchMarkCpuKernels::Simd4XM
#endif
#if !GMX_HAVE_NBNXM_SIMD_2XMM
            || options.nbnxmCpuSimd == NbnxmBenchMarkCpuKernels::Simd2XMM
#endif
        )
        {
            return "the requested SIMD kernel was not set up at configuration time";
        }
    }
#if !GMX_GPU
    if (options.nbnxmBackend == NbnxmBenchMarkBackend::GPU)
    {
        return "Can't run on the GPU if not a GPU build";
    }
#endif

    if (options.reportTime && secondsPerCycle() < 0)
    {
        return "the -time option is not supported on this system";
    }

    if (options.nbnxmBackend == NbnxmBenchMarkBackend::GPU)
    {
        return haveDeviceDetectionProblems(hwInfo);
    }

    return {};
}

//! Helper to translate between the different enumeration values.
static NbnxmKernelType translateBenchmarkEnum(const NbnxmBenchMarkCpuKernels& kernel)
{
    int kernelInt = static_cast<int>(kernel);
    return static_cast<NbnxmKernelType>(kernelInt);
}

/*! \brief Returns the kernel setup
 */
static NbnxmKernelSetup getKernelSetup(const NbnxmKernelBenchOptions& options, const gmx_hw_info_t& hwInfo)
{
    auto messageWhenInvalid = checkKernelSetup(options, hwInfo);
    GMX_RELEASE_ASSERT(!messageWhenInvalid, "Need valid options");

    NbnxmKernelSetup kernelSetup;

    if (options.nbnxmBackend == NbnxmBenchMarkBackend::GPU)
    {
        kernelSetup.kernelType         = NbnxmKernelType::Gpu8x8x8;
        kernelSetup.ewaldExclusionType = options.useTabulatedEwaldCorr ? EwaldExclusionType::Table
                                                                       : EwaldExclusionType::Analytical;
    }
    else
    {

        // The int enum options.nbnxmSimd is set up to match KernelType + 1
        kernelSetup.kernelType = translateBenchmarkEnum(options.nbnxmCpuSimd);
        // The plain-C kernel does not support analytical ewald correction
        if (kernelSetup.kernelType == NbnxmKernelType::Cpu4x4_PlainC)
        {
            kernelSetup.ewaldExclusionType = EwaldExclusionType::Table;
        }
        else
        {
            kernelSetup.ewaldExclusionType = options.useTabulatedEwaldCorr
                                                     ? EwaldExclusionType::Table
                                                     : EwaldExclusionType::Analytical;
        }
    }

    return kernelSetup;
}

//! Converts the benchmark interaction modifier enum to the corresponding NBNxM enum
static InteractionModifiers convertInteractionModifiers(const NbnxmBenchMarkInteractionModifiers interactionModifier)
{
    switch (interactionModifier)
    {
        case NbnxmBenchMarkInteractionModifiers::PotShift: return InteractionModifiers::PotShift;
        case NbnxmBenchMarkInteractionModifiers::PotSwitch: return InteractionModifiers::PotSwitch;
        case NbnxmBenchMarkInteractionModifiers::ForceSwitch:
            return InteractionModifiers::ForceSwitch;
        default: GMX_RELEASE_ASSERT(false, "Unhandled case");
    }

    return InteractionModifiers::None;
}

//! Return an interaction constants struct with members used in the benchmark set appropriately
static interaction_const_t setupInteractionConst(const NbnxmKernelBenchOptions& options)
{
    interaction_const_t ic;

    // The interaction modifier selected with -interactmodifier applies to the LJ interactions.
    // The switch modifiers need a switch distance, we use a typical ratio to the cut-off.
    const real c_switchDistanceFraction = static_cast<real>(0.8);

    ic.vdw.type           = VanDerWaalsType::Cut;
    ic.vdw.modifier       = convertInteractionModifiers(options.interactionModifier);
    ic.vdw.cutoff         = options.pairlistCutoff;
    ic.vdw.switchDistance = c_switchDistanceFraction * options.pairlistCutoff;
    ic.vdw                = setVdwModifierConstants(ic.vdw);

    ic.coulomb.type = (options.coulombType == NbnxmBenchMarkCoulomb::Pme ? CoulombInteractionType::Pme
                                                                         : CoulombInteractionType::RF);
    ic.coulomb.modifier = InteractionModifiers::PotShift;
    ic.coulomb.cutoff   = options.pairlistCutoff;

    // Reaction-field with reactionFieldPermitivity=inf
    // TODO: Replace by calc_rffac() after refactoring that
    ic.coulomb.reactionFieldCoefficient = 0.5 * std::pow(ic.coulomb.cutoff, -3);
    ic.coulomb.reactionFieldShift =
            1 / ic.coulomb.cutoff + ic.coulomb.reactionFieldCoefficient * gmx::square(ic.coulomb.cutoff);

    if (usingPmeOrEwald(ic.coulomb.type))
    {
        // Ewald coefficients, we ignore the potential shift
        GMX_RELEASE_ASSERT(options.ewaldcoeff_q > 0, "Ewald coefficient should be > 0");
        ic.coulomb.ewaldCoeff = options.ewaldcoeff_q;
        ic.coulombEwaldTables = std::make_unique<EwaldCorrectionTables>();
        init_interaction_const_tables(nullptr, &ic, 0, 0);
    }

    return ic;
}

//! Converts the benchmark LJ comb.rule. enum to the corresponding NBNxM enum
static LJCombinationRule convertLJCombinationRule(const NbnxmBenchMarkCombRule combRule)
{
    switch (combRule)
    {
        case NbnxmBenchMarkCombRule::RuleGeom: return LJCombinationRule::Geometric;
        case NbnxmBenchMarkCombRule::RuleLB: return LJCombinationRule::LorentzBerthelot;
        case NbnxmBenchMarkCombRule::RuleNone: return LJCombinationRule::None;
        default: GMX_RELEASE_ASSERT(false, "Unhandled case");
    }

    return LJCombinationRule::None;
}

//! Sets up and returns a Nbnxm object for the given benchmark options and system
static std::unique_ptr<nonbonded_verlet_t> setupNbnxmForBenchInstance(const NbnxmKernelBenchOptions& options,
                                                                      const BenchmarkSystem& system,
                                                                      const interaction_const_t& ic,
                                                                      const gmx_hw_info_t& hwInfo,
                                                                      gmx::DeviceStreamManager* deviceStreamManager)
{
    const bool                      useGpu = options.nbnxmBackend == NbnxmBenchMarkBackend::GPU;
    const gmx::HostAllocationPolicy hostAllocationPolicy =
            useGpu ? gmx::HostAllocationPolicy{ deviceStreamManager->context(), PinningPolicy::PinnedIfSupported }
                   : gmx::HostAllocationPolicy{};
    const int        numThreads  = options.numThreads;
    NbnxmKernelSetup kernelSetup = getKernelSetup(options, hwInfo);

    const bool haveMultipleDomains = false;

    std::optional<PairlistType> gpuPairlist;
    if (useGpu)
    {
        gpuPairlist = PairlistType::Hierarchical8x8x8;
    }


    PairlistParams pairlistParams(kernelSetup.kernelType, gpuPairlist, false, options.pairlistCutoff, false);
    pairlistParams.haveNonbondedFEGpu_ = false;


    auto pairSearch = std::make_unique<PairSearch>(
            PbcType::Xyz, false, nullptr, nullptr, pairlistParams.pairlistType, false, false, numThreads, hostAllocationPolicy);

    const int numEnergyGroups  = 1;
    const int numOutputBuffers = useGpu ? 1 : numThreads;
    auto      atomData         = std::make_unique<nbnxm_atomdata_t>(hostAllocationPolicy,
                                                       MDLogger(),
                                                       kernelSetup.kernelType,
                                                       convertLJCombinationRule(options.ljCombinationRule),
                                                       LJCombinationRule::None,
                                                       system.nonbondedParameters,
                                                       true,
                                                       numEnergyGroups,
                                                       numOutputBuffers);

    NbnxmGpu* gpu_nbv = nullptr;
    if (useGpu)
    {
        gpu_nbv = gpu_init(*deviceStreamManager,
                           &ic,
                           pairlistParams,
                           atomData.get(),
                           kernelSetup.ewaldExclusionType,
                           haveMultipleDomains,
                           std::nullopt);
    }

    // Balance the GPU list over the multiprocessors in the same way as mdrun
    const int minimumIlistCountForGpuBalancing =
            useGpu ? getMinimumIlistCountForGpuBalancing(gpu_nbv) : 0;
    auto pairlistSets = std::make_unique<PairlistSets>(
            pairlistParams, false, minimumIlistCountForGpuBalancing, hostAllocationPolicy);

    // Put everything together
    auto nbv = std::make_unique<nonbonded_verlet_t>(
            std::move(pairlistSets), std::move(pairSearch), std::move(atomData), kernelSetup, gpu_nbv);

    t_nrnb nrnb;

    GMX_RELEASE_ASSERT(!TRICLINIC(system.box), "Only rectangular unit-cells are supported here");
    const rvec lowerCorner = { 0, 0, 0 };
    const rvec upperCorner = { system.box[XX][XX], system.box[YY][YY], system.box[ZZ][ZZ] };

    ArrayRef<const int32_t> atomInfo;
    if (options.useHalfLJOptimization)
    {
        atomInfo = system.atomInfoOxygenVdw;
    }
    else
    {
        atomInfo = system.atomInfoAllVdw;
    }

    const real atomDensity = system.coordinates.size() / det(system.box);

    nbv->putAtomsOnGrid(system.box,
                        0,
                        lowerCorner,
                        upperCorner,
                        nullptr,
                        { 0, int(system.coordinates.size()) },
                        system.coordinates.size(),
                        atomDensity,
                        atomInfo,
                        system.coordinates,
                        nullptr);

    nbv->setAtomProperties(system.atomTypes, system.charges, atomInfo);

    if (useGpu)
    {
        gpu_init_atomdata(nbv->gpuNbv(), &nbv->nbat());
        // The GPU kernels need the shift vectors for periodic images
        nbnxm_atomdata_copy_shiftvec(false, system.forceRec.shift_vec, &nbv->nbat());
        gpu_upload_shiftvec(nbv->gpuNbv(), &nbv->nbat());
        gpu_copy_xq_to_gpu(nbv->gpuNbv(), &nbv->nbat(), AtomLocality::Local);
    }

    nbv->constructPairlist(InteractionLocality::Local, system.excls, false, 0, &nrnb);
    nbv->setupGpuShortRangeWork(nullptr, InteractionLocality::Local);

    return nbv;
}

//! Add the options instance to the list for all requested kernel SIMD types
static void expandSimdOptionAndPushBack(const NbnxmKernelBenchOptions&        options,
                                        const gmx_hw_info_t&                  hwInfo,
                                        std::vector<NbnxmKernelBenchOptions>* optionsList)
{
    if (options.nbnxmBackend == NbnxmBenchMarkBackend::CPU)
    {
        if (options.nbnxmCpuSimd == NbnxmBenchMarkCpuKernels::SimdAuto)
        {
            bool addedInstance = false;
#if GMX_HAVE_NBNXM_SIMD_4XM
            optionsList->push_back(options);
            optionsList->back().nbnxmCpuSimd = NbnxmBenchMarkCpuKernels::Simd4XM;
            optionsList->back().nbnxmBackend = NbnxmBenchMarkBackend::CPU;
            addedInstance                    = true;
#endif
#if GMX_HAVE_NBNXM_SIMD_2XMM
            optionsList->push_back(options);
            optionsList->back().nbnxmCpuSimd = NbnxmBenchMarkCpuKernels::Simd2XMM;
            optionsList->back().nbnxmBackend = NbnxmBenchMarkBackend::CPU;
            addedInstance                    = true;
#endif
            if (!addedInstance)
            {
                optionsList->push_back(options);
                optionsList->back().nbnxmCpuSimd = NbnxmBenchMarkCpuKernels::SimdNo;
                optionsList->back().nbnxmBackend = NbnxmBenchMarkBackend::CPU;
            }
        }
        else
        {
            optionsList->push_back(options);
        }
    }
    if (options.nbnxmBackend == NbnxmBenchMarkBackend::GPU)
    {
        if (options.useHalfLJOptimization)
        {
            // early return for this, as we don't use it on the GPU
            return;
        }
        if constexpr (GMX_GPU)
        {
            if (const auto detectionProblem = haveDeviceDetectionProblems(hwInfo))
            {
                GMX_THROW(InconsistentInputError(
                        "The GPU backend was requested, but no GPU can be used: " + *detectionProblem));
            }
            const std::vector<int> compatibleDeviceIds = getCompatibleDeviceIds(hwInfo.deviceInfoList);
            if (compatibleDeviceIds.empty())
            {
                GMX_THROW(InconsistentInputError(
                        "The GPU backend was requested, but no compatible GPU was found"));
            }
            if (options.useAllAvailableGpus)
            {
                for (auto id : compatibleDeviceIds)
                {
                    optionsList->push_back(options);
                    optionsList->back().nbnxmGpu     = NbnxmBenchMarkGpuKernels::Gpu;
                    optionsList->back().nbnxmBackend = NbnxmBenchMarkBackend::GPU;
                    optionsList->back().deviceId     = id;
                }
            }
            else
            {
                auto idInList = std::find(
                        compatibleDeviceIds.begin(), compatibleDeviceIds.end(), options.deviceId);
                if (idInList == compatibleDeviceIds.end())
                {
                    GMX_THROW(InconsistentInputError(formatString(
                            "GPU with ID %d is not available or not compatible. Compatible "
                            "GPU IDs: %s",
                            options.deviceId,
                            formatAndJoin(compatibleDeviceIds, ",", StringFormatter("%d")).c_str())));
                }
                optionsList->push_back(options);
                optionsList->back().nbnxmGpu     = NbnxmBenchMarkGpuKernels::Gpu;
                optionsList->back().nbnxmBackend = NbnxmBenchMarkBackend::GPU;
                optionsList->back().deviceId     = *idInList;
            }
        }
        else
        {
            GMX_UNUSED_VALUE(hwInfo);
            GMX_THROW(InconsistentInputError("The GPU backend requires a build with GPU support"));
        }
    }
}

//! Sets up and runs the requested benchmark instance and prints the results
static void setupAndRunInstance(const BenchmarkSystem&         system,
                                const NbnxmKernelBenchOptions& options,
                                const gmx_hw_info_t&           gmxHardwareInfo)
{
    // Generate an, accurate, estimate of the number of non-zero pair interactions
    const real atomDensity = system.coordinates.size() / det(system.box);
    const real numPairsWithinCutoff =
            atomDensity * 4.0 / 3.0 * M_PI * std::pow(options.pairlistCutoff, 3);
    const real numUsefulPairs = system.coordinates.size() * 0.5 * (numPairsWithinCutoff + 1);

    const bool useGpu = options.nbnxmBackend == NbnxmBenchMarkBackend::GPU;
    // We set the interaction cut-off to the pairlist cut-off
    interaction_const_t ic = setupInteractionConst(options);

    auto messageWhenInvalid = checkKernelSetup(options, gmxHardwareInfo);
    if (messageWhenInvalid)
    {
        gmx_fatal(FARGS, "Requested kernel is unavailable because %s.", messageWhenInvalid->c_str());
    }

    gmx::SimulationWorkload simulationWork;
    simulationWork.computeNonbonded = true;
    simulationWork.useGpuNonbonded  = useGpu;
    simulationWork.useGpuUpdate     = false;

    const bool useTiming = false;
    // This creates and activates a DeviceContext, which must already
    // be active so that possible pinned allocations can be made
    // correctly.
    std::unique_ptr<gmx::DeviceStreamManager> deviceStreamManager;
    if (useGpu)
    {
        deviceStreamManager = std::make_unique<DeviceStreamManager>(
                *gmxHardwareInfo.deviceInfoList[options.deviceId], simulationWork, useTiming);
    }

    std::unique_ptr<nonbonded_verlet_t> nbv = setupNbnxmForBenchInstance(
            options, system, ic, gmxHardwareInfo, deviceStreamManager.get());

    t_nrnb nrnb = { 0 };

    gmx_enerdata_t enerd(1, nullptr);

    StepWorkload stepWork;
    stepWork.computeForces = true;
    if (options.computeVirialAndEnergy)
    {
        stepWork.computeVirial = true;
        stepWork.computeEnergy = true;
    }

    const EnumerationArray<NbnxmBenchMarkCpuKernels, std::string> cpuKernelNames = {
        "auto", "no", "4xM", "2xMM"
    };

    const EnumerationArray<NbnxmBenchMarkGpuKernels, std::string> gpuKernelNames = { "auto",
                                                                                     "Gpu8x8x8" };

    const EnumerationArray<NbnxmBenchMarkCombRule, std::string> combruleNames = { "geom.",
                                                                                  "LB",
                                                                                  "none" };

    const EnumerationArray<NbnxmBenchMarkInteractionModifiers, std::string> interactionModifierNames = {
        "PotShift", "PotSwitch", "ForceSwitch"
    };


    const char* format = "%-7s %-4s %-5s %-12s %-12s %-12s";
    // The GPU module can override the requested Ewald correction type
    // (e.g. through environment variables), so ask the GPU module what is used.
    const bool useTabulatedEwaldCorr =
            useGpu ? !gpu_is_kernel_ewald_analytical(nbv->gpuNbv())
                   : (nbv->kernelSetup().ewaldExclusionType == EwaldExclusionType::Table);
    const char* ewaldCorr = (options.coulombType != NbnxmBenchMarkCoulomb::ReactionField)
                                    ? (useTabulatedEwaldCorr ? "table" : "analytical")
                                    : "N/A";
    fprintf(stdout,
            format,
            options.coulombType == NbnxmBenchMarkCoulomb::Pme ? "Ewald" : "RF",
            options.useHalfLJOptimization ? "half" : "all",
            combruleNames[options.ljCombinationRule].c_str(),
            useGpu ? gmx::formatString("%s %d", gpuKernelNames[options.nbnxmGpu].c_str(), options.deviceId)
                             .c_str()
                   : cpuKernelNames[options.nbnxmCpuSimd].c_str(),
            interactionModifierNames[options.interactionModifier].c_str(),
            ewaldCorr);

    if (!options.outputFile.empty())
    {
        const char* csvFormat =
                "\"%d\",\"%zu\",\"%g\",\"%d\",\"%d\",\"%s\",\"%s\",\"%s\",\"%s\",\"%s\","
                "\"%s\",\"%s\",";

        fprintf(system.csv,
                csvFormat,
#if GMX_SIMD
                (!useGpu && options.nbnxmCpuSimd != NbnxmBenchMarkCpuKernels::SimdNo) ? GMX_SIMD_REAL_WIDTH
                                                                                      : 0,
#else
                0,
#endif
                system.coordinates.size(),
                options.pairlistCutoff,
                options.numThreads,
                options.numIterations,
                options.computeVirialAndEnergy ? "yes" : "no",
                (options.coulombType != NbnxmBenchMarkCoulomb::ReactionField)
                        ? (useTabulatedEwaldCorr ? "table" : "analytical")
                        : "",
                options.coulombType == NbnxmBenchMarkCoulomb::Pme ? "Ewald" : "RF",
                options.useHalfLJOptimization ? "half" : "all",
                combruleNames[options.ljCombinationRule].c_str(),
                useGpu ? gmx::formatString("%s %d", gpuKernelNames[options.nbnxmGpu].c_str(), options.deviceId)
                                 .c_str()
                       : cpuKernelNames[options.nbnxmCpuSimd].c_str(),
                interactionModifierNames[options.interactionModifier].c_str());
    }

    auto runKernel = [&](const int clearForceBuffer)
    {
        nbv->dispatchNonbondedKernel(
                InteractionLocality::Local,
                ic,
                stepWork,
                clearForceBuffer,
                system.forceRec.shift_vec,
                enerd.grpp.energyGroupPairTerms[system.forceRec.haveBuckingham ? NonBondedEnergyTerms::BuckinghamSR
                                                                               : NonBondedEnergyTerms::LJSR],
                enerd.grpp.energyGroupPairTerms[NonBondedEnergyTerms::CoulombSR],
                &nrnb);
    };

    // Run pre-iteration to avoid cache misses. On the GPU the first iteration
    // also prunes and sorts the fresh pairlist, as in mdrun.
    GMX_RELEASE_ASSERT(!useGpu || options.numPreIterations > 0,
                       "The GPU pairlist needs to be pruned in a pre-iteration");
    for (int iter = 0; iter < options.numPreIterations; iter++)
    {
        runKernel(enbvClearFYes);
    }
    if (useGpu)
    {
        // Make the timed iterations use the pruned and sorted list without pruning again
        gpu_mark_pairlist_as_pruned(nbv->gpuNbv(), InteractionLocality::Local);
    }

    // Run the untimed warmup iterations in this instance, so that the
    // processor or GPU used here is warm, also when running on multiple devices.
    for (int iter = 0; iter < options.numWarmupIterations; iter++)
    {
        runKernel(enbvClearFNo);
    }

    const int          numIterations = options.numIterations;
    const PairlistSet& pairlistSet   = nbv->pairlistSets().pairlistSet(InteractionLocality::Local);
    const Index numPairs = pairlistSet.natpair_ljq_ + pairlistSet.natpair_lj_ + pairlistSet.natpair_q_;
    if (useGpu)
    {
        // Ensure the pre-iteration and warmup have completed before starting timing
        deviceStreamManager->synchronizeStream(gmx::DeviceStreamType::NonBondedLocal);
    }
    gmx_cycles_t cycles = gmx_cycles_read();
    for (int iter = 0; iter < numIterations; iter++)
    {
        // Run the kernel without force clearing
        runKernel(enbvClearFNo);
    }
    if (useGpu)
    {
        deviceStreamManager->synchronizeStream(gmx::DeviceStreamType::NonBondedLocal);
    }
    cycles = gmx_cycles_read() - cycles;
    double totalUnits;
    double unitsPerIter;
    double totalPairsRate;
    double usefulPairsRate;

    if (options.reportTime)
    {
        totalUnits      = static_cast<double>(cycles) * secondsPerCycle() * 1.e6;
        unitsPerIter    = totalUnits / options.numIterations;
        totalPairsRate  = options.cyclesPerPair ? totalUnits / (options.numIterations * numPairs)
                                                : (options.numIterations * numPairs) / totalUnits;
        usefulPairsRate = options.cyclesPerPair
                                  ? totalUnits / (options.numIterations * numUsefulPairs)
                                  : (options.numIterations * numUsefulPairs) / totalUnits;

        fprintf(stdout, "%13.2f %13.3f %10.3f %10.3f\n", totalUnits, unitsPerIter, totalPairsRate, usefulPairsRate);
    }
    else
    {
        const double dCycles = static_cast<double>(cycles);
        totalUnits           = dCycles * 1e-6;
        unitsPerIter         = totalUnits / options.numIterations;
        totalPairsRate       = options.cyclesPerPair ? dCycles / (options.numIterations * numPairs)
                                                     : (options.numIterations * numPairs) / dCycles;
        usefulPairsRate = options.cyclesPerPair ? dCycles / (options.numIterations * numUsefulPairs)
                                                : (options.numIterations * numUsefulPairs) / dCycles;

        fprintf(stdout, "%10.3f %10.4f %8.4f %8.4f\n", totalUnits, unitsPerIter, totalPairsRate, usefulPairsRate);
    }

    if (!options.outputFile.empty())
    {
        fprintf(system.csv, "\"%.3f\",\"%.4f\",\"%.4f\",\"%.4f\"\n", totalUnits, unitsPerIter, totalPairsRate, usefulPairsRate);
    }
}

void bench(const int sizeFactor, const NbnxmKernelBenchOptions& options, const gmx_hw_info_t& gmxHardwareInfo)
{
    // We don't want to call gmx_omp_nthreads_init(), so we init what we need
    gmx_omp_nthreads_set(ModuleMultiThread::Pairsearch, options.numThreads);
    gmx_omp_nthreads_set(ModuleMultiThread::Nonbonded, options.numThreads);

    const BenchmarkSystem system(sizeFactor, options.outputFile);

    real minBoxSize = norm(system.box[XX]);
    for (int dim = YY; dim < DIM; dim++)
    {
        minBoxSize = std::min(minBoxSize, norm(system.box[dim]));
    }
    if (options.pairlistCutoff > 0.5 * minBoxSize)
    {
        gmx_fatal(FARGS, "The cut-off should be shorter than half the box size");
    }

    std::vector<NbnxmKernelBenchOptions> optionsList;
    if (options.doAll)
    {
        NbnxmKernelBenchOptions                                opt = options;
        EnumerationWrapper<NbnxmBenchMarkInteractionModifiers> interactionIter;
        for (auto interactionModifier : interactionIter)
        {
            opt.interactionModifier = interactionModifier;
            EnumerationWrapper<NbnxmBenchMarkCoulomb> coulombIter;
            for (auto coulombType : coulombIter)
            {
                opt.coulombType = coulombType;
                for (int halfLJ = 0; halfLJ <= 1; halfLJ++)
                {
                    opt.useHalfLJOptimization = (halfLJ == 1);
                    EnumerationWrapper<NbnxmBenchMarkCombRule> combRuleIter;
                    for (auto combRule : combRuleIter)
                    {
                        opt.ljCombinationRule = combRule;
                        if (opt.coulombType == NbnxmBenchMarkCoulomb::ReactionField)
                        {
                            expandSimdOptionAndPushBack(opt, gmxHardwareInfo, &optionsList);
                        }
                        else
                        {
                            EnumerationWrapper<YesNoType> tabulatedCorrIter;
                            for (auto tabulatedCorr : tabulatedCorrIter)
                            {
                                opt.useTabulatedEwaldCorr = tabulatedCorr == YesNoType::Yes;
                                expandSimdOptionAndPushBack(opt, gmxHardwareInfo, &optionsList);
                            }
                        }
                    }
                }
            }
        }
    }
    else
    {
        expandSimdOptionAndPushBack(options, gmxHardwareInfo, &optionsList);
    }
    GMX_RELEASE_ASSERT(!optionsList.empty(), "Expect at least on benchmark setup");

#if GMX_SIMD
    if (options.nbnxmBackend == NbnxmBenchMarkBackend::CPU
        && options.nbnxmCpuSimd != NbnxmBenchMarkCpuKernels::SimdNo)
    {
        fprintf(stdout, "SIMD width:           %d\n", GMX_SIMD_REAL_WIDTH);
    }
#endif
#if GMX_GPU
    if (options.nbnxmBackend != NbnxmBenchMarkBackend::CPU)
    {
        auto gpuDescriptionMap = gpuDescriptions();
        fprintf(stdout, "GPU support:          %s\n", gpuDescriptionMap.at("GPU support").c_str());
        if (const std::optional<std::string> description = nbnxmGpuClusteringDescription())
        {
            fprintf(stdout, "NBNxM GPU setup:      %s\n", description.value().c_str());
        }
    }
#endif
    fprintf(stdout, "System size:          %zu atoms\n", system.coordinates.size());
    fprintf(stdout, "Cut-off radius:       %g nm\n", options.pairlistCutoff);
    fprintf(stdout, "Number of threads:    %d\n", options.numThreads);
    fprintf(stdout, "Number of iterations: %d\n", options.numIterations);
    fprintf(stdout, "Compute energies:     %s\n", options.computeVirialAndEnergy ? "yes" : "no");
    printf("\n");

    const bool useGpu = optionsList[0].nbnxmBackend == NbnxmBenchMarkBackend::GPU;

    const std::string formatTime = formatString(
            "Coulomb LJ   comb. %s        intmod.      Ew. ex. corr.     usec         "
            "usec/it.   "
            "     ",
            useGpu ? "GPU  " : "SIMD ");
    const std::string formatCycles = formatString(
            "Coulomb LJ   comb. %s        intmod.      Ew. ex. corr.     Mcycles  "
            "Mcycles/it.   ",
            useGpu ? "GPU  " : "SIMD ");

    const char* unit     = options.reportTime ? "usec" : "Mcycles";
    const char* pairUnit = options.reportTime ? (options.cyclesPerPair ? "usec/pair" : "pairs/usec")
                                              : (options.cyclesPerPair ? "cycles/pair" : "pairs/cycle");
    const std::string csvFormat = formatString(
            "\"width\",\"atoms\",\"cut-off radius\",\"threads\",\"iter\",\"compute "
            "energy\",\"Ewald excl. "
            "corr.\",\"Coulomb\",\"LJ\",\"comb\",%s,\"intmod\",\"%s\",\"%s/"
            "it\",\"total %s\",\"useful %s\"\n",
            useGpu ? "\"GPU\"" : "\"SIMD\"",
            unit,
            unit,
            pairUnit,
            pairUnit);

    if (options.reportTime)
    {
        fprintf(stdout, "%s%s\n", formatTime.c_str(), options.cyclesPerPair ? "usec/pair" : "pairs/usec");
        if (!options.outputFile.empty())
        {
            fprintf(system.csv, "%s", csvFormat.c_str());
        }
        fprintf(stdout,
                "                                                                             "
                "           total      "
                "useful\n");
    }
    else
    {
        fprintf(stdout, "%s%s\n", formatCycles.c_str(), options.cyclesPerPair ? "cycles/pair" : "pairs/cycle");
        if (!options.outputFile.empty())
        {
            fprintf(system.csv, "%s", csvFormat.c_str());
        }
        fprintf(stdout,
                "                                                                             "
                "           total    "
                "useful\n");
    }

    for (const auto& optionsInstance : optionsList)
    {
        setupAndRunInstance(system, optionsInstance, gmxHardwareInfo);
    }

    if (!options.outputFile.empty())
    {
        std::fclose(system.csv);
    }
}

} // namespace gmx
