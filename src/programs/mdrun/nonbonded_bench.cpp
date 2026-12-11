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
 *
 * \brief This file contains the main function for the non-bonded kernel benchmark
 *
 * \author Berk Hess <hess@kth.se>
 */

#include "gmxpre.h"

#include "nonbonded_bench.h"

#include <memory>
#include <vector>

#include "gromacs/commandline/cmdlineoptionsmodule.h"
#include "gromacs/ewald/ewald_utils.h"
#include "gromacs/hardware/detecthardware.h"
#include "gromacs/hardware/hw_info.h"
#include "gromacs/nbnxm/benchmark/bench_setup.h"
#include "gromacs/options/basicoptions.h"
#include "gromacs/options/filenameoption.h"
#include "gromacs/options/ioptionscontainer.h"
#include "gromacs/options/optionfiletype.h"
#include "gromacs/selection/selectionoptionbehavior.h"
#include "gromacs/utility/arrayref.h"
#include "gromacs/utility/arraysize.h"
#include "gromacs/utility/basenetwork.h"
#include "gromacs/utility/enumerationhelpers.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/physicalnodecommunicator.h"
#include "gromacs/utility/real.h"

namespace gmx
{
class CommandLineModuleSettings;


namespace
{

class NonbondedBenchmark : public ICommandLineOptionsModule
{
public:
    NonbondedBenchmark() {}

    // From ICommandLineOptionsModule
    void init(CommandLineModuleSettings* /*settings*/) override {}
    void initOptions(IOptionsContainer* options, ICommandLineOptionsModuleSettings* settings) override;
    void optionsFinished() override;
    int  run() override;

private:
    int                            sizeFactor_ = 1;
    NbnxmKernelBenchOptions        benchmarkOptions_;
    std::unique_ptr<gmx_hw_info_t> hardwareInfo_;
};

void NonbondedBenchmark::initOptions(IOptionsContainer* options, ICommandLineOptionsModuleSettings* settings)
{
    std::vector<const char*> desc = {
        "[THISMODULE] runs benchmarks for one or more so-called Nbnxm",
        "non-bonded pair kernels, on the CPU or on a GPU, as selected",
        "with [TT]-backend[tt]. The non-bonded pair kernels are",
        "the most compute intensive part of MD simulations",
        "and usually comprise 60 to 90 percent of the runtime.",
        "For this reason they are highly optimized and several different",
        "setups are available to compute the same physical interactions.",
        "In addition, there are different physical treatments of Coulomb",
        "interactions and optimizations for atoms without Lennard-Jones",
        "interactions. Lennard-Jones interactions use a plain cut-off with",
        "one of three interaction modifiers, selected with",
        "[TT]-interactmodifier[tt]: potential shift, potential switch",
        "or force switch. The switch modifiers use a switch distance of",
        "0.8 times the cut-off. Only the potential-shift kernels use",
        "LJ combination rules, the switch kernels always use a full",
        "LJ parameter matrix, so [TT]-combrule[tt] does not affect them.",
        "LJ-PME is not supported in this tool.",
        "And finally, while force output is always necessary, energy output",
        "is only required at certain steps. In total there are",
        "60 relevant combinations of options for the CPU backend and 30 for the GPU backend, 36 or "
        "18 with potential shift",
        "and 24 or 12 with the switch modifiers. With the CPU backend,",
        "the combinations double when two different SIMD setups are",
        "supported. All combinations, apart from [TT]-energy[tt], can be run",
        "with a single invocation using the [TT]-all[tt] option.",
        "Note that [TT]-all[tt] also runs the switch modifiers with each",
        "combination rule, which times the same kernels.",
        "The behavior of each kernel is affected by caching behavior,",
        "which is determined by the hardware used together with the system size",
        "and the cut-off radius. The larger the number of atoms per thread,",
        "the more L1 cache is needed to avoid L1 cache misses.",
        "The cut-off radius mainly affects the data reuse: a larger cut-off",
        "results in more data reuse and makes the kernel less sensitive to cache",
        "misses.[PAR]",
        "OpenMP parallelization is used to utilize multiple hardware threads",
        "within a compute node. In these benchmarks there is no interaction",
        "between threads, apart from starting and closing a single OpenMP",
        "parallel region per iteration. Additionally, threads interact",
        "through sharing and evicting data from shared caches.",
        "The number of threads to use is set with the [TT]-nt[tt] option.",
        "Thread affinity is important, especially with SMT and shared",
        "caches. Affinities can be set through the OpenMP library using",
        "the GOMP_CPU_AFFINITY environment variable.[PAR]",
        "The benchmark tool times one or more kernels by running them",
        "repeatedly for a number of iterations set by the [TT]-iter[tt]",
        "option. An initial, untimed kernel call is done to avoid additional",
        "initial cache misses. Times are measured with efficient,",
        "high accuracy cycle counters in the CPU. By default, with",
        "[TT]-time[tt], they are reported in microseconds. With",
        "[TT]-notime[tt] the cycle counts are reported, but note that these",
        "often do not correspond to actual clock cycles. For each kernel,",
        "the tool reports the total time, the time per iteration and the",
        "(total and useful) pair interactions per time unit, or, with",
        "[TT]-cycles[tt], the time per pair interaction.",
        "Because a cluster pair list is used instead of an atom pair list,",
        "interactions are also computed for some atom pairs that are beyond",
        "the cut-off distance. These pairs are not useful (except for",
        "additional buffering, but that is not of interest here),",
        "only a side effect of the cluster-pair setup. The SIMD 2xMM kernel",
        "has a higher useful pair ratio than the 4xM kernel due to a smaller",
        "cluster size, but a lower total pair throughput.",
        "The pairlist is built once and all iterations use the same",
        "coordinates, so the times are for a freshly built pairlist.",
        "In mdrun a pairlist is used for multiple steps while the atoms",
        "move, which makes the average kernel time a few percent higher.[PAR]",
        "With [TT]-backend gpu[tt], the kernels run on GPU 0, on the GPU",
        "selected with [TT]-device-id[tt], or on all compatible GPUs with",
        "[TT]-use-all-gpus[tt]. The pair search is done on the CPU, so the",
        "[TT]-nt[tt] option then only affects the pair search. The",
        "[TT]-simd[tt] and [TT]-halflj[tt] options are not used.",
        "The untimed initial kernel call also prunes and sorts the freshly",
        "built pairlist, as mdrun does after each pair search.",
        "The reported time is the host time over the whole timed loop,",
        "from before the first kernel launch until the GPU has finished",
        "the last kernel, divided by the number of iterations, so it",
        "includes the kernel launch overhead. The timed loop only contains",
        "kernel launches, no transfers between the host and the GPU.[PAR]",
        "It is best to run this, or for that matter any, benchmark",
        "with locked CPU and GPU clocks, as thermal throttling and",
        "clock boosting can significantly affect performance.",
        "If that is not an option, the [TT]-warmup[tt] option can be used",
        "to run untimed iterations before the timed iterations of each",
        "kernel to warm up the processor or GPU. GPUs need some time to",
        "ramp up their clocks, so the warmup iterations should take",
        "at least about one second.[PAR]",
        "The most relevant regime is between 0.1 to 1 millisecond per",
        "iteration. Thus it is useful to run with system sizes that cover",
        "both ends of this regime.[PAR]",
        "The [TT]-simd[tt] and [TT]-table[tt] options select different",
        "implementations to compute the same physics. The choice of these",
        "options should ideally be optimized for the target hardware.",
        "Historically, we only found tabulated Ewald correction to be useful",
        "on 2-wide SIMD or 4-wide SIMD without FMA support. As all modern",
        "architectures are wider and support FMA, we do not use tables by",
        "default. The only exceptions are kernels without SIMD, which only",
        "support tables. On GPUs, mdrun chooses between tabulated and",
        "analytical Ewald correction depending on the GPU. Here [TT]-table[tt]",
        "is a request on GPUs, which the environment variables",
        "GMX_GPU_NB_ANA_EWALD and GMX_GPU_NB_TAB_EWALD can override.",
        "The 'Ew. ex. corr.' column shows the correction that was used.",
        "Options [TT]-coulomb[tt], [TT]-combrule[tt], [TT]-interactmodifier[tt]",
        "and [TT]-halflj[tt] depend on the force field and composition of",
        "the simulated system.",
        "The optimization of computing Lennard-Jones interactions for only",
        "half of the atoms in a cluster is useful for water, which does not",
        "use Lennard-Jones on hydrogen atoms in most water models.",
        "In the MD engine, any clusters where at most half of the atoms",
        "have LJ interactions will automatically use this kernel.",
        "And finally, the [TT]-energy[tt] option selects the computation",
        "of energies, which are usually only needed infrequently."
    };

    settings->setHelpText(desc);

    static const EnumerationArray<NbnxmBenchMarkBackend, const char*> c_nbnxmBackendStrings = {
        { "cpu", "gpu" }
    };
    static const EnumerationArray<NbnxmBenchMarkCpuKernels, const char*> c_nbnxmSimdStrings = {
        { "auto", "no", "4xm", "2xmm" }
    };
    static const EnumerationArray<NbnxmBenchMarkGpuKernels, const char*> c_nbnxmGpuStrings = {
        { "auto", "default" }
    };
    static const EnumerationArray<NbnxmBenchMarkCombRule, const char*> c_combRuleStrings = {
        { "geometric", "lb", "none" }
    };
    static const EnumerationArray<NbnxmBenchMarkCoulomb, const char*> c_coulombTypeStrings = {
        { "ewald", "reaction-field" }
    };

    static const EnumerationArray<NbnxmBenchMarkInteractionModifiers, const char*> c_interactionModifierStrings = {
        { "PotShift", "PotSwitch", "ForceSwitch" }
    };

    options->addOption(
            IntegerOption("nt").store(&benchmarkOptions_.numThreads).description("The number of OpenMP threads to use, with -backend gpu only used for the pair search"));

    options->addOption(EnumOption<NbnxmBenchMarkBackend>("backend")
                               .store(&benchmarkOptions_.nbnxmBackend)
                               .enumValue(c_nbnxmBackendStrings)
                               .description("Calculation backend to use"));
    options->addOption(
            IntegerOption("size").store(&sizeFactor_).required().description("The system size is 3000 atoms times this value"));

    options->addOption(
            EnumOption<NbnxmBenchMarkCpuKernels>("simd")
                    .store(&benchmarkOptions_.nbnxmCpuSimd)
                    .enumValue(c_nbnxmSimdStrings)
                    .description(
                            "SIMD type for CPU backend, auto runs all supported SIMD setups or no "
                            "SIMD when SIMD is not supported"));
    options->addOption(EnumOption<NbnxmBenchMarkGpuKernels>("gpu")
                               .store(&benchmarkOptions_.nbnxmGpu)
                               .enumValue(c_nbnxmGpuStrings)
                               .description("GPU kernel to use for GPU backend, currently only "
                                            "supports single kernel type"));

    options->addOption(EnumOption<NbnxmBenchMarkCoulomb>("coulomb")
                               .store(&benchmarkOptions_.coulombType)
                               .enumValue(c_coulombTypeStrings)
                               .description("The functional form for the Coulomb interactions"));
    options->addOption(EnumOption<NbnxmBenchMarkInteractionModifiers>("interactmodifier")
                               .store(&benchmarkOptions_.interactionModifier)
                               .enumValue(c_interactionModifierStrings)
                               .description("The LJ interaction modifier, Coulomb always uses "
                                            "potential shift. The switch modifiers use a switch "
                                            "distance of 0.8 times the cut-off. Reported under "
                                            "the 'intmod.' column"));

    options->addOption(
            BooleanOption("table")
                    .store(&benchmarkOptions_.useTabulatedEwaldCorr)
                    .description("Use lookup table for Ewald correction instead of analytical. "
                                 "On GPUs this is a request, which GMX_GPU_NB_ANA_EWALD and "
                                 "GMX_GPU_NB_TAB_EWALD can override. Reported under the "
                                 "'Ew. ex. corr.' column, which shows what was used"));
    options->addOption(
            EnumOption<NbnxmBenchMarkCombRule>("combrule")
                    .store(&benchmarkOptions_.ljCombinationRule)
                    .enumValue(c_combRuleStrings)
                    .description("The LJ combination rule. Reported under the 'comb.' column"));
    options->addOption(
            BooleanOption("halflj").store(&benchmarkOptions_.useHalfLJOptimization).description("Use optimization for LJ on half of the atoms. Reported under the 'LJ' column. Not used for GPU backend."));
    options->addOption(BooleanOption("energy")
                               .store(&benchmarkOptions_.computeVirialAndEnergy)
                               .description("Compute energies in addition to forces"));
    options->addOption(
            BooleanOption("all").store(&benchmarkOptions_.doAll).description("Run all combinations of options for coulomb, halflj, combrule, interactmodifier, ewald correction"));
    options->addOption(RealOption("cutoff")
                               .store(&benchmarkOptions_.pairlistCutoff)
                               .description("Pair-list and interaction cut-off distance"));
    options->addOption(IntegerOption("iter")
                               .store(&benchmarkOptions_.numIterations)
                               .required()
                               .description("The number of iterations for each kernel"));
    options->addOption(
            IntegerOption("warmup").store(&benchmarkOptions_.numWarmupIterations).required().description("The number of untimed warmup iterations before the timed iterations of each kernel"));
    options->addOption(BooleanOption("cycles")
                               .store(&benchmarkOptions_.cyclesPerPair)
                               .description("Report time (or cycles) per pair instead of pairs "
                                            "per time (or cycle)"));
    options->addOption(
            BooleanOption("time").store(&benchmarkOptions_.reportTime).description("Report micro-seconds instead of cycles"));
    options->addOption(FileNameOption("o")
                               .filetype(OptionFileType::Csv)
                               .outputFile()
                               .store(&benchmarkOptions_.outputFile)
                               .defaultBasename("nonbonded-benchmark")
                               .description("Also output results in csv format"));
    options->addOption(
            BooleanOption("use-all-gpus")
                    .store(&benchmarkOptions_.useAllAvailableGpus)
                    .description(
                            "Run the benchmarks on all available GPUs instead of just device 0"));
    options->addOption(
            IntegerOption("device-id").store(&benchmarkOptions_.deviceId).description("Specific device ID to use when running on a GPU. Does nothing when running CPU only"));
}

void NonbondedBenchmark::optionsFinished()
{
    // We compute the Ewald coefficient here to avoid a dependency of the Nbnxm on the Ewald module
    const real ewald_rtol = 1e-5;
    benchmarkOptions_.ewaldcoeff_q = calc_ewaldcoeff_q(benchmarkOptions_.pairlistCutoff, ewald_rtol);
    // Just running -halflj itself doesn't work when running on the GPU backend, so we want to
    // provide a good error message early for the user
    if ((benchmarkOptions_.useHalfLJOptimization
         && benchmarkOptions_.nbnxmBackend == NbnxmBenchMarkBackend::GPU)
        && !benchmarkOptions_.doAll)
    {
        GMX_THROW(
                InconsistentInputError("Half LJ optimizations are not implemented for the GPU "
                                       "backend, so there is nothing to do!"));
    }
}

int NonbondedBenchmark::run()
{
    // heavy handed approach to handle device detection, but avoids having to
    // include device information here
    MPI_Comm                 communicator = GMX_LIB_MPI ? MPI_COMM_WORLD : MPI_COMM_NULL;
    PhysicalNodeCommunicator physicalNodeCommunicator(communicator, gmx_physicalnode_id_hash());
    hardwareInfo_ = gmx_detect_hardware(physicalNodeCommunicator, communicator);

    bench(sizeFactor_, benchmarkOptions_, *hardwareInfo_);

    return 0;
}

} // namespace

const char NonbondedBenchmarkInfo::name[] = "nonbonded-benchmark";
const char NonbondedBenchmarkInfo::shortDescription[] =
        "Benchmarking tool for the non-bonded pair kernels.";

ICommandLineOptionsModulePointer NonbondedBenchmarkInfo::create()
{
    return ICommandLineOptionsModulePointer(std::make_unique<NonbondedBenchmark>());
}

} // namespace gmx
