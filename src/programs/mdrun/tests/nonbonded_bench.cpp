/*
 * This file is part of the GROMACS molecular simulation package.
 *
 * Copyright 2018- The GROMACS Authors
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
 * This implements basic Nonbonded bench tests.
 *
 * \author Paul Bauer <paul.bauer.q@gmail.com>
 * \ingroup module_mdrun_integration_tests
 */
#include "gmxpre.h"

#include "programs/mdrun/nonbonded_bench.h"

#include "config.h"

#include <functional>

#include <gtest/gtest.h>

#include "gromacs/commandline/cmdlineoptionsmodule.h"
#include "gromacs/hardware/detecthardware.h"
#include "gromacs/hardware/device_management.h"
#include "gromacs/hardware/hw_info.h"
#include "gromacs/utility/basenetwork.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/gmxmpi.h"
#include "gromacs/utility/physicalnodecommunicator.h"

#include "testutils/cmdlinetest.h"
#include "testutils/testasserts.h"

namespace gmx
{
namespace test
{
namespace
{

TEST(NonbondedBenchTest, BasicEndToEndTest)
{
    const char* const command[] = { "nonbonded-benchmark" };
    CommandLine       cmdline(command);
    cmdline.addOption("-iter", 1);
    cmdline.addOption("-size", 1);
    cmdline.addOption("-warmup", 0);
    EXPECT_EQ(0,
              gmx::test::CommandLineTestHelper::runModuleFactory(
                      &gmx::NonbondedBenchmarkInfo::create, &cmdline));
}

TEST(NonbondedBenchTest, BasicEndToEndTestWithEnergy)
{
    const char* const command[] = { "nonbonded-benchmark" };
    CommandLine       cmdline(command);
    cmdline.addOption("-iter", 1);
    cmdline.addOption("-size", 1);
    cmdline.addOption("-warmup", 0);
    cmdline.addOption("-energy");
    EXPECT_EQ(0,
              gmx::test::CommandLineTestHelper::runModuleFactory(
                      &gmx::NonbondedBenchmarkInfo::create, &cmdline));
}

TEST(NonbondedBenchTest, EndToEndTestWithWarmup)
{
    const char* const command[] = { "nonbonded-benchmark" };
    CommandLine       cmdline(command);
    cmdline.addOption("-iter", 1);
    cmdline.addOption("-size", 1);
    cmdline.addOption("-warmup", 2);
    EXPECT_EQ(0,
              gmx::test::CommandLineTestHelper::runModuleFactory(
                      &gmx::NonbondedBenchmarkInfo::create, &cmdline));
}

TEST(NonbondedBenchTest, EndToEndTestWithInteractionModifiers)
{
    for (const char* const modifier : { "PotSwitch", "ForceSwitch" })
    {
        const char* const command[] = { "nonbonded-benchmark" };
        CommandLine       cmdline(command);
        cmdline.addOption("-iter", 1);
        cmdline.addOption("-size", 1);
        cmdline.addOption("-warmup", 0);
        cmdline.addOption("-interactmodifier", modifier);
        EXPECT_EQ(0, gmx::test::CommandLineTestHelper::runModuleFactory(&gmx::NonbondedBenchmarkInfo::create, &cmdline))
                << "with modifier " << modifier;
    }
}

#if GMX_GPU
bool haveCompatibleGpu()
{
    static const bool s_haveCompatibleGpu = []()
    {
        const auto hwinfo = gmx_detect_hardware(
                PhysicalNodeCommunicator{ MPI_COMM_WORLD, gmx_physicalnode_id_hash() }, MPI_COMM_WORLD);
        return !getCompatibleDevices(hwinfo->deviceInfoList).empty();
    }();
    return s_haveCompatibleGpu;
}

TEST(NonbondedBenchTest, BasicEndToEndGpuTest)
{
    if (!haveCompatibleGpu())
    {
        GTEST_SKIP() << "No compatible GPUs to test on.";
    }
    const char* const command[] = { "nonbonded-benchmark" };
    CommandLine       cmdline(command);
    cmdline.addOption("-iter", 1);
    cmdline.addOption("-size", 1);
    cmdline.addOption("-warmup", 0);
    cmdline.addOption("-backend", "gpu");
    EXPECT_EQ(0,
              gmx::test::CommandLineTestHelper::runModuleFactory(
                      &gmx::NonbondedBenchmarkInfo::create, &cmdline));
}

TEST(NonbondedBenchTest, BasicEndToEndGpuTestWithEnergy)
{
    if (!haveCompatibleGpu())
    {
        GTEST_SKIP() << "No compatible GPUs to test on.";
    }
    const char* const command[] = { "nonbonded-benchmark" };
    CommandLine       cmdline(command);
    cmdline.addOption("-iter", 1);
    cmdline.addOption("-size", 1);
    cmdline.addOption("-warmup", 0);
    cmdline.addOption("-backend", "gpu");
    cmdline.addOption("-energy");
    EXPECT_EQ(0,
              gmx::test::CommandLineTestHelper::runModuleFactory(
                      &gmx::NonbondedBenchmarkInfo::create, &cmdline));
}

TEST(NonbondedBenchTest, InvalidGpuIdGivesError)
{
    if (!haveCompatibleGpu())
    {
        GTEST_SKIP() << "No compatible GPUs to test on.";
    }
    const char* const command[] = { "nonbonded-benchmark" };
    CommandLine       cmdline(command);
    cmdline.addOption("-iter", 1);
    cmdline.addOption("-size", 1);
    cmdline.addOption("-warmup", 0);
    cmdline.addOption("-backend", "gpu");
    cmdline.addOption("-device-id", 1000);
    EXPECT_THROW_GMX(gmx::test::CommandLineTestHelper::runModuleFactory(
                             &gmx::NonbondedBenchmarkInfo::create, &cmdline),
                     InconsistentInputError);
}

TEST(NonbondedBenchTest, EndToEndTestWithGpuAndInteractionModifiers)
{
    if (!haveCompatibleGpu())
    {
        GTEST_SKIP() << "No compatible GPUs to test on.";
    }
    for (const char* const modifier : { "PotSwitch", "ForceSwitch" })
    {
        const char* const command[] = { "nonbonded-benchmark" };
        CommandLine       cmdline(command);
        cmdline.addOption("-iter", 1);
        cmdline.addOption("-size", 1);
        cmdline.addOption("-warmup", 0);
        cmdline.addOption("-interactmodifier", modifier);
        cmdline.addOption("-backend", "gpu");
        EXPECT_EQ(0, gmx::test::CommandLineTestHelper::runModuleFactory(&gmx::NonbondedBenchmarkInfo::create, &cmdline))
                << "with modifier " << modifier;
    }
}

#endif

} // namespace
} // namespace test
} // namespace gmx
