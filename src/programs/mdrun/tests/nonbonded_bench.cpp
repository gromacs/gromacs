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

#include <functional>
#include <memory>
#include <string>

#include <gtest/gtest.h>

#include "gromacs/commandline/cmdlineoptionsmodule.h"
#include "gromacs/utility/stringutil.h"
#include "gromacs/utility/textreader.h"

#include "testutils/cmdlinetest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"

#include "moduletest.h"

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

} // namespace
} // namespace test
} // namespace gmx
