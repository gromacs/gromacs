/*
 * This file is part of the GROMACS molecular simulation package.
 *
 * Copyright 2026- The GROMACS Authors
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
 * Tests for the counting of the degrees of freedom in gmx grompp.
 *
 * \ingroup module_gmxpreprocess
 */
#include "gmxpre.h"

#include <filesystem>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>

#include <gtest/gtest.h>

#include "gromacs/fileio/tpxio.h"
#include "gromacs/gmxpreprocess/grompp.h"
#include "gromacs/gmxpreprocess/readir.h"
#include "gromacs/mdtypes/inputrec.h"
#include "gromacs/mdtypes/state.h"
#include "gromacs/topology/topology.h"
#include "gromacs/utility/real.h"
#include "gromacs/utility/textwriter.h"

#include "testutils/cmdlinetest.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"

namespace gmx
{
namespace test
{
namespace
{

//! Temperature coupling of all four waters together
const std::string c_coupleSystem = "tc-grps = System\ntau-t = 0.1\nref-t = 300\n";
//! Temperature coupling of the first water and the three others separately
const std::string c_coupleQMAndMM = "tc-grps = QM MM\ntau-t = 0.1 0.1\nref-t = 300 300\n";
//! QM/MM with the first water as the QM region
const std::string c_qmmm = "qmmm-cp2k-active = true\nqmmm-cp2k-qmgroup = QM\n";
//! No removal of the center-of-mass motion, which takes 3 degrees of freedom otherwise
const std::string c_noComRemoval = "comm-mode = None\n";

/*! \brief Runs grompp on four waters with \p mdpContents and reads the topology and the
 * input record back from the tpr file */
void runGromppOnFourWaters(const std::string& mdpContents, gmx_mtop_t* mtop, t_inputrec* ir)
{
    TestFileManager             fileManager;
    const std::filesystem::path mdpInputFileName = fileManager.getTemporaryFilePath("4water.mdp");
    TextWriter::writeFileFromString(mdpInputFileName, "integrator = md\ntcoupl = v-rescale\n" + mdpContents);
    // The QM group is the first water
    const std::filesystem::path indexFileName = fileManager.getTemporaryFilePath("4water.ndx");
    TextWriter::writeFileFromString(indexFileName,
                                    "[ System ]\n1 2 3 4 5 6 7 8 9 10 11 12\n[ QM ]\n1 2 3\n"
                                    "[ MM ]\n4 5 6 7 8 9 10 11 12\n");
    const std::filesystem::path tprFileName = fileManager.getTemporaryFilePath("4water.tpr");
    CommandLine                 caller;
    caller.append("grompp");
    caller.addOption("-f", mdpInputFileName.string());
    caller.addOption("-p", TestFileManager::getInputFilePath("4water.top").string());
    caller.addOption("-c", TestFileManager::getInputFilePath("4water.gro").string());
    caller.addOption("-n", indexFileName.string());
    caller.addOption("-o", tprFileName.string());
    caller.addOption("-po", fileManager.getTemporaryFilePath("4water-out.mdp").string());
    ASSERT_EQ(0, gmx_grompp(caller.argc(), caller.argv())) << "grompp failed";
    t_state state;
    read_tpx_state(tprFileName, ir, &state, mtop);
}

//! Returns the degrees of freedom of the temperature-coupling groups of \p ir
std::vector<real> degreesOfFreedomOfGroups(const t_inputrec& ir)
{
    return std::vector<real>(ir.opts.nrdf, ir.opts.nrdf + ir.opts.ngtc);
}

/*! \brief Runs grompp on four waters with \p mdpContents and returns the degrees of freedom
 * of the temperature-coupling groups */
std::vector<real> degreesOfFreedomOfFourWaters(const std::string& mdpContents)
{
    gmx_mtop_t mtop;
    t_inputrec ir;
    runGromppOnFourWaters(mdpContents, &mtop, &ir);
    return degreesOfFreedomOfGroups(ir);
}

/* QM/MM replaces the SETTLE of a water in the QM region by connection
 * bonds when grompp notifies it of the topology, so the degrees of freedom
 * are counted after that: the water gains the 3 that the SETTLE took. Four
 * waters with SETTLE have 4 * 6 - 3 = 21. */
TEST(GromppDegreesOfFreedomTest, CountsAfterMdModulesRemoveConstraints)
{
    EXPECT_EQ(std::vector<real>{ 21 }, degreesOfFreedomOfFourWaters(c_coupleSystem));
    EXPECT_EQ(std::vector<real>{ 24 }, degreesOfFreedomOfFourWaters(c_coupleSystem + c_qmmm));
}

/* Without the removal of the center-of-mass motion, the QM water gains
 * exactly the 3 degrees of freedom that its SETTLE took, from 6 to 9, and
 * the three other waters keep their 3 * 6 = 18. */
TEST(GromppDegreesOfFreedomTest, AddsToEachTemperatureCouplingGroupWhatMdModulesRemove)
{
    EXPECT_EQ((std::vector<real>{ 6, 18 }), degreesOfFreedomOfFourWaters(c_coupleQMAndMM + c_noComRemoval));
    EXPECT_EQ((std::vector<real>{ 9, 18 }),
              degreesOfFreedomOfFourWaters(c_coupleQMAndMM + c_noComRemoval + c_qmmm));
}

/* With a single group for the removal of the center-of-mass motion, its 3
 * degrees of freedom are taken from the temperature-coupling groups in
 * proportion to their counts, so a group with n of the N degrees of freedom
 * keeps n (N - 3) / N. With SETTLE on all four waters, the QM water has 6
 * of 24, so 5.25, and the others 18, so 15.75. In the QM region of QM/MM it
 * has 9 of 27, so 8, and the others 18, so 16. */
TEST(GromppDegreesOfFreedomTest, CountsAfterMdModulesRemoveConstraintsInEachTemperatureCouplingGroup)
{
    const std::vector<real> withoutQM = degreesOfFreedomOfFourWaters(c_coupleQMAndMM);
    const std::vector<real> withQM    = degreesOfFreedomOfFourWaters(c_coupleQMAndMM + c_qmmm);
    ASSERT_EQ(2U, withoutQM.size());
    ASSERT_EQ(2U, withQM.size());
    EXPECT_REAL_EQ(5.25, withoutQM[0]);
    EXPECT_REAL_EQ(15.75, withoutQM[1]);
    EXPECT_REAL_EQ(8, withQM[0]);
    EXPECT_REAL_EQ(16, withQM[1]);
}

//! Whether the center-of-mass motion is removed, and whether QM/MM is active
using CountAfterMdModulesParameters = std::tuple<bool, bool>;

//! Runs grompp with and without the removal of the center-of-mass motion and QM/MM
class GromppDegreesOfFreedomOfSystemTest : public ::testing::TestWithParam<CountAfterMdModulesParameters>
{
};

/* Of the 4 * 9 = 36 degrees of freedom of the waters, each SETTLE takes 3,
 * and the removal of the center-of-mass motion 3 or none. QM/MM replaces
 * one SETTLE, so 3 fewer are taken. Counting the topology that grompp wrote
 * gives the total and leaves the counts of the groups that grompp wrote,
 * which add up to the total, as there is at most one group for the removal
 * of the center-of-mass motion. */
TEST_P(GromppDegreesOfFreedomOfSystemTest, ReturnsTheTotalAfterMdModules)
{
    const auto [removeComMotion, useQmmm] = GetParam();
    const int numSettles                  = useQmmm ? 3 : 4;
    const int numDegreesOfFreedom         = 36 - 3 * numSettles - (removeComMotion ? 3 : 0);

    gmx_mtop_t mtop;
    t_inputrec ir;
    ASSERT_NO_FATAL_FAILURE(runGromppOnFourWaters(
            c_coupleQMAndMM + (removeComMotion ? "" : c_noComRemoval) + (useQmmm ? c_qmmm : ""), &mtop, &ir));
    const std::vector<real> written = degreesOfFreedomOfGroups(ir);
    EXPECT_REAL_EQ(numDegreesOfFreedom, countDegreesOfFreedomAfterMdModules(mtop, &ir));
    EXPECT_EQ(written, degreesOfFreedomOfGroups(ir));
    EXPECT_REAL_EQ(numDegreesOfFreedom, std::accumulate(written.begin(), written.end(), 0.0));
}

//! Names the test cases after their parameters
std::string namesOfCountAfterMdModulesTests(const testing::TestParamInfo<CountAfterMdModulesParameters>& info)
{
    const auto [removeComMotion, useQmmm] = info.param;
    return std::string(removeComMotion ? "WithComRemoval" : "WithoutComRemoval")
           + (useQmmm ? "_WithQmmm" : "_WithoutQmmm");
}

INSTANTIATE_TEST_SUITE_P(ComRemovalAndQmmm,
                         GromppDegreesOfFreedomOfSystemTest,
                         ::testing::Combine(::testing::Bool(), ::testing::Bool()),
                         namesOfCountAfterMdModulesTests);

} // namespace
} // namespace test
} // namespace gmx
