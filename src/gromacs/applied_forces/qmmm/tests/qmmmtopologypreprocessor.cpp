/*
 * This file is part of the GROMACS molecular simulation package.
 *
 * Copyright 2021- The GROMACS Authors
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
 * Tests for QMMMInputGenerator class for QMMM MDModule
 *
 * \author Dmitry Morozov <dmitry.morozov@jyu.fi>
 * \ingroup module_applied_forces
 */
#include "gmxpre.h"

#include <filesystem>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include "gromacs/applied_forces/qmmm/qmmm.h"
#include "gromacs/applied_forces/qmmm/qmmmoptions.h"
#include "gromacs/fileio/confio.h"
#include "gromacs/fileio/warninp.h"
#include "gromacs/gmxpreprocess/grompp.h"
#include "gromacs/mdrunutility/mdmodulesnotifiers.h"
#include "gromacs/mdtypes/imdpoptionprovider_test_helper.h"
#include "gromacs/pbcutil/pbc.h"
#include "gromacs/selection/indexutil.h"
#include "gromacs/topology/index.h"
#include "gromacs/topology/mtop_lookup.h"
#include "gromacs/topology/mtop_util.h"
#include "gromacs/topology/topology.h"
#include "gromacs/utility/arrayref.h"
#include "gromacs/utility/basedefinitions.h"
#include "gromacs/utility/keyvaluetree.h"
#include "gromacs/utility/keyvaluetreebuilder.h"
#include "gromacs/utility/logger.h"
#include "gromacs/utility/loggerbuilder.h"
#include "gromacs/utility/path.h"
#include "gromacs/utility/stringutil.h"
#include "gromacs/utility/textwriter.h"
#include "gromacs/utility/vec.h"
#include "gromacs/utility/vectypes.h"

#include "testutils/cmdlinetest.h"
#include "testutils/loggertest.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"

enum class PbcType : int;

namespace gmx
{

namespace test
{

class QMMMTopologyPreprocessorTest : public ::testing::Test
{
public:
    /*! \brief Generates tpr file from *.top and *.gro existing in the simulation database directory
     * and loads gmx_mtop_t from it
     */
    static std::unique_ptr<gmx_mtop_t> makeMtopFromFile(const std::string& fileName,
                                                        const std::string& mdpContent)
    {
        const std::filesystem::path simData =
                gmx::test::TestFileManager::getTestSimulationDatabaseDirectory();
        TestFileManager fileManager;

        // Generate empty mdp file
        const std::string mdpInputFileName = fileManager.getTemporaryFilePath(fileName + ".mdp").string();
        gmx::TextWriter::writeFileFromString(mdpInputFileName, mdpContent);

        // Generate tpr file
        const std::string tprName = fileManager.getTemporaryFilePath(fileName + ".tpr").string();
        {
            gmx::test::CommandLine caller;
            caller.append("grompp");
            caller.addOption("-f", mdpInputFileName);
            caller.addOption("-p", (simData / fileName).replace_extension(".top").string());
            caller.addOption("-c", (simData / fileName).replace_extension(".gro").string());
            caller.addOption("-o", tprName);
            EXPECT_EQ(0, gmx_grompp(caller.argc(), caller.argv()));
        }

        // Load topology
        bool                        fullTopology;
        PbcType                     pbcType;
        matrix                      box;
        std::unique_ptr<gmx_mtop_t> mtop(std::make_unique<gmx_mtop_t>());
        readConfAndTopology(tprName.c_str(), &fullTopology, mtop.get(), &pbcType, nullptr, nullptr, box);
        return mtop;
    }

    //! \brief Generates a default mdp values for NNPotOptions
    static KeyValueTreeObject nnpotBuildDefaultMdpValues()
    {
        // Prepare MDP inputs
        KeyValueTreeBuilder mdpValueBuilder;
        mdpValueBuilder.rootObject().addValue(std::string(QMMMModuleInfo::sc_name) + "-active",
                                              std::string("true"));
        return mdpValueBuilder.build();
    }

    //! \brief Creates an IndexGroupsAndNames object with the given atom indices
    static IndexGroupsAndNames indexGroupsAndNames(const std::vector<int>& qmIndices)
    {
        // Create an IndexGroupsAndNames object
        std::vector<IndexGroup> indexGroups;
        // "System" is the default group name for QMMM
        indexGroups.push_back({ "System", qmIndices });
        return IndexGroupsAndNames(indexGroups);
    }

    //! \brief Helper function to create a QMMMOptions object
    QMMMOptions buildDefaultOptions(const std::vector<int>& qmIndices, WarningHandler* wi)
    {
        QMMMOptions options;
        test::fillOptionsFromMdpValues(nnpotBuildDefaultMdpValues(), &options);
        options.setLogger(logHelper_.logger());
        options.setWarninp(wi);
        options.setQMMMGroupIndices(indexGroupsAndNames(qmIndices));
        return options;
    }

    /*! \brief Embeds the first of the four waters and returns the warning count
     *
     * \param[in] firstWaterCharge    charge added to the first water
     * \param[in] qmCharge            charge of the QM region given in the mdp options
     * \param[in] chargeScalingFactor factor by which grompp scaled the charges in the topology
     */
    int warningCountWithFirstWaterCharge(const real firstWaterCharge, const int qmCharge, const double chargeScalingFactor)
    {
        // All four waters share the molecule type, which doesn't matter here, because
        // only the first one is embedded
        std::unique_ptr<gmx_mtop_t> mtop = makeMtopFromFile("4water", "");
        mtop->moltype[0].atoms.atom[0].q += firstWaterCharge;

        KeyValueTreeBuilder mdpValueBuilder;
        mdpValueBuilder.rootObject().addValue(std::string(QMMMModuleInfo::sc_name) + "-active",
                                              std::string("true"));
        mdpValueBuilder.rootObject().addValue(std::string(QMMMModuleInfo::sc_name) + "-qmcharge",
                                              std::to_string(qmCharge));
        WarningHandler wi(true, 0);
        QMMMOptions    options;
        test::fillOptionsFromMdpValues(mdpValueBuilder.build(), &options);
        options.setLogger(logHelper_.logger());
        options.setWarninp(&wi);
        options.setChargeScalingFactor(MDModulesChargeScalingFactor{ chargeScalingFactor });
        options.setQMMMGroupIndices(indexGroupsAndNames({ 0, 1, 2 }));
        EXPECT_NO_THROW(options.modifyQMMMTopology(mtop.get()));
        return wi.warningCount();
    }

protected:
    LoggerTestHelper logHelper_;
};

TEST_F(QMMMTopologyPreprocessorTest, FourWatersFirstQMNoLink)
{
    // Reference input 4x SPCE waters from database 4waters.top (first one QM) and no Link atoms
    std::unique_ptr<gmx_mtop_t> mtop      = makeMtopFromFile("4water", "");
    std::vector<int>            qmIndices = { 0, 1, 2 };

    // Create NNPotOptions object and set required things
    WarningHandler wi(true, 0);
    QMMMOptions    options = buildDefaultOptions(qmIndices, &wi);

    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info, "QMMM Interface with CP2K is active, topology was modified!");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Number of embedded QM atoms: 3\nNumber of regular atoms: 9\n");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Total charge of the classical system \\(before modifications\\): 0.00000");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info,
                                        "Classical charge removed from embedded atoms: 0.00000\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of exclusions made: 3\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info,
                                        "Number of settles removed: 1 \\(replaced by 2 "
                                        "InteractionFunction::ConnectBonds\\) \n");
    EXPECT_NO_THROW(options.modifyQMMMTopology(mtop.get()));
}

TEST_F(QMMMTopologyPreprocessorTest, QMChargeMatchesScaledClassicalCharges)
{
    // The charge-scaling-factor of AMBER14SB and AMBER19SB, and one far from 1
    for (const double factor : { 0.99998268990523353, 0.5 })
    {
        SCOPED_TRACE(formatString("With charge-scaling-factor %.17g", factor));
        EXPECT_EQ(warningCountWithFirstWaterCharge(factor, 1, factor), 0);
        EXPECT_EQ(warningCountWithFirstWaterCharge(-2 * factor, -2, factor), 0);
    }
}

TEST_F(QMMMTopologyPreprocessorTest, QMChargeDifferentFromClassicalChargesGivesWarning)
{
    constexpr double c_amberChargeScalingFactor = 0.99998268990523353;
    // Scaled charges, but grompp didn't scale them
    EXPECT_EQ(warningCountWithFirstWaterCharge(c_amberChargeScalingFactor, 1, 1.0), 1);
    // Unscaled charges, but grompp scaled them
    EXPECT_EQ(warningCountWithFirstWaterCharge(1, 1, c_amberChargeScalingFactor), 1);
    // A wrong charge of the QM region
    EXPECT_EQ(warningCountWithFirstWaterCharge(c_amberChargeScalingFactor, 0, c_amberChargeScalingFactor), 1);
}

TEST_F(QMMMTopologyPreprocessorTest, FourWatersSeondAndForthQMNoLink)
{
    // Reference input 4x SPCE waters from database 4waters.top (second and forth are QM) and no Link atoms
    std::unique_ptr<gmx_mtop_t> mtop      = makeMtopFromFile("4water", "");
    std::vector<int>            qmIndices = { 3, 4, 5, 9, 10, 11 };

    // Create QMMMOptions object and set required things
    WarningHandler wi(true, 0);
    QMMMOptions    options = buildDefaultOptions(qmIndices, &wi);

    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info, "QMMM Interface with CP2K is active, topology was modified!");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Number of embedded QM atoms: 6\nNumber of regular atoms: 6\n");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Total charge of the classical system \\(before modifications\\): 0.00000");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info,
                                        "Classical charge removed from embedded atoms: 0.00000\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of exclusions made: 6\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info,
                                        "Number of settles removed: 2 \\(replaced by 4 "
                                        "InteractionFunction::ConnectBonds\\) \n");
    EXPECT_NO_THROW(options.modifyQMMMTopology(mtop.get()));
}

TEST_F(QMMMTopologyPreprocessorTest, FourWatersFirstQMWithLink)
{
    // Reference input 4x SPCE waters from database 4waters.top (first one QM) with Link atom
    std::unique_ptr<gmx_mtop_t> mtop      = makeMtopFromFile("4water", "");
    std::vector<int>            qmIndices = { 0, 1 };

    WarningHandler wi(true, 0);
    QMMMOptions    options = buildDefaultOptions(qmIndices, &wi);

    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info, "QMMM Interface with CP2K is active, topology was modified!");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Number of embedded QM atoms: 2\nNumber of regular atoms: 10\n");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Total charge of the classical system \\(before modifications\\): 0.00000");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info,
                                        "Classical charge removed from embedded atoms: -0.41000\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of exclusions made: 2\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info,
                                        "Number of settles removed: 1 \\(replaced by 2 "
                                        "InteractionFunction::ConnectBonds\\) \n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of link bonds added: 1\n");
    EXPECT_NO_THROW(options.modifyQMMMTopology(mtop.get()));
}

TEST_F(QMMMTopologyPreprocessorTest, AlanineDipeptideWithLinksNoConstraints)
{
    // Reference input alanine_vacuo.top
    std::unique_ptr<gmx_mtop_t> mtop      = makeMtopFromFile("alanine_vacuo", "");
    std::vector<int>            qmIndices = { 8, 9, 10, 11, 12, 13 };

    WarningHandler wi(true, 0);
    QMMMOptions    options = buildDefaultOptions(qmIndices, &wi);

    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info, "QMMM Interface with CP2K is active, topology was modified!");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Number of embedded QM atoms: 6\nNumber of regular atoms: 16\n");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Total charge of the classical system \\(before modifications\\): 0.00000");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info,
                                        "Classical charge removed from embedded atoms: 0.11440\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of exclusions made: 6\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of bonds removed: 8\n");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Number of InteractionFunction::ConnectBonds \\(type 5 bonds\\) added: 5\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of angles removed: 11\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info,
                                        "Number of dihedrals removed: 9\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of link bonds added: 2\n");
    EXPECT_NO_THROW(options.modifyQMMMTopology(mtop.get()));
}

TEST_F(QMMMTopologyPreprocessorTest, AlanineDipeptideWithLinksWithConstraints)
{
    // Reference input alanine_vacuo.top with constraints=all-bonds
    std::unique_ptr<gmx_mtop_t> mtop = makeMtopFromFile("alanine_vacuo", "constraints = all-bonds");
    std::vector<int>            qmIndices = { 8, 9, 10, 11, 12, 13 };

    WarningHandler wi(true, 0);
    QMMMOptions    options = buildDefaultOptions(qmIndices, &wi);

    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info, "QMMM Interface with CP2K is active, topology was modified!");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Number of embedded QM atoms: 6\nNumber of regular atoms: 16\n");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Total charge of the classical system \\(before modifications\\): 0.00000");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info,
                                        "Classical charge removed from embedded atoms: 0.11440\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of exclusions made: 6\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of bonds removed: 3\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of angles removed: 11\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info,
                                        "Number of dihedrals removed: 9\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of link bonds added: 2\n");
    EXPECT_NO_THROW(options.modifyQMMMTopology(mtop.get()));

    // expect two warnings about constrained bonds and qm system charge
    ASSERT_EQ(wi.warningCount(), 2);
}

TEST_F(QMMMTopologyPreprocessorTest, RemovingQMVsites)
{
    // Reference input vistes_test.top
    std::unique_ptr<gmx_mtop_t> mtop = makeMtopFromFile("vsite_test", "");
    std::vector<int> qmIndices       = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15 };

    WarningHandler wi(true, 0);
    QMMMOptions    options = buildDefaultOptions(qmIndices, &wi);

    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info, "QMMM Interface with CP2K is active, topology was modified!");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Number of embedded QM atoms: 16\nNumber of regular atoms: 10\n");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Total charge of the classical system \\(before modifications\\): 0.00000");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info,
                                        "Classical charge removed from embedded atoms: 0.00000\n");
    // The two VsiteN sites count as 3 + 5 here, as the preprocessor counts every constructing
    // atom of a VsiteN site as a separate virtual site.
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Note: There are 16 virtual sites found, which are built from embedded atoms only. "
            "Classical charges on them have been removed as well.\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of exclusions made: 16\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of bonds removed: 28\n");
    logHelper_.expectEntryMatchingRegex(
            MDLogger::LogLevel::Info,
            "Number of InteractionFunction::ConnectBonds \\(type 5 bonds\\) added: 15\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info, "Number of angles removed: 14\n");
    logHelper_.expectEntryMatchingRegex(MDLogger::LogLevel::Info,
                                        "Number of dihedrals removed: 13\n");
    EXPECT_NO_THROW(options.modifyQMMMTopology(mtop.get()));
}

} // namespace test

} // namespace gmx
