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
 * Tests for grompp directives parsing
 *
 * \author Eliane Briand <eliane@br.iand.fr>
 */

#include "gmxpre.h"

#include <cmath>

#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <gtest/gtest.h>

#include "gromacs/fileio/tpxio.h"
#include "gromacs/gmxpreprocess/gmxcpp.h"
#include "gromacs/gmxpreprocess/grompp.h"
#include "gromacs/mdtypes/inputrec.h"
#include "gromacs/mdtypes/state.h"
#include "gromacs/topology/ifunc.h"
#include "gromacs/topology/topology.h"
#include "gromacs/utility/futil.h"
#include "gromacs/utility/stringutil.h"
#include "gromacs/utility/textreader.h"
#include "gromacs/utility/textwriter.h"

#include "testutils/cmdlinetest.h"
#include "testutils/conftest.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"
#include "testutils/textblockmatchers.h"

namespace gmx
{
namespace test
{
namespace
{

using gmx::test::CommandLine;
using gmx::test::TestFileManager;

enum class ExpectedResult
{
    Success,
    Death
};

class GromppDirectiveTest :
    public ::testing::TestWithParam<std::tuple<std::string, std::array<std::array<int, 4>, 2>>>
{
public:
    GromppDirectiveTest() = default;

protected:
    gmx::test::TestFileManager fileManager_;
    std::string                mdpContentString_ =
            "title                   = Directive edge case test \n"
            "integrator              = md \n"
            "nsteps                  = 1 \n"
            "dt                      = 0.002 \n"
            "vdwtype                 = cutoff \n"
            "coulombtype             = cutoff \n"
            "tcoupl                  = no \n"
            "pcoupl                  = no \n"
            "pbc                     = xyz \n"
            "gen_vel                 = yes \n";
};

TEST_F(GromppDirectiveTest, edgeCaseAtomTypeNames)
{
    CommandLine cmdline;
    cmdline.addOption("grompp");

    const std::string mdpInputFileName = fileManager_.getTemporaryFilePath("directives.mdp").string();
    gmx::TextWriter::writeFileFromString(mdpInputFileName, mdpContentString_);
    cmdline.addOption("-f", mdpInputFileName);


    cmdline.addOption("-c", TestFileManager::getInputFilePath("directives.gro").string());
    cmdline.addOption("-p", TestFileManager::getInputFilePath("directives.top").string());

    std::string outTprFilename = fileManager_.getTemporaryFilePath("directives.tpr").string();
    cmdline.addOption("-o", outTprFilename);

    ASSERT_EQ(0, gmx_grompp(cmdline.argc(), cmdline.argv()));
    {
        gmx_mtop_t top_after;
        t_inputrec ir_after;
        t_state    state;
        read_tpx_state(outTprFilename, &ir_after, &state, &top_after);

        int indexInMoltype = top_after.molblock[0].type;

        // Check atomic numbers (or lack thereof coded as -1)
        ASSERT_EQ(top_after.moltype[indexInMoltype].atoms.nr, 8);
        EXPECT_EQ(top_after.moltype[indexInMoltype].atoms.atom[0].atomnumber, -1);
        EXPECT_EQ(top_after.moltype[indexInMoltype].atoms.atom[1].atomnumber, 6);
        EXPECT_EQ(top_after.moltype[indexInMoltype].atoms.atom[2].atomnumber, 7);
        EXPECT_EQ(top_after.moltype[indexInMoltype].atoms.atom[3].atomnumber, -1);
        EXPECT_EQ(top_after.moltype[indexInMoltype].atoms.atom[4].atomnumber, -1);
        EXPECT_EQ(top_after.moltype[indexInMoltype].atoms.atom[5].atomnumber, 6);
        EXPECT_EQ(top_after.moltype[indexInMoltype].atoms.atom[6].atomnumber, 7);
        EXPECT_EQ(top_after.moltype[indexInMoltype].atoms.atom[7].atomnumber, -1);
    }
}

TEST_F(GromppDirectiveTest, NoteOnDihedralNotSumToZero)
{
    CommandLine cmdline;
    cmdline.addOption("grompp");

    std::string mdpString = mdpContentString_;
    mdpString += "define = -DDIHEDRAL_SUM_NOT_ZERO";

    const std::string mdpInputFileName = fileManager_.getTemporaryFilePath("directives.mdp").string();
    gmx::TextWriter::writeFileFromString(mdpInputFileName, mdpString);
    cmdline.addOption("-f", mdpInputFileName);


    cmdline.addOption("-c", TestFileManager::getInputFilePath("directives.gro").string());
    cmdline.addOption("-p", TestFileManager::getInputFilePath("directives.top").string());

    std::string outTprFilename = fileManager_.getTemporaryFilePath("directives.tpr").string();
    cmdline.addOption("-o", outTprFilename);

    // We cannot directly check printing of a note, but we at least check that it terminates
    // successfully.
    EXPECT_EQ(gmx_grompp(cmdline.argc(), cmdline.argv()), 0);
}

TEST_F(GromppDirectiveTest, WarnOnDihedralSumDifferentForFreeEnergy)
{
    CommandLine cmdline;
    cmdline.addOption("grompp");

    std::string mdpString = mdpContentString_;
    mdpString +=
            "define = -DDIHEDRAL_SUM_DIFFERENT_STATEA_STATEB\n"
            "free-energy = yes\n"
            "init-lambda = 0.5";

    const std::string mdpInputFileName = fileManager_.getTemporaryFilePath("directives.mdp").string();
    gmx::TextWriter::writeFileFromString(mdpInputFileName, mdpString);
    cmdline.addOption("-f", mdpInputFileName);


    cmdline.addOption("-c", TestFileManager::getInputFilePath("directives.gro").string());
    cmdline.addOption("-p", TestFileManager::getInputFilePath("directives.top").string());

    std::string outTprFilename = fileManager_.getTemporaryFilePath("directives.tpr").string();
    cmdline.addOption("-o", outTprFilename);

    GMX_EXPECT_DEATH_IF_SUPPORTED(gmx_grompp(cmdline.argc(), cmdline.argv()),
                                  "undesired offset in dHdl values");
}

TEST_P(GromppDirectiveTest, LEaPImproperDihedralAtomReordering)
{
    CommandLine cmdline;
    cmdline.addOption("grompp");

    auto        testParam = GetParam();
    std::string mdpString = mdpContentString_;
    mdpString += std::get<0>(testParam);

    const std::string mdpInputFileName = fileManager_.getTemporaryFilePath("directives.mdp").string();
    gmx::TextWriter::writeFileFromString(mdpInputFileName, mdpString);
    cmdline.addOption("-f", mdpInputFileName);

    cmdline.addOption("-c", TestFileManager::getInputFilePath("directives.gro").string());
    cmdline.addOption("-p", TestFileManager::getInputFilePath("directives.top").string());

    std::string outTprFilename = fileManager_.getTemporaryFilePath("directives.tpr").string();
    cmdline.addOption("-o", outTprFilename);

    EXPECT_EQ(gmx_grompp(cmdline.argc(), cmdline.argv()), 0);
    {
        gmx_mtop_t top_after;
        t_inputrec ir_after;
        t_state    state;
        read_tpx_state(outTprFilename, &ir_after, &state, &top_after);

        int indexInMoltype = top_after.molblock[0].type;

        const int nDihedrals = 2;
        ASSERT_EQ(top_after.moltype[indexInMoltype]
                          .ilist[InteractionFunction::PeriodicImproperDihedrals]
                          .size(),
                  (1 + NRAL(InteractionFunction::PeriodicImproperDihedrals)) * nDihedrals);

        auto expectedAtomIndexes = std::get<1>(testParam);
        ASSERT_EQ(top_after.ffparams.functype[top_after.moltype[indexInMoltype]
                                                      .ilist[InteractionFunction::PeriodicImproperDihedrals]
                                                      .iatoms[0]],
                  InteractionFunction::PeriodicImproperDihedrals);
        ASSERT_EQ(top_after.moltype[indexInMoltype]
                          .ilist[InteractionFunction::PeriodicImproperDihedrals]
                          .iatoms[1],
                  expectedAtomIndexes[0][0]);
        ASSERT_EQ(top_after.moltype[indexInMoltype]
                          .ilist[InteractionFunction::PeriodicImproperDihedrals]
                          .iatoms[2],
                  expectedAtomIndexes[0][1]);
        ASSERT_EQ(top_after.moltype[indexInMoltype]
                          .ilist[InteractionFunction::PeriodicImproperDihedrals]
                          .iatoms[3],
                  expectedAtomIndexes[0][2]);
        ASSERT_EQ(top_after.moltype[indexInMoltype]
                          .ilist[InteractionFunction::PeriodicImproperDihedrals]
                          .iatoms[4],
                  expectedAtomIndexes[0][3]);

        ASSERT_EQ(top_after.ffparams.functype[top_after.moltype[indexInMoltype]
                                                      .ilist[InteractionFunction::PeriodicImproperDihedrals]
                                                      .iatoms[5]],
                  InteractionFunction::PeriodicImproperDihedrals);
        ASSERT_EQ(top_after.moltype[indexInMoltype]
                          .ilist[InteractionFunction::PeriodicImproperDihedrals]
                          .iatoms[6],
                  expectedAtomIndexes[1][0]);
        ASSERT_EQ(top_after.moltype[indexInMoltype]
                          .ilist[InteractionFunction::PeriodicImproperDihedrals]
                          .iatoms[7],
                  expectedAtomIndexes[1][1]);
        ASSERT_EQ(top_after.moltype[indexInMoltype]
                          .ilist[InteractionFunction::PeriodicImproperDihedrals]
                          .iatoms[8],
                  expectedAtomIndexes[1][2]);
        ASSERT_EQ(top_after.moltype[indexInMoltype]
                          .ilist[InteractionFunction::PeriodicImproperDihedrals]
                          .iatoms[9],
                  expectedAtomIndexes[1][3]);
    }
}

std::vector<std::tuple<std::string, std::array<std::array<int, 4>, 2>>> dihedralAtomOrderings = {
    { "define = -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_NOX", { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
    { "define = -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X1", { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
    { "define = -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X2", { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
    { "define = -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X4", { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
    { "define = -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X12", { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
    { "define = -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X14", { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
    { "define = -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X24", { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
    { "define = -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X124", { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
    { "define = -DPRETEND_TO_BE_FF19SB -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_NOX",
      { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
    { "define = -DPRETEND_TO_BE_FF19SB -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X1",
      { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
    { "define = -DPRETEND_TO_BE_FF19SB -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X2",
      { { { 0, 2, 1, 3 }, { 6, 4, 5, 7 } } } },
    { "define = -DPRETEND_TO_BE_FF19SB -DSTOP_PRETENDING -DIMPROPER_DIHEDRALS "
      "-DIMPROPER_DIHEDRAL_TYPE_X2",
      { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
    { "define = -DPRETEND_TO_BE_FF19SB -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X4",
      { { { 3, 1, 2, 0 }, { 7, 4, 6, 5 } } } },
    { "define = -DPRETEND_TO_BE_FF19SB -DSTOP_PRETENDING -DIMPROPER_DIHEDRALS "
      "-DIMPROPER_DIHEDRAL_TYPE_X4",
      { { { 3, 1, 2, 0 }, { 4, 6, 5, 7 } } } },
    { "define = -DPRETEND_TO_BE_FF19SB -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X12",
      { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
    { "define = -DPRETEND_TO_BE_FF19SB -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X14",
      { { { 0, 2, 1, 3 }, { 4, 7, 5, 6 } } } },
    { "define = -DPRETEND_TO_BE_FF19SB -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X24",
      { { { 3, 1, 2, 0 }, { 7, 4, 6, 5 } } } },
    { "define = -DPRETEND_TO_BE_FF19SB -DSTOP_PRETENDING -DIMPROPER_DIHEDRALS "
      "-DIMPROPER_DIHEDRAL_TYPE_X24",
      { { { 3, 1, 2, 0 }, { 4, 6, 5, 7 } } } },
    { "define = -DPRETEND_TO_BE_FF19SB -DIMPROPER_DIHEDRALS -DIMPROPER_DIHEDRAL_TYPE_X124",
      { { { 0, 2, 1, 3 }, { 4, 6, 5, 7 } } } },
};

INSTANTIATE_TEST_SUITE_P(DihedralAtomOrdering, GromppDirectiveTest, testing::ValuesIn(dihedralAtomOrderings));

class GromppCmapDirectiveTest :
    public ::testing::TestWithParam<std::tuple<std::string, ExpectedResult, std::string>>
{
public:
    GromppCmapDirectiveTest() = default;

protected:
    gmx::test::TestFileManager fileManager_;
    std::string                mdpContentString_ =
            "title                   = Directive edge case test \n"
            "integrator              = md \n"
            "nsteps                  = 1 \n"
            "dt                      = 0.002 \n"
            "vdwtype                 = cutoff \n"
            "coulombtype             = cutoff \n"
            "tcoupl                  = no \n"
            "pcoupl                  = no \n"
            "pbc                     = xyz \n"
            "gen_vel                 = yes \n";
};

TEST_P(GromppCmapDirectiveTest, AcceptValidAndErrorOnInvalidCMAP)
{
    auto testParam = GetParam();

    CommandLine cmdline;
    cmdline.addOption("grompp");

    std::string mdpString = mdpContentString_;
    mdpString += std::get<0>(testParam);

    const std::string mdpInputFileName =
            fileManager_.getTemporaryFilePath("directives-cmap.mdp").string();
    gmx::TextWriter::writeFileFromString(mdpInputFileName, mdpString);
    cmdline.addOption("-f", mdpInputFileName);


    cmdline.addOption("-c", TestFileManager::getInputFilePath("directives-cmap.gro").string());
    cmdline.addOption("-p", TestFileManager::getInputFilePath("directives-cmap.top").string());

    std::string outTprFilename = fileManager_.getTemporaryFilePath("directives-cmap.tpr").string();
    cmdline.addOption("-o", outTprFilename);

    switch (std::get<1>(testParam))
    {
        case ExpectedResult::Success:
            EXPECT_EQ(gmx_grompp(cmdline.argc(), cmdline.argv()), 0);
            break;
        case ExpectedResult::Death:
            GMX_EXPECT_DEATH_IF_SUPPORTED(gmx_grompp(cmdline.argc(), cmdline.argv()),
                                          std::get<2>(testParam));
            break;
        default: FAIL();
    }
}

std::vector<std::tuple<std::string, ExpectedResult, std::string>> cmapValidInputOutput = {
    { "",
      ExpectedResult::Death,
      "Unable to assign a cmap type to torsion between atoms 1 2 3 4 and 5" },
    { "define = -DNOT_A_CMAPTYPE",
      ExpectedResult::Death,
      "Unknown atomtype 1 found at position 5 in cmap type" },
    { "define = -DMATCHING_CMAPTYPE", ExpectedResult::Success, "" },
    { "define = -DMATCHING_CMAPTYPE_DOUBLESPACED", ExpectedResult::Success, "" },
    { "define = -DMATCHING_CMAPTYPE_PADDED", ExpectedResult::Success, "" },
    { "define = -DMATCHING_CMAPTYPE_TABBED", ExpectedResult::Success, "" },
    { "define = -DUNKNOWN_ATOMTYPE_IN_CMAPTYPE",
      ExpectedResult::Death,
      "Unknown bond_atomtype for Z in cmap atomtypes X Y X X Z" },
    { "define = -DTOO_MANY_ATOMTYPES_IN_CMAPTYPE",
      ExpectedResult::Death,
      "Invalid function type for cmap type: must be a number, found Y" },
    { "define = -DTOO_FEW_ATOMTYPES_IN_CMAPTYPE",
      ExpectedResult::Death,
      "Invalid function type for cmap type: must be 1" },
    { "define = -DINVALID_FUNCTYPE_IN_CMAPTYPE",
      ExpectedResult::Death,
      "Invalid function type for cmap type: must be 1" },
    { "define = -DRECTANGULAR_GRID_IN_CMAPTYPE",
      ExpectedResult::Death,
      "Not the same grid extent in x and y for cmap grid: x=2, y=3" },
    { "define = -DUNREAL_GRID_EXTENT_IN_CMAPTYPE",
      ExpectedResult::Death,
      "Invalid cmap-type grid extents in x and y dimensions: must be numbers,\n  found Tarydium" },
    { "define = -DTOO_FEW_GRID_PARAMETERS_IN_CMAPTYPE",
      ExpectedResult::Death,
      "Error in reading cmap parameter for atomtypes X Y X X Y: found 3,\n  expected 4" },
    { "define = -DTOO_MANY_GRID_PARAMETERS_IN_CMAPTYPE",
      ExpectedResult::Death,
      "One or more unread cmap parameters exist for atomtypes X Y X X Y" },
    { "define = -DUNREAL_GRID_PARAMETER_IN_CMAPTYPE",
      ExpectedResult::Death,
      "Invalid cmap parameters for atomtypes X Y X X Y: must be real numbers,\n  found Tarydium" },
    { "define = -DSOME_RESIDUE_NAMES_IN_CMAPTYPE",
      ExpectedResult::Death,
      "Incorrect format for cmap atomtypes X Y X X Y, residuetypes are required\n  for all 5 "
      "atomtypes or none" },
    { "define = -DMATCHING_RESIDUE_STARS_IN_CMAPTYPE", ExpectedResult::Success, "" },
    { "define = -DMATCHING_RESIDUE_NAMES_IN_CMAPTYPE", ExpectedResult::Success, "" },
    { "define = -DNONMATCHING_RESIDUE_NAMES_IN_CMAPTYPE",
      ExpectedResult::Death,
      "Unable to assign a cmap type to torsion between atoms 1 2 3 4 and 5" },
    { "define = -DNOT_A_CMAP_TORSION", ExpectedResult::Death, "Too few parameters on line" },
    { "define = -DINVALID_FUNCTYPE_IN_CMAP_TORSION",
      ExpectedResult::Death,
      "Invalid function type for cmap torsion: must be 1" },
    { "define = -DUSER_SPECIFIED_CMAPTYPE", ExpectedResult::Success, "" },
    { "define = -DUSER_SPECIFIED_CMAPTYPE_OUT_OF_BOUNDS",
      ExpectedResult::Death,
      "Unable to assign a cmap type to torsion between atoms 1 2 3 4 and 5" },
    { "define = -DUSER_SPECIFIED_NAMED_CMAPTYPES", ExpectedResult::Success, "" }, // both A and B grids resolved by name
    { "define = -DUSER_SPECIFIED_NUMBER_CMAPTYPES", ExpectedResult::Success, "" }, // A/B grids resolved by 1-based integer index
    { "define = -DUSER_SPECIFIED_NUMBER_UNNAMED_CMAPTYPE",
      ExpectedResult::Success,
      "" }, // unnamed cmaptype (old format, no name token) selectable by 1-based integer index
    { "define = -DUSER_SPECIFIED_MIXED_NAME_AND_INDEX",
      ExpectedResult::Death,
      "must both be names or both be indices" }, // mixing name and integer index is not allowed
    { "define = -DUSER_SPECIFIED_MIXED_INDEX_AND_NAME",
      ExpectedResult::Death,
      "must both be names or both be indices" }, // reverse: integer A + name B also rejected
    { "define = -DUSER_SPECIFIED_UNKNOWN_CMAP_NAME", ExpectedResult::Death, "name 'UNKNOWN' found" }, // unrecognised B-state name must trigger fatal error
    { "define = -DALL_CMAP_TYPES_MUST_USE_SAME_GRID_EXTENT",
      ExpectedResult::Death,
      "each CMAP must have the same grid extent" },
};

INSTANTIATE_TEST_SUITE_P(CMAPDefinesAndErrors, GromppCmapDirectiveTest, testing::ValuesIn(cmapValidInputOutput));

/*! \brief Test parameters for the charge scaling factor in the [ defaults ] directive
 *
 * 1st: preprocessor define selecting the [ defaults ] line in directives.top
 * 2nd: expected A-state charge of atom 5 (0.5 in the topology)
 * 3rd: expected B-state charge of atom 5 (0.25 in the topology)
 *
 * Atom 6 has the same charges with the opposite sign.
 */
using ChargeScalingFactorParams = std::tuple<std::string, double, double>;

class GromppDefaultsDirectiveTest : public ::testing::TestWithParam<ChargeScalingFactorParams>
{
public:
    GromppDefaultsDirectiveTest() = default;

protected:
    gmx::test::TestFileManager fileManager_;
    std::string                mdpContentString_ =
            "title                   = Defaults directive test \n"
            "integrator              = md \n"
            "nsteps                  = 1 \n"
            "dt                      = 0.002 \n"
            "vdwtype                 = cutoff \n"
            "coulombtype             = cutoff \n"
            "tcoupl                  = no \n"
            "pcoupl                  = no \n"
            "pbc                     = xyz \n"
            "gen_vel                 = yes \n"
            "free-energy             = yes \n"
            "init-lambda             = 0 \n";
};

TEST_P(GromppDefaultsDirectiveTest, ChargeScalingFactorIsAppliedToAllCharges)
{
    const auto [define, expectedChargeA, expectedChargeB] = GetParam();

    CommandLine cmdline;
    cmdline.addOption("grompp");

    const std::string mdpInputFileName = fileManager_.getTemporaryFilePath("directives.mdp").string();
    gmx::TextWriter::writeFileFromString(
            mdpInputFileName, mdpContentString_ + "define = -DCHARGES_WITH_B_STATE " + define);
    cmdline.addOption("-f", mdpInputFileName);

    cmdline.addOption("-c", TestFileManager::getInputFilePath("directives.gro").string());
    cmdline.addOption("-p", TestFileManager::getInputFilePath("directives.top").string());

    const std::string outTprFilename = fileManager_.getTemporaryFilePath("directives.tpr").string();
    cmdline.addOption("-o", outTprFilename);

    ASSERT_EQ(gmx_grompp(cmdline.argc(), cmdline.argv()), 0);
    {
        gmx_mtop_t top_after;
        t_inputrec ir_after;
        t_state    state;
        read_tpx_state(outTprFilename, &ir_after, &state, &top_after);

        const int      indexInMoltype = top_after.molblock[0].type;
        const t_atoms& atoms          = top_after.moltype[indexInMoltype].atoms;
        ASSERT_EQ(atoms.nr, 8);
        EXPECT_REAL_EQ(expectedChargeA, atoms.atom[4].q);
        EXPECT_REAL_EQ(-expectedChargeA, atoms.atom[5].q);
        EXPECT_REAL_EQ(expectedChargeB, atoms.atom[4].qB);
        EXPECT_REAL_EQ(-expectedChargeB, atoms.atom[5].qB);
    }
}

const std::vector<ChargeScalingFactorParams> chargeScalingFactorCases = {
    // No repulsion power and no charge scaling factor
    { "", 0.5, 0.25 },
    // Repulsion power only
    { "-DDEFAULTS_WITH_REPULSION_POWER", 0.5, 0.25 },
    // Factor used by AMBER14SB and AMBER19SB
    { "-DDEFAULTS_WITH_AMBER_CHARGE_SCALING_FACTOR", 0.499991344952616765, 0.2499956724763083825 },
    // A factor far from 1, so that a failure to apply it is obvious
    { "-DDEFAULTS_WITH_HALF_CHARGE_SCALING_FACTOR", 0.25, 0.125 },
};

INSTANTIATE_TEST_SUITE_P(ChargeScalingFactor,
                         GromppDefaultsDirectiveTest,
                         testing::ValuesIn(chargeScalingFactorCases));

/*! \brief Runs grompp on topologies that use a charge-scaling-factor
 *
 * The topologies and coordinates are test input files.
 */
class GromppChargeScalingTest : public ::testing::Test
{
protected:
    /*! \brief Runs grompp on \p name.top and \p name.gro and returns the name of the tpr file
     *
     * \p mdpExtra is added to a basic mdp file.
     */
    std::string runGrompp(const std::string& name, const std::string& mdpExtra)
    {
        const std::string mdpInputFileName = fileManager_.getTemporaryFilePath(name + ".mdp").string();
        gmx::TextWriter::writeFileFromString(mdpInputFileName,
                                             "integrator = md\n"
                                             "nsteps = 0\n"
                                                     + mdpExtra);
        const std::string outTprFilename = fileManager_.getTemporaryFilePath(name + ".tpr").string();

        CommandLine cmdline;
        cmdline.addOption("grompp");
        cmdline.addOption("-f", mdpInputFileName);
        cmdline.addOption("-c", TestFileManager::getInputFilePath(name + ".gro").string());
        cmdline.addOption("-p", TestFileManager::getInputFilePath(name + ".top").string());
        cmdline.addOption("-o", outTprFilename);
        EXPECT_EQ(gmx_grompp(cmdline.argc(), cmdline.argv()), 0);
        return outTprFilename;
    }

    //! Reads the topology from \p tprFileName
    static std::unique_ptr<gmx_mtop_t> readTopology(const std::string& tprFileName)
    {
        auto       mtop = std::make_unique<gmx_mtop_t>();
        t_inputrec ir;
        t_state    state;
        read_tpx_state(tprFileName, &ir, &state, mtop.get());
        return mtop;
    }

    gmx::test::TestFileManager fileManager_;
};

TEST_F(GromppChargeScalingTest, ChargesFromAtomTypesAreScaled)
{
    const auto     mtop  = readTopology(runGrompp(
            "directives",
            "define = -DDEFAULTS_WITH_HALF_CHARGE_SCALING_FACTOR -DCHARGES_FROM_ATOM_TYPES\n"
                 "free-energy = yes\n"
                 "init-lambda = 0\n"));
    const t_atoms& atoms = mtop->moltype[mtop->molblock[0].type].atoms;
    ASSERT_EQ(atoms.nr, 8);
    // Atom 5 has its A-state charge, 0.2, in [ atoms ] and takes its B-state charge from
    // type Qneg, -0.4; atom 6 takes both charges from type Qneg
    EXPECT_REAL_EQ(0.1, atoms.atom[4].q);
    EXPECT_REAL_EQ(-0.2, atoms.atom[4].qB);
    EXPECT_REAL_EQ(-0.2, atoms.atom[5].q);
    EXPECT_REAL_EQ(-0.2, atoms.atom[5].qB);
}

TEST_F(GromppChargeScalingTest, ExplicitPairChargesAreScaled)
{
    const auto  mtop = readTopology(runGrompp(
            "directives",
            "define = -DDEFAULTS_WITH_HALF_CHARGE_SCALING_FACTOR -DEXPLICIT_PAIR_CHARGES\n"));
    const auto& pairs =
            mtop->moltype[mtop->molblock[0].type].ilist[InteractionFunction::LennardJonesCoulomb14Q];
    ASSERT_EQ(pairs.size(), 3);
    const t_iparams& params = mtop->ffparams.iparams[pairs.iatoms[0]];
    EXPECT_REAL_EQ(0.2, params.ljc14.qi);
    EXPECT_REAL_EQ(-0.2, params.ljc14.qj);
}

TEST_F(GromppChargeScalingTest, ExplicitNonbondedPairChargesAreScaled)
{
    const auto  mtop = readTopology(runGrompp("directives",
                                             "define = -DDEFAULTS_WITH_HALF_CHARGE_SCALING_FACTOR "
                                              "-DEXPLICIT_NONBONDED_PAIR_CHARGES\n"));
    const auto& pairsNB =
            mtop->moltype[mtop->molblock[0].type].ilist[InteractionFunction::LennardJonesCoulombNonBondedPairs];
    ASSERT_EQ(pairsNB.size(), 3);
    const t_iparams& params = mtop->ffparams.iparams[pairsNB.iatoms[0]];
    EXPECT_REAL_EQ(0.2, params.ljcnb.qi);
    EXPECT_REAL_EQ(-0.2, params.ljcnb.qj);
}

TEST_F(GromppChargeScalingTest, NeutralSystemHasNoNetCharge)
{
    // grompp would stop on the warning about a net charge with PME, see the comment in
    // charge-scaling-neutral.top, so it is enough that it succeeds
    runGrompp("charge-scaling-neutral", "coulombtype = PME\n");
}

/*! \brief Tests that grompp applies the Lipid21 pair types of AMBER19SB
 *
 * Lipid21 scales 1-4 Lennard-Jones interactions by 1/6 only between atoms
 * of type cD and cDa, which the [ pairtypes ] of the force field implement,
 * and by fudgeLJ = 1/2 otherwise. The topology includes the force field, so
 * this also tests that grompp applies its charge-scaling-factor.
 */
TEST_F(GromppChargeScalingTest, Amber19sbAppliesLipid21PairTypes)
{
    const auto  mtop    = readTopology(runGrompp("lipid21-pairs", ""));
    const auto& moltype = mtop->moltype[mtop->molblock[0].type];

    constexpr double c_amberChargeScalingFactor = 0.99998268990523353;
    ASSERT_EQ(moltype.atoms.nr, 9);
    EXPECT_REAL_EQ(0.5 * c_amberChargeScalingFactor, moltype.atoms.atom[0].q);
    EXPECT_REAL_EQ(-0.5 * c_amberChargeScalingFactor, moltype.atoms.atom[8].q);

    // Lennard-Jones parameters of cD, cDa, and cB in ffnonbonded.itp
    constexpr double c_sigma     = 0.339966950842;
    constexpr double c_epsilonCD = 0.4577296;
    constexpr double c_epsilonCB = 0.359824;
    // Expected epsilon for each pair, by the zero-based indices of its atoms
    const std::map<std::pair<int, int>, double> expectedEpsilons = {
        { { 0, 3 }, c_epsilonCD / 6 },                            // cD-cD
        { { 1, 4 }, c_epsilonCD / 6 },                            // cD-cDa
        { { 2, 5 }, 0.5 * std::sqrt(c_epsilonCD * c_epsilonCB) }, // cD-cB
        { { 4, 7 }, 0.5 * c_epsilonCD },                          // cDa-cDa, across the double bond
    };

    const auto& pairs = moltype.ilist[InteractionFunction::LennardJones14];
    ASSERT_EQ(pairs.size(), 3 * static_cast<int>(expectedEpsilons.size()));
    for (int i = 0; i < pairs.size(); i += 3)
    {
        const std::pair<int, int> atoms{ pairs.iatoms[i + 1], pairs.iatoms[i + 2] };
        SCOPED_TRACE(formatString("Pair of atoms %d and %d", atoms.first + 1, atoms.second + 1));
        ASSERT_EQ(expectedEpsilons.count(atoms), 1);
        const double     epsilon = expectedEpsilons.at(atoms);
        const double     c6      = 4 * epsilon * std::pow(c_sigma, 6);
        const double     c12     = 4 * epsilon * std::pow(c_sigma, 12);
        const t_iparams& params  = mtop->ffparams.iparams[pairs.iatoms[i]];
        EXPECT_REAL_EQ_TOL(c6, params.lj14.c6A, relativeToleranceAsFloatingPoint(c6, 1e-6));
        EXPECT_REAL_EQ_TOL(c12, params.lj14.c12A, relativeToleranceAsFloatingPoint(c12, 1e-6));
    }
}

//! Values of the charge-scaling-factor that grompp should reject
const std::vector<std::string> invalidChargeScalingFactors = { "0", "-1", "nan" };

class GromppInvalidChargeScalingFactorTest :
    public GromppChargeScalingTest,
    public ::testing::WithParamInterface<std::string>
{
};

TEST_P(GromppInvalidChargeScalingFactorTest, IsAnError)
{
    GMX_EXPECT_DEATH_IF_SUPPORTED(
            runGrompp("directives", "define = -DCHARGE_SCALING_FACTOR=" + GetParam() + "\n"),
            "charge-scaling-factor in \\[ defaults \\] should be a positive");
}

INSTANTIATE_TEST_SUITE_P(ChargeScalingFactor,
                         GromppInvalidChargeScalingFactorTest,
                         testing::ValuesIn(invalidChargeScalingFactors));

TEST(GmxcppTest, LongIfdefBlockDoesNotOverflowStack)
{
    TestFileManager       fileManager;
    std::filesystem::path topPath = fileManager.getTemporaryFilePath("long_ifdef.top");
    {
        std::ofstream file(topPath);
        file << "before_ifdef\n";
        file << "#ifdef NOT_DEFINED\n";
        for (int i = 0; i < 100000; ++i)
        {
            file << "skipped line " << i << "\n";
        }
        file << "#else\n";
        file << "in_else_branch\n";
        file << "#endif\n";
        file << "after_ifdef\n";
    }

    CPreProcessor_t handle = nullptr;
    ASSERT_EQ(cpp_open_file(topPath, &handle, nullptr), eCPP_OK);
    char buf[1024];

    ASSERT_EQ(cpp_read_line(&handle, sizeof(buf), buf), eCPP_OK);
    EXPECT_STREQ(buf, "before_ifdef");

    ASSERT_EQ(cpp_read_line(&handle, sizeof(buf), buf), eCPP_OK);
    EXPECT_STREQ(buf, "in_else_branch");

    ASSERT_EQ(cpp_read_line(&handle, sizeof(buf), buf), eCPP_OK);
    EXPECT_STREQ(buf, "after_ifdef");

    EXPECT_EQ(cpp_read_line(&handle, sizeof(buf), buf), eCPP_EOF);
    cpp_done(handle);
}

} // namespace
} // namespace test
} // namespace gmx
