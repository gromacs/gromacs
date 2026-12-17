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
 * Tests for H5MD file I/O routines
 *
 * \author Magnus Lundborg <lundborg.magnus@gmail.com>
 * \author Yang Zhang <yang.zhang@scilifelab.se>
 * \ingroup module_fileio
 */
#include "gmxpre.h"

#include "gromacs/fileio/h5md/h5md.h"

#include <filesystem>
#include <optional>
#include <string>

#include <gtest/gtest.h>

#include "gromacs/fileio/confio.h"
#include "gromacs/fileio/h5md/binary_information.h"
#include "gromacs/fileio/h5md/h5md_attribute.h"
#include "gromacs/fileio/h5md/h5md_datasetbuilder.h"
#include "gromacs/fileio/h5md/h5md_fixeddataset.h"
#include "gromacs/fileio/h5md/h5md_framedatasetbuilder.h"
#include "gromacs/fileio/h5md/h5md_group.h"
#include "gromacs/fileio/h5md/h5md_guard.h"
#include "gromacs/fileio/h5md/h5md_indexgroup.h"
#include "gromacs/fileio/h5md/h5md_topologycompound.h"
#include "gromacs/fileio/h5md/tests/h5mdtestbase.h"
#include "gromacs/mdtypes/inputrec.h"
#include "gromacs/topology/mtop_util.h"
#include "gromacs/topology/topology.h"
#include "gromacs/trajectory/trajectoryframe.h"
#include "gromacs/utility/baseversion.h"
#include "gromacs/utility/message_string_collector.h"
#include "gromacs/utility/stringutil.h"

#include "testutils/generate_frame_data.h"
#include "testutils/setenv.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"
#include "testutils/testmatchers.h"
#include "testutils/tprfilegenerator.h"

namespace gmx
{
namespace test
{
namespace
{

using ::testing::Pointwise;

//! \brief Test fixture which sets up an empty H5md file.
using H5mdIoTest = H5mdTestBase;

//! \brief Dummy simulation box, used in tests where this is not needed.
constexpr matrix c_unusedBox = { { -1.0, -1.0, -1.0 }, { -1.0, -1.0, -1.0 }, { -1.0, -1.0, -1.0 } };

// Helper variables
constexpr int64_t oneParticle    = 1;
constexpr int64_t sevenParticles = 7;

//! \brief Read the solvated alanine dipeptide into \p mtop, with Protein and Water as T-coupling groups.
void readTopologyWithSimulationGroups(gmx_mtop_t* mtop)
{
    const std::string mdpSettings =
            "t-coupl = v-rescale\n"
            "tc-grps = Protein Water\n"
            "tau-t = 0.1 0.1\n"
            "ref-t = 300 300\n";
    TprAndFileManager tprFileHandle("alanine_vsite_solvated", mdpSettings);
    tprFileHandle.setIndexFile("alanine_vsite_solvated.ndx");
    bool haveTopology;
    readConfAndTopology(tprFileHandle.tprName(), &haveTopology, mtop, nullptr, nullptr, nullptr, nullptr);
}

/*! \brief Test that opening (creating a new), closing, re-opening and closing
 * an H5MD file works
 */
TEST(H5mdFileTest, CanCreateAndCloseH5mdFile)
{
    TestFileManager       fileManager;
    std::filesystem::path filename = fileManager.getTemporaryFilePath("ref.h5md");
    {
        EXPECT_THROW_GMX(H5md fileToRead(filename, H5mdFileMode::Read), H5mdError);
    }
    {
        H5md fileToWrite(filename, H5mdFileMode::Write);
    }
    {
        H5md fileToRead(filename, H5mdFileMode::Read);
    }
}

TEST(H5mdFileTest, OpeningFileInWriteModeCreatesMetadata)
{
    TestFileManager       fileManager;
    std::filesystem::path filename = fileManager.getTemporaryFilePath("ref.h5md");

    {
        H5md file(filename, H5mdFileMode::Write);

        const auto [h5mdGroup, h5mdGroupGuard] =
                makeH5mdGroupGuard(openGroup(file.fileid(), "/h5md"));
        EXPECT_THAT(getAttributeVector<int>(h5mdGroup, "version"), ::testing::Optional(std::vector<int>{ 1, 1 }))
                << "H5md specification version should be 1.1";

        const auto [creatorGroup, creatorGroupGuard] =
                makeH5mdGroupGuard(openGroup(h5mdGroup, "creator"));
        EXPECT_THAT(getAttribute<std::string>(creatorGroup, "name"),
                    ::testing::Optional(::testing::StrEq("GROMACS")));
        EXPECT_THAT(getAttribute<std::string>(creatorGroup, "version"),
                    ::testing::Optional(::testing::StrEq(gmx_version())));

        const auto [authorGroup, authorGroupGuard] =
                makeH5mdGroupGuard(openGroup(h5mdGroup, "author"));
        // The author name can be set using environment variables, checked
        // separately below. Only assert that a value was written here.
        EXPECT_TRUE(getAttribute<std::string>(authorGroup, "name").has_value());
    }
}

TEST(H5mdFileTest, OpeningFileInReadModeDoesNotAllowWrite)
{
    TestFileManager       fileManager;
    std::filesystem::path filename = fileManager.getTemporaryFilePath("ref.h5md");
    {
        // Create an empty file for opening in read-only mode below:
        // closed at end of scope!
        H5md fileToWrite(filename, H5mdFileMode::Write);
    }
    {
        H5md fileToRead(filename, H5mdFileMode::Read);
        EXPECT_THROW_GMX(createGroup(fileToRead.fileid(), "h5md"), H5mdError)
                << "Must not be able to create group in read-mode file";
        EXPECT_THROW_GMX(H5mdFrameDataSetBuilder<int32_t>(fileToRead.fileid(), "dataSet").build(), H5mdError)
                << "Must not be able to create data set in read-mode file";
    }
}

TEST(H5mdFileTest, OpeningFileInAppendModeAllowsWrite)
{
    TestFileManager       fileManager;
    std::filesystem::path filename = fileManager.getTemporaryFilePath("ref.h5md");

    const std::vector<int> valuesToWrite = { 10, -1, 15, 6 };
    {
        SCOPED_TRACE("Open a file in write-mode and write some values into a data set");
        H5md fileToWrite(filename, H5mdFileMode::Write);

        H5mdScalarFrameDataSet<int> dataSet(
                H5mdFrameDataSetBuilder<int>(fileToWrite.fileid(), "testDataSet").build());
        for (const int value : valuesToWrite)
        {
            dataSet.writeNextFrame(value);
        }
    }
    {
        SCOPED_TRACE(
                "Open the created file in append-mode and test writing into existing data sets");
        H5md fileToRead(filename, H5mdFileMode::Append);

        const std::vector<int> valuesToAppend = { 15, -10, 3, 7 };
        std::vector<int32_t>   allValues      = valuesToWrite;

        H5mdScalarFrameDataSet<int> dataSet(fileToRead.fileid(), "testDataSet");
        for (const int value : valuesToAppend)
        {
            dataSet.writeNextFrame(value);
            allValues.push_back(value);
        }

        EXPECT_EQ(dataSet.numFrames(), allValues.size());
        for (int i = 0; i < gmx::ssize(allValues); ++i)
        {
            int value;
            dataSet.readFrame(i, &value);
            EXPECT_EQ(value, allValues[i]);
        }
    }
}

TEST(H5mdFileTest, OpeningFileInAppendModeDoesNotEraseData)
{
    TestFileManager       fileManager;
    std::filesystem::path filename = fileManager.getTemporaryFilePath("ref.h5md");

    const std::vector<int32_t> valuesToWrite = { 10, -1, 15, 6 };
    {
        H5md h5md(filename, H5mdFileMode::Write);

        const auto [creatorGroup, creatorGroupGuard] =
                makeH5mdGroupGuard(createGroup(h5md.fileid(), "/h5md/mygroup"));
        setAttribute(creatorGroup, "name", "GROMACS");
        setAttribute(creatorGroup, "version", "2026.0");

        H5mdFixedDataSet<int32_t> dataSet{ H5mdDataSetBuilder<int32_t>(h5md.fileid(), "values")
                                                   .withDimension({ valuesToWrite.size() })
                                                   .build() };
        dataSet.writeData(valuesToWrite);
    }
    {
        H5md file(filename, H5mdFileMode::Append);

        const auto [creatorGroup, creatorGroupGuard] =
                makeH5mdGroupGuard(openGroup(file.fileid(), "/h5md/mygroup"));
        EXPECT_EQ(getAttribute<std::string>(creatorGroup, "name").value_or(""), "GROMACS");
        EXPECT_EQ(getAttribute<std::string>(creatorGroup, "version").value_or(""), "2026.0");

        H5mdFixedDataSet<int32_t> dataSet(file.fileid(), "values");
        std::vector<int32_t>      values(valuesToWrite.size());
        dataSet.readData(values);
        EXPECT_EQ(values, valuesToWrite);
    }
}

//! \brief Test fixture which unsets author-related environment variables for each test
class H5mdAuthorGroupTest : public ::testing::Test
{
    gmx::test::GmxEnvGuard disableAuthorName_{ "GMX_AUTHOR_NAME", nullptr };
    gmx::test::GmxEnvGuard disableAuthorEmail_{ "GMX_AUTHOR_EMAIL", nullptr };
};

TEST_F(H5mdAuthorGroupTest, AuthorNameAndEmailIsSetFromEnvironmentVariable)
{
    constexpr char         authorName[]  = "Alvar Aalto";
    constexpr char         authorEmail[] = "noreply@gromacs.org";
    gmx::test::GmxEnvGuard envAuthorName{ "GMX_AUTHOR_NAME", authorName };
    gmx::test::GmxEnvGuard envAuthorEmail{ "GMX_AUTHOR_EMAIL", authorEmail };

    TestFileManager       fileManager;
    std::filesystem::path filename = fileManager.getTemporaryFilePath("ref.h5md");
    H5md                  file(filename, H5mdFileMode::Write);

    const auto [h5mdGroup, h5mdGroupGuard] = makeH5mdGroupGuard(openGroup(file.fileid(), "h5md"));
    const auto [authorGroup, authorGroupGuard] = makeH5mdGroupGuard(openGroup(h5mdGroup, "author"));
    EXPECT_THAT(getAttribute<std::string>(authorGroup, "name"),
                ::testing::Optional(::testing::StrEq(authorName)));
    EXPECT_THAT(getAttribute<std::string>(authorGroup, "email"),
                ::testing::Optional(::testing::StrEq(authorEmail)));
}

TEST_F(H5mdAuthorGroupTest, AuthorNameDefaultsToPlaceHolder)
{
    TestFileManager       fileManager;
    std::filesystem::path filename = fileManager.getTemporaryFilePath("ref.h5md");
    H5md                  file(filename, H5mdFileMode::Write);

    const auto [h5mdGroup, h5mdGroupGuard] = makeH5mdGroupGuard(openGroup(file.fileid(), "h5md"));
    const auto [authorGroup, authorGroupGuard] = makeH5mdGroupGuard(openGroup(h5mdGroup, "author"));

    EXPECT_THAT(getAttribute<std::string>(authorGroup, "name"),
                ::testing::Optional(::testing::StrEq("N/A")));
}

TEST_F(H5mdAuthorGroupTest, AuthorEmailDefaultsToNotBeingSet)
{
    TestFileManager       fileManager;
    std::filesystem::path filename = fileManager.getTemporaryFilePath("ref.h5md");
    H5md                  file(filename, H5mdFileMode::Write);

    const auto [h5mdGroup, h5mdGroupGuard] = makeH5mdGroupGuard(openGroup(file.fileid(), "h5md"));
    const auto [authorGroup, authorGroupGuard] = makeH5mdGroupGuard(openGroup(h5mdGroup, "author"));

    EXPECT_FALSE(getAttribute<std::string>(authorGroup, "email").has_value());
}

TEST_F(H5mdAuthorGroupTest, EmptyAuthorNameAndEmailVariablesAreWrittenAsEmptyStrings)
{
    gmx::test::GmxEnvGuard envAuthorName{ "GMX_AUTHOR_NAME", "" };
    gmx::test::GmxEnvGuard envAuthorEmail{ "GMX_AUTHOR_EMAIL", "" };

    TestFileManager       fileManager;
    std::filesystem::path filename = fileManager.getTemporaryFilePath("ref.h5md");
    H5md                  file(filename, H5mdFileMode::Write);

    const auto [h5mdGroup, h5mdGroupGuard] = makeH5mdGroupGuard(openGroup(file.fileid(), "h5md"));
    const auto [authorGroup, authorGroupGuard] = makeH5mdGroupGuard(openGroup(h5mdGroup, "author"));

    EXPECT_THAT(getAttribute<std::string>(authorGroup, "name"), ::testing::Optional(::testing::StrEq("")));
    EXPECT_THAT(getAttribute<std::string>(authorGroup, "email"),
                ::testing::Optional(::testing::StrEq("")));
}

TEST_F(H5mdIoTest, SetupFileFromInputWritesModuleInformation)
{
    gmx_mtop_t mtop;
    mtop.natoms = 1;
    t_inputrec inputRecord;
    file().setupFileFromInput(mtop, inputRecord);

    const auto [metadataGroup, metadataGroupGuard] = makeH5mdGroupGuard(openGroup(fileid(), "h5md"));
    ASSERT_TRUE(objectExists(metadataGroup, "modules"))
            << "modules group must exist in /h5md metadata group after setup";

    // Check that our GROMACS module exists and has an experimental version
    const auto [gromacsGroup, gromacsGroupGuard] =
            makeH5mdGroupGuard(openGroup(fileid(), "/h5md/modules/gromacs"));
    EXPECT_EQ(getAttributeVector<int>(gromacsGroup, "version").value()[0], 0)
            << "GROMACS module specification must have experimental version 0.x to follow semantic "
               "versioning";
    // Ideally we would test some of its content here, but until that is specified
    // we only check its existence

    // Check that the units module is defined and has the correct version
    const auto [unitsGroup, unitsGroupGuard] =
            makeH5mdGroupGuard(openGroup(fileid(), "/h5md/modules/units"));
    EXPECT_EQ(getAttributeVector<int>(unitsGroup, "version").value(), (std::vector<int>{ 1, 0 }))
            << "units module specification version should be 1.0";

    // Check that the file declares the biophysics module, with unstable version 0.1
    const auto [biophysicsGroup, biophysicsGroupGuard] =
            makeH5mdGroupGuard(openGroup(fileid(), "/h5md/modules/biophysics"));
    EXPECT_THAT(getAttributeVector<int>(biophysicsGroup, "version"),
                ::testing::Optional(std::vector<int>{ 0, 1 }));
}

TEST_F(H5mdIoTest, SetupFileFromInputCreatesParticlesGroup)
{
    gmx_mtop_t mtop;
    mtop.natoms = 1;
    t_inputrec inputRecord;

    file().setupFileFromInput(mtop, inputRecord);
    EXPECT_NO_THROW_GMX(openGroup(fileid(), "/particles/system"));
}

TEST_F(H5mdIoTest, SetupMDParametersWritesTheParameterCategories)
{
    gmx_mtop_t mtop;
    mtop.natoms = 1;
    t_inputrec inputRecord;
    inputRecord.eI = IntegrationAlgorithm::MD;
    file().setupFileFromInput(mtop, inputRecord);

    file().setupMDParameters(inputRecord, mtop, false);

    for (const char* category : { "run_control",
                                  "output_control",
                                  "coulomb_interactions",
                                  "vdw_interactions",
                                  "boundary_conditions" })
    {
        SCOPED_TRACE(category);
        EXPECT_TRUE(objectExists(fileid(), formatString("/parameters/%s", category).c_str()));
    }
    EXPECT_TRUE(objectExists(fileid(), "/parameters/run_control/molecular_dynamics"));
}

TEST_F(H5mdIoTest, SetupMDParametersDescribesARerun)
{
    gmx_mtop_t mtop;
    mtop.natoms = 1;
    t_inputrec inputRecord;
    inputRecord.eI = IntegrationAlgorithm::MD;
    file().setupFileFromInput(mtop, inputRecord);

    file().setupMDParameters(inputRecord, mtop, true);

    // A rerun integrates nothing, so its run control only holds the simulation type
    EXPECT_TRUE(objectExists(fileid(), "/parameters/run_control/simulation_type"));
    EXPECT_FALSE(objectExists(fileid(), "/parameters/run_control/molecular_dynamics"));
}

TEST_F(H5mdIoTest, SetupMDParametersThrowsWhenWrittenTwice)
{
    gmx_mtop_t mtop;
    mtop.natoms = 1;
    t_inputrec inputRecord;
    file().setupFileFromInput(mtop, inputRecord);
    file().setupMDParameters(inputRecord, mtop, false);

    EXPECT_THROW_GMX(file().setupMDParameters(inputRecord, mtop, false), H5mdError);
}

TEST_F(H5mdIoTest, SetupFromOtherFileCopiesMDParameters)
{
    gmx_mtop_t mtop;
    mtop.natoms = 1;
    t_inputrec inputRecord;
    inputRecord.eI = IntegrationAlgorithm::MD;

    TestFileManager             fileManager;
    const std::filesystem::path otherFileName = fileManager.getTemporaryFilePath("other.h5md");
    {
        H5md other(otherFileName, H5mdFileMode::Write);
        other.setupFileFromInput(mtop, inputRecord);
        other.setupMDParameters(inputRecord, mtop, false);
        // The number of particles is read from the trajectory data of the other file
        const std::vector<RVec> positions(mtop.natoms, { 0.0, 0.0, 0.0 });
        other.writeNextFrame(positions, {}, {}, c_unusedBox, 0, 0.0, std::nullopt);
    }

    const H5md other(otherFileName, H5mdFileMode::Read);
    file().setupFromOtherFile(other, {}, "system");

    EXPECT_TRUE(objectExists(fileid(), "/parameters/run_control/molecular_dynamics"));
}

TEST_F(H5mdIoTest, SetupFromOtherFileCopiesSystemTopology)
{
    gmx_mtop_t        mtop;
    t_inputrec        inputRecord;
    bool              haveTopology;
    TprAndFileManager tprFileHandle("alanine_vsite_solvated");
    readConfAndTopology(tprFileHandle.tprName(), &haveTopology, &mtop, nullptr, nullptr, nullptr, nullptr);

    TestFileManager             fileManager;
    const std::filesystem::path otherFileName = fileManager.getTemporaryFilePath("other.h5md");
    {
        H5md other(otherFileName, H5mdFileMode::Write);
        other.setupFileFromInput(mtop, inputRecord);
        const std::vector<RVec> positions(mtop.natoms, { 0.0, 0.0, 0.0 });
        other.writeNextFrame(positions, {}, {}, c_unusedBox, 0, 0.0, std::nullopt);
    }

    const H5md other(otherFileName, H5mdFileMode::Read);
    file().setupFromOtherFile(other, {}, "system");

    EXPECT_TRUE(objectExists(fileid(), "/h5md/modules/biophysics"));
    EXPECT_TRUE(objectExists(fileid(), "/topology/molecule_blocks"));
    EXPECT_TRUE(objectExists(fileid(), "/topology/SOL/particle_data"));
}

TEST_F(H5mdIoTest, SetupFromOtherFileCopiesSimulationGroupsOnlyForTheWholeSystem)
{
    gmx_mtop_t mtop;
    readTopologyWithSimulationGroups(&mtop);
    t_inputrec inputRecord;

    TestFileManager             fileManager;
    const std::filesystem::path otherFileName = fileManager.getTemporaryFilePath("other.h5md");
    {
        H5md other(otherFileName, H5mdFileMode::Write);
        other.setupFileFromInput(mtop, inputRecord);
        const std::vector<RVec> positions(mtop.natoms, { 0.0, 0.0, 0.0 });
        other.writeNextFrame(positions, {}, {}, c_unusedBox, 0, 0.0, std::nullopt);
    }
    const H5md other(otherFileName, H5mdFileMode::Read);

    file().setupFromOtherFile(other, {}, "system");
    EXPECT_TRUE(objectExists(fileid(), "/selections/Protein"));

    // The indices of the selections are global, so a subset of the system gets none
    H5md subsetFile(fileManager.getTemporaryFilePath("subset.h5md"), H5mdFileMode::Write);
    const std::vector<int> subsetIndices = { 0, 1, 2 };
    subsetFile.setupFromOtherFile(other, subsetIndices, "system");
    EXPECT_FALSE(objectExists(subsetFile.fileid(), "/selections"));
}

TEST_F(H5mdIoTest, SetupFileFromInputThrowsForNoAtoms)
{
    gmx_mtop_t mtop;
    mtop.natoms = 0;
    t_inputrec inputRecord;

    EXPECT_THROW_GMX(file().setupFileFromInput(mtop, inputRecord), H5mdError);
}

using H5mdSetupFromExistingFile = H5mdIoTest;

TEST_F(H5mdSetupFromExistingFile, WorksForTrajectoryData)
{
    const auto [group, groupGuard] = makeH5mdGroupGuard(createGroup(fileid(), "/particles/system"));
    H5mdTimeDataBlockBuilder<RVec>(group, "position").withFrameDimension({ 1 }).build();
    H5mdTimeDataBlockBuilder<RVec>(group, "velocity").withFrameDimension({ 1 }).build();
    H5mdTimeDataBlockBuilder<RVec>(group, "force").withFrameDimension({ 1 }).build();
    const auto [boxGroup, boxGroupGuard] = makeH5mdGroupGuard(createGroup(group, "box/edges"));
    H5mdFrameDataSetBuilder<real>(boxGroup, "value").withFrameDimension({ DIM, DIM }).build();
    EXPECT_NO_THROW_GMX(file().setupFromExistingFile());
}

TEST_F(H5mdSetupFromExistingFile, WorksForPositionPlusBoxDataOnly)
{
    const auto [group, groupGuard] = makeH5mdGroupGuard(createGroup(fileid(), "/particles/system"));
    H5mdTimeDataBlockBuilder<RVec>(group, "position").withFrameDimension({ 1 }).build();
    const auto [boxGroup, boxGroupGuard] = makeH5mdGroupGuard(createGroup(group, "box/edges"));
    H5mdFrameDataSetBuilder<real>(boxGroup, "value").withFrameDimension({ DIM, DIM }).build();
    EXPECT_NO_THROW_GMX(file().setupFromExistingFile());
}

TEST_F(H5mdSetupFromExistingFile, ThrowsForPositionWithoutBoxData)
{
    const auto [group, groupGuard] = makeH5mdGroupGuard(createGroup(fileid(), "/particles/system"));
    H5mdTimeDataBlockBuilder<RVec>(group, "position").withFrameDimension({ 1 }).build();
    EXPECT_THROW_GMX(file().setupFromExistingFile(), H5mdError)
            << "Must throw if there is a position but not a box data block";
}

TEST_F(H5mdSetupFromExistingFile, WorksForVelocityDataOnly)
{
    const auto [group, groupGuard] = makeH5mdGroupGuard(createGroup(fileid(), "/particles/system"));
    H5mdTimeDataBlockBuilder<RVec>(group, "velocity").withFrameDimension({ 1 }).build();
    EXPECT_NO_THROW_GMX(file().setupFromExistingFile());
}

TEST_F(H5mdSetupFromExistingFile, WorksForForceDataOnly)
{
    const auto [group, groupGuard] = makeH5mdGroupGuard(createGroup(fileid(), "/particles/system"));
    H5mdTimeDataBlockBuilder<RVec>(group, "force").withFrameDimension({ 1 }).build();
    EXPECT_NO_THROW_GMX(file().setupFromExistingFile());
}

TEST_F(H5mdSetupFromExistingFile, ThrowsIfTrajectoryGroupDoesNotExist)
{
    EXPECT_THROW_GMX(file().setupFromExistingFile(), H5mdError)
            << "Must throw before setting up /particles/system";
}

TEST_F(H5mdSetupFromExistingFile, ThrowsIfTrajectoryDataBlocksHaveInconsistentNumParticles)
{
    const auto [group, groupGuard] = makeH5mdGroupGuard(createGroup(fileid(), "/particles/system"));
    H5mdTimeDataBlockBuilder<RVec>(group, "position").withFrameDimension({ 1 }).build();
    H5mdTimeDataBlockBuilder<RVec>(group, "velocity").withFrameDimension({ 2 }).build();
    H5mdTimeDataBlockBuilder<RVec>(group, "force").withFrameDimension({ 1 }).build();
    const auto [boxGroup, boxGroupGuard] = makeH5mdGroupGuard(createGroup(group, "box/edges"));
    H5mdFrameDataSetBuilder<real>(boxGroup, "value").withFrameDimension({ DIM, DIM }).build();
    EXPECT_THROW_GMX(file().setupFromExistingFile(), H5mdError)
            << "Must throw if blocks have different numParticles";
}

TEST_F(H5mdSetupFromExistingFile, ThrowsIfParticleCountIsNotMatchingIfGiven)
{
    constexpr int numAtomsInParticleBlock = 3;
    const auto [group, groupGuard] = makeH5mdGroupGuard(createGroup(fileid(), "/particles/system"));
    H5mdTimeDataBlockBuilder<RVec>(group, "position")
            .withFrameDimension({ numAtomsInParticleBlock })
            .build();
    const auto [boxGroup, boxGroupGuard] = makeH5mdGroupGuard(createGroup(group, "box/edges"));
    H5mdFrameDataSetBuilder<real>(boxGroup, "value").withFrameDimension({ DIM, DIM }).build();

    ASSERT_NO_THROW_GMX(file().setupFromExistingFileForAppending(0, numAtomsInParticleBlock))
            << "Sanity check failed: should not throw for numAtoms == numAtomsInParticleBlock";

    EXPECT_THROW_GMX(file().setupFromExistingFileForAppending(0, numAtomsInParticleBlock - 1), H5mdError)
            << "Must throw for numAtoms < numAtomsInParticleBlock";
    EXPECT_THROW_GMX(file().setupFromExistingFileForAppending(0, numAtomsInParticleBlock + 1), H5mdError)
            << "Must throw for numAtoms > numAtomsInParticleBlock";
}

TEST_F(H5mdIoTest, SetupFileFromInputWritesSystemTopology)
{
    gmx_mtop_t        mtop;
    t_inputrec        inputRecord;
    bool              haveTopology;
    TprAndFileManager tprFileHandle("alanine_vsite_solvated");
    readConfAndTopology(tprFileHandle.tprName(), &haveTopology, &mtop, nullptr, nullptr, nullptr, nullptr);

    file().setupFileFromInput(mtop, inputRecord);
    const auto [group, groupGuard] = makeH5mdGroupGuard(openGroup(fileid(), "/topology"));

    EXPECT_THAT(getAttribute<std::string>(group, "system_name"),
                ::testing::Optional(::testing::StrEq(*(mtop.name))));
    EXPECT_THAT(getAttribute<int64_t>(group, "total_particle_count"), ::testing::Optional(mtop.natoms));
    EXPECT_THAT(getAttribute<int64_t>(group, "total_residue_count"),
                ::testing::Optional(gmx_mtop_nres(mtop)));

    H5mdFixedDataSet<MoleculeBlock> blockDataSet(group, "molecule_blocks");
    std::vector<MoleculeBlock>      blocks(blockDataSet.numValues());
    blockDataSet.readData(blocks);
    ASSERT_EQ(blocks.size(), mtop.molblock.size());
    int64_t numParticlesInBlocks = 0;
    int64_t numResiduesInBlocks  = 0;
    for (int i = 0; i < gmx::ssize(blocks); ++i)
    {
        const gmx_moltype_t& molType = mtop.moltype[mtop.molblock[i].type];
        EXPECT_STREQ(blocks[i].name.data(), *(molType.name));
        EXPECT_EQ(blocks[i].count, mtop.molblock[i].nmol);

        // Each block refers to the group of its molecule type
        const auto [molTypeGroup, molTypeGroupGuard] =
                makeH5mdGroupGuard(openGroup(group, blocks[i].name.data()));
        const std::optional<int64_t> particleCount =
                getAttribute<int64_t>(molTypeGroup, "particle_count");
        ASSERT_TRUE(particleCount.has_value());
        EXPECT_EQ(particleCount.value(), molType.atoms.nr);
        const std::optional<int64_t> residueCount =
                getAttribute<int64_t>(molTypeGroup, "residue_count");
        ASSERT_TRUE(residueCount.has_value());
        EXPECT_TRUE(objectExists(molTypeGroup, "particle_data"));
        EXPECT_TRUE(objectExists(molTypeGroup, "sequence"));
        numParticlesInBlocks += blocks[i].count * particleCount.value();
        numResiduesInBlocks += blocks[i].count * residueCount.value();
    }
    EXPECT_EQ(numParticlesInBlocks, mtop.natoms)
            << "The molecule blocks must expand to all particles of the system";
    EXPECT_EQ(numResiduesInBlocks, gmx_mtop_nres(mtop))
            << "The molecule blocks must expand to all residues of the system";
}

TEST_F(H5mdIoTest, SetupFileFromInputTopologyWritesConnectivity)
{
    gmx_mtop_t        mtop;
    t_inputrec        inputRecord;
    bool              haveTopology;
    TprAndFileManager tprFileHandle("alanine_vsite_solvated");
    readConfAndTopology(tprFileHandle.tprName(), &haveTopology, &mtop, nullptr, nullptr, nullptr, nullptr);

    file().setupFileFromInput(mtop, inputRecord);
    EXPECT_NO_THROW_GMX(openGroup(fileid(), "/connectivity"));
    const auto [connGroup, connGroupGuard] =
            makeH5mdGroupGuard(openGroup(fileid(), "/connectivity"));
    EXPECT_NO_THROW_GMX(getAttribute<int64_t>(connGroup, "bond_count"));
    EXPECT_NO_THROW_GMX(H5mdDataSetBase<int64_t>(connGroup, "bonds"));
}

TEST_F(H5mdIoTest, SetupFileFromInputTopologyWritingSkipsEmptyTopology)
{
    gmx_mtop_t mtop;
    mtop.natoms = 1;
    t_inputrec inputRecord;
    file().setupFileFromInput(mtop, inputRecord);
    EXPECT_THROW_GMX(openGroup(fileid(), "/topology"), H5mdError);
}

TEST_F(H5mdIoTest, SetupFileFromInputWritesSimulationGroupsAsSelections)
{
    gmx_mtop_t mtop;
    readTopologyWithSimulationGroups(&mtop);
    t_inputrec inputRecord;

    file().setupFileFromInput(mtop, inputRecord);

    const auto [selections, selectionsGuard] =
            makeH5mdGroupGuard(openGroup(fileid(), "/selections"));
    EXPECT_EQ(getNamesOfIndexGroups(selections), (std::vector<std::string>{ "Protein", "Water" }));
}

TEST_F(H5mdIoTest, SetupFileFromInputWritesNothingWithoutSimulationGroups)
{
    gmx_mtop_t mtop;
    mtop.natoms = 1;
    t_inputrec inputRecord;
    file().setupFileFromInput(mtop, inputRecord);
    EXPECT_FALSE(objectExists(fileid(), "/selections"));
}

TEST_F(H5mdIoTest, BoxGroupForPbcXyz)
{
    t_inputrec inputRecord;
    inputRecord.pbcType = PbcType::Xyz;

    const hsize_t numAtoms = 6;
    gmx_mtop_t    mtop;
    mtop.natoms = numAtoms;

    file().setupFileFromInput(mtop, inputRecord);
    const auto [group, groupGuard] =
            makeH5mdGroupGuard(openGroup(fileid(), "/particles/system/box"));

    EXPECT_EQ(getAttribute<int32_t>(group, "dimension"), DIM)
            << "Dimension attribute must be 3 for all kinds of PBC";
    EXPECT_EQ(getAttributeVector<std::string>(group, "boundary"),
              (std::vector<std::string>{ "periodic", "periodic", "periodic" }))
            << "For PBC=Xyz all boundaries are periodic";
}

TEST_F(H5mdIoTest, BoxGroupAttributesPbcXy)
{
    t_inputrec inputRecord;
    inputRecord.pbcType = PbcType::XY;

    const hsize_t numAtoms = 6;
    gmx_mtop_t    mtop;
    mtop.natoms = numAtoms;

    file().setupFileFromInput(mtop, inputRecord);
    const auto [group, groupGuard] =
            makeH5mdGroupGuard(openGroup(fileid(), "/particles/system/box"));

    EXPECT_EQ(getAttribute<int32_t>(group, "dimension"), DIM)
            << "Dimension attribute must be 3 for all kinds of PBC";
    EXPECT_EQ(getAttributeVector<std::string>(group, "boundary"),
              std::vector<std::string>({ "periodic", "periodic", "none" }))
            << "For PBC=XY the Z value is none";
}

TEST_F(H5mdIoTest, BoxGroupAttributesPbcNo)
{
    t_inputrec inputRecord;
    inputRecord.pbcType = PbcType::No;

    const hsize_t numAtoms = 6;
    gmx_mtop_t    mtop;
    mtop.natoms = numAtoms;

    file().setupFileFromInput(mtop, inputRecord);
    const auto [group, groupGuard] =
            makeH5mdGroupGuard(openGroup(fileid(), "/particles/system/box"));

    EXPECT_EQ(getAttribute<int32_t>(group, "dimension"), DIM)
            << "Dimension attribute must be 3 for all kinds of PBC";
    EXPECT_EQ(getAttributeVector<std::string>(group, "boundary"),
              std::vector<std::string>({ "none", "none", "none" }))
            << "For PBC=no all values are none";
}

TEST_F(H5mdIoTest, BoxGroupAttributesPbcScrew)
{
    t_inputrec inputRecord;
    inputRecord.pbcType = PbcType::Screw;

    const hsize_t numAtoms = 6;
    gmx_mtop_t    mtop;
    mtop.natoms = numAtoms;

    file().setupFileFromInput(mtop, inputRecord);
    const auto [group, groupGuard] =
            makeH5mdGroupGuard(openGroup(fileid(), "/particles/system/box"));

    EXPECT_EQ(getAttribute<int32_t>(group, "dimension"), DIM)
            << "Dimension attribute must be 3 for all kinds of PBC";
    EXPECT_EQ(getAttributeVector<std::string>(group, "boundary"),
              std::vector<std::string>({ "none", "none", "none" }))
            << "For PBC=screw all values are none";
}

// Test helper alias for parametrizing fixtures with position precision (nullopt = full precision)
using PositionPrecision = std::optional<double>;

//! Help GoogleTest name our test cases.
std::string nameOfTest(const testing::TestParamInfo<PositionPrecision>& info)
{
    std::string testName = info.param.has_value()
                                   ? formatString("PositionPrecision%g", info.param.value())
                                   : "FullPrecision";

    // Note that the returned names must be unique and may use only
    // alphanumeric ASCII characters. It's not supposed to contain
    // underscores (see the GoogleTest FAQ
    // why-should-test-suite-names-and-test-names-not-contain-underscore),
    // but doing so works for now, is likely to remain so, and makes
    // such test names much more readable.
    testName = replaceAll(testName, "-", "_");
    testName = replaceAll(testName, ".", "_");
    testName = replaceAll(testName, " ", "_");
    return testName;
}

class H5mdWriteNextFrameTest : public H5mdIoTest, public ::testing::WithParamInterface<PositionPrecision>
{
public:
    H5mdWriteNextFrameTest() :
        absoluteError_{ GetParam().has_value() ? std::make_optional(1.0 / (2.0 * GetParam().value()))
                                               : std::nullopt },
        tolerance_{ absoluteError_.has_value() ? absoluteTolerance(absoluteError_.value())
                                               : defaultRealTolerance() }
    {
    }

    //! Return the absolute error for the parametrized position precision
    const std::optional<double>& absoluteError() const { return absoluteError_; }

    //! Return the floating point tolerance for the parametrized position precision
    FloatingPointTolerance tolerance() const { return tolerance_; }

    //! Return any common reasons to skip this test if necessary.
    MessageStringCollector getSkipMessagesIfNecessary() const
    {
        MessageStringCollector messages;
        MessageStringContext   messagesContext(&messages, "Test is being skipped because:");

        messages.appendIf(!sz3CompressionIsAvailable() && GetParam().has_value(),
                          "Position precision is used but GROMACS is not built with SZ3");

        return messages;
    }

private:
    const std::optional<double> absoluteError_;

    const FloatingPointTolerance tolerance_;
};

TEST_P(H5mdWriteNextFrameTest, FirstCallWithPositionsCreatesTimeDataBlock)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;
    gmx_mtop_t mtop;
    mtop.natoms = sevenParticles;

    constexpr char pathToPosition[] = "/particles/system/position";
    constexpr char pathToVelocity[] = "/particles/system/velocity";
    constexpr char pathToForce[]    = "/particles/system/force";

    file().setupFileFromInput(mtop, inputRecord);
    std::vector<RVec> valuesToWrite(sevenParticles, { 0.0, 0.0, 0.0 });

    {
        SCOPED_TRACE("Sanity check: No time data blocks should exist before first write");
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToPosition), H5mdError);
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToVelocity), H5mdError);
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToForce), H5mdError);
    }
    {
        SCOPED_TRACE("Writing positions creates corresponding time data block only");
        file().writeNextFrame(valuesToWrite, {}, {}, c_unusedBox, 0, 0, GetParam());
        ASSERT_NO_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToPosition));
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToVelocity), H5mdError);
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToForce), H5mdError);
    }
}

TEST_P(H5mdWriteNextFrameTest, PositionPrecisionSetsSz3CompressionToPositionDataBlockOnly)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    constexpr int64_t numParticles = 7;
    t_inputrec        inputRecord;
    gmx_mtop_t        mtop;
    mtop.natoms = numParticles;

    constexpr char pathToPosition[] = "/particles/system/position";
    constexpr char pathToVelocity[] = "/particles/system/velocity";
    constexpr char pathToForce[]    = "/particles/system/force";

    file().setupFileFromInput(mtop, inputRecord);
    std::vector<RVec> valuesToWrite(numParticles, { 0.0, 0.0, 0.0 });

    file().writeNextFrame(valuesToWrite, valuesToWrite, valuesToWrite, c_unusedBox, 0, 0, GetParam());

    H5mdTimeDataBlock<RVec> positionBlock(fileid(), pathToPosition);
    H5mdTimeDataBlock<RVec> velocityBlock(fileid(), pathToVelocity);
    H5mdTimeDataBlock<RVec> forceBlock(fileid(), pathToForce);

    EXPECT_EQ(positionBlock.absoluteError().has_value(), GetParam().has_value());
    if (GetParam().has_value())
    {
        EXPECT_DOUBLE_EQ(positionBlock.absoluteError().value(), absoluteError().value());
    }
    EXPECT_FALSE(velocityBlock.absoluteError().has_value());
    EXPECT_FALSE(forceBlock.absoluteError().has_value());
}

TEST_P(H5mdWriteNextFrameTest, FirstCallWithVelocitiesCreatesTimeDataBlock)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;
    gmx_mtop_t mtop;
    mtop.natoms = sevenParticles;

    constexpr char pathToPosition[] = "/particles/system/position";
    constexpr char pathToVelocity[] = "/particles/system/velocity";
    constexpr char pathToForce[]    = "/particles/system/force";

    file().setupFileFromInput(mtop, inputRecord);
    std::vector<RVec> valuesToWrite(sevenParticles, { 0.0, 0.0, 0.0 });

    {
        SCOPED_TRACE("Sanity check: No time data blocks should exist before first write");
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToPosition), H5mdError);
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToVelocity), H5mdError);
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToForce), H5mdError);
    }
    {
        SCOPED_TRACE("Writing velocities creates corresponding time data block only");
        file().writeNextFrame({}, valuesToWrite, {}, c_unusedBox, 0, 0, GetParam());
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToPosition), H5mdError);
        ASSERT_NO_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToVelocity));
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToForce), H5mdError);
    }
}

TEST_P(H5mdWriteNextFrameTest, FirstCallWithForcesCreatesTimeDataBlock)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;
    gmx_mtop_t mtop;
    mtop.natoms = sevenParticles;

    constexpr char pathToPosition[] = "/particles/system/position";
    constexpr char pathToVelocity[] = "/particles/system/velocity";
    constexpr char pathToForce[]    = "/particles/system/force";

    file().setupFileFromInput(mtop, inputRecord);
    std::vector<RVec> valuesToWrite(sevenParticles, { 0.0, 0.0, 0.0 });

    {
        SCOPED_TRACE("Sanity check: No time data blocks should exist before first write");
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToPosition), H5mdError);
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToVelocity), H5mdError);
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToForce), H5mdError);
    }
    {
        SCOPED_TRACE("Writing forces creates corresponding time data block only");
        file().writeNextFrame({}, {}, valuesToWrite, c_unusedBox, 0, 0, GetParam());
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToPosition), H5mdError);
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToVelocity), H5mdError);
        ASSERT_NO_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToForce));
    }
}

TEST_P(H5mdWriteNextFrameTest, FirstCallWithPositionsAlsoCreatesLinkedBoxTimeDataBlock)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;
    gmx_mtop_t mtop;
    mtop.natoms = sevenParticles;

    constexpr char pathToPosition[] = "/particles/system/position";
    constexpr char pathToBox[]      = "/particles/system/box/edges";

    file().setupFileFromInput(mtop, inputRecord);
    const std::vector<RVec> valuesToWrite(sevenParticles, { 0.0, 0.0, 0.0 });
    const matrix boxToWrite = { { 0.1, 0.2, 0.3 }, { 1.1, 1.2, 1.3 }, { 2.1, 2.2, 2.3 } };

    {
        SCOPED_TRACE("Sanity check: No time data blocks should exist before first write");
        ASSERT_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToPosition), H5mdError);
        ASSERT_THROW_GMX(H5mdTimeDataBlock<real>(fileid(), pathToBox), H5mdError);
    }
    {
        SCOPED_TRACE("Writing positions creates box data set");
        file().writeNextFrame(valuesToWrite, {}, {}, boxToWrite, 0, 0, GetParam());
        ASSERT_NO_THROW_GMX(H5mdTimeDataBlock<RVec>(fileid(), pathToPosition));
        ASSERT_NO_THROW_GMX(H5mdTimeDataBlock<real>(fileid(), pathToBox));
    }
    {
        SCOPED_TRACE("Assert that box time and step data sets are hard linked");

        // Open the position step and time data sets explicitly
        // and write an extra frame
        H5mdScalarFrameDataSet<int64_t> stepInPositionGroup(fileid(),
                                                            "/particles/system/position/step");
        H5mdScalarFrameDataSet<double>  timeInPositionGroup(fileid(),
                                                           "/particles/system/position/time");
        const int64_t                   stepToWrite = 51;
        stepInPositionGroup.writeNextFrame(stepToWrite);
        const double timeToWrite = -501.5;
        timeInPositionGroup.writeNextFrame(timeToWrite);

        // Open the box step and time data sets and assert that
        // the values were also "written" here
        H5mdScalarFrameDataSet<int64_t> stepInBoxGroup(fileid(), "/particles/system/box/edges/step");
        int64_t readStepBuffer;
        stepInBoxGroup.readFrame(1, &readStepBuffer);
        EXPECT_EQ(readStepBuffer, stepToWrite)
                << "Step written to position block must exist in the box block";

        H5mdScalarFrameDataSet<double> timeInBoxGroup(fileid(), "/particles/system/box/edges/time");
        double                         readTimeBuffer;
        timeInBoxGroup.readFrame(1, &readTimeBuffer);
        EXPECT_EQ(readTimeBuffer, timeToWrite)
                << "Time written to position block must exist in the box block";
    }
}

TEST_P(H5mdWriteNextFrameTest, Works)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;

    // Read the topology from a test system in our simulation data base
    const std::string fileNameBase = "spc2-traj";
    TprAndFileManager tprFileHandle(fileNameBase);
    bool              haveTopology;
    gmx_mtop_t        mtop;
    readConfAndTopology(tprFileHandle.tprName(), &haveTopology, &mtop, nullptr, nullptr, nullptr, nullptr);
    const hsize_t numAtoms = static_cast<hsize_t>(mtop.natoms);

    file().setupFileFromInput(mtop, inputRecord);

    constexpr int                            numFrames = 3;
    const std::array<int64_t, numFrames>     steps     = { 5001, 10, 200050 };
    const std::array<double, numFrames>      times     = { 50.1, -1.15, 256.1 };
    std::array<std::vector<RVec>, numFrames> positions;
    std::array<std::vector<RVec>, numFrames> velocities;
    std::array<std::vector<RVec>, numFrames> forces;
    std::array<matrix, numFrames>            boxes;

    TrajectoryFrameDataGenerator positionGenerator(TrajectoryFrameMode::Positive);
    TrajectoryFrameDataGenerator velocityGenerator(TrajectoryFrameMode::Negative);
    TrajectoryFrameDataGenerator forceGenerator(TrajectoryFrameMode::Alternating);
    MatrixFrameDataGenerator     boxGenerator;

    // Write unique per-frame values to the file (and to our per-frame buffers above for verification)
    for (int frameIndex = 0; frameIndex < numFrames; ++frameIndex)
    {
        positions[frameIndex].resize(numAtoms);
        velocities[frameIndex].resize(numAtoms);
        forces[frameIndex].resize(numAtoms);

        positionGenerator(positions[frameIndex]);
        velocityGenerator(velocities[frameIndex]);
        forceGenerator(forces[frameIndex]);
        boxGenerator(boxes[frameIndex]);

        file().writeNextFrame(positions[frameIndex],
                              velocities[frameIndex],
                              forces[frameIndex],
                              boxes[frameIndex],
                              steps[frameIndex],
                              times[frameIndex],
                              GetParam());
    }

    H5mdTimeDataBlock<RVec> positionDataSet(fileid(), "/particles/system/position");
    H5mdTimeDataBlock<RVec> velocityDataSet(fileid(), "/particles/system/velocity");
    H5mdTimeDataBlock<RVec> forceDataSet(fileid(), "/particles/system/force");
    H5mdFrameDataSet<real>  boxDataSet(fileid(), "/particles/system/box/edges/value");

    {
        SCOPED_TRACE("Assert that the correct number of frames were written");
        EXPECT_EQ(positionDataSet.numFrames(), numFrames);
        EXPECT_EQ(velocityDataSet.numFrames(), numFrames);
        EXPECT_EQ(forceDataSet.numFrames(), numFrames);
        EXPECT_EQ(boxDataSet.numFrames(), numFrames);
    }
    {
        SCOPED_TRACE("Assert that trajectory data was written correctly");
        for (int i = 0; i < numFrames; ++i)
        {
            std::vector<RVec> readValueBuffer(numAtoms);
            positionDataSet.readValueAtIndex(i, readValueBuffer);
            EXPECT_THAT(readValueBuffer, Pointwise(RVecEq(tolerance()), positions[i]));
            velocityDataSet.readValueAtIndex(i, readValueBuffer);
            EXPECT_EQ(readValueBuffer, velocities[i]);
            forceDataSet.readValueAtIndex(i, readValueBuffer);
            EXPECT_EQ(readValueBuffer, forces[i]);
            std::array<real, DIM * DIM> readBoxBuffer;
            boxDataSet.readFrame(i, readBoxBuffer);
            EXPECT_THAT(constArrayRefFromArray(reinterpret_cast<real*>(boxes[i]), 9),
                        ::testing::Pointwise(::testing::Eq(), readBoxBuffer));
        }
    }
    {
        SCOPED_TRACE("Assert that steps were written correctly");
        for (int i = 0; i < numFrames; ++i)
        {
            EXPECT_EQ(*positionDataSet.readStepAtIndex(i), steps[i]);
            EXPECT_EQ(*velocityDataSet.readStepAtIndex(i), steps[i]);
            EXPECT_EQ(*forceDataSet.readStepAtIndex(i), steps[i]);
        }
    }
    {
        SCOPED_TRACE("Assert that times were written correctly");
        for (int i = 0; i < numFrames; ++i)
        {
            EXPECT_FLOAT_EQ(*positionDataSet.readTimeAtIndex(i), times[i]);
            EXPECT_FLOAT_EQ(*velocityDataSet.readTimeAtIndex(i), times[i]);
            EXPECT_FLOAT_EQ(*forceDataSet.readTimeAtIndex(i), times[i]);
        }
    }
}

TEST_P(H5mdWriteNextFrameTest, DoesNotWriteEmptyRefs)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;

    // Read the topology from a test system in our simulation data base
    const std::string fileNameBase = "spc2-traj";
    TprAndFileManager tprFileHandle(fileNameBase);
    bool              haveTopology;
    gmx_mtop_t        mtop;
    readConfAndTopology(tprFileHandle.tprName(), &haveTopology, &mtop, nullptr, nullptr, nullptr, nullptr);
    const hsize_t numAtoms = static_cast<hsize_t>(mtop.natoms);

    file().setupFileFromInput(mtop, inputRecord);

    std::vector<RVec> positionsToWrite(numAtoms);
    std::vector<RVec> velocitiesToWrite(numAtoms);
    std::vector<RVec> forcesToWrite(numAtoms);

    // Generate unique values to fill each value array above
    TrajectoryFrameDataGenerator(TrajectoryFrameMode::Positive, {})(positionsToWrite);
    TrajectoryFrameDataGenerator(TrajectoryFrameMode::Negative, {})(velocitiesToWrite);
    TrajectoryFrameDataGenerator(TrajectoryFrameMode::Alternating, {})(forcesToWrite);

    file().writeNextFrame({}, {}, {}, c_unusedBox, 0, 0, GetParam());
    file().writeNextFrame(positionsToWrite, {}, {}, c_unusedBox, 0, 0, GetParam());
    file().writeNextFrame({}, velocitiesToWrite, {}, c_unusedBox, 0, 0, GetParam());
    file().writeNextFrame({}, {}, forcesToWrite, c_unusedBox, 0, 0, GetParam());

    H5mdTimeDataBlock<RVec> positionDataSet(fileid(), "/particles/system/position");
    H5mdTimeDataBlock<RVec> velocityDataSet(fileid(), "/particles/system/velocity");
    H5mdTimeDataBlock<RVec> forceDataSet(fileid(), "/particles/system/force");
    {
        SCOPED_TRACE("Assert that only one frame was written to each data set");
        EXPECT_EQ(positionDataSet.numFrames(), 1);
        EXPECT_EQ(velocityDataSet.numFrames(), 1);
        EXPECT_EQ(forceDataSet.numFrames(), 1);
    }
    {
        SCOPED_TRACE("Assert that the correct values were written to frame 0");
        std::vector<RVec> readValueBuffer(numAtoms);
        positionDataSet.readValueAtIndex(0, readValueBuffer);
        EXPECT_EQ(readValueBuffer, positionsToWrite);
        velocityDataSet.readValueAtIndex(0, readValueBuffer);
        EXPECT_EQ(readValueBuffer, velocitiesToWrite);
        forceDataSet.readValueAtIndex(0, readValueBuffer);
        EXPECT_EQ(readValueBuffer, forcesToWrite);
    }
}

TEST_P(H5mdWriteNextFrameTest, ThrowsForBuffersWithIncorrectSize)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;

    // Read the topology from a test system in our simulation data base
    const std::string fileNameBase = "spc2-traj";
    TprAndFileManager tprFileHandle(fileNameBase);
    bool              haveTopology;
    gmx_mtop_t        mtop;
    readConfAndTopology(tprFileHandle.tprName(), &haveTopology, &mtop, nullptr, nullptr, nullptr, nullptr);
    const hsize_t numAtoms = static_cast<hsize_t>(mtop.natoms);

    file().setupFileFromInput(mtop, inputRecord);

    std::vector<RVec> bufferTooSmall(numAtoms - 1, { 0.0, 0.0, 0.0 });
    std::vector<RVec> bufferTooLarge(numAtoms + 1, { 0.0, 0.0, 0.0 });
    std::vector<RVec> bufferJustRight(numAtoms, { 0.0, 0.0, 0.0 });

    EXPECT_NO_THROW_GMX(file().writeNextFrame(bufferJustRight, {}, {}, c_unusedBox, 0, 0, GetParam()));
    EXPECT_THROW_GMX(file().writeNextFrame(bufferTooSmall, {}, {}, c_unusedBox, 0, 0, GetParam()), H5mdError);
    EXPECT_THROW_GMX(file().writeNextFrame(bufferTooLarge, {}, {}, c_unusedBox, 0, 0, GetParam()), H5mdError);
    EXPECT_NO_THROW_GMX(file().writeNextFrame({}, bufferJustRight, {}, c_unusedBox, 0, 0, GetParam()));
    EXPECT_THROW_GMX(file().writeNextFrame({}, bufferTooSmall, {}, c_unusedBox, 0, 0, GetParam()), H5mdError);
    EXPECT_THROW_GMX(file().writeNextFrame({}, bufferTooLarge, {}, c_unusedBox, 0, 0, GetParam()), H5mdError);
    EXPECT_NO_THROW_GMX(file().writeNextFrame({}, {}, bufferJustRight, c_unusedBox, 0, 0, GetParam()));
    EXPECT_THROW_GMX(file().writeNextFrame({}, {}, bufferTooSmall, c_unusedBox, 0, 0, GetParam()), H5mdError);
    EXPECT_THROW_GMX(file().writeNextFrame({}, {}, bufferTooLarge, c_unusedBox, 0, 0, GetParam()), H5mdError);
}

TEST_P(H5mdWriteNextFrameTest, UnitsAreSetCorrectly)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;
    gmx_mtop_t mtop;
    mtop.natoms = oneParticle;

    file().setupFileFromInput(mtop, inputRecord);
    std::vector<RVec> valuesToWrite(oneParticle, { 0.0, 0.0, 0.0 });
    file().writeNextFrame(valuesToWrite, valuesToWrite, valuesToWrite, c_unusedBox, 0, 0, GetParam());

    {
        SCOPED_TRACE("Units for position data sets");
        const auto [group, groupGuard] =
                makeH5mdGroupGuard(openGroup(fileid(), "/particles/system/position"));
        const auto [valueDataSet, valueDataSetGuard] =
                makeH5mdDataSetGuard(H5Dopen(group, "value", H5P_DEFAULT));
        const auto [stepDataSet, stepDataSetGuard] =
                makeH5mdDataSetGuard(H5Dopen(group, "step", H5P_DEFAULT));
        const auto [timeDataSet, timeDataSetGuard] =
                makeH5mdDataSetGuard(H5Dopen(group, "time", H5P_DEFAULT));

        EXPECT_THAT(getAttribute<std::string>(valueDataSet, "unit"),
                    ::testing::Optional(::testing::StrEq("nm")));
        EXPECT_EQ(getAttribute<std::string>(stepDataSet, "unit"), std::nullopt);
        EXPECT_THAT(getAttribute<std::string>(timeDataSet, "unit"),
                    ::testing::Optional(::testing::StrEq("ps")));
    }
    {
        SCOPED_TRACE("Units for velocity data sets");
        const auto [group, groupGuard] =
                makeH5mdGroupGuard(openGroup(fileid(), "/particles/system/velocity"));
        const auto [valueDataSet, valueDataSetGuard] =
                makeH5mdDataSetGuard(H5Dopen(group, "value", H5P_DEFAULT));
        const auto [stepDataSet, stepDataSetGuard] =
                makeH5mdDataSetGuard(H5Dopen(group, "step", H5P_DEFAULT));
        const auto [timeDataSet, timeDataSetGuard] =
                makeH5mdDataSetGuard(H5Dopen(group, "time", H5P_DEFAULT));

        EXPECT_THAT(getAttribute<std::string>(valueDataSet, "unit"),
                    ::testing::Optional(::testing::StrEq("nm ps-1")));
        EXPECT_EQ(getAttribute<std::string>(stepDataSet, "unit"), std::nullopt);
        EXPECT_THAT(getAttribute<std::string>(timeDataSet, "unit"),
                    ::testing::Optional(::testing::StrEq("ps")));
    }
    {
        SCOPED_TRACE("Units for force data sets");
        const auto [group, groupGuard] =
                makeH5mdGroupGuard(openGroup(fileid(), "/particles/system/force"));
        const auto [valueDataSet, valueDataSetGuard] =
                makeH5mdDataSetGuard(H5Dopen(group, "value", H5P_DEFAULT));
        const auto [stepDataSet, stepDataSetGuard] =
                makeH5mdDataSetGuard(H5Dopen(group, "step", H5P_DEFAULT));
        const auto [timeDataSet, timeDataSetGuard] =
                makeH5mdDataSetGuard(H5Dopen(group, "time", H5P_DEFAULT));

        EXPECT_THAT(getAttribute<std::string>(valueDataSet, "unit"),
                    ::testing::Optional(::testing::StrEq("kJ mol-1 nm-1")));
        EXPECT_EQ(getAttribute<std::string>(stepDataSet, "unit"), std::nullopt);
        EXPECT_THAT(getAttribute<std::string>(timeDataSet, "unit"),
                    ::testing::Optional(::testing::StrEq("ps")));
    }
    {
        SCOPED_TRACE("Units for box data set");
        const auto [group, groupGuard] =
                makeH5mdGroupGuard(openGroup(fileid(), "/particles/system/box/edges"));
        const auto [valueDataSet, valueDataSetGuard] =
                makeH5mdDataSetGuard(H5Dopen(group, "value", H5P_DEFAULT));

        // Since the step and time data sets are hard linked to
        // the position group we only check the value data set here
        EXPECT_THAT(getAttribute<std::string>(valueDataSet, "unit"),
                    ::testing::Optional(::testing::StrEq("nm")));
    }
}

INSTANTIATE_TEST_SUITE_P(Works, H5mdWriteNextFrameTest, ::testing::Values(std::nullopt, 1000), nameOfTest);

//! \brief Helper function to return an ArrayRef<RVec> from an input rvec pointer \p values.
ArrayRef<RVec> asRVecArray(rvec* values, int64_t numValues)
{
    return arrayRefFromArray(reinterpret_cast<RVec*>(values), numValues);
}

using H5mdReadNextFrame = H5mdWriteNextFrameTest;

TEST_P(H5mdReadNextFrame, Works)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;

    const int  numAtoms = 6;
    gmx_mtop_t mtop;
    mtop.natoms = numAtoms;

    file().setupFileFromInput(mtop, inputRecord);

    constexpr int                            numFrames = 3;
    const std::array<int64_t, numFrames>     steps     = { 5001, 10, 200050 };
    const std::array<double, numFrames>      times     = { 50.1, -1.15, 256.1 };
    std::array<std::vector<RVec>, numFrames> positions;
    std::array<std::vector<RVec>, numFrames> velocities;
    std::array<std::vector<RVec>, numFrames> forces;
    std::array<matrix, numFrames>            boxes;

    TrajectoryFrameDataGenerator positionGenerator(TrajectoryFrameMode::Positive);
    TrajectoryFrameDataGenerator velocityGenerator(TrajectoryFrameMode::Negative);
    TrajectoryFrameDataGenerator forceGenerator(TrajectoryFrameMode::Alternating);
    MatrixFrameDataGenerator     boxGenerator;

    // Write unique per-frame values to the file (and to our per-frame buffers above for verification)
    for (int frameIndex = 0; frameIndex < numFrames; ++frameIndex)
    {
        positions[frameIndex].resize(numAtoms);
        velocities[frameIndex].resize(numAtoms);
        forces[frameIndex].resize(numAtoms);

        positionGenerator(positions[frameIndex]);
        velocityGenerator(velocities[frameIndex]);
        forceGenerator(forces[frameIndex]);
        boxGenerator(boxes[frameIndex]);

        file().writeNextFrame(positions[frameIndex],
                              velocities[frameIndex],
                              forces[frameIndex],
                              boxes[frameIndex],
                              steps[frameIndex],
                              times[frameIndex],
                              GetParam());
    }

    t_trxframe* frame;
    snew(frame, 1);
    for (int frameIndex = 0; frameIndex < numFrames; ++frameIndex)
    {
        EXPECT_TRUE(file().readNextFrame(frame)) << "Must return true for a successful read";

        EXPECT_EQ(frame->bPrec, GetParam().has_value());
        if (GetParam().has_value())
        {
            EXPECT_REAL_EQ(frame->prec, GetParam().value());
        }

        EXPECT_TRUE(frame->bX);
        EXPECT_THAT(asRVecArray(frame->x, frame->natoms),
                    Pointwise(RVecEq(tolerance()), positions[frameIndex]));
        EXPECT_TRUE(frame->bV);
        EXPECT_THAT(asRVecArray(frame->v, frame->natoms),
                    ::testing::Pointwise(::testing::Eq(), velocities[frameIndex]));
        EXPECT_TRUE(frame->bF);
        EXPECT_THAT(asRVecArray(frame->f, frame->natoms),
                    ::testing::Pointwise(::testing::Eq(), forces[frameIndex]));
        EXPECT_TRUE(frame->bX);
        EXPECT_THAT(constArrayRefFromArray(reinterpret_cast<real*>(frame->box), DIM * DIM),
                    ::testing::Pointwise(
                            ::testing::FloatEq(),
                            constArrayRefFromArray(reinterpret_cast<real*>(boxes[frameIndex]), DIM * DIM)));
        EXPECT_TRUE(frame->bStep);
        EXPECT_EQ(frame->step, steps[frameIndex]);
        EXPECT_TRUE(frame->bTime);
        EXPECT_FLOAT_EQ(frame->time, times[frameIndex]);
    }
    EXPECT_FALSE(file().readNextFrame(frame))
            << "Must return false when no more frames exist to read";
    done_frame(frame);
    sfree(frame);
}

TEST_P(H5mdReadNextFrame, ReturnsFalseBeforeDataIsWritten)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;
    const int  numAtoms = 1;
    gmx_mtop_t mtop;
    mtop.natoms = numAtoms;
    file().setupFileFromInput(mtop, inputRecord);

    t_trxframe* frame;
    snew(frame, 1);
    EXPECT_FALSE(file().readNextFrame(frame));
    std::vector<RVec> valuesToWrite = { { 0.0, 1.0, 2.0 } };
    file().writeNextFrame(valuesToWrite, valuesToWrite, valuesToWrite, c_unusedBox, 0, 0.0, GetParam());
    EXPECT_TRUE(file().readNextFrame(frame));
    done_frame(frame);
    sfree(frame);
}

TEST_P(H5mdReadNextFrame, WorksIfNoDataSetsExists)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;
    const int  numAtoms = 1;
    gmx_mtop_t mtop;
    mtop.natoms = numAtoms;
    file().setupFileFromInput(mtop, inputRecord);

    t_trxframe* frame;
    snew(frame, 1);
    EXPECT_FALSE(file().readNextFrame(frame));
    EXPECT_FALSE(frame->bX);
    EXPECT_FALSE(frame->bV);
    EXPECT_FALSE(frame->bF);
    EXPECT_FALSE(frame->bBox);
    EXPECT_FALSE(frame->bStep);
    EXPECT_FALSE(frame->bTime);
    done_frame(frame);
    sfree(frame);
}

TEST_P(H5mdReadNextFrame, WorksIfOnlyPositionDataExists)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;
    const int  numAtoms = 1;
    gmx_mtop_t mtop;
    mtop.natoms = numAtoms;

    file().setupFileFromInput(mtop, inputRecord);

    const std::vector<RVec> valuesToWrite = { { 0.0, 1.0, 2.0 } };
    matrix boxToWrite = { { 0.1, 0.2, 0.3 }, { 1.1, 1.2, 1.3 }, { 2.1, 2.2, 2.3 } };
    file().writeNextFrame(valuesToWrite, {}, {}, boxToWrite, -1, -1.0, GetParam());

    t_trxframe* frame;
    snew(frame, 1);
    EXPECT_TRUE(file().readNextFrame(frame));
    EXPECT_TRUE(frame->bX);
    EXPECT_THAT(asRVecArray(frame->x, frame->natoms), Pointwise(RVecEq(tolerance()), valuesToWrite));
    EXPECT_FALSE(frame->bV);
    EXPECT_FALSE(frame->bF);
    EXPECT_TRUE(frame->bBox) << "Simulation box must be read when positions are";
    EXPECT_THAT(constArrayRefFromArray(reinterpret_cast<real*>(frame->box), DIM * DIM),
                ::testing::Pointwise(
                        ::testing::FloatEq(),
                        constArrayRefFromArray(reinterpret_cast<real*>(boxToWrite), DIM * DIM)));
    done_frame(frame);
    sfree(frame);
}

TEST_P(H5mdReadNextFrame, WorksIfOnlyVelocityDataExists)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;
    const int  numAtoms = 1;
    gmx_mtop_t mtop;
    mtop.natoms = numAtoms;

    file().setupFileFromInput(mtop, inputRecord);

    const std::vector<RVec> valuesToWrite = { { 0.0, 1.0, 2.0 } };
    file().writeNextFrame({}, valuesToWrite, {}, c_unusedBox, -1, -1.0, GetParam());

    t_trxframe* frame;
    snew(frame, 1);
    EXPECT_TRUE(file().readNextFrame(frame));
    EXPECT_FALSE(frame->bX);
    EXPECT_TRUE(frame->bV);
    EXPECT_THAT(asRVecArray(frame->v, frame->natoms), ::testing::Pointwise(::testing::Eq(), valuesToWrite));
    EXPECT_FALSE(frame->bF);
    EXPECT_FALSE(frame->bBox);
    done_frame(frame);
    sfree(frame);
}

TEST_P(H5mdReadNextFrame, WorksIfOnlyForceDataExists)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;
    const int  numAtoms = 1;
    gmx_mtop_t mtop;
    mtop.natoms = numAtoms;

    file().setupFileFromInput(mtop, inputRecord);

    const std::vector<RVec> valuesToWrite = { { 0.0, 1.0, 2.0 } };
    matrix boxToWrite = { { 0.1, 0.2, 0.3 }, { 1.1, 1.2, 1.3 }, { 2.1, 2.2, 2.3 } };
    file().writeNextFrame({}, {}, valuesToWrite, boxToWrite, -1, -1.0, GetParam());

    t_trxframe* frame;
    snew(frame, 1);
    EXPECT_TRUE(file().readNextFrame(frame));
    EXPECT_FALSE(frame->bX);
    EXPECT_FALSE(frame->bV);
    EXPECT_TRUE(frame->bF);
    EXPECT_THAT(asRVecArray(frame->f, frame->natoms), ::testing::Pointwise(::testing::Eq(), valuesToWrite));
    EXPECT_FALSE(frame->bBox);
    done_frame(frame);
    sfree(frame);
}

TEST_P(H5mdReadNextFrame, DataSetsWithDifferentStepFrequenciesAreReadInOrder)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;

    const int  numAtoms = 1;
    gmx_mtop_t mtop;
    mtop.natoms = numAtoms;
    file().setupFileFromInput(mtop, inputRecord);

    // First frame: Velocity only
    const int64_t           step1     = 1;
    const std::vector<RVec> velocity1 = { { 0.3, 0.4, 0.5 } };
    file().writeNextFrame({}, velocity1, {}, c_unusedBox, step1, static_cast<double>(step1), GetParam());

    // Second frame: Position + Force
    const int64_t           step2     = 2;
    const std::vector<RVec> position1 = { { 0.0, 0.1, 0.2 } };
    const std::vector<RVec> force1    = { { 0.6, 0.7, 0.8 } };
    file().writeNextFrame(
            position1, {}, force1, c_unusedBox, step2, static_cast<double>(step2), GetParam());

    // Third frame: Velocity + force
    const int64_t           step3     = 3;
    const std::vector<RVec> velocity2 = { { 1.3, 1.4, 1.5 } };
    const std::vector<RVec> force2    = { { 1.6, 1.7, 1.8 } };
    file().writeNextFrame(
            {}, velocity2, force2, c_unusedBox, step3, static_cast<double>(step3), GetParam());

    // Fourth frame: Position only
    const int64_t           step4     = 4;
    const std::vector<RVec> position2 = { { 1.0, 1.1, 1.2 } };
    file().writeNextFrame(position2, {}, {}, c_unusedBox, step4, static_cast<double>(step4), GetParam());

    // Fifth frame: All
    const int64_t           step5     = 5;
    const std::vector<RVec> position3 = { { 2.0, 2.1, 2.2 } };
    const std::vector<RVec> velocity3 = { { 2.3, 2.4, 2.5 } };
    const std::vector<RVec> force3    = { { 2.6, 2.7, 2.8 } };
    file().writeNextFrame(
            position3, velocity3, force3, c_unusedBox, step5, static_cast<double>(step5), GetParam());

    t_trxframe* frame;
    snew(frame, 1);
    {
        SCOPED_TRACE("Frame 1: Velocity only");
        file().readNextFrame(frame);
        EXPECT_FALSE(frame->bX);
        EXPECT_TRUE(frame->bV);
        EXPECT_THAT(asRVecArray(frame->v, frame->natoms), ::testing::Pointwise(::testing::Eq(), velocity1));
        EXPECT_FALSE(frame->bF);
        EXPECT_FALSE(frame->bBox) << "Box frames are only read when positions are read";
        EXPECT_TRUE(frame->bStep);
        EXPECT_EQ(frame->step, step1);
        EXPECT_TRUE(frame->bTime);
        EXPECT_FLOAT_EQ(frame->time, static_cast<double>(step1));
    }
    {
        SCOPED_TRACE("Frame 2: Position + Force");
        file().readNextFrame(frame);
        EXPECT_TRUE(frame->bX);
        EXPECT_THAT(asRVecArray(frame->x, frame->natoms), Pointwise(RVecEq(tolerance()), position1));
        EXPECT_FALSE(frame->bV);
        EXPECT_TRUE(frame->bF);
        EXPECT_THAT(asRVecArray(frame->f, frame->natoms), ::testing::Pointwise(::testing::Eq(), force1));
        EXPECT_TRUE(frame->bBox) << "Box frames are only read when positions are read";
        EXPECT_TRUE(frame->bStep);
        EXPECT_EQ(frame->step, step2);
        EXPECT_TRUE(frame->bTime);
        EXPECT_FLOAT_EQ(frame->time, static_cast<double>(step2));
    }
    {
        SCOPED_TRACE("Frame 3: Velocity + Force");
        file().readNextFrame(frame);
        EXPECT_FALSE(frame->bX);
        EXPECT_TRUE(frame->bV);
        EXPECT_THAT(asRVecArray(frame->v, frame->natoms), ::testing::Pointwise(::testing::Eq(), velocity2));
        EXPECT_TRUE(frame->bF);
        EXPECT_THAT(asRVecArray(frame->f, frame->natoms), ::testing::Pointwise(::testing::Eq(), force2));
        EXPECT_FALSE(frame->bBox) << "Box frames are only read when positions are read";
        EXPECT_TRUE(frame->bStep);
        EXPECT_EQ(frame->step, step3);
        EXPECT_TRUE(frame->bTime);
        EXPECT_FLOAT_EQ(frame->time, static_cast<double>(step3));
    }
    {
        SCOPED_TRACE("Frame 4: Position only");
        file().readNextFrame(frame);
        EXPECT_TRUE(frame->bX);
        EXPECT_THAT(asRVecArray(frame->x, frame->natoms), Pointwise(RVecEq(tolerance()), position2));
        EXPECT_FALSE(frame->bV);
        EXPECT_FALSE(frame->bF);
        EXPECT_TRUE(frame->bBox) << "Box frames are only read when positions are read";
        EXPECT_TRUE(frame->bStep);
        EXPECT_EQ(frame->step, step4);
        EXPECT_TRUE(frame->bTime);
        EXPECT_FLOAT_EQ(frame->time, static_cast<double>(step4));
    }
    {
        SCOPED_TRACE("Frame 3: Position + Velocity + Force");
        file().readNextFrame(frame);
        EXPECT_TRUE(frame->bX);
        EXPECT_THAT(asRVecArray(frame->x, frame->natoms), Pointwise(RVecEq(tolerance()), position3));
        EXPECT_TRUE(frame->bV);
        EXPECT_THAT(asRVecArray(frame->v, frame->natoms), ::testing::Pointwise(::testing::Eq(), velocity3));
        EXPECT_TRUE(frame->bF);
        EXPECT_THAT(asRVecArray(frame->f, frame->natoms), ::testing::Pointwise(::testing::Eq(), force3));
        EXPECT_TRUE(frame->bBox) << "Box frames are only read when positions are read";
        EXPECT_TRUE(frame->bStep);
        EXPECT_EQ(frame->step, step5);
        EXPECT_TRUE(frame->bTime);
        EXPECT_FLOAT_EQ(frame->time, static_cast<double>(step5));
    }
    done_frame(frame);
    sfree(frame);
}

TEST_P(H5mdReadNextFrame, MissingTimeDataSetsAreHandled)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    // Manually set up the trajectory tree, only position and force data sets store time!
    const DataSetDims frameDims = { 1 };
    {
        const auto [positionGroup, positionGroupGuard] =
                makeH5mdGroupGuard(createGroup(fileid(), "/particles/system/position"));
        H5mdFrameDataSetBuilder<RVec>(positionGroup, "value").withFrameDimension(frameDims).build();
        H5mdFrameDataSetBuilder<int64_t>(positionGroup, "step").build();
        H5mdFrameDataSetBuilder<double>(positionGroup, "time").build();

        const auto [velocityGroup, velocityGroupGuard] =
                makeH5mdGroupGuard(createGroup(fileid(), "/particles/system/velocity"));
        H5mdFrameDataSetBuilder<RVec>(velocityGroup, "value").withFrameDimension(frameDims).build();
        H5mdFrameDataSetBuilder<int64_t>(velocityGroup, "step").build();
        // No time data set here!

        const auto [forceGroup, forceGroupGuard] =
                makeH5mdGroupGuard(createGroup(fileid(), "/particles/system/force"));
        H5mdFrameDataSetBuilder<RVec>(forceGroup, "value").withFrameDimension(frameDims).build();
        H5mdFrameDataSetBuilder<int64_t>(forceGroup, "step").build();
        H5mdFrameDataSetBuilder<double>(forceGroup, "time").build();

        const auto [boxGroup, boxGroupGuard] =
                makeH5mdGroupGuard(createGroup(fileid(), "/particles/system/box/edges"));
        H5mdFrameDataSetBuilder<real>(boxGroup, "value").withFrameDimension({ DIM, DIM }).build();

        file().setupFromExistingFile();
    }

    const std::vector<RVec> valuesToWrite = { { -1.0, -1.0, -1.0 } };

    // Frame 1: Write velocities only (will not write time)
    const double time1 = 1.1;
    file().writeNextFrame({}, valuesToWrite, {}, c_unusedBox, 1, time1, GetParam());

    // Frame 2: Write position + velocity (will write time)
    const double time2 = 2.2;
    file().writeNextFrame(valuesToWrite, valuesToWrite, {}, c_unusedBox, 2, time2, GetParam());

    // Frame 3: Write position only (will write time)
    const double time3 = 3.3;
    file().writeNextFrame(valuesToWrite, {}, {}, c_unusedBox, 3, time3, GetParam());

    // Frame 4: Write velocities only (will not write time)
    const double time4 = 4.4;
    file().writeNextFrame({}, valuesToWrite, {}, c_unusedBox, 4, time4, GetParam());

    // Frame 5: Write velocities + force (will write time)
    const double time5 = 5.5;
    file().writeNextFrame({}, valuesToWrite, valuesToWrite, c_unusedBox, 5, time5, GetParam());

    // Frame 1: Write force only (will write time)
    const double time6 = 6.6;
    file().writeNextFrame({}, {}, valuesToWrite, c_unusedBox, 6, time6, GetParam());

    t_trxframe* frame;
    snew(frame, 1);
    {
        SCOPED_TRACE("Read frame 1 (velocity only, will not have time)");
        file().readNextFrame(frame);
        EXPECT_FALSE(frame->bTime);
    }
    {
        SCOPED_TRACE("Read frame 2 (position + velocity, will have time)");
        file().readNextFrame(frame);
        EXPECT_TRUE(frame->bTime);
        EXPECT_FLOAT_EQ(frame->time, time2);
    }
    {
        SCOPED_TRACE("Read frame 3 (position only, will have time)");
        file().readNextFrame(frame);
        EXPECT_TRUE(frame->bTime);
        EXPECT_FLOAT_EQ(frame->time, time3);
    }
    {
        SCOPED_TRACE("Read frame 4 (velocity only, will not have time)");
        file().readNextFrame(frame);
        EXPECT_FALSE(frame->bTime);
    }
    {
        SCOPED_TRACE("Read frame 5 (velocity + force, will have time)");
        file().readNextFrame(frame);
        EXPECT_TRUE(frame->bTime);
        EXPECT_FLOAT_EQ(frame->time, time5);
    }
    {
        SCOPED_TRACE("Read frame 6 (force only, will have time)");
        file().readNextFrame(frame);
        EXPECT_TRUE(frame->bTime);
        EXPECT_FLOAT_EQ(frame->time, time6);
    }
    done_frame(frame);
    sfree(frame);
}

TEST_P(H5mdReadNextFrame, NonTrajectoryFrameBoolsInTrxFrameAreFalse)
{
    if (const MessageStringCollector skipMessages = getSkipMessagesIfNecessary(); !skipMessages.isEmpty())
    {
        GTEST_SKIP() << skipMessages.toString();
    }

    t_inputrec inputRecord;

    const int  numAtoms = 1;
    gmx_mtop_t mtop;
    mtop.natoms = numAtoms;
    file().setupFileFromInput(mtop, inputRecord);

    const std::vector<RVec> valuesToWrite = { { -1.0, -1.0, -1.0 } };
    file().writeNextFrame(valuesToWrite, valuesToWrite, valuesToWrite, c_unusedBox, -1, -1.0, GetParam());

    t_trxframe* frame;
    snew(frame, 1);

    file().readNextFrame(frame);
    EXPECT_FALSE(frame->bAtoms);
    EXPECT_FALSE(frame->bLambda);
    EXPECT_FALSE(frame->bFepState);
    EXPECT_FALSE(frame->bIndex);
    EXPECT_FALSE(frame->bPBC);
    EXPECT_EQ(frame->bPrec, GetParam().has_value());

    done_frame(frame);
    sfree(frame);
}

INSTANTIATE_TEST_SUITE_P(Works, H5mdReadNextFrame, ::testing::Values(std::nullopt, 1000), nameOfTest);

} // namespace
} // namespace test
} // namespace gmx
