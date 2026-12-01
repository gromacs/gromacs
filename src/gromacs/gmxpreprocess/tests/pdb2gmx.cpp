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
 * Tests for pdb2gmx
 *
 * \author Mark Abraham <mark.j.abraham@gmail.com>
 */

#include "gmxpre.h"

#include "gromacs/gmxpreprocess/pdb2gmx.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include "gromacs/commandline/cmdlineoptionsmodule.h"
#include "gromacs/fileio/confio.h"
#include "gromacs/fileio/filetypes.h"
#include "gromacs/topology/atoms.h"
#include "gromacs/topology/residuetypes.h"
#include "gromacs/topology/symtab.h"
#include "gromacs/utility/arrayref.h"
#include "gromacs/utility/exceptions.h"
#include "gromacs/utility/futil.h"
#include "gromacs/utility/stringutil.h"
#include "gromacs/utility/textreader.h"
#include "gromacs/utility/textwriter.h"
#include "gromacs/utility/unique_cptr.h"
#include "gromacs/utility/vec.h"

#include "testutils/cmdlinetest.h"
#include "testutils/conftest.h"
#include "testutils/filematchers.h"
#include "testutils/refdata.h"
#include "testutils/testasserts.h"
#include "testutils/testfilemanager.h"
#include "testutils/testmatchers.h"
#include "testutils/textblockmatchers.h"

namespace gmx
{
namespace test
{
namespace
{

using test::CommandLine;

//! Test parameter struct.
using CommandLineOptionParams =
        std::tuple<std::string, std::string, std::string, std::string, std::string, std::string, int, bool>;

/*! \brief Strings containing regular expressions for lines to skip
 * when matching.
 *
 * \todo It would be preferable to just scrub the content that actually
 * varies, but we don't use enough regular expression support for that
 * yet. */
std::vector<std::string> c_regexStringsToSkip = { "^;[[:blank:]] *File '.*' was generated.*",
                                                  "^;[[:blank:]]*By user:.*",
                                                  "^;[[:blank:]]*On host:.*",
                                                  "^;[[:blank:]]*At date:.*",
                                                  "^;[[:blank:]]*:-\\).*\\(-:.*",
                                                  "^;[[:blank:]]*Executable:.*",
                                                  "^;[[:blank:]]*Data prefix:.*",
                                                  "^;[[:blank:]]*Working dir:.*",
                                                  "^;[[:blank:]]*pdb2gmx.*-test.*" };
//! Compiled regular expressions for lines to skip when matching.
FilteringExactTextMatch c_textMatcher(c_regexStringsToSkip, false, true);

#if AMBER
bool contains(const std::vector<std::string>& values, const std::string& value)
{
    return std::find(values.begin(), values.end(), value) != values.end();
}

std::map<std::string, std::vector<std::string>> readRtpAtomNames(const std::string& forceFieldName,
                                                                 const std::string& rtpBaseName,
                                                                 const std::vector<std::string>& residueNamesToCheck)
{
    const std::filesystem::path rtpFileName = findLibraryFile(
            formatString("%s.ff/%s.rtp", forceFieldName.c_str(), rtpBaseName.c_str()), false, true);

    std::ifstream inputFile(rtpFileName);
    if (!inputFile.is_open())
    {
        ADD_FAILURE() << "Could not open " << rtpFileName;
        return {};
    }

    std::map<std::string, std::vector<std::string>> atomNamesByResidue;
    std::string                                     residueName;
    bool                                            inAtomsSection = false;
    std::string                                     line;
    while (std::getline(inputFile, line))
    {
        line = line.substr(0, line.find(';'));
        line = stripString(line);
        if (line.empty())
        {
            continue;
        }

        if (line.front() == '[' && line.back() == ']')
        {
            const std::string sectionName = stripString(line.substr(1, line.size() - 2));
            if (sectionName == "atoms")
            {
                // Only collect names from the [ atoms ] block of the residues exercised below.
                inAtomsSection = contains(residueNamesToCheck, residueName);
            }
            else
            {
                inAtomsSection = false;
                residueName = contains(residueNamesToCheck, sectionName) ? sectionName : std::string();
            }
            continue;
        }

        if (inAtomsSection)
        {
            std::istringstream lineStream(line);
            std::string        atomName;
            lineStream >> atomName;
            if (!atomName.empty())
            {
                atomNamesByResidue[residueName].push_back(atomName);
            }
        }
    }

    for (const auto& residueNameToCheck : residueNamesToCheck)
    {
        EXPECT_FALSE(atomNamesByResidue[residueNameToCheck].empty())
                << "No RTP atom names found for residue " << residueNameToCheck << " in " << rtpFileName;
    }

    return atomNamesByResidue;
}

void checkGeneratedHydrogenNamesMatchRtp(const std::string&              outputConfFileName,
                                         const std::string&              forceFieldName,
                                         const std::string&              rtpBaseName,
                                         const std::vector<std::string>& residueNamesToCheck)
{
    // The RTP is the expected naming source. This test therefore passes both before and after an
    // AMBER data rename, as long as generated hydrogen names follow the selected force field.
    const auto rtpAtomNamesByResidue = readRtpAtomNames(forceFieldName, rtpBaseName, residueNamesToCheck);
    ASSERT_EQ(rtpAtomNamesByResidue.size(), residueNamesToCheck.size());

    std::ifstream inputFile(outputConfFileName);
    ASSERT_TRUE(inputFile.is_open()) << "Could not open " << outputConfFileName;

    std::string line;
    ASSERT_TRUE(std::getline(inputFile, line));
    ASSERT_TRUE(std::getline(inputFile, line));
    const int numberOfAtoms = std::stoi(stripString(line));

    std::vector<std::string> checkedResidueNames;
    int                      checkedHydrogenCount = 0;
    for (int atomIndex = 0; atomIndex < numberOfAtoms; atomIndex++)
    {
        ASSERT_TRUE(std::getline(inputFile, line));
        ASSERT_GE(line.size(), 15);

        const std::string residueName = stripString(line.substr(5, 5));
        if (!contains(residueNamesToCheck, residueName))
        {
            continue;
        }

        // pdb2gmx is run with -ignh, so these hydrogens were generated from HDB entries.
        const std::string atomName = stripString(line.substr(10, 5));
        if (atomName.empty() || atomName[0] != 'H')
        {
            continue;
        }

        if (!contains(checkedResidueNames, residueName))
        {
            checkedResidueNames.push_back(residueName);
        }
        checkedHydrogenCount++;
        const auto rtpResidue = rtpAtomNamesByResidue.find(residueName);
        ASSERT_NE(rtpResidue, rtpAtomNamesByResidue.end());
        EXPECT_TRUE(contains(rtpResidue->second, atomName))
                << "Generated hydrogen atom " << atomName << " in residue " << residueName
                << " is not present in " << forceFieldName << ".ff/" << rtpBaseName << ".rtp";
    }

    for (const auto& residueName : residueNamesToCheck)
    {
        EXPECT_TRUE(contains(checkedResidueNames, residueName))
                << "No generated hydrogens checked for residue " << residueName;
    }
    EXPECT_GT(checkedHydrogenCount, 10);
}
#endif

class Pdb2gmxTest : public test::CommandLineTestBase, public ::testing::WithParamInterface<CommandLineOptionParams>
{
public:
    Pdb2gmxTest()
    {
        int outputFileType = std::get<6>(GetParam());
        // If the file type of the output configuration is one
        // commonly used (ie. pdb, gro), then check its content,
        // otherwise just check the output file exists.
        if (outputFileType == efPDB)
        {
            // If we're writing PDB output, we are interested in
            // testing things like TER records and chain IDs.
            std::string outputfile = "conf.";
            outputfile += ftp2ext(outputFileType);
            ExactTextMatch settings;
            setOutputFile("-o", outputfile.c_str(), TextFileMatch(settings));
        }
        else if (outputFileType == efGRO)
        {
            setOutputFile("-o", "conf.gro", ConfMatch().matchFullConfiguration(std::get<7>(GetParam())));
        }
        setOutputFile("-p", "topol.top", TextFileMatch(c_textMatcher));
        std::string inputFileName = std::get<5>(GetParam());
        std::string mergeChoice   = std::get<4>(GetParam());
        if (inputFileName.find("mult-cyc-pep-1") != std::string::npos and mergeChoice == "no")
        {
            for (const auto& fileName : { "topol_Protein_chain_C.itp", "topol_Protein_chain_A.itp" })
            {
                setOutputFileWithGeneratedName(fileName,
                                               fileManager().getTemporaryFilePath(fileName),
                                               TextFileMatch(c_textMatcher));
            }
        }
        if (inputFileName.find("mult-cyc-pep-2") != std::string::npos and mergeChoice == "no")
        {
            for (const auto& fileName : { "topol_Protein_chain_C.itp",
                                          "topol_Protein_chain_E.itp",
                                          "topol_Protein_chain_F.itp" })
            {
                setOutputFileWithGeneratedName(fileName,
                                               fileManager().getTemporaryFilePath(fileName),
                                               TextFileMatch(c_textMatcher));
            }
        }
        if (inputFileName.find("cyc-rna") != std::string::npos and mergeChoice == "no")
        {
            for (const auto& fileName :
                 { "topol_Ion_chain_Q2.itp", "topol_RNA_chain_Q.itp", "topol_RNA_chain_P.itp" })
            {
                setOutputFileWithGeneratedName(fileName,
                                               fileManager().getTemporaryFilePath(fileName),
                                               TextFileMatch(c_textMatcher));
            }
        }
    }

    void runTest(const CommandLine& args)
    {
        CommandLine& cmdline = commandLine();
        cmdline.merge(args);

        TestReferenceChecker rootChecker(this->rootChecker());

        ASSERT_EQ(0, CommandLineTestHelper::runModuleFactory(&pdb2gmxInfo::create, &cmdline));

        checkOutputFiles();
    }
};

TEST_P(Pdb2gmxTest, Runs)
{
    checkTestNameLength();
    const auto& params    = GetParam();
    std::string cmdline[] = { "pdb2gmx",   "-ignh",
                              "-ff",       std::get<0>(params),
                              "-water",    std::get<1>(params),
                              "-vsite",    std::get<2>(params),
                              "-chainsep", std::get<3>(params),
                              "-merge",    std::get<4>(params) };
    setInputFile("-f", std::get<5>(params));
    runTest(CommandLine(cmdline));
}

#if AMBER
class Pdb2gmxAmberHydrogenNamingTest : public test::CommandLineTestBase
{
public:
    void runTest(const std::string&              forceFieldName,
                 const std::string&              inputFileName,
                 const std::string&              rtpBaseName,
                 const std::vector<std::string>& residueNamesToCheck)
    {
        const std::string outputConfFileName = fileManager().getTemporaryFilePath("conf.gro").string();
        const std::string outputTopologyFileName =
                fileManager().getTemporaryFilePath("topol.top").string();

        std::string cmdline[] = { "pdb2gmx",   "-ignh",
                                  "-ff",       forceFieldName,
                                  "-water",    "tip3p",
                                  "-chainsep", "id_or_ter",
                                  "-merge",    "no",
                                  "-o",        outputConfFileName,
                                  "-p",        outputTopologyFileName };
        setInputFile("-f", inputFileName);

        CommandLine& commandLine = this->commandLine();
        commandLine.merge(CommandLine(cmdline));

        ASSERT_EQ(0, CommandLineTestHelper::runModuleFactory(&pdb2gmxInfo::create, &commandLine));

        checkGeneratedHydrogenNamesMatchRtp(
                outputConfFileName, forceFieldName, rtpBaseName, residueNamesToCheck);
    }
};

// Keep this targeted: these stock residues include generated hydrogens whose names come from
// HDB stems, including methylene hydrogens, without adding a test-only force field.
const std::vector<std::string> c_proteinResidueNamesToCheck = { "ASP", "CYS", "ILE", "LEU", "PRO" };

// Nucleotides have methylene hydrogens whose names differ only by primes, e.g. H5' and H5''.
const std::vector<std::string> c_rnaResidueNamesToCheck = { "A", "C", "G", "U" };

TEST_F(Pdb2gmxAmberHydrogenNamingTest, Amber14sbHydrogenNamesMatchResidueTopology)
{
    runTest("amber14sb", "A.pdb", "aminoacids", c_proteinResidueNamesToCheck);
}

TEST_F(Pdb2gmxAmberHydrogenNamingTest, Amber19sbHydrogenNamesMatchResidueTopology)
{
    runTest("amber19sb", "A.pdb", "aminoacids", c_proteinResidueNamesToCheck);
}

TEST_F(Pdb2gmxAmberHydrogenNamingTest, Amber14sbRnaHydrogenNamesMatchResidueTopology)
{
    runTest("amber14sb", "cyc-rna.pdb", "rna", c_rnaResidueNamesToCheck);
}

TEST_F(Pdb2gmxAmberHydrogenNamingTest, Amber19sbRnaHydrogenNamesMatchResidueTopology)
{
    runTest("amber19sb", "cyc-rna.pdb", "rna", c_rnaResidueNamesToCheck);
}

/*! \brief
 * AMBER19SB writes the names of the residue topology building blocks, e.g.
 * A5 and C3 at the ends of an RNA chain. Tools that read the output of
 * pdb2gmx classify residues using residuetypes.dat, so these names must be
 * listed there as RNA.
 */
TEST_F(Pdb2gmxAmberHydrogenNamingTest, Amber19sbRnaOutputResiduesAreRna)
{
    const std::filesystem::path outputConfFileName = fileManager().getTemporaryFilePath("conf.gro");

    CommandLine commandLine;
    commandLine.addOption("pdb2gmx");
    commandLine.addOption("-f", TestFileManager::getInputFilePath("rna-linear-chain.pdb"));
    commandLine.addOption("-ignh");
    commandLine.addOption("-ff", "amber19sb");
    commandLine.addOption("-water", "none");
    commandLine.addOption("-o", outputConfFileName);
    commandLine.addOption("-p", fileManager().getTemporaryFilePath("topol.top"));
    ASSERT_EQ(0, CommandLineTestHelper::runModuleFactory(&pdb2gmxInfo::create, &commandLine));

    t_symtab symtab;
    open_symtab(&symtab);
    const unique_cptr<t_symtab, done_symtab> symtabGuard(&symtab);
    char*                                    title = nullptr;
    t_atoms                                  atoms;
    rvec*                                    x = nullptr;
    PbcType                                  pbcType;
    matrix                                   box;
    readConfAndAtoms(outputConfFileName, &symtab, &title, &atoms, &pbcType, &x, nullptr, box);
    const sfree_guard                     titleGuard(title);
    const sfree_guard                     xGuard(x);
    const unique_cptr<t_atoms, done_atom> atomsGuard(&atoms);

    std::vector<std::string> residueNames;
    residueNames.reserve(atoms.nres);
    for (int i = 0; i < atoms.nres; i++)
    {
        residueNames.emplace_back(*atoms.resinfo[i].name);
    }
    EXPECT_THAT(residueNames, testing::ElementsAre("A5", "G", "U", "C3"));

    const ResidueTypeMap residueTypeMap = residueTypeMapFromLibraryFile("residuetypes.dat");
    for (const auto& residueName : residueNames)
    {
        EXPECT_TRUE(namedResidueHasType(residueTypeMap, residueName, "RNA")) << residueName;
    }
}

//! An atom read from a coordinate file: its name and position (nm).
struct ConfAtom
{
    std::string name;
    RVec        position;
};

//! Read the atom names and positions (nm) from a coordinate file (.gro or .pdb).
std::vector<ConfAtom> readConfAtoms(const std::filesystem::path& fileName)
{
    t_symtab symtab;
    open_symtab(&symtab);
    const unique_cptr<t_symtab, done_symtab> symtabGuard(&symtab);
    char*                                    title = nullptr;
    t_atoms                                  atoms;
    rvec*                                    x = nullptr;
    PbcType                                  pbcType;
    matrix                                   box;
    readConfAndAtoms(fileName, &symtab, &title, &atoms, &pbcType, &x, nullptr, box);
    const sfree_guard                     titleGuard(title);
    const sfree_guard                     xGuard(x);
    const unique_cptr<t_atoms, done_atom> atomsGuard(&atoms);

    std::vector<ConfAtom> result;
    result.reserve(atoms.nr);
    for (int i = 0; i < atoms.nr; i++)
    {
        result.push_back({ *atoms.atomname[i], x[i] });
    }
    return result;
}

//! Find the atom with the given name; throws if it is not present.
ConfAtom findConfAtom(ArrayRef<const ConfAtom> atoms, const std::string& name)
{
    const auto found =
            std::find_if(atoms.begin(),
                         atoms.end(),
                         [&name](const ConfAtom& candidate) { return candidate.name == name; });
    if (found == atoms.end())
    {
        GMX_THROW(InvalidInputError(
                formatString("Atom '%s' not found in the coordinate file", name.c_str())));
    }
    return *found;
}

/*! \brief
 * pdb2gmx must keep hydrogens that are already present in the input,
 * wherever they are in the atom list relative to the atom that the
 * corresponding patch is anchored to (issue #5766: the 5'-terminal hydrogen
 * of RNA precedes its anchor atom in the residue template, which used to
 * corrupt the topology and crash in the next pass of add_h()).
 */
class Pdb2gmxAlreadyPresentHydrogenTest : public test::CommandLineTestBase
{
public:
    void runPdb2gmxKeepingInputHydrogens(const std::filesystem::path& inputFile,
                                         const std::filesystem::path& outputFile)
    {
        // A new command line is used, so that consecutive runs in one test
        // do not accumulate options in the fixture's command line.
        CommandLine commandLine;
        commandLine.addOption("pdb2gmx");
        commandLine.addOption("-f", inputFile);
        commandLine.addOption("-ff", "amber99sb-ildn");
        commandLine.addOption("-water", "tip3p");
        commandLine.addOption("-chainsep", "id_or_ter");
        commandLine.addOption("-merge", "no");
        commandLine.addOption("-o", outputFile);
        commandLine.addOption("-p", fileManager().getTemporaryFilePath("topol.top"));

        ASSERT_EQ(0, CommandLineTestHelper::runModuleFactory(&pdb2gmxInfo::create, &commandLine));
    }
};

TEST_F(Pdb2gmxAlreadyPresentHydrogenTest, TerminalHydrogensInInputMatchGenerated)
{
    const std::filesystem::path confFileNameWithHydrogens =
            fileManager().getTemporaryFilePath("with-h.gro");
    const std::filesystem::path confFileNameWithoutHydrogens =
            fileManager().getTemporaryFilePath("no-h.gro");

    // Without terminal hydrogens in the input they are generated from the
    // topology database.
    runPdb2gmxKeepingInputHydrogens(
            TestFileManager::getInputFilePath("rna-no-terminal-hydrogens.pdb"), confFileNameWithoutHydrogens);
    // With both terminal hydrogens present, including H5T which sits far
    // from the atom its patch is anchored to, the result must contain the
    // same atoms as with generated hydrogens. Before the fix, this run
    // crashed after corrupting the topology.
    runPdb2gmxKeepingInputHydrogens(TestFileManager::getInputFilePath("rna-terminal-hydrogens.pdb"),
                                    confFileNameWithHydrogens);

    const auto atomsWithout = readConfAtoms(confFileNameWithoutHydrogens);
    const auto atomsWith    = readConfAtoms(confFileNameWithHydrogens);

    std::vector<std::string> atomNamesWithout;
    std::vector<std::string> atomNamesWith;
    atomNamesWithout.reserve(atomsWithout.size());
    atomNamesWith.reserve(atomsWith.size());
    for (const auto& atom : atomsWithout)
    {
        atomNamesWithout.push_back(atom.name);
    }
    for (const auto& atom : atomsWith)
    {
        atomNamesWith.push_back(atom.name);
    }

    EXPECT_TRUE(contains(atomNamesWith, "H5T"));
    EXPECT_TRUE(contains(atomNamesWith, "H3T"));
    // An already present atom keeps its place in the input, while a generated
    // one is inserted next to the atom its patch is anchored to, so compare
    // the atom names as sets.
    EXPECT_THAT(atomNamesWith, testing::UnorderedElementsAreArray(atomNamesWithout));

    // The terminal hydrogens that were present in the input keep their
    // coordinates (rna.arn renames HO5' and HO3' to H5T and H3T), while in
    // the run without them they are generated at template positions. The
    // .gro format stores three decimals, so the tolerance is absolute and
    // corresponds to the storage precision.
    const auto inputAtoms =
            readConfAtoms(TestFileManager::getInputFilePath("rna-terminal-hydrogens.pdb"));
    const std::pair<const char*, const char*> terminalHydrogens[] = { { "HO5'", "H5T" },
                                                                      { "HO3'", "H3T" } };
    for (const auto& terminalHydrogen : terminalHydrogens)
    {
        const ConfAtom inputAtom  = findConfAtom(inputAtoms, terminalHydrogen.first);
        const ConfAtom outputAtom = findConfAtom(atomsWith, terminalHydrogen.second);
        EXPECT_THAT(std::vector<RVec>{ outputAtom.position },
                    testing::Pointwise(RVecEq(absoluteTolerance(0.002)),
                                       std::vector<RVec>{ inputAtom.position }));
    }
}

/*! \brief
 * Tests the AMBER19SB topology of a lipid.
 *
 * There is no hydrogen database for Lipid21, so the input contains all
 * hydrogens and, unlike in Pdb2gmxTest, pdb2gmx is run without -ignh.
 */
class Pdb2gmxAmberLipidTest : public test::CommandLineTestBase
{
};

TEST_F(Pdb2gmxAmberLipidTest, Amber19sbPopcTopologyMatchesReference)
{
    setOutputFile("-o", "conf.gro", ConfMatch());
    setOutputFile("-p", "topol.top", TextFileMatch(c_textMatcher));
    setInputFile("-f", "popc.pdb");
    const std::string cmdline[] = { "pdb2gmx", "-ff", "amber19sb", "-water", "none" };
    commandLine().merge(CommandLine(cmdline));

    ASSERT_EQ(0, CommandLineTestHelper::runModuleFactory(&pdb2gmxInfo::create, &commandLine()));

    checkOutputFiles();
}

//! PDB version 3 names of nucleic acid atoms and the legacy GROMACS names for them
const std::map<std::string, std::string> c_legacyNucleicAcidAtomNames = {
    { "OP1", "O1P" },   { "OP2", "O2P" },  { "H5'", "H5'1" },
    { "H5''", "H5'2" }, { "H2'", "H2'1" }, { "H2''", "H2'2" },
    { "HO2'", "HO'2" }, { "HO5'", "H5T" }, { "HO3'", "H3T" }
};

/*! \brief
 * Tests that input with the legacy GROMACS names of nucleic acid atoms, e.g.
 * O1P, H5'1, and H5T, gives the same topology as input with the PDB version
 * 3 names, which pdb2gmx renames them to as listed in dna.arn and rna.arn.
 *
 * The input with PDB names and all hydrogens is the output of pdb2gmx for
 * the test input file; a copy of it with the atoms renamed is the input with
 * legacy names. Both are read with their hydrogens, which keep their place in
 * the input. AMBER14SB is used because it writes the PDB residue names, e.g. A
 * instead of A5, unlike AMBER19SB, and the two force fields share these files.
 */
class Pdb2gmxAmberLegacyAtomNamesTest :
    public test::CommandLineTestBase,
    public ::testing::WithParamInterface<std::string>
{
public:
    /*! \brief Runs pdb2gmx and returns the lines of the topology
     *
     * Comments and empty lines are left out, as is the [ system ] section,
     * which contains the title of the input file.
     */
    std::vector<std::string> runPdb2gmx(const std::filesystem::path& inputFile,
                                        const bool                   ignoreHydrogens,
                                        const std::filesystem::path& outputConfFile,
                                        const std::string&           topologyName)
    {
        const std::filesystem::path topologyFile = fileManager().getTemporaryFilePath(topologyName);

        CommandLine commandLine;
        commandLine.addOption("pdb2gmx");
        commandLine.addOption("-f", inputFile);
        if (ignoreHydrogens)
        {
            commandLine.addOption("-ignh");
        }
        commandLine.addOption("-ff", "amber14sb");
        commandLine.addOption("-water", "none");
        commandLine.addOption("-o", outputConfFile);
        commandLine.addOption("-p", topologyFile);
        EXPECT_EQ(0, CommandLineTestHelper::runModuleFactory(&pdb2gmxInfo::create, &commandLine));

        std::vector<std::string> lines;
        for (const auto& line : splitDelimitedString(TextReader::readFileToString(topologyFile), '\n'))
        {
            const std::string strippedLine = stripString(line);
            if (strippedLine == "[ system ]")
            {
                break;
            }
            if (!strippedLine.empty() && strippedLine[0] != ';')
            {
                lines.push_back(strippedLine);
            }
        }
        return lines;
    }
};

TEST_P(Pdb2gmxAmberLegacyAtomNamesTest, GiveSameTopologyAsPdbNames)
{
    const std::filesystem::path pdbNamesFile = fileManager().getTemporaryFilePath("pdb-names.pdb");
    runPdb2gmx(TestFileManager::getInputFilePath(GetParam()), true, pdbNamesFile, "hydrogens.top");
    const auto topologyWithPdbNames =
            runPdb2gmx(pdbNamesFile,
                       false,
                       fileManager().getTemporaryFilePath("pdb-names-out.pdb"),
                       "pdb-names.top");

    // Rename the atoms in the PDB file. Atom names of four characters start
    // in column 13, shorter ones in column 14.
    std::string           legacyNames;
    std::set<std::string> renamedAtomNames;
    for (const auto& line : splitDelimitedString(TextReader::readFileToString(pdbNamesFile), '\n'))
    {
        std::string newLine = line;
        if ((startsWith(line, "ATOM") || startsWith(line, "HETATM")) && line.size() >= 16)
        {
            const auto legacyName = c_legacyNucleicAcidAtomNames.find(stripString(line.substr(12, 4)));
            if (legacyName != c_legacyNucleicAcidAtomNames.end())
            {
                renamedAtomNames.insert(legacyName->first);
                const std::string field = legacyName->second.size() == 4
                                                  ? legacyName->second
                                                  : formatString(" %-3s", legacyName->second.c_str());
                newLine.replace(12, 4, field);
            }
        }
        legacyNames += newLine + "\n";
    }
    // Atoms of every nucleotide and at both ends of the chain were renamed
    EXPECT_THAT(renamedAtomNames,
                testing::IsSupersetOf({ "OP1", "OP2", "H5'", "H5''", "HO5'", "HO3'" }));
    const std::filesystem::path legacyNamesFile =
            fileManager().getTemporaryFilePath("legacy-names.pdb");
    TextWriter::writeFileFromString(legacyNamesFile, legacyNames);

    const auto topologyWithLegacyNames =
            runPdb2gmx(legacyNamesFile,
                       false,
                       fileManager().getTemporaryFilePath("legacy-names-out.pdb"),
                       "legacy-names.top");

    EXPECT_GT(topologyWithPdbNames.size(), 100);
    EXPECT_EQ(topologyWithPdbNames, topologyWithLegacyNames);
}

INSTANTIATE_TEST_SUITE_P(NucleicAcids,
                         Pdb2gmxAmberLegacyAtomNamesTest,
                         ::testing::Values("dna-linear-chain.pdb", "rna-linear-chain.pdb"),
                         [](const testing::TestParamInfo<std::string>& paramInfo)
                         { return paramInfo.param.substr(0, paramInfo.param.find('-')); });
#endif

//! Help GoogleTest name our test cases
std::string namesOfTests(const testing::TestParamInfo<Pdb2gmxTest::ParamType>& info)
{
    const auto& param = info.param;

    std::string testName = formatString(
            "ff_%s_"
            "%s_"
            "vsite_%s_"
            "%s_"
            "merge_%s_"
            "%s_"
            "format_%s_"
            "match_%s",
            std::get<0>(param).c_str(),
            std::get<1>(param).c_str(),
            std::get<2>(param).c_str(),
            std::get<3>(param).c_str(),
            std::get<4>(param).c_str(),
            std::get<5>(param).c_str(),
            ftp2ext(std::get<6>(param)),
            std::get<7>(param) ? "full" : "file");

    // Note that the returned names must be unique and may use only
    // alphanumeric ASCII characters. It's not supposed to contain
    // underscores (see the GoogleTest FAQ
    // why-should-test-suite-names-and-test-names-not-contain-underscore),
    // but doing so works for now, is likely to remain so, and makes
    // such test names much more readable.
    testName = replaceAll(testName, "-", "");
    testName = replaceAll(testName, ".", "");
    return testName;
}

// These tests are still rather slow when run with TSAN, so in the
// CMakeLists.txt file we split them into separtae test binaries.

#if OPLSAA
INSTANTIATE_TEST_SUITE_P(
        Oplsaa,
        Pdb2gmxTest,
        ::testing::Combine(::testing::Values("oplsaa"),
                           ::testing::Values("tip3p", "tip4p", "tip5p"),
                           ::testing::Values("none", "h"),
                           ::testing::Values("id_or_ter"),
                           ::testing::Values("no"),
                           ::testing::Values("A.pdb", "B.pdb", "C.pdb", "D.pdb", "E.pdb"),
                           ::testing::Values(efGRO),
                           ::testing::Values(false)),
        namesOfTests);
#endif

#if GROMOS
INSTANTIATE_TEST_SUITE_P(
        G43a1,
        Pdb2gmxTest,
        ::testing::Combine(::testing::Values("gromos43a1"),
                           ::testing::Values("spc", "spce"),
                           ::testing::Values("none", "h"),
                           ::testing::Values("id_or_ter"),
                           ::testing::Values("no"),
                           ::testing::Values("A.pdb", "B.pdb", "C.pdb", "D.pdb", "E.pdb"),
                           ::testing::Values(efGRO),
                           ::testing::Values(false)),
        namesOfTests);

INSTANTIATE_TEST_SUITE_P(
        G53a6,
        Pdb2gmxTest,
        ::testing::Combine(::testing::Values("gromos53a6"),
                           ::testing::Values("spc", "spce"),
                           ::testing::Values("none", "h"),
                           ::testing::Values("id_or_ter"),
                           ::testing::Values("no"),
                           ::testing::Values("A.pdb", "B.pdb", "C.pdb", "D.pdb", "E.pdb"),
                           ::testing::Values(efGRO),
                           ::testing::Values(false)),
        namesOfTests);
#endif

#if AMBER
INSTANTIATE_TEST_SUITE_P(
        Amber,
        Pdb2gmxTest,
        ::testing::Combine(::testing::Values("amber99sb-ildn"),
                           ::testing::Values("tip3p"),
                           ::testing::Values("none", "h"),
                           ::testing::Values("id_or_ter"),
                           ::testing::Values("no"),
                           ::testing::Values("A.pdb", "B.pdb", "C.pdb", "D.pdb", "E.pdb"),
                           ::testing::Values(efGRO),
                           ::testing::Values(false)),
        namesOfTests);
INSTANTIATE_TEST_SUITE_P(AmberTip4p,
                         Pdb2gmxTest,
                         ::testing::Combine(::testing::Values("amber99sb-ildn"),
                                            ::testing::Values("tip4p"),
                                            ::testing::Values("none"),
                                            ::testing::Values("id_or_ter"),
                                            ::testing::Values("no"),
                                            ::testing::Values("tip4p.pdb"),
                                            ::testing::Values(efGRO),
                                            ::testing::Values(true)),
                         namesOfTests);
INSTANTIATE_TEST_SUITE_P(
        Amber14Sb,
        Pdb2gmxTest,
        ::testing::Combine(::testing::Values("amber14sb"),
                           ::testing::Values("tip3p", "opc3"),
                           ::testing::Values("none"),
                           ::testing::Values("id_or_ter"),
                           ::testing::Values("no"),
                           ::testing::Values("A.pdb", "B.pdb", "C.pdb", "D.pdb", "E.pdb"),
                           ::testing::Values(efGRO),
                           ::testing::Values(false)),
        namesOfTests);
INSTANTIATE_TEST_SUITE_P(Amber19SbHo4,
                         Pdb2gmxTest,
                         ::testing::Combine(::testing::Values("amber19sb"),
                                            ::testing::Values("opc", "tip4pew"),
                                            ::testing::Values("none"),
                                            ::testing::Values("id_or_ter"),
                                            ::testing::Values("no"),
                                            ::testing::Values("tip4p.pdb"),
                                            ::testing::Values(efGRO),
                                            ::testing::Values(true)),
                         namesOfTests);
INSTANTIATE_TEST_SUITE_P(Amber19Sb,
                         Pdb2gmxTest,
                         ::testing::Combine(::testing::Values("amber19sb"),
                                            ::testing::Values("none"),
                                            ::testing::Values("none"),
                                            ::testing::Values("id_or_ter"),
                                            ::testing::Values("no"),
                                            ::testing::Values("dna-linear-chain.pdb",
                                                              "rna-linear-chain.pdb"),
                                            ::testing::Values(efGRO),
                                            ::testing::Values(false)),
                         namesOfTests);
#endif

#if CHARMM
INSTANTIATE_TEST_SUITE_P(
        Charmm,
        Pdb2gmxTest,
        ::testing::Combine(
                ::testing::Values("charmm27"),
                ::testing::Values("tip3p"),
                ::testing::Values("none", "h"),
                ::testing::Values("id_or_ter"),
                ::testing::Values("no"),
                ::testing::Values("A.pdb", "B.pdb", "C.pdb", "D.pdb", "E.pdb", "monomer.pdb"),
                ::testing::Values(efGRO),
                ::testing::Values(false)),
        namesOfTests);


INSTANTIATE_TEST_SUITE_P(
        ChainSep,
        Pdb2gmxTest,
        ::testing::Combine(::testing::Values("charmm27"),
                           ::testing::Values("tip3p"),
                           ::testing::Values("none"),
                           ::testing::Values("id", "ter", "id_or_ter", "id_and_ter"),
                           ::testing::Values("all", "no"),
                           ::testing::Values("chainTer.pdb"),
                           ::testing::Values(efGRO),
                           ::testing::Values(false)),
        namesOfTests);

INSTANTIATE_TEST_SUITE_P(
        ChainChanges,
        Pdb2gmxTest,
        ::testing::Combine(::testing::Values("charmm27"),
                           ::testing::Values("tip3p"),
                           ::testing::Values("none"),
                           ::testing::Values("id", "ter", "id_or_ter", "id_and_ter"),
                           ::testing::Values("no"),
                           ::testing::Values("fragments.pdb"),
                           ::testing::Values(efPDB),
                           ::testing::Values(false)),
        namesOfTests);

INSTANTIATE_TEST_SUITE_P(Cyclic,
                         Pdb2gmxTest,
                         ::testing::Combine(::testing::Values("charmm27"),
                                            ::testing::Values("tip3p"),
                                            ::testing::Values("none"),
                                            ::testing::Values("id_or_ter"),
                                            ::testing::Values("no", "all"),
                                            ::testing::Values("cyc-rna.pdb", "cyc-prot.pdb"),
                                            ::testing::Values(efGRO),
                                            ::testing::Values(false)),
                         namesOfTests);

INSTANTIATE_TEST_SUITE_P(MultipleCyclic,
                         Pdb2gmxTest,
                         ::testing::Combine(::testing::Values("amber96"),
                                            ::testing::Values("tip3p"),
                                            ::testing::Values("none"),
                                            ::testing::Values("id_or_ter"),
                                            ::testing::Values("no", "all"),
                                            ::testing::Values("mult-cyc-pep-1.pdb",
                                                              "mult-cyc-pep-2.pdb"),
                                            ::testing::Values(efGRO),
                                            ::testing::Values(false)),
                         namesOfTests);
#endif

} // namespace
} // namespace test
} // namespace gmx
