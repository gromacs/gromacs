/*
 * This file is part of the GROMACS molecular simulation package.
 *
 * Copyright 1991- The GROMACS Authors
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
/*! \file
 * \brief
 * Declares interaction function types and related things.
 *
 * \ingroup module_topology
 * \inlibraryapi
 */
#ifndef GMX_TOPOLOGY_IFUNC_H
#define GMX_TOPOLOGY_IFUNC_H

#include "gromacs/utility/enumerationhelpers.h"
#include "gromacs/utility/vectypes.h"

/* TODO: Remove this typedef when t_ilist is removed */
typedef int t_iatom;

/* Real vector type with an additional, unused 4th element.
 * This type is used to allow aligned 4-wide SIMD loads and stores.
 */
typedef real rvec4[4];

/*! \brief These flags tell some of the routines what can be done with
 * particular kinds of interaction functions.
 *
 * These are used to define the values used for
 * \c InteractionFunctionCategoryFlags.
 */
enum class InteractionFunctionCategory : int
{
    //!< Indicates the intent to set no category
    Null,
    //!< A bonded force interaction will be calculated, e.g. bond, angle, dihedral, etc.
    BondedForce,
    //!< A virtual site
    VirtualSite,
    //!< Either a constraint or a SETTLE
    Constraint,
    //!< A bond, constraint, or SETTLE that expresses connectivity
    ChemicalBond,
    /*!< \brief A two-body bond that grompp can manipulate in topology
     * preparation.
     *
     * Originally IF_BYTPE was introduced to describe all kinds of bonds that
     * were then supported in GROMACS, and used in preparing virtual sites
     * and in conversions to either constraints or Morse bonds.  Later
     * other kinds of two-body interactions were introduced, and sometimes
     * they were added to sc_ifcBType. Then the descriptor sc_ifcChemicalBond
     * was introduced to describe all kinds of connective two-body
     * associations, including constraints.
     *
     * Bond would be a better name, but that word was originally used
     * in IF_BOND to refer to all kinds of bonded interactions, so
     * should be avoided here.
     *
     * This category is used in preprocessing for handling the above three
     * roles.  There are other two-body bonded interactions that could
     * perhaps have this category added. Or those three roles could be
     * differentiated when we have a use case for that.
     *
     * This category should be avoided in mdrun, to avoid making the
     * mulptiple use cases even more complex. Prefer \c ChemicalBond
     * or checking the number of particles in the interaction. */
    BType,
    //!< Angle interactions
    Angle,
    //!< Dihedral interactions
    Dihedral,
    //!< Pair interactions
    Pair,
    //!< Tabulated interactions
    Tabulated,
    /*!< \brief Indicates that for a bonded interaction the potential
     * does goes to zero for large distances, thus if such an interaction
     * is not assigned to any rank by the domain decomposition, the simulation
     * may continue, when mdrun has been told to permit that.
     */
    ZeroAtLargeDistances,
    //!< Conventional final delimiter for an enum class
    Count
};

/*! \brief Type for specifying a set of interaction categories
 *
 * A std::bitset might be nice in C++23, but until then it is not
 * constexpr enough.
 */
using InteractionFunctionCategoryFlags = unsigned int;

/*! \brief Flags describing categories of interaction functions
 *
 * These values can be used (individually or in groups) in bitwise
 * operations to see e.g. if an interaction type is either a
 * constraint or a bond.
 */
//! \{
// clang-format off
static constexpr InteractionFunctionCategoryFlags sc_ifcNull =                 0;
static constexpr InteractionFunctionCategoryFlags sc_ifcBondedForce =          1 << static_cast<int>(InteractionFunctionCategory::BondedForce);
static constexpr InteractionFunctionCategoryFlags sc_ifcVirtualSite =          1 << static_cast<int>(InteractionFunctionCategory::VirtualSite);
static constexpr InteractionFunctionCategoryFlags sc_ifcConstraint =           1 << static_cast<int>(InteractionFunctionCategory::Constraint);
static constexpr InteractionFunctionCategoryFlags sc_ifcChemicalBond =         1 << static_cast<int>(InteractionFunctionCategory::ChemicalBond);
static constexpr InteractionFunctionCategoryFlags sc_ifcBType =                1 << static_cast<int>(InteractionFunctionCategory::BType);
static constexpr InteractionFunctionCategoryFlags sc_ifcAngle =                1 << static_cast<int>(InteractionFunctionCategory::Angle);
static constexpr InteractionFunctionCategoryFlags sc_ifcDihedral =             1 << static_cast<int>(InteractionFunctionCategory::Dihedral);
static constexpr InteractionFunctionCategoryFlags sc_ifcPair =                 1 << static_cast<int>(InteractionFunctionCategory::Pair);
static constexpr InteractionFunctionCategoryFlags sc_ifcTabulated =            1 << static_cast<int>(InteractionFunctionCategory::Tabulated);
static constexpr InteractionFunctionCategoryFlags sc_ifcZeroAtLargeDistances = 1 << static_cast<int>(InteractionFunctionCategory::ZeroAtLargeDistances);
// clang-format on
//! \}

//! Interaction function.
struct t_interaction_function // NOLINT(clang-analyzer-optin.performance.Padding)
{
    const char* name;                            //!< The name of this function.
    const char* longname;                        //!< The name for printing etc.
    int         nratoms;                         //!< Number of atoms needed for this function.
    int         nrfpA, nrfpB;                    /*!< \brief Number of parameters for this function.
                                                  *
                                                  * This corresponds to the number of parameters in
                                                  * iparams struct.
                                                  *
                                                  * A and B are for normal and free energy components
                                                  * respectively.
                                                  */
    InteractionFunctionCategoryFlags categories; //!< Categories for this interaction (bond, constraint, etc.)
};

/*! \brief Interaction function enums.
 *
 * This MUST correspond to the interaction_function array below.
 */
enum class InteractionFunction : int
{
    Bonds,
    GROMOS96Bonds,
    MorsePotential,
    CubicBonds,
    ConnectBonds,
    HarmonicPotential,
    FENEBonds,
    TabulatedBonds,
    TabulatedBondsNoCoupling,
    RestraintBonds,
    Angles,
    GROMOS96Angles,
    RestrictedBendingPotential,
    LinearAngles,
    CrossBondBonds,
    CrossBondAngles,
    UreyBradleyPotential,
    QuarticAngles,
    TabulatedAngles,
    ProperDihedrals,
    RyckaertBellemansDihedrals,
    RestrictedTorsionPotential,
    CombinedBendingTorsionPotential,
    FourierDihedrals,
    ImproperDihedrals,
    PeriodicImproperDihedrals,
    TabulatedDihedrals,
    DihedralEnergyCorrectionMap,
    GeneralizedBorn12PolarizationUnused,
    GeneralizedBorn13PolarizationUnused,
    GeneralizedBorn14PolarizationUnused,
    GeneralizedBornPolarizationUnused,
    NonpolarSolvationUnused,
    LennardJones14,
    Coulomb14,
    LennardJonesCoulomb14Q,
    LennardJonesCoulombNonBondedPairs,
    LennardJonesShortRange,
    BuckinghamShortRange,
    LennardJonesLongRangeUnused,
    BuckinghamLongRangeUnused,
    DispersionCorrection,
    CoulombShortRange,
    CoulombLongRangeUnused,
    ReactionFieldExclusion,
    CoulombReciprocalSpace,
    LennardJonesReciprocalSpace,
    DissipativeParticleDynamics,
    Polarization,
    WaterPolarization,
    TholePolarization,
    AnharmonicPolarization,
    PositionRestraints,
    FlatBottomedPositionRestraints,
    DistanceRestraints,
    DistanceRestraintViolations,
    OrientationRestraints,
    OrientationRestraintDeviations,
    AngleRestraints,
    AngleZAxisRestraints,
    DihedralRestraints,
    DihedralRestraintViolations,
    Constraints,
    ConstraintsNoCoupling,
    SETTLE,
    VirtualSite1,
    VirtualSite2,
    VirtualSite2FixedDistance,
    VirtualSite3,
    VirtualSite3FixedDistance,
    VirtualSite3FixedAngleDistance,
    VirtualSite3Outside,
    VirtualSite4FixedDistance,
    VirtualSite4FixedDistanceNormalization,
    VirtualSiteN,
    CenterOfMassPullingEnergy,
    DensityFitting,
    QuantumMechanicalRegionEnergy,
    NeuralNetworkPotentialEnergy,
    PotentialEnergy,
    KineticEnergy,
    TotalEnergy,
    ConservedEnergy,
    Temperature,
    VirialTemperatureUnused,
    PressureDispersionCorrection,
    Pressure,
    dHdLambdaConstraint,
    dVremainingdLambda,
    dEkineticdLambda,
    dVCoulombdLambda,
    dVvanderWaalsdLambda,
    dVbondeddLambda,
    dVrestraintdLambda,
    dVtemperaturedLambda, //!< Not calculated for now, but should just be the energy (NVT) or enthalpy (NPT), or 0 (NVE).
    Count //!< This number is for the total number of energies.
};

static inline bool IS_RESTRAINT_TYPE(InteractionFunction ifunc)
{
    return ifunc == InteractionFunction::PositionRestraints
           || ifunc == InteractionFunction::FlatBottomedPositionRestraints
           || ifunc == InteractionFunction::DistanceRestraints || ifunc == InteractionFunction::RestraintBonds
           || ifunc == InteractionFunction::DistanceRestraintViolations
           || ifunc == InteractionFunction::OrientationRestraints
           || ifunc == InteractionFunction::OrientationRestraintDeviations
           || ifunc == InteractionFunction::AngleRestraints
           || ifunc == InteractionFunction::AngleZAxisRestraints
           || ifunc == InteractionFunction::DihedralRestraints;
}

//! Maximum allowed number of atoms
constexpr int MAXATOMLIST = 6;
//! Maximum allowed number of parameters
constexpr int MAXFORCEPARAM = 12;
//! Maximum terms in interaction_function. Check src/gromacs/gmxpreprocess/toppush.cpp when you change these numbers.
constexpr int NR_RBDIHS   = 6;
constexpr int NR_CBTDIHS  = 6;
constexpr int NR_FOURDIHS = 4;

/*! \brief Interaction function definitions.
 *
 * This MUST correspond to the InteractionFunction enum above.
 *
 * Note also that the longname field of the interaction is used for
 * printing e.g. the mdrun log file in a columnar style, and pr_ebin
 * makes available only 14 printing characters (ie not including the
 * terminating '\0'). So please abbreviate accordingly,
 * e.g. "Conserved En."
 *
 * The table is defined in this header, rather than in a source file of
 * libgromacs, so that code outside libgromacs, such as the tests and
 * gmx tools, can use it both directly and through the inline
 * helper functions below. Having the definition in a translation unit
 * is particularly inconvenient with Windows DLL.
 *
 * Being inline constexpr, the table is initialized at compile time and
 * each executable or library gets its own read-only copy, which is harmless
 * for constant data and may permit the compiler to make optimizations.
 */
// clang-format off
inline constexpr gmx::EnumerationArray<InteractionFunction, t_interaction_function> interaction_function = {
//    Name                Long name         Number of atoms
//                                             Number of A-state parameters
//                                                Number of B-state parameters
//                                                   Interaction function categories
    {{"BONDS",            "Bond",           2, 2, 2, sc_ifcBondedForce | sc_ifcChemicalBond | sc_ifcBType },
     {"G96BONDS",         "G96Bond",        2, 2, 2, sc_ifcBondedForce | sc_ifcChemicalBond | sc_ifcBType },
     {"MORSE",            "Morse",          2, 3, 3, sc_ifcBondedForce | sc_ifcChemicalBond | sc_ifcBType },
     {"CUBICBONDS",       "Cubic Bonds",    2, 3, 0, sc_ifcBondedForce | sc_ifcChemicalBond | sc_ifcBType },
     {"CONNBONDS",        "Connect Bonds",  2, 0, 0, sc_ifcBondedForce | sc_ifcChemicalBond },
     {"HARMONIC",         "Harmonic Pot.",  2, 2, 2, sc_ifcBondedForce },
     {"FENEBONDS",        "FENE Bonds",     2, 2, 0, sc_ifcBondedForce | sc_ifcChemicalBond },
     {"TABBONDS",         "Tab. Bonds",     2, 2, 2, sc_ifcBondedForce | sc_ifcChemicalBond | sc_ifcBType | sc_ifcTabulated },
     {"TABBONDSNC",       "Tab. Bonds NC",  2, 2, 2, sc_ifcBondedForce | sc_ifcTabulated | sc_ifcZeroAtLargeDistances },
     {"RESTRAINTPOT",     "Restraint Pot.", 2, 4, 4, sc_ifcBondedForce },
     {"ANGLES",           "Angle",          3, 2, 2, sc_ifcBondedForce | sc_ifcAngle },
     {"G96ANGLES",        "G96Angle",       3, 2, 2, sc_ifcBondedForce | sc_ifcAngle },
     {"RESTRANGLES",      "Restr. Angles",  3, 2, 2, sc_ifcBondedForce | sc_ifcAngle },
     {"LINEAR_ANGLES",    "Lin. Angle",     3, 2, 2, sc_ifcBondedForce | sc_ifcAngle },
     {"CROSS_BOND_BOND",  "Bond-Cross",     3, 3, 0, sc_ifcBondedForce },
     {"CROSS_BOND_ANGLE", "BA-Cross",       3, 4, 0, sc_ifcBondedForce },
     {"UREY_BRADLEY",     "U-B",            3, 4, 4, sc_ifcBondedForce | sc_ifcAngle },
     {"QANGLES",          "Quartic Angles", 3, 6, 0, sc_ifcBondedForce | sc_ifcAngle },
     {"TABANGLES",        "Tab. Angles",    3, 2, 2, sc_ifcBondedForce | sc_ifcTabulated | sc_ifcAngle },
     {"PDIHS",            "Proper Dih.",    4, 3, 3, sc_ifcBondedForce | sc_ifcDihedral },
     {"RBDIHS",           "Ryckaert-Bell.", 4, 6, 6, sc_ifcBondedForce | sc_ifcDihedral },
     {"RESTRDIHS",        "Restr. Dih.",    4, 2, 2, sc_ifcBondedForce | sc_ifcDihedral },
     {"CBTDIHS",          "CBT Dih.",       4, 6, 6, sc_ifcBondedForce | sc_ifcDihedral },
     {"FOURDIHS",         "Fourier Dih.",   4, 4, 4, sc_ifcBondedForce | sc_ifcDihedral },
     {"IDIHS",            "Improper Dih.",  4, 2, 2, sc_ifcBondedForce | sc_ifcDihedral },
     {"PIDIHS",           "Per. Imp. Dih.", 4, 3, 3, sc_ifcBondedForce | sc_ifcDihedral },
     {"TABDIHS",          "Tab. Dih.",      4, 2, 2, sc_ifcBondedForce | sc_ifcDihedral | sc_ifcTabulated },
     {"CMAP",             "CMAP Dih.",      5, 1, 1, sc_ifcBondedForce | sc_ifcDihedral },
     {"GB12",             "GB 1-2 Pol.",    0, 0, 0, sc_ifcNull }, /* unused */
     {"GB13",             "GB 1-3 Pol.",    0, 0, 0, sc_ifcNull }, /* unused */
     {"GB14",             "GB 1-4 Pol.",    0, 0, 0, sc_ifcNull }, /* unused */
     {"GBPOL",            "GB Polariz.",    0, 0, 0, sc_ifcNull }, /* unused */
     {"NPSOLVATION",      "Nonpolar Sol.",  0, 0, 0, sc_ifcNull }, /* unused */
     {"LJ14",             "LJ-14",          2, 2, 2, sc_ifcBondedForce | sc_ifcPair | sc_ifcZeroAtLargeDistances },
     {"COUL14",           "Coulomb-14",     0, 0, 0, sc_ifcNull },
     {"LJC14_Q",          "LJC-14 q",       2, 5, 0, sc_ifcBondedForce | sc_ifcPair | sc_ifcZeroAtLargeDistances },
     {"LJC_NB",           "LJC Pairs NB",   2, 4, 0, sc_ifcBondedForce | sc_ifcPair | sc_ifcZeroAtLargeDistances },
     {"LJ_SR",            "LJ (SR)",        2, 2, 0, sc_ifcNull },
     {"BHAM",             "Buck.ham (SR)",  2, 3, 0, sc_ifcNull },
     {"LJ_LR",            "LJ",             0, 0, 0, sc_ifcNull }, /* unused */
     {"BHAM_LR",          "B.ham",          0, 0, 0, sc_ifcNull }, /* unused */
     {"DISPCORR",         "Disper. corr.",  0, 0, 0, sc_ifcNull },
     {"COUL_SR",          "Coulomb (SR)",   0, 0, 0, sc_ifcNull },
     {"COUL_LR",          "Coul",           0, 0, 0, sc_ifcNull }, /* unused */
     {"RF_EXCL",          "RF excl.",       0, 0, 0, sc_ifcNull },
     {"COUL_RECIP",       "Coul. recip.",   0, 0, 0, sc_ifcNull },
     {"LJ_RECIP",         "LJ recip.",      0, 0, 0, sc_ifcNull },
     {"DPD",              "DPD",            0, 0, 0, sc_ifcNull },
     {"POLARIZATION",     "Polarization",   2, 1, 0, sc_ifcBondedForce | sc_ifcChemicalBond },
     {"WATERPOL",         "Water Pol.",     5, 6, 0, sc_ifcBondedForce },
     {"THOLE",            "Thole Pol.",     4, 3, 0, sc_ifcBondedForce },
     {"ANHARM_POL",       "Anharm. Pol.",   2, 3, 0, sc_ifcBondedForce | sc_ifcChemicalBond },
     {"POSRES",           "Position Rest.", 1, 3, 3, sc_ifcBondedForce },
     {"FBPOSRES",         "Flat-b. P-R.",   1, 3, 0, sc_ifcBondedForce },
     {"DISRES",           "Dis. Rest.",     2, 6, 0, sc_ifcBondedForce },
     {"DISRESVIOL",       "D.R.Viol. (nm)", 0, 0, 0, sc_ifcNull },
     {"ORIRES",           "Orient. Rest.",  2, 6, 0, sc_ifcBondedForce },
     {"ORDEV",            "Ori. R. RMSD",   0, 0, 0, sc_ifcNull },
     {"ANGRES",           "Angle Rest.",    4, 3, 3, sc_ifcBondedForce },
     {"ANGRESZ",          "Angle Rest. Z",  2, 3, 3, sc_ifcBondedForce },
     {"DIHRES",           "Dih. Rest.",     4, 3, 3, sc_ifcBondedForce },
     {"DIHRESVIOL",       "Dih. Rest. Vi.", 0, 0, 0, sc_ifcNull }, /* obsolete */
     {"CONSTR",           "Constraint",     2, 1, 1, sc_ifcConstraint | sc_ifcChemicalBond },
     {"CONSTRNC",         "Constr. No Co.", 2, 1, 1, sc_ifcConstraint },
     {"SETTLE",           "Settle",         3, 2, 0, sc_ifcConstraint | sc_ifcChemicalBond },
     {"VSITE1",           "Virtual site 1", 2, 0, 0, sc_ifcVirtualSite },
     {"VSITE2",           "Virtual site 2", 3, 1, 0, sc_ifcVirtualSite },
     {"VSITE2FD",         "Virt. site 2fd", 3, 1, 0, sc_ifcVirtualSite },
     {"VSITE3",           "Virtual site 3", 4, 2, 0, sc_ifcVirtualSite },
     {"VSITE3FD",         "Virt. site 3fd", 4, 2, 0, sc_ifcVirtualSite },
     {"VSITE3FAD",        "Vir. site 3fad", 4, 2, 0, sc_ifcVirtualSite },
     {"VSITE3OUT",        "Vir. site 3out", 4, 3, 0, sc_ifcVirtualSite },
     {"VSITE4FD",         "Virt. site 4fd", 5, 3, 0, sc_ifcVirtualSite },
     {"VSITE4FDN",        "Vir. site 4fdn", 5, 3, 0, sc_ifcVirtualSite },
     {"VSITEN",           "Virtual site N", 2, 2, 0, sc_ifcVirtualSite },
     {"COM_PULL",         "COM Pull En.",   0, 0, 0, sc_ifcNull },
     {"DENSITYFIT",       "Dens. fitting",  0, 0, 0, sc_ifcNull },
     {"EQM",              "Quantum En.",    0, 0, 0, sc_ifcNull },
     {"ENNPOT",           "NN Potential",   0, 0, 0, sc_ifcNull },
     {"EPOT",             "Potential",      0, 0, 0, sc_ifcNull },
     {"EKIN",             "Kinetic En.",    0, 0, 0, sc_ifcNull },
     {"ETOT",             "Total Energy",   0, 0, 0, sc_ifcNull },
     {"ECONS",            "Conserved En.",  0, 0, 0, sc_ifcNull },
     {"TEMP",             "Temperature",    0, 0, 0, sc_ifcNull },
     {"VTEMP",            "Vir. Temp.",     0, 0, 0, sc_ifcNull }, /* unused */
    /* Note that pressure names can not be more than 8 characters,
     * because " (bar)" is appended to them. */
     {"PDISPCORR",        "Pres. DC",       0, 0, 0, sc_ifcNull },
     {"PRES",             "Pressure",       0, 0, 0, sc_ifcNull },
     {"DH/DL_CON",        "dH/dl constr.",  0, 0, 0, sc_ifcNull }, /* obsolete */
     {"DV/DL",            "dVremain/dl",    0, 0, 0, sc_ifcNull },
     {"DK/DL",            "dEkin/dl",       0, 0, 0, sc_ifcNull },
     {"DVC/DL",           "dVcoul/dl",      0, 0, 0, sc_ifcNull },
     {"DVV/DL",           "dVvdw/dl",       0, 0, 0, sc_ifcNull },
     {"DVB/DL",           "dVbonded/dl",    0, 0, 0, sc_ifcNull },
     {"DVR/DL",           "dVrestraint/dl", 0, 0, 0, sc_ifcNull },
     {"DVT/DL",           "dVtemp/dl",      0, 0, 0, sc_ifcNull }}
};
// clang-format on

static inline int NRFPA(InteractionFunction iftype)
{
    return interaction_function[iftype].nrfpA;
}

static inline int NRFPB(InteractionFunction iftype)
{
    return interaction_function[iftype].nrfpB;
}

static inline int NRFP(InteractionFunction iftype)
{
    return NRFPA(iftype) + NRFPB(iftype);
}

static inline int NRAL(InteractionFunction iftype)
{
    return interaction_function[iftype].nratoms;
}

//! \brief Tells if function type ftype represents a two-bond Lewis-style chemical bond.
static inline bool IS_CHEMBOND(InteractionFunction iftype)
{
    // Note that SETTLE has sc_ifcChemicalBond, so we need to check for the
    // atom count.
    return interaction_function[iftype].nratoms == 2
           && (interaction_function[iftype].categories & sc_ifcChemicalBond) != 0;
}

/*! \brief Tells if a function type ftype represents an angle.
 *
 * Per Larsson, 2007-11-06.
 */
static inline bool IS_ANGLE(InteractionFunction iftype)
{
    return interaction_function[iftype].nratoms == 3
           && (interaction_function[iftype].categories & sc_ifcAngle) != 0;
}

static inline bool IS_VSITE(InteractionFunction iftype)
{
    return (interaction_function[iftype].categories & sc_ifcVirtualSite) != 0;
}

static inline bool IS_TABULATED(InteractionFunction iftype)
{
    return (interaction_function[iftype].categories & sc_ifcTabulated) != 0;
}

#endif
