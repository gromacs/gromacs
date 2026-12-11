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
 * \brief Tests for the AtomPairlist class
 *
 * \ingroup module_nbnxm
 */

#include "gmxpre.h"

#include "gromacs/nbnxm/atompairlist.h"

#include <gtest/gtest.h>

namespace gmx
{

namespace test
{

namespace
{

TEST(AtomPairlistTest, AddsIAndJEntries)
{
    AtomPairlist list;

    list.addIEntry({ 0, 0, 0 }, 2);
    list.addJEntry({ 1, true });
    list.addJEntry({ 2, false });
    list.addIEntry({ 3, 1, 0 }, 1);
    list.addJEntry({ 4, true });

    ASSERT_EQ(list.iList().ssize(), 2);
    EXPECT_EQ(list.iList()[0].atom, 0);
    EXPECT_EQ(list.iList()[1].atom, 3);
    ASSERT_EQ(list.jList(0).ssize(), 2);
    EXPECT_EQ(list.jList(0)[0].atom, 1);
    EXPECT_EQ(list.jList(0)[1].atom, 2);
    ASSERT_EQ(list.jList(1).ssize(), 1);
    EXPECT_EQ(list.jList(1)[0].atom, 4);
    EXPECT_EQ(list.flatJList().ssize(), 3);
    EXPECT_EQ(list.numExclusionsWithinRlist(), 1);
}

TEST(AtomPairlistTest, PopsEmptyIEntry)
{
    AtomPairlist list;

    list.addIEntry({ 0, 0, 0 }, 1);
    list.addJEntry({ 1, true });
    list.addIEntry({ 2, 0, 0 }, 1);
    list.popIEntryWhenEmpty();
    list.addIEntry({ 3, 0, 0 }, 1);
    list.addJEntry({ 4, true });

    ASSERT_EQ(list.iList().ssize(), 2);
    EXPECT_EQ(list.iList()[1].atom, 3);
    ASSERT_EQ(list.jList(1).ssize(), 1);
    EXPECT_EQ(list.jList(1)[0].atom, 4);
}

/* This mimics what the free-energy pairlist construction does with
 * multiple energy groups: an i-entry is added and, before any j-entry
 * is added, it is replaced by an entry with a different energy-group
 * pair index. Replacing the empty entry should not change the
 * association of j-entries with i-entries.
 */
TEST(AtomPairlistTest, ReplacesEmptyIEntry)
{
    AtomPairlist list;

    list.addIEntry({ 0, 0, 0 }, 2);
    list.addIEntry({ 0, 0, 1 }, 0);
    list.addJEntry({ 1, true });
    list.addJEntry({ 2, true });
    list.popIEntryWhenEmpty();

    list.addIEntry({ 3, 0, 0 }, 1);
    list.addIEntry({ 3, 0, 2 }, 0);
    list.addJEntry({ 4, false });
    list.popIEntryWhenEmpty();

    ASSERT_EQ(list.iList().ssize(), 2);
    EXPECT_EQ(list.iList()[0].atom, 0);
    EXPECT_EQ(list.iList()[0].energyGroupPair, 1);
    EXPECT_EQ(list.iList()[1].atom, 3);
    EXPECT_EQ(list.iList()[1].energyGroupPair, 2);
    ASSERT_EQ(list.jList(0).ssize(), 2);
    EXPECT_EQ(list.jList(0)[0].atom, 1);
    EXPECT_EQ(list.jList(0)[1].atom, 2);
    ASSERT_EQ(list.jList(1).ssize(), 1);
    EXPECT_EQ(list.jList(1)[0].atom, 4);
    EXPECT_FALSE(list.jList(1)[0].interacts);
    EXPECT_EQ(list.flatJList().ssize(), 3);
}

} // namespace

} // namespace test

} // namespace gmx
