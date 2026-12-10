/*
 * This file is part of the GROMACS molecular simulation package.
 *
 * Copyright 2025- The GROMACS Authors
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

/*! \brief Declarations of H5md frame data set builder routines.
 *
 * \author Petter Johansson <pettjoha@kth.se>
 */

#ifndef GMX_FILEIO_H5MD_FRAMEDATASETBUILDER_H
#define GMX_FILEIO_H5MD_FRAMEDATASETBUILDER_H

#include <hdf5.h>

#include <string_view>
#include <vector>

#include "gromacs/fileio/h5md/h5md_datasetbuilder.h"
#include "gromacs/utility/arrayref.h"

namespace gmx
{

/*! \brief Builder class for framed H5md data sets.
 *
 * This constructs data sets with the outermost dimension being for frames.
 * The dimension for each frame can be specified using withFrameDimension()
 * and the number of frames in the created data set controlled with withNumFrames()
 * and withMaxNumFrames().
 *
 * By default data sets are created with 0 initial frames and an unlimited maximum
 * number of frames. The default frame dimensions are empty (identical to calling
 * withFrameDimension({})), which means that each frame contains a scalar value.
 *
 * See also the documentation for H5mdDataSetBuilder.
 *
 * \tparam ValueType Native type to create data set for.
 */
template<typename ValueType>
class H5mdFrameDataSetBuilder : private H5mdDataSetBuilder<ValueType>
{
public:
    using Base = H5mdDataSetBuilder<ValueType>;

    // Inherit constructor with no further changes
    using Base::Base;

    //! \copydoc H5mdDataSetBuilder::withCompression()
    H5mdFrameDataSetBuilder& withCompression(const H5mdCompression compression,
                                             const double          absoluteError = 0.0)
    {
        Base::withCompression(compression, absoluteError);
        return *this;
    }

    //! \brief Set dimension for a single frame in the data set.
    H5mdFrameDataSetBuilder& withFrameDimension(ArrayRef<const hsize_t> dims)
    {
        frameDims_.assign(dims.begin(), dims.end());
        return *this;
    }

    //! \copydoc withFrameDimension()
    H5mdFrameDataSetBuilder& withFrameDimension(std::initializer_list<hsize_t> dims)
    {
        return withFrameDimension(ArrayRef<const hsize_t>(dims.begin(), dims.end()));
    }

    /*! \brief Set chunk dimension for a single frame in the data set.
     *
     * By default the chunk dimension is the frame dimension, set through
     * withFrameDimension(). If both are set, they must have equal sizes.
     * Furthermore, frame chunk dimensions cannot exceed the corresponding
     * frame dimension for any value. The call to build() will throw if
     * either of these conditions is not true.
     */
    H5mdFrameDataSetBuilder& withFrameChunkDimension(ArrayRef<const hsize_t> frameChunkDims)
    {
        frameChunkDims_.assign(frameChunkDims.begin(), frameChunkDims.end());
        return *this;
    }

    //! \copydoc withFrameChunkDimension()
    H5mdFrameDataSetBuilder& withFrameChunkDimension(std::initializer_list<hsize_t> frameChunkDims)
    {
        return withFrameChunkDimension(
                ArrayRef<const hsize_t>(frameChunkDims.begin(), frameChunkDims.end()));
    }

    //! \brief Set the number of frames per chunk in the data set (default is 1).
    H5mdFrameDataSetBuilder& withNumFramesPerChunk(const hsize_t numFramesPerChunk)
    {
        numFramesPerChunk_ = numFramesPerChunk;
        return *this;
    }

    //! \brief Set number of frames to create the data set with (default is 0).
    H5mdFrameDataSetBuilder& withNumFrames(const hsize_t numFrames)
    {
        numFrames_ = numFrames;
        return *this;
    }

    //! \brief Set maximum number of frames for the created data set (default is unlimited).
    H5mdFrameDataSetBuilder& withMaxNumFrames(const hsize_t maxNumFrames)
    {
        maxNumFrames_ = maxNumFrames;
        return *this;
    }

    //! \brief Set the frame data set to use a fixed length string with maximum length \p maxLength.
    //
    // \note The max length must be positive and count the null-terminator character.
    // If neither withMaxStringLength() nor withVariableStringLength() is called,
    // the default is variable-length strings for string data sets.
    H5mdFrameDataSetBuilder& withMaxStringLength(const int maxLength)
    {
        // Use int to prevent the integer overflow if passed a negative value
        GMX_H5MD_THROW_UPON_ERROR(
                maxLength <= 0,
                "Cannot create fixed-length string data set with non-positive maximum length");
        Base::withMaxStringLength(maxLength);
        return *this;
    }

    //! \brief Set the frame data set to use variable length strings.
    H5mdFrameDataSetBuilder& withVariableStringLength()
    {
        Base::withVariableStringLength();
        return *this;
    }

    //! \copydoc H5mdDataSetBuilder::withUnit()
    H5mdFrameDataSetBuilder& withUnit(std::string_view unit)
    {
        Base::withUnit(unit);
        return *this;
    }

    //! \brief Create the data set, then build and return it.
    H5mdDataSetBase<ValueType> build()
    {
        std::vector<hsize_t> dimensions;
        dimensions.reserve(1 + frameDims_.size());
        dimensions.push_back(numFrames_);
        dimensions.insert(dimensions.end(), frameDims_.begin(), frameDims_.end());
        Base::withDimension(dimensions);

        dimensions[0] = maxNumFrames_;
        Base::withMaxDimension(dimensions);

        std::vector<hsize_t> chunkDims = { numFramesPerChunk_ };
        chunkDims.reserve(dimensions.size());
        if (frameChunkDims_.empty())
        {
            chunkDims.insert(chunkDims.end(), frameDims_.begin(), frameDims_.end());
        }
        else
        {
            chunkDims.insert(chunkDims.end(), frameChunkDims_.begin(), frameChunkDims_.end());
        }
        // The call to build() below asserts that chunkDims.size() == dimensions.size()
        Base::withChunkDimension(chunkDims);

        return Base::build();
    }

private:
    //! Dimensions of a single frame in the data set.
    std::vector<hsize_t> frameDims_;

    //! Dimensions for each per-frame chunk in the data set.
    std::vector<hsize_t> frameChunkDims_;

    //! Number of frames to use for each chunk in the data set.
    hsize_t numFramesPerChunk_ = 1;

    //! Number of frames to create the data set with.
    hsize_t numFrames_ = 0;

    //! Maximum number of frames for the data set.
    hsize_t maxNumFrames_ = H5S_UNLIMITED;
};

} // namespace gmx

#endif // GMX_FILEIO_H5MD_FRAMEDATASETBUILDER_H
