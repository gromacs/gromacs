#
# This file is part of the GROMACS molecular simulation package.
#
# Copyright 2022- The GROMACS Authors
# and the project initiators Erik Lindahl, Berk Hess and David van der Spoel.
# Consult the AUTHORS/COPYING files and https://www.gromacs.org for details.
#
# GROMACS is free software; you can redistribute it and/or
# modify it under the terms of the GNU Lesser General Public License
# as published by the Free Software Foundation; either version 2.1
# of the License, or (at your option) any later version.
#
# GROMACS is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
# Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public
# License along with GROMACS; if not, see
# https://www.gnu.org/licenses, or write to the Free Software Foundation,
# Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA.
#
# If you want to redistribute modifications to GROMACS, please
# consider that scientific software is very special. Version
# control is crucial - bugs must be traceable. We will be happy to
# consider code for inclusion in the official distribution, but
# derived work must not be called official GROMACS. Details are found
# in the README & COPYING files - if they are missing, get the
# official version at https://www.gromacs.org.
#
# To help us fund GROMACS development, we humbly ask that you cite
# the research papers on the package. Check out https://www.gromacs.org.

# Manage VkFFT, GPU FFT library used with OpenCL and SYCL.

function(gmx_manage_vkfft BACKEND_NAME)
    set(GMX_EXTERNAL_VKFFT FALSE CACHE BOOL "Use VkFFT library that is external to GROMACS (ON), or the bundled one (OFF)")
    mark_as_advanced(GMX_EXTERNAL_VKFFT)

    if (NOT GMX_EXTERNAL_VKFFT)
        set(vkfft_DIR ${PROJECT_SOURCE_DIR}/src/external/vkfft)
        set(vkfft_VERSION "internal (1.3.4) with ${BACKEND_NAME} backend" PARENT_SCOPE)
    else()
        find_path(vkfft_DIR
            NAMES vkFFT.h
            HINTS "${VKFFT_INCLUDE_DIR}"
            DOC "vkFFT directory"
        )
        if(NOT vkfft_DIR)
            message(FATAL_ERROR "External VkFFT requested, but could not be found. Please set VKFFT_INCLUDE_DIR to the directory containing vkFFT.h")
        endif()
        set(vkfft_VERSION "external (from ${vkfft_DIR}) with ${BACKEND_NAME} backend" PARENT_SCOPE)
    endif()

    add_library(VkFFT INTERFACE)
    target_include_directories(VkFFT INTERFACE ${vkfft_DIR})

    gmx_target_interface_warning_suppression(VkFFT "-Wno-unused-parameter" HAS_WARNING_NO_UNUSED_PARAMETER)
    gmx_target_interface_warning_suppression(VkFFT "-Wno-unused-variable" HAS_WARNING_NO_UNUSED_VARIABLE)
    gmx_target_interface_warning_suppression(VkFFT "-Wno-newline-eof" HAS_WARNING_NO_NEWLINE_EOF)
    gmx_target_interface_warning_suppression(VkFFT "-Wno-old-style-cast" HAS_WARNING_NO_OLD_STYLE_CAST)
    gmx_target_interface_warning_suppression(VkFFT "-Wno-zero-as-null-pointer-constant" HAS_WARNING_NO_ZERO_AS_NULL_POINTER_CONSTANT)
    gmx_target_interface_warning_suppression(VkFFT "-Wno-unused-but-set-variable" HAS_WARNING_NO_UNUSED_BUT_SET_VARIABLE)
    gmx_target_interface_warning_suppression(VkFFT "-Wno-sign-compare" HAS_WARNING_NO_SIGN_COMPARE)
    gmx_target_interface_warning_suppression(VkFFT "-Wno-nan-infinity-disabled" HAS_WARNING_NO_NAN_INFINITY_DISABLED)

    if (APPLE)
        # macOS Ventura because `sprintf` was deprecated in favor of `snprintf`.
        gmx_target_interface_warning_suppression(VkFFT "-Wno-deprecated-declarations" HAS_WARNING_NO_DEPRECATED_DECLARATIONS)
        # Newer macOS SDKs (e.g. the macOS 26 CoreFoundation headers, pulled in transitively by
        # metal-cpp) use enum syntax that non-Apple Clang builds (e.g. Homebrew LLVM, needed for
        # AdaptiveCpp) reject as an error by default.
        gmx_target_interface_warning_suppression(VkFFT "-Wno-elaborated-enum-base" HAS_WARNING_NO_ELABORATED_ENUM_BASE)
    endif()

    # Backend-specific settings and workarounds
    if (BACKEND_NAME STREQUAL "CUDA")
        target_compile_definitions(VkFFT INTERFACE VKFFT_BACKEND=1)
        # This is not ideal, because it uses some random version of CUDA. See #4621.
        find_package(CUDAToolkit REQUIRED)
        target_link_libraries(VkFFT INTERFACE CUDA::cuda_driver CUDA::nvrtc)
        list(APPEND GMX_PUBLIC_LIBRARIES CUDA::cuda_driver) # Workaround for #4902, #4922
        set(GMX_PUBLIC_LIBRARIES ${GMX_PUBLIC_LIBRARIES} PARENT_SCOPE)
        if (GMX_SYCL_DPCPP)
            target_link_libraries(VkFFT INTERFACE CUDA::cudart) # Needed only with DPC++
        endif()
    elseif(BACKEND_NAME STREQUAL "HIP")
        target_compile_definitions(VkFFT INTERFACE VKFFT_BACKEND=2)
        # Since ROCm 7.0 the hiprtc symbols are no longer part of amdhip64, so we need
        # to ensure we pull those in for all builds.
        # HIP does not include hiprtc CMake config prior to version 5.6
        # https://github.com/ROCm-Developer-Tools/HIP/issues/3131
        # Using find_package(HIP) pulls in too many dependencies, in particular clang_rt.
        # Once we require ROCm 5.6 or newer, we can simply do
        # find_package(hiprtc REQUIRED)
        # target_link_libraries(VkFFT INTERFACE hiprtc::hiprtc)
        # But for now, we use our custom cmake/FindHip.cmake module:
        find_package(Hip REQUIRED COMPONENTS hiprtc)
        target_link_libraries(VkFFT INTERFACE Hip::amdhip Hip::hiprtc)
        # hipFree is marked `nodiscard` but VkFFT ignores it
        gmx_target_interface_warning_suppression(VkFFT "-Wno-unused-result" HAS_WARNING_NO_UNUSED_RESULT)
        # ... and since Clang 20 this warning is called -Wunused-value
        gmx_target_interface_warning_suppression(VkFFT "-Wno-unused-value" HAS_WARNING_NO_UNUSED_VALUE)
        # Needed with ROCm < 7, see https://github.com/ROCm/HIP/issues/3426
        gmx_target_interface_warning_suppression(VkFFT "-Wno-cast-qual" HAS_WARNING_NO_CAST_QUAL)
    elseif(BACKEND_NAME STREQUAL "OpenCL")
        target_compile_definitions(VkFFT INTERFACE VKFFT_BACKEND=3)
        # The "-Wcast-qual" warning appears when compiling VkFFT for OpenCL
        gmx_target_interface_warning_suppression(VkFFT "-Wno-cast-qual" HAS_WARNING_NO_CAST_QUAL)
    elseif(BACKEND_NAME STREQUAL "LevelZero")
        target_compile_definitions(VkFFT INTERFACE VKFFT_BACKEND=4)
    elseif(BACKEND_NAME STREQUAL "Metal")
        target_compile_definitions(VkFFT INTERFACE VKFFT_BACKEND=5)
        # VkFFT's Metal backend uses Apple's header-only metal-cpp bindings. Use the same
        # cache variable as AdaptiveCpp so one path can be supplied to both projects.
        find_path(METAL_INCLUDE_DIR
            NAMES Metal/Metal.hpp
            PATHS
                $ENV{METAL_INCLUDE_DIR}
                ${METAL_INCLUDE_DIR}
                /Applications/Xcode.app/Contents/Developer/Platforms/MacOSX.platform/Developer/SDKs/MacOSX.sdk/System/Library/Frameworks/Metal.framework/Headers
                /Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/System/Library/Frameworks/Metal.framework/Headers
                /System/Library/Frameworks/Metal.framework/Headers
            PATH_SUFFIXES include
            DOC "Path to Apple's metal-cpp headers"
        )
        if(NOT METAL_INCLUDE_DIR)
            message(FATAL_ERROR "VkFFT's Metal backend requires Apple's metal-cpp headers. Please set METAL_INCLUDE_DIR to the directory containing Metal/Metal.hpp")
        endif()
        target_include_directories(VkFFT SYSTEM INTERFACE ${METAL_INCLUDE_DIR})
        find_library(METAL_LIBRARY Metal REQUIRED)
        find_library(FOUNDATION_LIBRARY Foundation REQUIRED)
        find_library(QUARTZCORE_LIBRARY QuartzCore REQUIRED)
        target_link_libraries(VkFFT INTERFACE ${METAL_LIBRARY} ${FOUNDATION_LIBRARY} ${QUARTZCORE_LIBRARY})
        # backend_interop<sycl::backend::metal>::get_native_device() (used by the SYCL FFT
        # binding) calls into AdaptiveCpp's Metal runtime backend directly, so unlike other
        # AdaptiveCpp backends -- which are only ever dlopen'd as plugins -- this one must also
        # be a normal link-time dependency here.
        find_library(ACPP_RT_BACKEND_METAL_LIBRARY
            NAMES rt-backend-metal
            HINTS "${adaptivecpp_DIR}/../../hipSYCL" "${adaptivecpp_DIR}/../.."
            PATH_SUFFIXES hipSYCL
            REQUIRED)
        target_link_libraries(VkFFT INTERFACE ${ACPP_RT_BACKEND_METAL_LIBRARY})
    else()
        message(FATAL_ERROR "Unknown VkFFT backend name ${BACKEND_NAME}")
    endif()

endfunction()

if (GMX_GPU_CUDA)
    gmx_manage_vkfft("CUDA")
elseif(GMX_GPU_HIP)
    gmx_manage_vkfft("HIP")
elseif(GMX_GPU_OPENCL)
    gmx_manage_vkfft("OpenCL")
elseif((GMX_SYCL_ACPP AND GMX_ACPP_HAVE_CUDA_TARGET) OR (GMX_SYCL_DPCPP AND GMX_DPCPP_HAVE_CUDA_TARGET))
    gmx_manage_vkfft("CUDA")
elseif((GMX_SYCL_ACPP AND GMX_ACPP_HAVE_HIP_TARGET) OR (GMX_SYCL_DPCPP AND GMX_DPCPP_HAVE_HIP_TARGET))
    gmx_manage_vkfft("HIP")
elseif(GMX_SYCL_ACPP AND GMX_ACPP_HAVE_GENERIC_TARGET AND APPLE)
    gmx_manage_vkfft("Metal")
else()
     message(FATAL_ERROR "VkFFT can only be used with GMX_GPU=SYCL, HIP, or OpenCL; with SYCL, it only supports NVIDIA (CUDA), AMD (HIP), and (on Apple, through the generic/SSCP target) Metal")
endif()
