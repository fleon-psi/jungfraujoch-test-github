# SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(JFJochGeomRefinement STATIC
        BeamCenterFromBackground.cpp
        BeamCenterFromBackground.h
        BeamCenterFFT.cpp
        BeamCenterFFT.h
        BeamCenterFFTEngine.h
        BeamCenterFFTCPU.cpp
        BeamCenterFFTCPU.h
        RingOptimizer.cpp
        RingOptimizer.h
        AssignSpotsToRings.cpp
        AssignSpotsToRings.h
        Calibrants.cpp
        Calibrants.h
        RingsFromProfile.cpp
        RingsFromProfile.h
        PowderCalibration.cpp
        PowderCalibration.h
        PowderAutoSeed.cpp
        PowderAutoSeed.h
        XtalOptimizer.cpp
        XtalOptimizer.h
        XtalResidual.h
        XtalRefine.cpp
        XtalRefine.h
        LMSolver.cpp
        LMSolver.h
        Dual.h
        BackgroundBand.h
        PostRefine.cpp
        PostRefine.h
        GeometryRefiner.cpp
        GeometryRefiner.h
        LatticeReduction.cpp
        LatticeReduction.h
        CellEsd.cpp
        CellEsd.h
)

TARGET_LINK_LIBRARIES(JFJochGeomRefinement Ceres::ceres Eigen3::Eigen JFJochCommon)

IF (JFJOCH_CUDA_AVAILABLE)
    TARGET_SOURCES(JFJochGeomRefinement PRIVATE BeamCenterFFTGPU.cu BeamCenterFFTGPU.h
            BeamCenterBackgroundGPU.cu BeamCenterBackgroundGPU.h)
ENDIF()
