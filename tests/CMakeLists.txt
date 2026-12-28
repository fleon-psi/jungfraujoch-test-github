# SPDX-FileCopyrightText: 2023 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

# Quick cross-platform checks: the results that depend on the architecture, the compiler or the
# standard library (bitshuffle/LZ4 SIMD paths, HDF5 read-back, CBF parsing, CPU spot finding, FFTW
# indexing, gemmi MTZ/CIF). Built in every configuration, the portable (viewer/rugnux-only) ones
# included, and linked only against what those build - so it runs on the macOS and Windows jobs.
# Only the cases tagged [portable] are meant to run there (a few seconds in all); the rest of these
# files is compiled in because the tagged cases live next to them.
# EXCLUDE_FROM_ALL: a product build does not pay for it, CI builds the target by name.
ADD_EXECUTABLE(jfjoch_portable_test EXCLUDE_FROM_ALL
        PortableTest.cpp
        TestData.h
        ZSTDCompressorTest.cpp
        JFJochReaderTest.cpp
        CrystFELGeometryTest.cpp
        XFELReaderTest.cpp
        SaturationCeilingTest.cpp
        DetectorModulesTest.cpp
        PanelLayoutTest.cpp
        CellPopulationTest.cpp
        MultiReaderTest.cpp
        ModuleRefinementTest.cpp
        SweepLayoutTest.cpp
        BrukerReaderTest.cpp
        CBORTest.cpp
        ImageSpotFinderCPUTest.cpp
        AdaptiveSpotFinderCPUTest.cpp
        AzimuthalIntegrationTest.cpp
        CalcBraggPredictionTest.cpp
        BraggStencilTest.cpp
        SpotFootprintTest.cpp
        BraggIntegrationEngineCompressedImageTest.cpp
        BraggIntegrationEngineCPUTest.cpp
        RingCentreTest.cpp
        BraggIntegrationEngineMetalTest.cpp
        MolecularReplacementMetalTest.cpp
        ModelDensityMetalTest.cpp
        AtomGradientMetalTest.cpp
        SideChainFieldMetalTest.cpp
        ShrinkMaskMetalTest.cpp
        WriteReflectionsTest.cpp
        LoadReferenceMtzFreeFlagsTest.cpp
        LoadReferenceSfCifTest.cpp
        RotationIndexerTest.cpp
        FFBIDXIndexerCPUTest.cpp
        DifferenceMapTest.cpp
        CorrectionSurfaceExactTest.cpp
)
target_link_libraries(jfjoch_portable_test Catch2WithMain JFJochRugnux JFJochReader JFJochImageAnalysis
                      JFJochWriter JFJochAPIConvert JFJochCommon)
target_include_directories(jfjoch_portable_test PRIVATE .)

IF (JFJOCH_PORTABLE_ONLY)
    RETURN()
ENDIF()

ADD_EXECUTABLE(jfjoch_test
        PortableTest.cpp
        DiffractionExperimentTest.cpp
        RawToConvertedGeometryTest.cpp
        ../common/RawToConvertedGeometry.h
        ../common/DiffractionExperiment.h
        CheckImageOutput.h
        MockCardOutput.h
        FPGAAcquisitionDeviceTest.cpp
        StrongPixelSetTest.cpp
        AdaptiveThresholdTest.cpp
        AdaptiveSpotFinderCPUTest.cpp
        ZSTDCompressorTest.cpp
        ReflectionArenaTest.cpp
        FrameTransformationTest.cpp
        HDF5WritingTest.cpp PedestalCalcTest.cpp
        ZMQImagePusherTest.cpp StreamWriterTest.cpp
        CoordTest.cpp JFJochStateMachineTest.cpp
        JFJochReceiverIntegrationTest.cpp
        AcquisitionCountersTest.cpp
        IndexingUnitTest.cpp
        FFBIDXIndexerCPUTest.cpp
        ThreadSafeFIFOSetTest.cpp
        ReceiveRingBufferTest.cpp
        JFPedestalTest.cpp
        JFCalibrationTest.cpp
        AzimuthalIntegrationTest.cpp
        StatusVectorTest.cpp
        CBORTest.cpp
        DetectorGeometryTest.cpp DetectorSetupTest.cpp DiffractionGeometryTest.cpp
        JFJochBrokerParserTest.cpp
        PreviewCounterTest.cpp
        DiffractionSpotTest.cpp
        TIFFTest.cpp
        JFJochReceiverProcessingTest.cpp
        JPEGTest.cpp
        HistogramTest.cpp
        ROIMapTest.cpp
        ROIIntegrationCPUTest.cpp
        BraggIntegrationEngineCompressedImageTest.cpp
        BraggIntegrationEngineCPUTest.cpp
        BackgroundGainTest.cpp
        BackgroundApertureTest.cpp
        BraggStencilTest.cpp
        SpotFootprintTest.cpp
        SpotTilesTest.cpp
        LossyFilterTest.cpp
        ImageBufferTest.cpp
        JFJochImageBufferReaderTest.cpp
        PixelMaskTest.cpp
        RegressionTest.cpp
        ZMQPreviewSocketTest.cpp
        DetectorSettingsTest.cpp
        AutoIncrVectorTest.cpp
        ModuleSummationTest.cpp
        ZMQMetadataSocketTest.cpp
        JFJochReaderTest.cpp
        MultiReaderTest.cpp
        CrystFELGeometryTest.cpp
        XFELReaderTest.cpp
        SaturationCeilingTest.cpp
        DetectorModulesTest.cpp
        PanelLayoutTest.cpp
        CellPopulationTest.cpp
        ModuleRefinementTest.cpp
        DatasetFromStartMessageTest.cpp
        RugnuxLiveStatusTest.cpp
        RugnuxLiveTriageTest.cpp
        RugnuxScaleInputsTest.cpp
        RugnuxSplitTest.cpp
        DifferenceMapTest.cpp
        StillsGPUAnalysisTest.cpp
        RugnuxStructureTest.cpp
        SweepLayoutTest.cpp
        BrukerReaderTest.cpp
        ShadowFinderTest.cpp
        HotPixelFinderTest.cpp
        BandwidthEstimateTest.cpp
        ParallelForTest.cpp
        HostMemoryTest.cpp
        RugnuxTest.cpp
        ResultReportTest.cpp
        DiagnosticOutputTest.cpp
        PostRefineTest.cpp
        CellEsdTest.cpp
        RotationScaleWalkTest.cpp
        RockingWidthFitTest.cpp
        RockingWidthChoiceTest.cpp
        RotationScaleMergeRockingWidthTest.cpp
        RotationScaleMergeSegmentsTest.cpp
        AndersonMixingTest.cpp
        JackknifeTest.cpp
        RugnuxLargeTest.cpp
        TestData.h
        MovingAverageTest.cpp
        ImageMetadataTest.cpp
        JFJochReceiverLiteTest.cpp
        JFJochReceiverRugnuxTest.cpp
        FPGAImagePullerTest.cpp
        FPGAImagePullerSummationTest.cpp
        StillsSelectionTest.cpp
        GridScanSettingsTest.cpp
        JFJochReceiverPlotsTest.cpp
        GoniometerAxisTest.cpp
        DetGeomCalibTest.cpp
        RingsFromProfileTest.cpp
        CalibrationTest.cpp
        XtalOptimizerTest.cpp
        XtalRefineTest.cpp
        XtalRefineCeres.h
        CrystalLatticeTest.cpp
        ResolutionShellsTest.cpp
        ImageSpotFinderCPUTest.cpp
        ImagePreprocessorPixelSumTest.cpp
        GPUWorkBesideTest.cpp
        CalcBraggPredictionTest.cpp
        SpotUtilsTest.cpp
        LatticeSearchTest.cpp
        LePageLatticeTest.cpp
        TimeTest.cpp
        RotationIndexerTest.cpp
        SpindleBlindFractionTest.cpp
        SpindleCuspLossTest.cpp
        SweepCoverageTest.cpp
        TopPixelsTest.cpp
        HKLKeyTest.cpp
        TCPImagePusherTest.cpp
        PreflightTest.cpp
        ModelValidationTest.cpp
        MolecularReplacementTest.cpp
        RefinementTest.cpp
        RefineOnlyTest.cpp
        SolventSitesTest.cpp
        DensityBlobsTest.cpp
        SolventBuildTest.cpp
        SideChainFieldTest.cpp
        SearchSpaceGroupTest.cpp
        SearchSpaceGroupTwinTest.cpp
        SyntheticMergedReflections.h
        XDSPluginTest.cpp
        LostImagesTest.cpp
        MergeScaleTest.cpp
        AnisotropyAnalysisTest.cpp
        ModelScalingTest.cpp
        CorrectionSurfaceExactTest.cpp
        TwinningAnalysisTest.cpp
        TranslationalNCSTest.cpp
        RfreeFlagsTest.cpp
        FrenchWilsonTest.cpp
        SphericalHarmonicSurfaceTest.cpp
        WilsonOutliersTest.cpp
        IceRingVerdictTest.cpp
        IceRingIntensityTest.cpp
        ReindexAmbiguityTest.cpp
        CrystalSettingTest.cpp
        LoadReferenceMtzFreeFlagsTest.cpp
        LoadReferenceSfCifTest.cpp
        WriteReflectionsTest.cpp
        RugnuxResultFilesTest.cpp
        RugnuxInputKindTest.cpp
        RugnuxSweepsTest.cpp
        StillsWedgesTest.cpp
        RugnuxJointSweepsTest.cpp
        UnitCellTest.cpp
        CCTest.cpp
        MultiLatticeSearchTest.cpp
        LatticeReductionTest.cpp
        BeamCenterFromBackgroundTest.cpp
        RingCentreTest.cpp
        BeamCenterFFTTest.cpp
        CpuFFTTest.cpp
        BearerTokensTest.cpp
        BrokerHttpAuthTest.cpp
        DectrisSimplonClientTest.cpp
        SLSDetectorLoaderTest.cpp
        ../broker/JFJochBrokerHttp.cpp
)

target_link_libraries(jfjoch_test Catch2WithMain JFJochBroker JFJochReceiver JFJochReader JFJochStreamWriter
                      JFJochRugnuxOutput JFJochRugnux JFJochModelWriter JFJochImageAnalysis JFJochCommon JFJochPreview
                      jfjoch_xds_plugin ZLIB::ZLIB httplib::httplib)
target_include_directories(jfjoch_test PRIVATE .)
SET_TARGET_PROPERTIES(jfjoch_test PROPERTIES BUILD_RPATH "$ORIGIN/../detector_control")   # SLSDetectorLoaderTest
# What most tests parse, parsed once
TARGET_PRECOMPILE_HEADERS(jfjoch_test PRIVATE <catch2/catch_all.hpp> <Eigen/Dense> ../common/DiffractionExperiment.h)
SET_SOURCE_FILES_PROPERTIES(XtalRefineTest.cpp PROPERTIES SKIP_PRECOMPILE_HEADERS ON)   # needs Ceres' CHECK out of the way first
# Every case that needs a card: the GPU engines against their CPU counterparts, and the device-memory helpers. It fails
# without a usable GPU (GpuTestMain.cpp). The cases that fill the card are run by a second call, in a process of their
# own:   ./jfjoch_gpu_test "~[fills-card]" && ./jfjoch_gpu_test "[fills-card]"
IF (JFJOCH_CUDA_AVAILABLE)
    ADD_EXECUTABLE(jfjoch_gpu_test
            GpuTestMain.cpp
            GpuParity.h
            AdaptiveSpotFinderGPUTest.cpp
            BeamCenterFFTGPUTest.cpp
            BeamCenterFromBackgroundGPUTest.cpp
            BraggIntegrationEngineGPUTest.cpp
            BraggPredictionGPUTest.cpp
            BSLZ4DecoderGPUFuzzTest.cpp
            BSLZ4DecoderGPUTest.cpp
            CorrectionSurfaceGPUTest.cpp
            CudaFFTTest.cpp
            CudaHandledErrorTest.cpp
            CUDAMemHelpersTest.cpp
            DirectHostReadGPUTest.cpp
            FFBIDXIndexerGPUTest.cpp
            FFTIndexerGPUTest.cpp
            HotPixelFinderGPUTest.cpp
            ImagePreprocessorGPUFusedTest.cpp
            ImagePreprocessorPixelSumGPUTest.cpp
            ImageSpotFinderGPUTest.cpp
            ModelDensityGPUTest.cpp
            ModelMaskGPUTest.cpp
            ModelScaleGPUTest.cpp
            ModelValidationGPUTest.cpp
            MolecularReplacementGPUTest.cpp
            MXAnalysisGPUTest.cpp
            PairSortGPUTest.cpp
            PanelLayoutGPUTest.cpp
            RefinementGPUTest.cpp
            ROIIntegrationGPUTest.cpp
            RotationIngestGPUTest.cpp
            RotationScaleMergeGPUTest.cpp
            ScaleMergeStatsGPUTest.cpp
            ShadowFinderGPUTest.cpp
            SideChainFieldGPUTest.cpp
            SpotExtractorGPUParityTest.cpp
            SpotTilesGPUTest.cpp
            StoredImageDecodeGPUTest.cpp
    )
    target_link_libraries(jfjoch_gpu_test Catch2 JFJochRugnux JFJochModelWriter JFJochImageAnalysis JFJochCommon)
    target_include_directories(jfjoch_gpu_test PRIVATE .)
    TARGET_PRECOMPILE_HEADERS(jfjoch_gpu_test PRIVATE <catch2/catch_all.hpp> <Eigen/Dense> ../common/DiffractionExperiment.h)
    # The fast-feedback indexer's cases read the library's own test spot lists
    TARGET_COMPILE_DEFINITIONS(jfjoch_gpu_test PRIVATE
            FFBIDX_SIMPLE_DATA_DIR="${CMAKE_SOURCE_DIR}/image_analysis/indexing/fast-feedback-indexer/data")
ENDIF()

find_package(Threads REQUIRED)

add_library(enospc_shim MODULE enospc_shim.c)
target_link_libraries(enospc_shim PRIVATE Threads::Threads dl)
set_target_properties(enospc_shim PROPERTIES PREFIX "" POSITION_INDEPENDENT_CODE ON) # remove "lib"

ADD_EXECUTABLE(jfjoch_hdf5_enospc_test jfjoch_hdf5_enospc_test.cpp)
target_link_libraries(jfjoch_hdf5_enospc_test Catch2WithMain JFJochWriter)

# Files of known content for the XDS plugin test (e2e/durin/run.sh)
ADD_EXECUTABLE(jfjoch_plugin_test_files EXCLUDE_FROM_ALL e2e/durin/write_files.cpp)
TARGET_LINK_LIBRARIES(jfjoch_plugin_test_files JFJochWriter JFJochCommon)
