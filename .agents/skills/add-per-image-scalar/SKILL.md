---
name: add-per-image-scalar
description: Add a new per-image scalar quantity (like bkg_estimate, ice_ring_score, mosaicity) through every layer of Jungfraujoch - analysis, message, CBOR, HDF5 write and read-back, scan result, receiver plot, OpenAPI, viewer, frontend, docs. Use when a new per-frame number must be computed, streamed, stored and plotted.
---

# Add a per-image scalar

A per-image scalar flows analysis -> message -> CBOR -> HDF5 -> scan result/plot -> API ->
viewer/frontend. Mirror `bkg_estimate` (a clean float template) at every layer; `grep -rn
bkg_estimate bkgEstimate` finds every site. Work through the list in order and tick each one; a
layer left out is invisible until a stored file re-opens without the field.

1. **Compute** where the azint profile is finalised: `image_analysis/MXAnalysisWithoutFPGA.cpp`
   (CPU), `receiver/JFJochReceiverFPGA.cpp` (FPGA), the offline azint worker in `rugnux/Rugnux.cpp`.
   ROI and azimuthal features exist in both workflows (FPGA and SIMPLON/CPU).
2. **Message** (`common/JFJochMessages.h`): `std::optional<float> <name>` in `DataMessage`; in
   `EndMessage` two members, `std::vector<float> v_<name>` (per image) and `std::optional<float>
   <name>` (run mean). Mind the `v_` prefix.
3. **CBOR** (`frame_serialize/`): one key in `SerializeImageInternal` and two (`<name>`, `v_<name>`)
   in `SerializeSequenceEnd` of `CBORStream2Serializer.cpp`; decode all three in
   `CBORStream2Deserializer.cpp`. Optional fields are back-compatible, no version bump.
4. **HDF5 write**: `writer/HDF5DataFilePluginMX.{h,cpp}` - `AutoIncrVector<float>` with reserve,
   per-image write, `SaveVector("/entry/MX/<camelName>")` (per-image arrays live in the data-file
   plugin); `writer/HDF5NXmx.cpp` - `SaveVectorIfMissing(..., end.v_<name>)` and
   `SaveScalar(... "Mean", end.<name>)` in the master. **Dataset names are camelCase**
   (`/entry/MX/bkgEstimate`, `bkgEstimateMean`) although message fields are snake_case. Must work
   for all three `FileWriterFormat`s (legacy, VDS, integrated single file).
5. **HDF5 read-back**: `reader/HDF5MetadataSource.cpp`, not `JFJochHDF5Reader.cpp` - mirror the
   three `bkgEstimate` sites (master `ReadOptVector`, data-file `ReadVector`, per-image message).
6. **Scan result**: `common/ScanResult.h` (`ScanResultElem`) + `common/ScanResultGenerator.cpp`
   (copy in `Add`, resize+fill in `FillEndMessage`). Names shorten here: `bkg_estimate` is `bkg`,
   also in the API.
7. **Receiver plot**: `common/Plot.h` (`PlotType`) + `common/JFJochReceiverPlots.{h,cpp}`
   (`StatusVector` member cleared in `Setup`, fed in `Add`, `GetPlots`/`GetPlotRaw` cases, optional
   mean accessor).
8. **API**: add to the `plot_type` enum and the `scan_result` images schema in
   `broker/jfjoch_api.yaml`; regenerate `broker/gen` (`java -jar openapi-generator-cli.jar generate
   -i broker/jfjoch_api.yaml -o broker/gen -g cpp-pistache-server`) and the frontend client
   (`cd frontend && npm run openapi`); wire `broker/OpenAPIConvert.cpp` (`ConvertPlotType`,
   `Convert(ScanResult)`). Never hand-edit generated code.
9. **Reader/viewer**: `reader/JFJochReaderDataset.h`, `viewer/JFJochHttpReader.cpp` (`GetPlot_i`),
   `viewer/JFJochViewerDatasetInfo.cpp` (combo item + `ExtractMetric`). Keep it MSVC-buildable.
10. **Frontend**: `frontend/src/components/DataProcessingPlots.tsx` (`MenuItem`) and
    `DataProcessingPlot.tsx` (`AxisTypeY` label).
11. **Docs**: `docs/CBOR.md` and `docs/HDF5.md` name the fields literally; `docs/CPU_DATA_ANALYSIS.md`
    describes the quantity in prose.

Gotcha: a new `broker/gen/model` source needs a `cmake .` reconfigure in an existing build dir
(`AUX_SOURCE_DIRECTORY` scans at configure time; `gen/api` is include-only).

Test: the CBOR round-trip and HDF5 writer cases in `tests/jfjoch_test` by name or tag, not the
whole suite.
