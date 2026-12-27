# jfjoch_broker

`jfjoch_broker` is the main service for the Jungfraujoch application. It is responsible for:

* Providing user interface via HTTP and OpenAPI
* Configuring FPGA firmware
* Building images from FPGA output and forwarding the results over ZeroMQ

## External interfaces
Broker operates four external interfaces.

**Image stream** ZeroMQ PUSH socket with CBOR serialization is used to send images, metadata and processing results for writing or downstream 
processing. See details [here](IMAGE_STREAM.md#image-stream).

**Preview stream** ZeroMQ PUB socket, as above but limited to subset of frames (1 image/s by default). See details [here](IMAGE_STREAM.md#preview-stream).

**Metadata stream** ZeroMQ PUB socket, contains metadata for all the images, with bundling. See details [here](IMAGE_STREAM.md#metadata-stream).

**Configuration, status and results interface** HTTP/REST interface described in the OpenAPI format.
Description of the API is presented in the [OpenAPI specification](OPENAPI_SPECS.rst). 

A dataset can be protected: `/start` takes an optional `tokens` list, and while the current dataset
has any, its statistics (`/statistics/data_collection`, `/result/scan`), buffered images
(`/image_buffer/*.cbor|jpeg|tiff`) and plots (`/preview/plot*`) need `Authorization: Bearer <token>`
and answer `401` otherwise; `/statistics` omits its `measurement` block instead. See
[Security](SECURITY.md#3-authenticated-read-access--per-dataset-bearer-tokens).

`/start` also takes an optional `module_placement`: where the JUNGFRAU modules lie, as `rugnux`
measures them on an earlier run. rugnux writes it as `<prefix>_module_placement.json`, a fragment of the
dataset settings (`{"module_placement": [...]}`) to merge into the `/start` body. Each entry has eight
required fields: it names its module as `custom_geometry` does - `x0`, `y0` (the image position of its
readout pixel 0) and `fast_axis`, `slow_axis` - but in the image as stored, after `mirror_y` (see below),
and gives where the module lies on the detector plane (`x0_plane`, `y0_plane`, `fast_step`, `slow_step`).
The first four identify the module, so the order does not matter, and a list that does not name exactly
the detector's modules (one left out,
named twice, or not the detector's) is refused with `400`. The module count and the assembly are the
configuration's (`custom_geometry` below); the placement only moves the modules relative to one another,
and goes into the start message, the master file's `module_NN` groups and the broker's analysis. See
[Module placement file](RUGNUX_FORMATS.md#module-placement-file-prefix_module_placementjson).

## Broker configuration
`jfjoch_broker <JSON config> [[<address>:]<HTTP port>]` requires JSON configuration files. The file is described by OpenAPI structure `jfjoch_settings` defined in `jfjoch_api.yaml` file.
The HTTP port is the second argument (default 5232); given as a port alone, the broker listens on all
interfaces (0.0.0.0), given as `<address>:<port>` (e.g. `127.0.0.1:5232`) on that address only.
It is recommended to go through example files in the `etc/`.
In `custom_geometry`, a module's `x0`, `y0` are where its readout pixel 0 goes in the image, and
`fast_axis`/`slow_axis` say which way its fast and slow readout axes run from there - in the image as
assembled, **before** `mirror_y`. The `module_placement` of `/start` uses the same words, but in the image
as stored, **after** `mirror_y`, because that is the only image a file reader (rugnux) sees. With `mirror_y`
on the two differ by the mirror: for an image of height H, `y0` (module_placement) = H - 1 - `y0`
(custom_geometry), `x0` is the same, and `Yp` and `Yn` swap in `fast_axis`/`slow_axis`. With `mirror_y`
off they are equal.

Example configuration (`etc/broker_local.json`, `broker_eiger.json` and `broker_crmx.json` are
complete, runnable configurations; a detector takes either `standard_geometry` or `custom_geometry`,
never both):

```json
{
  "pcie": [
    {
      "blk": "/dev/jfjoch0",
      "ipv4": "10.1.1.7"
    },
    {
      "blk": "/dev/jfjoch1",
      "ipv4": "10.1.1.8"
    }
  ],
  "zeromq": {
    "send_watermark": 100,
    "send_buffer_size": 1024,
    "image_socket": [
      "tcp://1.2.3.4:5000",
      "tcp://1.2.3.4:5001"
    ],
    "writer_notification_socket": "tcp://1.3.4.6:7000"
  },
  "instrument": {
    "source_name": "Swiss Light Source",
    "source_type": "Synchrotron X-ray Source",
    "instrument_name": "X06SA",
    "pulsed_source": false,
    "electron_source": false
  },
  "detector": [
    {
      "description": "EIGER 1M",
      "serial_number": "E1M-01",
      "type": "EIGER",
      "high_voltage_V": 150,
      "udp_interface_count": 1,
      "module_sync": true,
      "sensor_thickness_um": 320,
      "calibration_file": [
        "/opt/jfjoch/eiger/trim/e1m-01.sn001",
        "/opt/jfjoch/eiger/trim/e1m-02.sn002"
      ],
      "trim_energies_eV": [
        12400
      ],
      "hostname": [
        "e1m-01",
        "e1m-02"
      ],
      "readout_time_ns": 3000,
      "sensor_material": "Si",
      "tx_delay": [
        0,1
      ],
      "base_data_ipv4_address": "10.10.10.50",
      "custom_geometry": [
        {
          "x0": 0,
          "y0": 0,
          "fast_axis": "Xp",
          "slow_axis": "Yp"
        }
      ],
      "mirror_y": true
    }
  ],
  "detector_settings": {
    "frame_time_us": 450,
    "count_time_us": 0,
    "internal_frame_generator": false,
    "internal_frame_generator_images": 1,
    "detector_trigger_delay_ns": 0,
    "timing": "auto",
    "eiger_threshold_keV": 6.0,
    "jungfrau_pedestal_g0_frames": 2000,
    "jungfrau_pedestal_g1_frames": 300,
    "jungfrau_pedestal_g2_frames": 300,
    "jungfrau_pedestal_min_image_count": 128,
    "jungfrau_storage_cell_count": 1,
    "jungfrau_storage_cell_delay_ns": 5000,
    "jungfrau_fixed_gain_g1": false,
    "jungfrau_use_gain_hg0": false
  },
  "azim_int": {
    "polarization_corr": true,
    "solid_angle_corr": true,
    "low_q_recipA": 0.01,
    "q_spacing": 0.002
  },
  "image_format": {
    "summation": true,
    "geometry_transform": true,
    "jungfrau_conversion": true,
    "jungfrau_conversion_factor_keV": 0.001,
    "bit_depth_image": 16,
    "signed_output": true,
    "mask_module_edges": true,
    "mask_chip_edges": true,
    "apply_mask": true,
    "jungfrau_pedestal_g0_rms_limit": 100
  },
  "image_buffer_MiB": 2048,
  "receiver_threads": 64,
  "frontend_directory": "/usr/share/jfjoch/frontend",
  "image_pusher": "ZeroMQ",
  "zeromq_metadata": {
    "enabled": true,
    "period_ms": 1000,
    "socket_address": "tcp://0.0.0.0:4357"
  },
  "zeromq_preview": {
    "enabled": true,
    "period_ms": 1000,
    "socket_address": "tcp://0.0.0.0:4356"
  }
}
```

`standard_geometry` (`nmodules`, `modules_in_row`, `gap_x`, `gap_y`) is the alternative for a regular
module grid. For an EIGER `hostname` lists two entries per module (one per half-module) and
`calibration_file` is either a directory of trim files or one trim file per half-module, with the energies
they were trimmed at in `trim_energies_eV`; for a JUNGFRAU both are one entry per module, the
calibration being the gain maps. For a JUNGFRAU of more than one module, `module_sync` (default on)
synchronises the modules to one timing master; `master_module` picks which module that is (an index
into `hostname`, default 0). For both, `sls_detector_version` (8 or 9, default 9) must be the major
version of the detector server on the modules, see [Supported detectors](DETECTORS.md). The polarization factor of the azimuthal integration is a dataset
setting (`/config/dataset`, `polarization_factor`), not part of `azim_int`. The Q bins of `azim_int`
are linear by default, set by `q_spacing` (0.01 Å⁻¹ when nothing is given) or by their number,
`q_bins` - one or the other, not both. `"q_binning": "log10"` lays them out in equal steps of
log10 Q instead (fine at low Q, coarse at high Q); it takes `q_bins` and refuses `q_spacing`.
A GET returns the one that was set, so once `q_bins` (or log10) is configured the reply carries
`q_bins` and no `q_spacing`, which a client generated before `q_spacing` became optional cannot parse.

## Online analysis

Without rugnux live mode the broker analyses each image on its own: masking, summation, azimuthal and ROI integration, spot finding, and - with indexing on - indexing
of the image and refinement of its geometry (`geom_refinement_algorithm`). A rotation collection is indexed image by image, as a serial
one. The broker neither integrates Bragg reflections nor determines a lattice for the whole rotation sweep, so the
reflections, the per-image B-factor and integrated-reflection count, and the rotation lattice are filled only where
rugnux processed the data: by rugnux live mode (below) during the collection, or by `rugnux` from the written files.
`indexing_settings.rotation_indexing`, `rotation_indexing_min_angular_range_deg`,
`rotation_indexing_angular_stride_deg` and `spot_finding_settings.quick_integration` are deprecated: accepted, ignored,
and returned at their old defaults. `bragg_integration_settings` apply to rugnux live mode.

### The receiver of a run

Each run is taken by one receiver, chosen when it starts from the detector type, the detector mode, the
goniometer and the rugnux live setting:

| Input | Run | Receiver | What it does |
|---|---|---|---|
| FPGA cards (PSI JUNGFRAU, PSI EIGER) | pedestal run | `JFJochReceiverPedestal` | the raw frames into the pedestal and its RMS; nothing on any stream |
| FPGA cards | rugnux live off | `JFJochReceiverFPGA` | the card's converted pixels, spots, azimuthal and ROI sums into the image; summation on the host above what the card sums; indexing of each image; the calibration to the writer |
| FPGA cards | rugnux live on | `FPGAImagePuller`, then `JFJochReceiverRugnuxRotation` or `JFJochReceiverRugnuxStills` (`JFJochReceiverLite` for a rotation run the image buffer cannot hold) | the cards' frames assembled (and summed above what the cards sum) and compressed on the host into a stream as a DECTRIS detector gives, then taken as the DECTRIS rows below; the pedestal and gain calibration is not written to the file on this path |
| DECTRIS stream | dark-mask sequence | `JFJochReceiverDarkMask` | the dark frames into the mask; nothing on any stream |
| DECTRIS stream | rugnux live off, or a rotation run the image buffer cannot hold | `JFJochReceiverLite` | each image on the GPU: masking, azimuthal and ROI integration, spot finding, indexing |
| DECTRIS stream | rugnux live on, rotation that fits the image buffer | `JFJochReceiverRugnuxRotation` | images forwarded as they come; rugnux reads the collection back from the image buffer and runs the whole pipeline |
| DECTRIS stream | rugnux live on, serial (or rotation with `force_still`) | `JFJochReceiverRugnuxStills` | a rugnux pre-pass on the first frames, then every frame analysed and integrated on the GPU and merged live |

`receiver_threads` is the number of image threads. The Lite receiver uses at most 16 of them for a
collection at 100 Hz or slower or of fewer than 256 images (each thread holds a GPU analysis of its
own); the FPGA receiver takes four when it sums images on the host. The rugnux live analysis of a serial
collection does not take its threads from `receiver_threads`: it runs 16 GPU analysis threads a card (fewer on a
card whose memory does not hold 16 of them). The GPU FFT indexers the broker's own indexing uses are built once and kept for the life of the process, and the ones
built for earlier indexing settings are released when the settings change. `azim_int.force_cpu`
moves the azimuthal integration of the FPGA workflow from the card to the host, which a profile with
more bins than the card holds needs.

A card sums up to 256 frames into an image. For more, it sums the largest number of frames up to 256 that divides
the frames of an image (250 of 1000) and the host adds up the card's images (4 of 250 each), in 32 bits, saturating;
a pixel in error or saturated in any of them is so in the sum, and a module missing from any of them is missing
from the image. A prime number of frames above 256 is summed on the host entirely, at the cost of reading every
frame. The start message and the master file's `summation_mode` say which: `fpga`, `hybrid` or `cpu`.

## Rugnux live mode

With rugnux live mode on, collections from a DECTRIS detector are processed inside the broker while they
arrive: rotation collections by rugnux, and serial (stills) collections on the GPU with the geometry and mask a
rugnux pre-pass decided (see [Serial collections](#serial-collections-experimental) below). In the FPGA workflow
(PSI JUNGFRAU and EIGER) the frames reach the same receivers through `FPGAImagePuller`, rotation and serial alike.
It is off by default; the
configuration file switches it on with
`"rugnux": {"enable": true, "reserved_cpus": 4}`, where `reserved_cpus` is the number of CPU threads
left to the receiver and the image pusher.

For a rotation collection, rugnux reads the images back from the broker's image buffer, so the buffer must hold the whole
collection - one slot per image. Where it holds fewer, the collection gets the per-image analysis of
the mode off (spots, indexing, scan result); the live status reports it as skipped and the collection's
statistics carry a warning saying how many images the buffer holds against how many the collection has.

The results - the merged data, the map coefficients and, with a model, the placed model and its
refinement - travel to the writer in the end message, which writes them beside the master file as
`<file_prefix>.mtz`, `<file_prefix>_maps.mtz`, `<file_prefix>_model.cif` and `<file_prefix>_model.pdb`,
and `<file_prefix>_refined_model.cif` (and `.pdb`), `<file_prefix>_refined_maps.mtz` and
`<file_prefix>_blobs.json`, as rugnux names them, and the results report `<file_prefix>_report.txt` - the
report `rugnux` writes for its runs. These files name both programs as the software that
made them: the MTZ files in a HISTORY record beside Rugnux's, the models in their `_software` loop
(Rugnux, and Jungfraujoch for the data collection). An end message
that would be too large for the pushers' buffer (256 MiB) goes without them, with an error in the log
and a warning in the live status; the collection itself is not affected.

The same settings are read with `GET /config/rugnux` and changed with `PUT /config/rugnux`. A model
for molecular replacement and validation (PDB or mmCIF, optionally gzipped, at most 64 MiB) is
uploaded as the raw file with `PUT /config/rugnux/model` (`application/octet-stream`; a larger body
gets `413`, an empty one or one that cannot be read as a model `400`). The broker parses it at upload
and keeps it in memory - nothing is written to disk - for every following collection until
`DELETE /config/rugnux/model` removes it or another upload replaces it; a broker restart drops it.
`GET /config/rugnux` reports whether a model is loaded and its size, never its contents. Changes are
refused during a collection. Like the rest of the configuration these routes need no bearer token:
they prepare the next collection and expose nothing of the current one.

Two more settings correspond to rugnux's options, both off by default and turned off again by
`POST /initialize`, as `enable` and the model are. `refine_solvent` (`rugnux --refine-solvent`) has the refinement of
a placed model build the solvent as well: waters added at difference-map peaks and removed where the maps no longer
hold them, waters and ions relabelled; `model.refinement` in `/rugnux/status` then carries `waters_added` and
`waters_removed`. `force_still` (`rugnux --force-still`) sends a rotation collection from a DECTRIS detector the
serial way: pre-pass, GPU analysis and stills merge (see [Serial collections](#serial-collections-experimental)).
The analysis takes the frames without the goniometer; the master file keeps it.

`stills_downsample` (default 1) lets a serial collection analyse on average 1 of every this many images, to keep up
with a stream faster than the analysis. Each image is chosen on its own, with probability 1 / `stills_downsample`
from a hash of its number: not every n-th image, which would be in step with a periodic pattern of the stream
(pump-probe on/off, storage cells) and could take, for example, only the dark frames. The choice is reproducible.
The images the pre-pass looks at (`stills_prepass_images`, below) are all analysed. An image not chosen is written as
it came, without its analysis. Reset to 1 by `POST /initialize`, as `force_still` and `refine_solvent` are.

`stills_prepass_images` (default 1000, 100 to 20000) is how many of the first images of a serial collection the
pre-pass looks at (see [Serial collections](#serial-collections-experimental)). Reset to 1000 by `POST /initialize`.

The end message, and with it the end of the collection, waits for the analysis. `deadline_s` (default
60 s; 0 for no cutoff) bounds that wait: this long after the last image the analysis is cut. `POST /cancel` is
the other way to cut it: while images still arrive it cancels the collection as with the mode off,
and the analysis with it - the live status then ends with verdict `CANCELLED` and the images that came before
the cancel; after the last image it ends only the analysis. A cut analysis gives what it
has established: a pass that is past its images still merges and makes its outputs, the canonical pass
cut among its images merges those it has read, only the placed model is left out, and
any other pass cut short gives way to the last one that ran to its end. The end message goes out at
once with that, and the live status records the cut (`deadline` or `cancel`) and when.

Where the uploaded model is placed, it is refined as `rugnux` refines it, after every decision of the run
and before the end message - seconds on a GPU, minutes on a broker without one. A cut before it starts leaves it out, as the model; a
cut while it runs cuts it short with what its finished weight trials found (`model.refinement.cancelled`). The refined model and its maps stay with the broker: the
writer writes the placed model, as without refinement. `GET /rugnux/status` gives the refined R-work and
R-free, the bond and angle rmsd, the time it took and the unexplained blobs of the refined difference map
(`model.refinement`; each with the anomalous difference map's peak height at it, `anomalous_sigma`, where the merge
kept the Bijvoet pairs - a reading of the blob only where `anomalous_signal` is set, and the page shows it only
then), and `/rugnux/model.cif` and `/rugnux/map.ccp4` serve the refined model and its maps
(`stage=placed` for the model as placed; the anomalous map is always on the placed model's phases).

`GET /rugnux/status` reports the live run of the last collection, kept until the next one starts or
`POST /rugnux/clear` (the "Clear" button of the "Rugnux live" page) puts it back to `Idle`, as before any
collection - refused during a collection; the images and the collection's plots are kept. It gives the
state, the images received, the step it is on and how far into it, the steps so far with what each
found, and once it is over the verdict, the summary, warnings and the time from the last image to
every result written. `shells` carries the merging statistics by resolution shell - the rows of the shell
table of `<file_prefix>_report.txt`, on the same shells: multiplicity, ⟨I/σ⟩, completeness, CC1/2, R_meas
(rotation), R_split (serial), CCref (with reference data) and the R-free of the placed model as given (with a
model), each absent where the run does not measure it - and `shells_merge` the merge they are of. With them come
the merge's `d_min`, the written range, and `resolution_fit`, where the CC1/2 fall-off is fitted: the resolution to
quote, which the written range deliberately reaches a shell beyond (the page marks the fit on its shell plots).
A rotation run fills them at the scaling checkpoint, before the model work; a serial one at each provisional merge and at the end, the R-free once the model
step on that same merge has its result. A rotation run also leaves `frame_scales`, the per-image scale factor of
the merge, and `frame_ranges`, the stretches of the sweep the merge downgraded or rejected (the report's SWEEP
section) with the reason it saw there - which frames rugnux left out, and why. The web frontend shows it on the
dashboard and in its "Rugnux live" tab, which plots the shells against resolution and the collection image by
image, changes the settings and uploads the model. It, `/rugnux/model.cif` and `/rugnux/map.ccp4` need the dataset's bearer token
like the dataset routes (`/statistics/data_collection`, `/image_buffer/*`, `/preview/plot*`). `GET /result/scan` carries the rotation lattice, unit cell and Bravais symbol
rugnux found. A collection in which rugnux finds no lattice still gets the spot count, resolution
estimate and background of every image in `GET /result/scan` and the master file, marked as not indexed.

`triage` is the pathology checklist of the SUMMARY of `<file_prefix>_report.txt`, built from the same result, so
the two always agree: one entry per condition the report lists (twinning, pseudo-symmetry, multiple lattices,
ice and powder rings, anisotropy, completeness, sweep gaps, supercell, overloads, ...), plus one for every
other warning that fired (e.g. `SCALING_NOT_CONVERGED`). Each has the report's label and words, the
`PATHOLOGY_FLAGS` codes it stands for and the warnings behind it, and a `severity`: `ok` - looked for and not
found; `attention` - its warning fired; `serious` - nothing usable came out (no lattice, or a merge without
signal: the report's verdict FAILED or UNUSABLE); `not_measured` - not looked for on this run. A rotation run
fills it when it is over; a serial one at each provisional merge and at the end, each merge analysed for
twinning, pseudo-translation and anisotropy as `rugnux` analyses its final merge, with the indexing ambiguity's
resolution (where the cell and space group admit one) as a row of its own. The serial merge has no pre-scan,
so on serial data the powder, ice and multiple-lattice conditions are `not_measured`. The "Rugnux live" tab
lists the conditions that fired first, in orange or red, then the green ones, with the report's warnings on
hover, and names the unmeasured ones in one line.

### Serial collections (experimental)

Live processing of serial collections is **experimental**. With rugnux live mode on, a serial
(non-rotation) collection from a DECTRIS detector, in the standard detector mode, is analysed frame by frame: the
frames as the stream delivers them go to GPU spot finding, indexing and integration, with rugnux's stills spot
finder (adaptive threshold, single-pixel spots kept). Before any frame is analysed, the first
`stills_prepass_images` frames (default 1000) are run through rugnux once, in memory, as `rugnux --no-merge` would run
on them. That pre-pass makes one decision about the geometry: where the dataset settings give a unit cell and at least
6 of those frames are strong indexed frames (20 or more spots on the lattice), the beam centre, detector distance and cell are refined on them (the
bundle indexed again at the fitted geometry until it stays put). With fewer, the distance and cell of the dataset
settings are kept, and the beam centre is decided as offline rugnux decides a stills centre: the dataset settings'
against the ones the scattered background points to (its isotropy walk and point-symmetry capture), each indexed on
the same sample of the frames at the stated distance (the live pre-pass does not search the distance). The
background's is taken where it puts materially more spots on the lattice; where nothing indexes, the stated centre
stays. Where the centre moved, the geometry fit is asked again
from it, and refines the geometry if it now finds 6 strong frames. The log and the live status say which: "Geometry
refined from K of N frames", "Fewer than 6 strong frames in the first N: header distance ..., beam centre ... from
the scattered background", or "... header geometry used". Independently of the hits, the same pre-pass measures on the start of those frames (about 60 of them,
empty ones as good as any) what needs only the X-ray beam: the beam-stop shadow, defective pixels, saturation, the
polarization plane, the background ring and signal radius of the integration, and powder rings. Every frame of the
collection is then analysed with that geometry and mask. The start message waits for the pre-pass, so it states them,
and the end message carries the centre and distance used (`refined_beam_center_x/y`, `refined_detector_distance_mm`,
[CBOR](CBOR.md)). The broker's own distance is taken as the beamline's: unlike offline rugnux, the pre-pass does not
search the whole distance range. It refines the centre and distance for a detector square to the beam, as the frames
are then analysed. The pre-pass holds its frames in half of the image buffer's slots, one frame to a slot (below):
where the `stills_prepass_images` frames do not fit there, `/start` refuses the collection (HTTP 400, or the error of `/wait_till_done` after an asynchronous start) before the
detector is armed, saying how large the image buffer must be.
The analysis starts when the pre-pass ends and catches up from the frames waiting.

The geometry is fixed when the pre-pass ends and does not change during the collection, so every frame is analysed
and merged at it and the radial profile has one binning throughout. Where the pre-pass did not refine it (fewer than 6
strong frames among its images, as with a low hit rate or a chip whose first frames are empty, or no unit cell
given), the header distance and cell are used for the whole run: a wrong header distance then costs resolution and
indexed frames, and a larger `stills_prepass_images` gives the fit more frames to find.

Frames arriving during the pre-pass, or faster than the analysis, wait in the image buffer, one frame to a slot,
whatever its compression; the image routes serve them from there, as images without analysis, while they wait. A
frame takes a slot only while more than half of the slots are free: the other half is for the analysed frames, which
go to the writer from a slot each. A slot is the largest compressed image plus 4 MiB for the per-image metadata, so

    slots = image_buffer_MiB × 1 MiB / (largest compressed image + 4 MiB)

and N = `stills_prepass_images` frames need N slots, which are half of the buffer's: 2N slots in all, an image
buffer of at least 2 × N × slot. Nothing is written before the pre-pass, so it always holds `slots / 2` frames; a
collection with N larger (and more than N images) is refused at the start. After the pre-pass, frames waiting for the writer use slots too, and fewer frames wait. The
receiver's image memory is the image buffer (`image_buffer_MiB`, `-B` of `jfjoch_fpga_stills_test`) and nothing
beside it. No stage on the host discards a frame: a frame that finds no slot it may take waits until the analysis
has made room, and the wait goes back to the source - from FPGA cards, `FPGAImagePuller` holds the cards' buffers and
the cards wait for the host, so analysis slower than the frame rate costs frames at the card, not memory. An analysed
frame that finds no slot to be written from within 2 s is not written and is counted as for a full image buffer. A pre-pass that fails leaves the stated geometry and
mask in use. Where the start message cannot be sent after the pre-pass (no writer listening) or the analysis
cannot be set up, the collection ends with that error, reported by `/status` and `/wait_till_done`, and the
next `/start` runs as usual.

The frames are indexed on at most `max_spot_count` spots of the dataset settings where it is given; left out, on as
many as the pre-pass measured (at most 1000, as `rugnux`), while the per-image analysis without rugnux live keeps 250.

The indexed frames are also merged, as `rugnux --mode scale` merges stills, in memory - in the consensus cell
of the frames indexed by the first merge (the cell of the dataset settings only picks the frames that are
merged) and the space group of the dataset settings (else P1): a space group given for the collection is binding.
At half of the images the frames so far are merged beside the analysis, on 8 threads, and
the result is reported as a provisional step note: crystals, resolution, CC1/2, R_split, completeness and
⟨I/σ⟩. This merge scales and post-refines every crystal so far and decides the indexing
ambiguity from the data; every crystal after it is placed in its indexing, scaled and post-refined against
it as it arrives. After the last frame only the error model, the merge, the resolution cut
and the statistics are left to do, on every thread - a few seconds for a chip of 160,000 frames on the full
JUNGFRAU 8M (measured with 1.0.0-rc.183), against about half a minute for the same merge made from nothing. The merged data travel to the
writer in the end message, as for rotation (`<file_prefix>.mtz`), and the run's step "Merge" carries the
final statistics.

With an uploaded model, the model step runs on every one of these merges, as `rugnux --mode scale --model`
places a model and `rugnux --mode refine` refines it: the model is placed by its rigid body where it fits the
data as given - its indexing ambiguity probed by R-free, and the merge put in the model's indexing - and by
molecular replacement where it does not (or is a prediction); the 2mFo-DFc and mFo-DFc maps are made, and the
placed model is refined, with the blobs of its difference map. Without a space group in the dataset settings
the frames are merged in the model's own, where the model's cell is the consensus cell of the run on the same
axes; otherwise the model is left out, with a warning in the live status saying why. The step on a provisional
merge runs on a thread of its own, on 8 CPU threads and the GPU, beside the analysis and the merge, which do not
wait for it: its result - the placed and the refined model, their maps, the scores - goes to the live status
(`model`, `/rugnux/model.cif`, `/rugnux/map.ccp4`) as soon as it is made, so the density can be looked at while
the collection goes on. A step still running when the next merge is made is cut (a refinement cut short keeps
the weight trials it finished), and each step starts from the placement of the one before: the merge is put in
the same indexing, and the model goes in where it was placed, with no null, indexing probe or search made again.
After the last frame the step on the merge of the collection runs on every thread, and the end message waits
for it until `deadline_s` after the last image; then it is cut as for rotation - the refinement first (cut
short, or left out where it has not started), and a molecular replacement that has not started. The end message
carries the merge in the model's indexing (`<file_prefix>.mtz`), the map coefficients, the placed and the
refined model, the refined maps and the blobs, written as for rotation; one that would not fit the pushers'
buffer goes without them. The GPU memory the analysis's indexers hold for the broker's life is counted against
the card when the model step decides what goes on it. `POST /cancel` cuts it
the same way, at any time (`cut` in `/rugnux/status`): the frames that came are still analysed and merged.

The frames wait in the image buffer compressed, and go on to the writer byte for byte, with their analysis. `efficiency` is the
images received over the images expected; a stream has no module packets, so per-image collection
efficiency, ADU histograms and pulse IDs are absent. The dark frames of the mask sequence stay outside this mode.

`GET /rugnux/status` reports such a run as three steps (pre-pass, GPU analysis, merge; with a model, the steps of
the model on the merge of the collection after them) and a `stills` block: the
pre-pass state and duration, the stated and decided beam centre and distance, the pixels masked, and the
images analysed and indexed with the analysis rate. The "Rugnux live" page of the web frontend shows the
same. `tools/jfjoch_stills_gpu_replay` replays a stored serial collection through the same analysis.

In the FPGA workflow (JUNGFRAU), a serial collection with rugnux live mode on is assembled on the host by
`FPGAImagePuller` and analysed by `JFJochReceiverRugnuxStills` exactly as a DECTRIS stream.
`tools/jfjoch_fpga_stills_test` measures this path on the cards with a stored dataset (see [Tools](TOOLS.md)).

## Setting up a local test for Jungfraujoch
For development, it is possible to set up a local installation of Jungfraujoch. 
This will work without FPGA installed in the computer and allows testing the Jungfraujoch software layer, including
ZeroMQ streaming and file writing. 

Without a `pcie` entry in the configuration, the broker runs on a mock of the FPGA card (`MockAcquisitionDevice`):
it behaves like the card towards the host - frames, completions, counters, start/stop/cancel, the internal frame
generator - but computes nothing. The images streamed and written are the ones uploaded as the internal generator's
images, unconverted; the card's spot finding, ROI and azimuthal results are zero in this mode (with rugnux live on,
the GPU analysis finds its own spots).

To run the test:

### Compile Jungfraujoch with frontend
```
mkdir build
cd build
cmake ..
make jfjoch_broker
make frontend
```
Alternatively, on a RHEL8 system, you can use the RPMs generated by the automated pipeline.
The `jfjoch` package alone is enough.
In this case - it is necessary to update `etc/broker_local.json` file with frontend path in `/usr/share/jfjoch/frontend`.

### Start service
Start broker (the HTTP port is optional; the default is 5232, listening on all interfaces):
```
cd build/broker
./jfjoch_broker ../../etc/broker_local.json 5232
```
The second argument is either a port, on which the broker listens on all interfaces, or `<address>:<port>`,
which listens on that address only - e.g. `127.0.0.1:5232` behind a TLS reverse proxy on the same host.

### Run tests
To run the test, a Python script is provided:
```
cd tests/test_data
python jfjoch_broker_test.py
```
The script will initialize Jungfraujoch, import test image and start data collection.

### Expected result
You can observe online data analysis by opening the following web page: [http://localhost:5232](http://localhost:5232).
Also, a dataset with images should be written in the `build/broker` directory.

