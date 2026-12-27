# Jungfraujoch: data acquisition

Jungfraujoch is the data-acquisition and real-time analysis system for the PSI **JUNGFRAU** and
**EIGER** detectors, and, through their detector control unit, for DECTRIS detectors. It takes
the detector's frames at the full frame rate, builds and analyses the images on the fly, and
streams them out for writing, with a web interface and a REST API for the beamline. It is the streaming half of the software; [Rugnux](RUGNUX.md) is the
processing half, which takes the data from the images to merged reflections and, given a model, to a
placed and refined structure (see [Naming](NAMING.md)).

## What runs where

| Program | Role |
| --- | --- |
| [`jfjoch_broker`](JFJOCH_BROKER.md) | The central service: configures the detector and the FPGA cards, builds images from their output, runs the real-time analysis (masking, summation, spot finding, azimuthal and ROI integration, indexing on the GPU, compression), streams the images over ZeroMQ or TCP, and serves the HTTP/REST interface and the [web frontend](WEB_FRONTEND.md). |
| [`jfjoch_writer`](JFJOCH_WRITER.md) | Receives the image stream and writes NeXus/NXmx HDF5 files; usually on a separate machine with the file system. |
| [FPGA smartNIC](FPGA.md) | AMD Alveo U55C cards with the Jungfraujoch firmware, one per few JUNGFRAU modules; they receive the detector's UDP stream and run the first stages of the analysis in hardware. The DECTRIS path has no FPGA: the stream from the detector control unit goes through the same analysis on the CPU and GPU. |
| [Web frontend](WEB_FRONTEND.md) | The browser interface served by the broker: detector state, live preview, plots of the on-line quality metrics, and the controls, including [Rugnux live mode](JFJOCH_BROKER.md#rugnux-live-mode), which processes a rotation sweep while it is being collected. |
| [Python client](PYTHON_CLIENT.md) | `pip install jfjoch-client`: the REST API as a generated Python package, for beamline control software; `jfjoch-client-async` is the same client for asyncio. |
| [Viewer](JFJOCH_VIEWER.md) | Optional: the desktop viewer follows a live collection from the broker over HTTP. |

The detectors, firmware and `slsDetectorPackage` versions the system is built against are in
[Supported detectors](DETECTORS.md); the server, FPGA, GPU and switch it needs are in
[Hardware requirements](HARDWARE.md).

## Installing

Jungfraujoch runs on Linux servers: RHEL / Rocky 8 and 9 are the supported platforms, Ubuntu
22.04 / 24.04 experimental ([Software requirements](SOFTWARE.md)).

- **Packages.** The [package repositories](REPOSITORIES.md) carry `jfjoch` (broker, frontend,
  FPGA and detector tools), `jfjoch-driver-dkms` (the PCIe kernel module), `jfjoch-writer` and
  `jfjoch-viewer`, in CUDA and non-CUDA variants and per `slsDetectorPackage` version. The writer's
  `.rpm` / `.deb` are also attached to every
  [release](https://gitea.psi.ch/mx/jungfraujoch/releases), for a file-writing machine without
  the rest.
- **FPGA firmware.** The `.mcs` images are attached to every release; the card is flashed once
  with `xbflash.qspi` and keeps its image across software upgrades.
- **From source.** `cmake` and `make` from the repository, with every dependency fetched during
  the first configure; the frontend is built separately with `make frontend`.

[Deployment](DEPLOYMENT.md) is the step-by-step guide: packages or source, flashing the cards,
the kernel driver, the network switch, the broker's configuration file and running the services.
[Release contents](RELEASE_CONTENTS.md) says what each package contains and what it needs on the
machine.

## Reading the output

The broker streams images as CBOR messages compatible with the DECTRIS Stream2 protocol
([Data streams](IMAGE_STREAM.md), [CBOR messages](CBOR.md)); the writer turns them into NXmx HDF5
([HDF5 / NeXus data format](HDF5.md)). Which downstream programs read which of the three HDF5
layouts, and the XDS plugin, are in [Integration with MX software](SOFTWARE_INTEGRATION.md). The
command-line tools shipped beside the services are listed in [Tools](TOOLS.md).

## How to cite

The primary citation for Jungfraujoch is F. Leonarski et al., "Jungfraujoch: hardware-accelerated
data-acquisition system for kilohertz pixel-array X-ray detectors" (2023), J. Synchrotron Rad. 30,
227-234 [doi:10.1107/S1600577522010268](https://doi.org/10.1107/S1600577522010268). For real-time
serial crystallography and live indexing feedback cite also J. Duan et al., "Jungfraujoch:
38 GB s⁻¹ real-time serial crystallography – data acquisition and live indexing feedback" (2026),
J. Appl. Cryst. 59, 1668-1677 [doi:10.1107/S1600576726008083](https://doi.org/10.1107/S1600576726008083).
The files `jfjoch_writer` writes from Rugnux live mode name both Jungfraujoch and Rugnux; cite the
[Rugnux paper](PUBLICATIONS.md#rugnux) too when you use them. All papers are on the
[Publications](PUBLICATIONS.md) page.
