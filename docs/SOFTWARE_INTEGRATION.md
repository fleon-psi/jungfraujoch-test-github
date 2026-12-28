# Integration with MX data processing software

Jungfraujoch writes NXmx HDF5 in three layouts (see [HDF5 / NeXus data format](HDF5.md)), and not
every downstream program reads all three. **`NXmxVDS` is the default and the one to use unless a
program specifically needs another.**

| | `NXmxLegacy` | `NXmxVDS` (default) | `NXmxIntegrated` |
|---|---|---|---|
| Jungfraujoch XDS plugin | yes | yes | yes |
| Durin (PSI or Global Phasing build) | yes | yes | yes |
| Durin (Diamond, original) | yes | known bugs | known bugs |
| Neggia | yes | **no** — no virtual-dataset support | not tested |
| DIALS / xia2 | **only one data file** | yes | yes |
| CrystFEL | yes | yes | yes |

`NXmxLegacy` joins the data files to the master with external links, which is what DECTRIS's
filewriter-1 format did. Use it only for a program that needs it, and then keep the whole run in a
single data file — see the DIALS section below.

## XDS

XDS reads HDF5 through a plugin, named in `XDS.INP`:

```
LIB=/opt/xds/durin-plugin.so
```

**We recommend the Durin plugin**, from either of two sources:

* the PSI build — [gitea.psi.ch/mx/durin/releases](https://gitea.psi.ch/mx/durin/releases);
* the Global Phasing fork by Clemens Vonrhein, distributed with autoPROC —
  [github.com/CV-GPhL/durin](https://github.com/CV-GPhL/durin).

Prefer either over the original Durin from Diamond Light Source, which has known bugs with
non-DECTRIS files (virtual datasets and the single-file layout). Durin is the only third-party plugin
that reads **signed** Jungfraujoch images correctly. Be aware that it does not act on every mask bit
— in particular not on the user mask, the beam-stop shadow or module edges (see
[Which pixels are masked](#which-pixels-are-masked)); where those matter, exclude the regions in
`XDS.INP` (`UNTRUSTED_RECTANGLE=` and friends).

The other options:

* **Jungfraujoch XDS plugin** — released for Linux (x86_64, built on RHEL 8) as
  `jfjoch_xds_plugin-<version>-linux-x86_64.tgz` on the Gitea release page, and also shipped inside
  the [`jfjoch_viewer`](JFJOCH_VIEWER.md) RPM/APT packages. Extract the archive into a directory of
  its own; it holds the library (`lib/libjfjoch_xds_plugin.so.<version>`) and its license notices
  (`share/doc/`). It acts on every mask bit Jungfraujoch writes.
* **Neggia** — [github.com/dectris/neggia](https://github.com/dectris/neggia/). No virtual-dataset
  support, so it cannot read the default layout. **It also mis-reads signed 16-bit images**: it
  dispatches on the pixel size in bytes and always casts to an unsigned type, so a count of `-2`
  reaches XDS as `65534` and the `-32768` error marker as `32768`. Signed 32-bit degrades safely.
  Since JUNGFRAU in photon-counting conversion writes signed images by default, this affects the
  ordinary PSI case — do not use Neggia for it.

### `OVERLOAD` must be set by hand

No XDS plugin — ours, Durin or Neggia — reads `saturation_value` from the file. XDS therefore takes
its overload from `OVERLOAD=` in `XDS.INP`, and you must set it to the master file's
`/entry/instrument/detector/saturation_value`. XDS treats it inclusively: a pixel is overloaded when
it *exceeds* `OVERLOAD`.

### Signed images

`MINIMUM_VALID_PIXEL_VALUE=` may not be negative in current XDS, so a genuinely negative photon
count — the reason signed output exists — cannot be declared valid. xia2 clamps the value to 0.
There is no header field that changes this: if XDS is the target, consider collecting unsigned.

### Which pixels are masked

The plugins do not all act on the same mask bits, so XDS and DIALS do not mask the same pixels.
Measured with the Durin and Neggia builds Jungfraujoch is tested against:

| mask bit | meaning | jfjoch plugin | Durin | Neggia | DIALS |
|---|---|---|---|---|---|
| 0 | module gap | yes | yes | yes | yes |
| 1–4 | error, noisy | yes | yes | yes | yes |
| 8, 9, 10, 11 | user mask, beam stop, defective, inactive | yes | **no** | **no** | yes |
| 30 | module edge | yes | **no** | **no** | yes |
| 31 | chip edge | yes | yes | **no** | yes |

DIALS masks a pixel whenever *any* `pixel_mask` bit is set. Bits 30 and 31 mark pixels that are not
defective but do not measure like the rest: a module-edge pixel is larger and reads high, and a
chip-edge pixel is split from a larger one and at low counts reads low. On a JUNGFRAU with the default
edge masking they are of order 2% of the detector, so a dataset processed through Neggia or Durin
will not have used the same pixels as one processed through the Jungfraujoch plugin or DIALS.

A saturated pixel is passed to XDS with its value by all three plugins, so XDS flags it against
`OVERLOAD`; only the error marker becomes an untrusted (negative) pixel.

### Compression and Durin

Durin reads images compressed with bitshuffle/LZ4 (the default) or not compressed. **It cannot read
bitshuffle/Zstandard**: from `NXmxLegacy` it returns noise without reporting an error, or crashes. Set
`compression` to `bslz4` for data to be processed with it. The Jungfraujoch XDS plugin reads both. In the
`NXmxVDS` and `NXmxIntegrated` layouts Durin needs the bitshuffle HDF5 filter, compiled in
(`make use_BITSHUFFLE=yes`) or found through `HDF5_PLUGIN_PATH`; `NXmxLegacy` needs neither.

### Lost images in `NXmxLegacy`

For an image that never reached the writer both plugins return an error; XDS reports that it cannot read
the image and goes on, and every other frame keeps its number. This needs files written by Jungfraujoch
1.1.0 or later. Earlier versions ended a data file at the last image that arrived, and a plugin that counts
frames through the lengths of the data files, as both do, takes every later frame of such a run for an
earlier one, at the wrong angle.

If every image of a data file was lost, that file does not exist and the link to it in the master leads
nowhere. No frame is taken for another, but the run is not read in full:

* **Durin** cannot read the run at all: XDS crashes when it opens the run (Durin of February 2026).
* The **Jungfraujoch plugin** gives the frames before the missing file and returns an error for all frames
  after it. If the first data file is missing, it does not open the run.

`NXmxVDS` is not affected: the lost images, a whole data file of them included, are masked, and all others
are read.

### How this is tested

`tests/e2e/durin/run.sh <build dir>` writes files of known content with the Jungfraujoch writer, reads them
through Durin (the Global Phasing fork, at a fixed commit) and the Jungfraujoch plugin as XDS would, and
compares the header and every pixel of every frame: all pixel types, compressions and layouts, several data
files, masked and saturated pixels. XDS is not needed. Build the targets `jfjoch_plugin_test_files` and
`jfjoch_xds_plugin` first.

## DIALS

Tested regularly against DIALS (currently 3.27.0), including the `xia2.ssx` pipeline for serial
crystallography.

* Use `NXmxVDS` or `NXmxIntegrated`. With `NXmxLegacy`, DIALS reads only the **first** data file and
  reports a correspondingly short image count, without an error; if a goniometer is present it then
  fails on the frames past the first file. A legacy run that fits in one data file is read
  correctly — set `images_per_file` to cover the whole run.
* Unsigned 32-bit images require `bit_depth_readout`, which Jungfraujoch writes. For signed images
  the field is deliberately omitted: DIALS remaps the top two codes of `2^bit_depth_readout`, and on
  signed data those land inside the trusted range.
* `trusted_range` is inclusive at both ends, and is taken from `underload_value` and
  `saturation_value`.

## pyFAI

`rugnux --mode calibration` writes a `.poni` file describing the detector geometry — see
[Detector geometry](DETECTOR_GEOMETRY.md) and [Rugnux](RUGNUX.md).

* It declares `orientation`, so it needs **pyFAI 2024.01 or newer**. An older pyFAI ignores the key
  and places the beam centre wrongly along the slow axis.
* A `.poni` file carries geometry only. pyFAI does **not** learn the saturation value, the error
  marker or the pixel mask from it, and will happily integrate a masked pixel at `UINTx_MAX` as a
  count. Pass the marker and the mask at integration time:

  ```python
  ai = pyFAI.load("calibration.poni")
  res = ai.integrate1d(image, 1000, dummy=65535, delta_dummy=0.5, mask=pixel_mask != 0)
  ```

  with `dummy` set to the master file's `/entry/instrument/detector/error_value` for the stored pixel
  type, and `pixel_mask` read from `/entry/instrument/detector/pixel_mask`.

## CrystFEL

Jungfraujoch files are compatible with CrystFEL. `max_adu` is inclusive — a pixel is bad when it
exceeds the value — so set it from `saturation_value`.
