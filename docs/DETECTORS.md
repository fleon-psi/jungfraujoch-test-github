# Supported detectors

## PSI detectors
Jungfraujoch supports PSI JUNGFRAU and PSI EIGER detectors. Jungfraujoch controls the detector via `slsDetectorPackage`.
Two versions of it are included in every build, 8.0.2 and 9.2.0. The one to use is set for each detector with
`sls_detector_version` (8 or 9) in the `detector` section of the [broker configuration](JFJOCH_BROKER.md), and
must be the major version of the detector server running on the modules:

```json
"detector": [
  {
    "description": "JUNGFRAU 4M",
    "type": "JUNGFRAU",
    "sls_detector_version": 8
  }
]
```

**The default is 9.** A detector with server version 8 needs `"sls_detector_version": 8`, also if it worked
without this setting before: earlier releases used version 8 unless they came from the `slsdet9` repositories.
Without it the initialization ends with an error that names the module, its version and the value to set.
The version in use is shown in the detector status of the web interface.

See [PSI Detector group website](https://www.psi.ch/en/lxn/software-releases) for details.

## DECTRIS detectors

Jungfraujoch can be used with DECTRIS detectors, as a data analysis tool.
In this solution Jungfraujoch controls the Detector Control Unit (DCU) of the detector, and handles the output data stream of the DCU.
This mode, called "lite" mode, doesn't use FPGA boards, but mostly CPUs and GPUs for indexing.
The mode is currently experimental and intended for low data rates (100 Hz). 
