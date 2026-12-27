# Linux package repositories
For convenience, we provide package repositories for RHEL based and Ubuntu systems. Both hold the same programs,
built with CUDA 12: they use an NVIDIA GPU if there is one, and run on the CPU otherwise. What ends up inside
each package, and what it needs on the target machine, is described in [Release contents](RELEASE_CONTENTS.md).

The packages control detectors with [slsDetectorPackage](DETECTORS.md) 8.0.2 and 9.2.0; which of the two is set
for each detector in the broker configuration.

## RHEL based systems

One repository serves RHEL 8 and 9, and the distributions compatible with them. Its address says `el8` because the
packages are built on RHEL 8:

```bash
dnf config-manager --add-repo https://gitea.psi.ch/api/packages/mx/rpm/centos/el8/slsdet8-cuda12.repo
```
The repository `slsdet9-cuda12`, at the same address otherwise, holds the same packages. The repositories for `el9`
and those named `nocuda` get no new versions: replace them with the one above.

RPMs are signed by the Gitea package registry as they are uploaded. If your system cannot verify the
signature, set `gpgcheck=0` in the repository file or install with `--nogpgcheck`.

We provide the following packages in the repository:
* jfjoch — broker, web frontend, FPGA and detector command-line tools
* jfjoch-driver-dkms — PCIe kernel-module source, built by DKMS
* jfjoch-writer — HDF5 writer service
* jfjoch-viewer — desktop viewer and the XDS plugin
* Rugnux — [the processing program](RUGNUX.md), independent of the acquisition stack

Note that `rugnux` is named without the `jfjoch-` prefix, matching the program and the release
archive.

## Ubuntu based systems

One repository serves Ubuntu 22.04 and newer:
```
sudo curl https://gitea.psi.ch/api/packages/mx/debian/repository.key -o /etc/apt/keyrings/gitea-mx.asc
echo "deb [signed-by=/etc/apt/keyrings/gitea-mx.asc] https://gitea.psi.ch/api/packages/mx/debian ubuntu cuda12" | sudo tee /etc/apt/sources.list.d/gitea.list
sudo apt update
```
The repositories for `jammy` and `noble` get no new versions: the commands above replace their entry.

The same five packages as above are provided: `jfjoch`, `jfjoch-driver-dkms`, `jfjoch-writer`,
`jfjoch-viewer` and `rugnux`.

Ubuntu packages currently undergo only very limited testing.
