# SPDX-FileCopyrightText: 2023 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: CERN-OHL-S-2.0

# The HLS kernels (hls/) and the RTL (hdl/) are kept as reference only: the firmware is not built from this tree
ADD_SUBDIRECTORY(pcie_driver)
ADD_SUBDIRECTORY(host_library)
