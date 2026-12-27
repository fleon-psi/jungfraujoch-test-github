# SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only

ADD_LIBRARY(JFJochLatticeSearch STATIC LatticeSearch.cpp LatticeSearch.h LePageLattice.cpp LePageLattice.h)
TARGET_LINK_LIBRARIES(JFJochLatticeSearch Eigen3::Eigen JFJochCommon)
