// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <QWidget>
#include <QLabel>
#include "../../reader/JFJochReader.h"

class JFJochViewerImageStatistics : public QWidget {
    Q_OBJECT

    QLabel *source_name;
    QLabel *sample_name;
    QLabel *dataset_name;
    QLabel *collection_time;
    QLabel *detector_name;
    QLabel *detector_distance;
    QLabel *beam_center;
    QLabel *wavelength;
    QLabel *exposure_time;
    QLabel *rotation_angle_label;
    QLabel *rotation_angle;
    QLabel *smargon_label;
    QLabel *smargon_angles;
    QLabel *spots;
    QLabel *valid_values;
    QLabel *indexed;
    QLabel *multiple_lattices;
    QLabel *bkg_estimate;
    QLabel *res_estimate;
    QLabel *masked_pixels;

    QLabel *profile_radius_label;
    QLabel *profile_radius;
public:
    JFJochViewerImageStatistics(QWidget *parent);

public slots:
    void loadImage(std::shared_ptr<const JFJochReaderImage> image);
};



