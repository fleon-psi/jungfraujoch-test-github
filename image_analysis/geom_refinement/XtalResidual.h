// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cmath>

#include <Eigen/Dense>

#include "gemmi/symmetry.hpp"

#include "../../common/JFJochException.h"
#include "../../common/JFJochMath.h"   // PI (M_PI is not standard, and MSVC does not define it)
#include "../../common/CrystalLattice.h"
#include "../../common/DetectorOrientation.h"

// Rodrigues rotation with everything that depends only on the angle-axis worked out once. This is
// ceres::AngleAxisRotatePoint term for term - so the rotated point is bit-identical to it - but that
// function derives theta and its sine and cosine from the angle-axis on every call, which is pure
// repetition when one rotation is applied to several points, as it is to the three lattice columns
// below. On a Jet those trigonometric evaluations are the expensive part of the rotation.
template<typename T>
struct AngleAxisRotator {
    explicit AngleAxisRotator(const T *const angle_axis)
        : aa{angle_axis[0], angle_axis[1], angle_axis[2]} {
        using std::cos;
        using std::fpclassify;
        using std::hypot;
        using std::sin;

        const T theta = hypot(aa[0], aa[1], aa[2]);
        at_zero = (fpclassify(theta) == FP_ZERO);
        if (at_zero)
            return;

        costheta = cos(theta);
        sintheta = sin(theta);
        const T theta_inverse = T(1.0) / theta;
        w[0] = aa[0] * theta_inverse;
        w[1] = aa[1] * theta_inverse;
        w[2] = aa[2] * theta_inverse;
    }

    // The point does not have to share the rotation's type. Where one side of the product is a
    // constant of the problem and the other carries the derivatives, the constant side stays a plain
    // double: multiplying a Jet by a double is the same arithmetic on the value and on every
    // derivative as multiplying it by a Jet whose derivatives are all zero, minus the zeros.
    template<typename P, typename R>
    void Rotate(const P pt[3], R result[3]) const {
        if (at_zero) {
            // At zero the rotation is I + hat(angle_axis); the Taylor form keeps the derivatives
            // meaningful where the angle-axis vanishes.
            const R w_cross_pt[3] = {aa[1] * pt[2] - aa[2] * pt[1],
                                     aa[2] * pt[0] - aa[0] * pt[2],
                                     aa[0] * pt[1] - aa[1] * pt[0]};
            result[0] = pt[0] + w_cross_pt[0];
            result[1] = pt[1] + w_cross_pt[1];
            result[2] = pt[2] + w_cross_pt[2];
            return;
        }

        const R w_cross_pt[3] = {w[1] * pt[2] - w[2] * pt[1],
                                 w[2] * pt[0] - w[0] * pt[2],
                                 w[0] * pt[1] - w[1] * pt[0]};
        const R tmp = (w[0] * pt[0] + w[1] * pt[1] + w[2] * pt[2]) * (T(1.0) - costheta);

        result[0] = pt[0] * costheta + w_cross_pt[0] * sintheta + w[0] * tmp;
        result[1] = pt[1] * costheta + w_cross_pt[1] * sintheta + w[1] * tmp;
        result[2] = pt[2] * costheta + w_cross_pt[2] * sintheta + w[2] * tmp;
    }

    const T aa[3];
    T w[3];
    T costheta, sintheta;
    bool at_zero;
};

// The cell that XtalResidual::ReciprocalBasis builds out of the parameter blocks p1 (lengths) and p2
// (angles, radians): the components a system does not read are filled in from its symmetry, so a caller
// holding a refined parameter set can turn it back into a cell or a lattice. The inverse of what that
// function reads, and kept beside it so the two conventions cannot drift apart.
inline void EffectiveCellFromParams(gemmi::CrystalSystem symmetry, const double p1[3], const double p2[3],
                                    double lengths[3], double angles_rad[3]) {
    const double right = PI / 2.0;
    lengths[0] = p1[0];
    lengths[1] = p1[1];
    lengths[2] = p1[2];
    angles_rad[0] = right; angles_rad[1] = right; angles_rad[2] = right;
    switch (symmetry) {
        case gemmi::CrystalSystem::Hexagonal:
            lengths[1] = p1[0];
            angles_rad[2] = 2.0 * PI / 3.0;
            break;
        case gemmi::CrystalSystem::Tetragonal:
            lengths[1] = p1[0];
            break;
        case gemmi::CrystalSystem::Cubic:
            lengths[1] = p1[0]; lengths[2] = p1[0];
            break;
        case gemmi::CrystalSystem::Monoclinic:
            angles_rad[1] = p2[0];
            break;
        case gemmi::CrystalSystem::Triclinic:
            angles_rad[0] = p2[0]; angles_rad[1] = p2[1]; angles_rad[2] = p2[2];
            break;
        default:   // orthorhombic
            break;
    }
}

// The scalar type is a template parameter throughout: a double, a ceres::Jet or a Dual (Dual.h). The
// mathematical functions are called unqualified, so each type's own overload is found by lookup.
//
// Detector -> reciprocal geometry residual, shared by the per-image XtalOptimizer (one lattice, one
// frame) and the offline GeometryRefiner (shared beam/distance/cell blocks, one orientation block per
// frame). Parameter blocks: beam(2), distance_mm(1), detector_rot(2 = rot1,rot2), rotation_axis(3),
// p0 = lattice orientation angle-axis(3), p1 = unit-cell lengths(3), p2 = unit-cell angles(3, rad).
// The residual is the difference between the observed reciprocal vector (from the detector position via
// the current beam/distance/tilt) and the predicted one (h*a* + k*b* + l*c* for the current cell +
// orientation), in Angstrom^-1. rot3 and the goniometer angle_rad are baked in as constants.
struct XtalResidual {
    // rot3 enters as its cosine and sine rather than as the angle: it is the same for every spot of a
    // frame, so the caller takes them once instead of two libm calls per residual built.
    XtalResidual(double x, double y,
                 double lambda,
                 double pixel_size,
                 double cos_rot3, double sin_rot3,
                 double angle_rad,
                 double exp_h, double exp_k,
                 double exp_l,
                 gemmi::CrystalSystem symmetry,
                 const DetectorOrientation &orientation = {})
        : obs_x(x), obs_y(y),
          inv_lambda(1.0/lambda),
          pixel_size(pixel_size),
          cos_rot3(cos_rot3),
          sin_rot3(sin_rot3),
          exp_h(exp_h),
          exp_k(exp_k),
          exp_l(exp_l),
          angle_rad(angle_rad),
          symmetry(symmetry) {
        if (std::fabs(lambda) < 1e-6)
            throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                "Lambda cannot be close to zero");

        const RotMatrix delta = orientation.Matrix();
        det_m00 = delta.Column(0).x;
        det_m01 = delta.Column(1).x;
        det_m10 = delta.Column(0).y;
        det_m11 = delta.Column(1).y;
    }

    // The observed reciprocal vector: the spot's detector position taken through the current beam,
    // distance and tilt and then back-rotated into the reference crystal frame. Split out of
    // operator() so that a caller holding some of those blocks fixed can hand them over as plain
    // doubles - C is the type of the blocks that are NOT refined, D that of the distance - and the
    // arithmetic that touches only those then stays out of the dual numbers. With C = D = T this is
    // the code operator() used to run inline, term for term.
    template<typename T, typename D, typename C>
    void ObservedRecip(const T *const beam, const D &distance_mm,
                       const C *const detector_rot, const C *const rotation_axis,
                       T *recip_obs) const {
        // PyFAI convention: poni_rot = Rz(-rot3) * Rx(-rot2) * Ry(+rot1).
        // detector_rot[0] = rot1, detector_rot[1] = rot2 are refined; rot3 is fixed
        // (e.g. from a PONI import) and baked in here as a constant so that a non-zero
        // rot3 is not silently dropped during refinement.
        using std::cos;
        using std::sin;
        const C rot1 = detector_rot[0];
        const C rot2 = detector_rot[1];

        // Ry(+rot1): rotation around Y-axis
        const C c1 = cos(rot1);
        const C s1 = sin(rot1);

        // Rx(-rot2): rotation around X-axis with inverted sign (PyFAI left-handed)
        const C c2 = cos(rot2);
        const C s2 = sin(rot2);

        // Apply the goniometer "back-to-start" rotation of this frame's angle.
        const C aa_back[3] = {
            C(angle_rad) * rotation_axis[0],
            C(angle_rad) * rotation_axis[1],
            C(angle_rad) * rotation_axis[2]
        };
        const AngleAxisRotator<C> rot_back(aa_back);

        ObservedRecipCore(beam, distance_mm, c1, s1, c2, s2, rot_back, recip_obs);
    }

    // The body of the above, with the detector angles' sines and cosines and the back-rotation handed
    // in rather than derived. Where the detector angles and the goniometer are held fixed - the reduced
    // residuals at the bottom of this file - they are constants of the frame, and deriving them inside
    // the residual is six trigonometric calls, a three-argument hypot and a division on every
    // evaluation of every block, all producing the same numbers every time.
    template<typename T, typename D, typename C, typename R>
    void ObservedRecipCore(const T *const beam, const D &distance_mm,
                           const C &c1, const C &s1, const C &c2, const C &s2,
                           const R &rot_back, T *recip_obs) const {
        // Rz(-rot3): rotation around Z (beam); constant, identity when rot3 == 0. Its sine and cosine
        // are handed to the constructor - they do not depend on any parameter, so recomputing them
        // per evaluation is two libm calls per residual for nothing.
        const double c3 = cos_rot3;
        const double s3 = sin_rot3;

        // Detector coordinates in mm, then the discrete image orientation, which turns the offset
        // from the PONI before the tilt acts on it. It cannot be folded into rot3: rot3 turns the
        // whole detector in the laboratory, this turns the image within the detector plane, and
        // Ry(rot1) and Rx(-rot2) sit between them. Identity unless a detector says otherwise.
        const T det_u = (T(obs_x) - beam[0]) * T(pixel_size);
        const T det_v = (T(obs_y) - beam[1]) * T(pixel_size);
        const T det_x = det_m00 * det_u + det_m01 * det_v;
        const T det_y = det_m10 * det_u + det_m11 * det_v;
        const D &det_z = distance_mm;

        // Apply Ry(rot1) first: rotate around Y
        const T t1_x = c1 * det_x + s1 * det_z;
        const T t1_y = det_y;
        const T t1_z = -s1 * det_x + c1 * det_z;

        // Then apply Rx(-rot2): rotate around X
        const T t2_x = t1_x;
        const T t2_y = c2 * t1_y + s2 * t1_z;
        const T t2_z = -s2 * t1_y + c2 * t1_z;

        // Then apply Rz(-rot3): rotate around Z (beam)
        const T x = c3 * t2_x + s3 * t2_y;
        const T y = -s3 * t2_x + c3 * t2_y;
        const T z = t2_z;

        // convert to recip space
        using std::sqrt;
        const T lab_norm = sqrt(x * x + y * y + z * z);
        const T inv_norm = T(1) / lab_norm;

        T recip_raw[3];
        recip_raw[0] = x * inv_norm * T(inv_lambda);
        recip_raw[1] = y * inv_norm * T(inv_lambda);
        recip_raw[2] = (z * inv_norm - T(1.0)) * T(inv_lambda);

        // The goniometer "back-to-start" rotation brings the observed reciprocal vector from the image
        // orientation into the reference crystal frame.
        rot_back.Rotate(recip_raw, recip_obs);
    }

    // The predicted reciprocal vector h a* + k b* + l c* in the UNROTATED crystal frame, i.e. what is
    // left of the prediction once the orientation is taken out of it. It depends on the cell alone, so
    // a caller that holds the cell fixed evaluates this once in double and never again.
    template<typename C>
    void PredictedRecipUnrot(const C *const p1, const C *const p2, C *recip_unrot_out) const {
        Eigen::Matrix<C, 3, 1> bxc, cxa, axb;
        C invV;
        ReciprocalBasis(p1, p2, symmetry, bxc, cxa, axb, invV);
        CombineRecipUnrot(bxc, cxa, axb, invV, recip_unrot_out);
    }

    // The reciprocal basis of the unrotated cell - the three cross products of the direct columns and
    // 1/V. It depends on the cell alone, not on the reflection, so a caller that holds the cell fixed
    // builds it once for the frame rather than once per spot.
    template<typename C>
    static void ReciprocalBasis(const C *const p1, const C *const p2, gemmi::CrystalSystem symmetry,
                                Eigen::Matrix<C, 3, 1> &bxc, Eigen::Matrix<C, 3, 1> &cxa,
                                Eigen::Matrix<C, 3, 1> &axb, C &invV) {
        using std::cos;
        using std::sin;
        using std::sqrt;
        // Build unit cell lengths and B (convention: columns are a, b, c prior to global rotation)
        Eigen::Matrix<C, 3, 1> e_uc_len = Eigen::Matrix<C, 3, 1>::Zero();
        Eigen::Matrix<C, 3, 3> B = Eigen::Matrix<C, 3, 3>::Identity();

        if (symmetry == gemmi::CrystalSystem::Hexagonal) {
            e_uc_len << p1[0], p1[0], p1[2];
            B(0, 1) = C(-0.5); // cos(120)
            B(1, 1) = C(sqrt(3.0) / 2.0); // sin(120)
        } else if (symmetry == gemmi::CrystalSystem::Orthorhombic) {
            e_uc_len << p1[0], p1[1], p1[2];
        } else if (symmetry == gemmi::CrystalSystem::Tetragonal) {
            e_uc_len << p1[0], p1[0], p1[2];
        } else if (symmetry == gemmi::CrystalSystem::Cubic) {
            e_uc_len << p1[0], p1[0], p1[0];
        } else if (symmetry == gemmi::CrystalSystem::Monoclinic) {
            // Unique axis b: alpha = gamma = 90°, beta free (angle between a and c)
            e_uc_len << p1[0], p1[1], p1[2];
            B(0, 2) = cos(p2[0]);
            B(2, 2) = sin(p2[0]);
        } else {
            // Triclinic: p1 = (a,b,c), p2 = (alpha, beta, gamma) in radians
            const C ca = cos(p2[0]);
            const C cb = cos(p2[1]);
            const C cg = cos(p2[2]);
            const C sg = sin(p2[2]);

            e_uc_len << p1[0], p1[1], p1[2];

            B(0, 0) = C(1);
            B(1, 0) = C(0);
            B(2, 0) = C(0);
            B(0, 1) = cg;
            B(1, 1) = sg;
            B(2, 1) = C(0);

            // c vector components:
            const C cx = cb;
            const C cy = (ca - cb * cg) / sg;
            const C v = C(1) - cx * cx - cy * cy;
            const C cz = (v >= C(0)) ? sqrt(v) : C(0);

            B(0, 2) = cx;
            B(1, 2) = cy;
            B(2, 2) = cz;
        }

        // Build the unrotated direct lattice columns: (B * D). The caller turns the reciprocal vector
        // they give by the orientation afterwards, which avoids AngleAxisToRotationMatrix and the
        // matrix multiplications - see the note on the cross products below.
        const C L0 = e_uc_len[0];
        const C L1 = e_uc_len[1];
        const C L2 = e_uc_len[2];

        C col0_unrot[3] = {B(0, 0) * L0, B(1, 0) * L0, B(2, 0) * L0};
        C col1_unrot[3] = {B(0, 1) * L1, B(1, 1) * L1, B(2, 1) * L1};
        C col2_unrot[3] = {B(0, 2) * L2, B(1, 2) * L2, B(2, 2) * L2};

        // Build the reciprocal vector in the UNROTATED frame and turn it once at the end, rather than
        // rotating all three direct columns first. A rotation commutes with the cross product and leaves
        // the triple product alone - (Rb)x(Rc) = R(bxc), and (Ra).(R(bxc)) = a.(bxc) - so the reciprocal
        // basis of the rotated cell is the rotation of the unrotated one, and h a* + k b* + l c* is the
        // rotation of the same combination built from the unrotated columns. Three rotations become one,
        // and the cross products now run on columns that are mostly zero for every system but triclinic.
        const Eigen::Matrix<C, 3, 1> a_unrot(col0_unrot[0], col0_unrot[1], col0_unrot[2]);
        const Eigen::Matrix<C, 3, 1> b_unrot(col1_unrot[0], col1_unrot[1], col1_unrot[2]);
        const Eigen::Matrix<C, 3, 1> c_unrot(col2_unrot[0], col2_unrot[1], col2_unrot[2]);

        bxc = b_unrot.cross(c_unrot);
        cxa = c_unrot.cross(a_unrot);
        axb = a_unrot.cross(b_unrot);

        // The clamp on cz above puts c in the a-b plane when the refined angles stop describing a
        // real cell, and the triple product is then zero: 1/V is infinite and every residual built
        // from it is NaN, which Ceres reports as a failed evaluation after dumping the block to
        // stderr. Hold the volume at the same fraction of |a||b||c| that the candidate filter calls
        // coplanar, so the step stays finite and the solver can walk back out of it.
        const C V = a_unrot.dot(bxc);
        const C V_min = C(MIN_BASIS_VOLUME_FRACTION) * L0 * L1 * L2;
        invV = C(1) / ((V > V_min) ? V : V_min);
    }

    // h a* + k b* + l c* in the unrotated frame, from a basis ReciprocalBasis has already built.
    template<typename C>
    void CombineRecipUnrot(const Eigen::Matrix<C, 3, 1> &bxc, const Eigen::Matrix<C, 3, 1> &cxa,
                           const Eigen::Matrix<C, 3, 1> &axb, const C &invV,
                           C *recip_unrot_out) const {
        const C h = C(exp_h);
        const C k = C(exp_k);
        const C l = C(exp_l);

        const Eigen::Matrix<C, 3, 1> recip_unrot = (bxc * h + cxa * k + axb * l) * invV;

        recip_unrot_out[0] = recip_unrot[0];
        recip_unrot_out[1] = recip_unrot[1];
        recip_unrot_out[2] = recip_unrot[2];
    }

    template<typename T>
    bool operator()(const T *const beam,
                    const T *const distance_mm,
                    const T *const detector_rot,
                    const T *const rotation_axis,
                    const T *const p0,
                    const T *const p1,
                    const T *const p2,
                    T *residual) const {
        T recip_obs[3];
        ObservedRecip(beam, distance_mm[0], detector_rot, rotation_axis, recip_obs);

        T recip_unrot[3];
        PredictedRecipUnrot(p1, p2, recip_unrot);

        T e_pred_recip[3];
        const AngleAxisRotator<T> rot_p0(p0);
        rot_p0.Rotate(recip_unrot, e_pred_recip);

        residual[0] = recip_obs[0] - e_pred_recip[0];
        residual[1] = recip_obs[1] - e_pred_recip[1];
        residual[2] = recip_obs[2] - e_pred_recip[2];

        return true;
    }

    const double obs_x, obs_y;
    const double inv_lambda;
    const double pixel_size;
    const double cos_rot3, sin_rot3;
    // The discrete image orientation's action on (u, v). Identity by default.
    double det_m00, det_m01, det_m10, det_m11;
    const double exp_h;
    const double exp_k;
    const double exp_l;
    const double angle_rad;
    gemmi::CrystalSystem symmetry;
};

// Everything the reduced residuals below need that is the same for every spot of a frame: the sines and
// cosines of the fixed detector angles, the goniometer back-rotation of the frame's angle, and the
// reciprocal basis of the fixed cell. They are constants of the whole problem there - one frame per
// image, one cell - and deriving them inside each residual costs six trigonometric calls, a hypot and a
// division per evaluation for numbers that never change. Built by the caller, which has to keep it alive
// as long as the residuals that point at it.
struct XtalFrameConstants {
    XtalFrameConstants(const double *detector_rot, const double *rotation_axis, double angle_rad,
                       const double *uc_len, const double *uc_angle, gemmi::CrystalSystem symmetry)
        : c1(cos(detector_rot[0])), s1(sin(detector_rot[0])),
          c2(cos(detector_rot[1])), s2(sin(detector_rot[1])),
          rot_back(BackRotator(angle_rad, rotation_axis)) {
        XtalResidual::ReciprocalBasis(uc_len, uc_angle, symmetry, bxc, cxa, axb, invV);
    }

    static AngleAxisRotator<double> BackRotator(double angle_rad, const double *rotation_axis) {
        const double aa_back[3] = {angle_rad * rotation_axis[0],
                                   angle_rad * rotation_axis[1],
                                   angle_rad * rotation_axis[2]};
        return AngleAxisRotator<double>(aa_back);
    }

    const double c1, s1, c2, s2;
    const AngleAxisRotator<double> rot_back;
    Eigen::Matrix<double, 3, 1> bxc, cxa, axb;
    double invV;
};

// Same residual with the detector angles, the rotation axis and the whole crystal - orientation, cell
// lengths, cell angles - baked in as constants, so that only beam(2) and distance(1) remain parameter
// blocks. That is the rotation post-refinement's detector step, which deliberately holds the crystal at
// the value its cell/axis step settled on: the seven-block form differentiates 17 parameters in order to
// use 3, this one runs on Jet<double, 3>. It calls the same two halves of XtalResidual with the very
// same values, so the residual and the beam/distance columns of its Jacobian are unchanged - and since
// the whole crystal is a constant here, the predicted side of the residual is worked out once in the
// constructor and never enters a dual number at all.
struct XtalResidualBeamDistance {
    XtalResidualBeamDistance(const XtalResidual &residual,
                             const XtalFrameConstants &fc,
                             const double *orientation)
        : residual(residual), fc(&fc) {
        double recip_unrot[3];
        this->residual.CombineRecipUnrot(fc.bxc, fc.cxa, fc.axb, fc.invV, recip_unrot);
        const AngleAxisRotator<double> rot_p0(orientation);
        rot_p0.Rotate(recip_unrot, e_pred_recip);
    }

    template<typename T>
    bool operator()(const T *const beam, const T *const distance, T *residual_out) const {
        T recip_obs[3];
        residual.ObservedRecipCore(beam, distance[0], fc->c1, fc->s1, fc->c2, fc->s2, fc->rot_back,
                                   recip_obs);
        residual_out[0] = recip_obs[0] - e_pred_recip[0];
        residual_out[1] = recip_obs[1] - e_pred_recip[1];
        residual_out[2] = recip_obs[2] - e_pred_recip[2];
        return true;
    }

    const XtalResidual residual;
    const XtalFrameConstants *fc;
    // The crystal is held whole here, so the predicted reciprocal vector is a constant of the
    // residual - cell, orientation and all - and is worked out once, in the constructor.
    double e_pred_recip[3];
};

// Same residual with only the detector distance baked in, leaving the other six blocks free: 16
// declared parameters instead of 17. Nothing in rugnux refines the distance from a single crystal - the
// rotation post-refinement fits it globally, with the cell held fixed so the two are no longer
// degenerate - so the block was only ever declared in order to be frozen. Dropping it is worth more
// than one parameter in seventeen suggests: Jet<double, N> keeps its derivatives in an Eigen vector, and
// 17 doubles is one lane past the four-wide boundary, so it costs five packet operations and cannot be
// over-aligned where 16 costs four and can. The distance is passed through as a plain double, so the
// residual and every remaining Jacobian column are the same.
struct XtalResidualFixedDistance {
    XtalResidualFixedDistance(const XtalResidual &residual, double distance_mm)
        : residual(residual), distance_mm(distance_mm) {
    }

    template<typename T>
    bool operator()(const T *const beam, const T *const detector_rot, const T *const rotation_axis,
                    const T *const p0, const T *const p1, const T *const p2, T *residual_out) const {
        T recip_obs[3];
        residual.ObservedRecip(beam, distance_mm, detector_rot, rotation_axis, recip_obs);

        T recip_unrot[3];
        residual.PredictedRecipUnrot(p1, p2, recip_unrot);

        T e_pred_recip[3];
        const AngleAxisRotator<T> rot_p0(p0);
        rot_p0.Rotate(recip_unrot, e_pred_recip);

        residual_out[0] = recip_obs[0] - e_pred_recip[0];
        residual_out[1] = recip_obs[1] - e_pred_recip[1];
        residual_out[2] = recip_obs[2] - e_pred_recip[2];
        return true;
    }

    const XtalResidual residual;
    const double distance_mm;
};

// Same residual with distance, detector angles, rotation axis and unit cell baked in as constants, so
// that only beam(2) and orientation(3) remain parameter blocks. Ceres sizes its autodiff dual numbers
// from the DECLARED blocks, not from which of them the caller then holds constant, so the seven-block
// form above differentiates 17 parameters even when 5 are free; this one runs on Jet<double, 5>. It
// calls the same two halves of XtalResidual with the very same values, so the residual and the
// beam/orientation columns of its Jacobian are unchanged - and the cell half, which no free parameter
// touches, is worked out once in the constructor rather than on every dual number.
struct XtalResidualBeamOrientation {
    XtalResidualBeamOrientation(const XtalResidual &residual,
                                double distance_mm,
                                const XtalFrameConstants &fc)
        : residual(residual),
          distance_mm(distance_mm),
          fc(&fc) {
        this->residual.CombineRecipUnrot(fc.bxc, fc.cxa, fc.axb, fc.invV, recip_unrot);
    }

    template<typename T>
    bool operator()(const T *const beam, const T *const p0, T *residual_out) const {
        T recip_obs[3];
        residual.ObservedRecipCore(beam, distance_mm, fc->c1, fc->s1, fc->c2, fc->s2, fc->rot_back,
                                   recip_obs);

        T e_pred_recip[3];
        const AngleAxisRotator<T> rot_p0(p0);
        rot_p0.Rotate(recip_unrot, e_pred_recip);

        residual_out[0] = recip_obs[0] - e_pred_recip[0];
        residual_out[1] = recip_obs[1] - e_pred_recip[1];
        residual_out[2] = recip_obs[2] - e_pred_recip[2];
        return true;
    }

    const XtalResidual residual;
    const double distance_mm;
    const XtalFrameConstants *fc;
    // The cell is held fixed here, so h a* + k b* + l c* in the unrotated frame is a constant of the
    // residual, worked out once here from the frame's reciprocal basis rather than on every dual
    // number.
    double recip_unrot[3];
};
