//! Finite end guards for the complete two-ring intersection path.
use vcad_kernel_geom::{CylinderSurface, DrillFrame};
use vcad_kernel_math::{Point3, Vec3};

#[test]
fn finite_ends_exclude_contact_and_accept_clearance() {
    // Independent section maxima at 30 degrees and offset 2.5.
    let dz = 4.290485398952377;
    let dt = 6.163658128758524;
    for scale in [0.001, 0.25, 1., 4., 1000.] {
        let z = Vec3::new(1., -2., 3.).normalize();
        let x = z.cross(Vec3::y()).normalize();
        let y = z.cross(x);
        let center = Point3::new(11., 29., -7.);
        let stock = CylinderSurface::with_axis(center - z * (8. * scale), z, 5. * scale);
        for sign in [-1., 1.] {
            for tilt in [-0.5_f64, 0.5] {
                let d = x * (1. - tilt * tilt).sqrt() + z * tilt;
                let tool = CylinderSurface::with_axis(
                    center + y * (sign * 2.5 * scale) - d * (7. * scale),
                    d,
                    1.5 * scale,
                );
                let frame = DrillFrame::new(&stock, &tool).unwrap();
                for (margin, pass) in [(-1e-5, false), (0., false), (1e-10, false), (1e-6, true)] {
                    let ends = [
                        8. - dz - margin,
                        8. + dz + margin,
                        7. - dt - margin,
                        7. + dt + margin,
                    ];
                    for i in 0..4 {
                        let mut range = [0., 16., 0., 17.];
                        range[i] = ends[i];
                        let [l, h, a, b] = range.map(|v| v * scale);
                        assert_eq!(
                            frame.spans([l, h], [a, b]),
                            pass,
                            "end {i} at {margin} × {scale}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn perpendicular_support_and_uncertain_ranges() {
    let stock = CylinderSurface::with_axis(Point3::origin(), Vec3::z(), 5.);
    for y in [0., 1., 2.5, -3.49] {
        let tool = CylinderSurface::with_axis(Point3::new(0., y, 0.), Vec3::x(), 1.5);
        let frame = DrillFrame::new(&stock, &tool).unwrap();
        // At a perpendicular cut the longest chord is the one
        // nearest y=0 within the lateral interval of the tool.
        let reach = (25. - (y.abs() - 1.5).max(0.).powi(2)).sqrt();
        assert!(frame.spans([-2., 2.], [-6., reach + 1e-6]));
        assert!(!frame.spans([-2., 2.], [-6., reach + 1e-10]));
        assert!(!frame.spans([-2., 2.], [-reach, 6.]));
        assert!(!frame.spans([-2., 1.5], [-6., 6.]));
        assert!(!frame.spans([1., -1.], [-6., 6.]));
        assert!(!frame.spans([f64::NAN, 2.], [-6., 6.]));
    }
}
