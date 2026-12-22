package org.jlab.rec.ahdc.KalmanFilter;

import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.RealVector;
import org.jlab.geom.prim.Line3D;
import org.jlab.geom.prim.Point3D;

/**
 * Linear 3D Cartesian vertex/beamline measurement on the 6D AHDC Kalman state
 * {@code (x, y, z, px, py, pz)} in {@code (mm, MeV/c)}.
 *
 * <p>Uses constant linear measurement projection {@code H = [I_3  0_3]} and a
 * full symmetric positive-definite 3x3 covariance matrix {@code R_xyz} (mm^2),
 * eliminating the {@code r -> 0} polar singularity and numerical Jacobian noise
 * of {@link RadialKFHit} for beamline constraints.
 */
public class VertexKFHit implements KFHit {

	/** Positive-definite diagonal variance floor in mm^2 ((0.01 mm)^2). */
	public static final double MIN_DIAG_VARIANCE_MM2 = 1e-4;
	private static final double DEFAULT_XY_VAR_MM2 = 0.09;
	private static final double DEFAULT_Z_VAR_MM2 = 1e10;

	private static final RealMatrix H_CARTESIAN = MatrixUtils.createRealMatrix(
			new double[][]{
					{1.0, 0.0, 0.0, 0.0, 0.0, 0.0},
					{0.0, 1.0, 0.0, 0.0, 0.0, 0.0},
					{0.0, 0.0, 1.0, 0.0, 0.0, 0.0}
			});

	private final double vx;
	private final double vy;
	private final double vz;
	private final Line3D line;
	private RealMatrix measurementNoise;

	public VertexKFHit(double vx, double vy, double vz) {
		if (!Double.isFinite(vx) || !Double.isFinite(vy) || !Double.isFinite(vz)) {
			throw new IllegalArgumentException(
					"VertexKFHit coordinates must be finite: (" + vx + ", " + vy + ", " + vz + ")");
		}
		this.vx = vx;
		this.vy = vy;
		this.vz = vz;
		this.line = new Line3D(vx, vy, 0.0, vx, vy, 1.0);
		this.measurementNoise = MatrixUtils.createRealDiagonalMatrix(
				new double[]{DEFAULT_XY_VAR_MM2, DEFAULT_XY_VAR_MM2, DEFAULT_Z_VAR_MM2});
	}

	public VertexKFHit(double vx, double vy, double vz, RealMatrix measurementNoise) {
		this(vx, vy, vz);
		setMeasurementNoise(measurementNoise);
	}

	public double getVx() {
		return vx;
	}

	public double getVy() {
		return vy;
	}

	public double getVz() {
		return vz;
	}

	@Override
	public RealVector getMeasurementVector() {
		return new ArrayRealVector(new double[]{vx, vy, vz});
	}

	@Override
	public RealMatrix getMeasurementNoiseMatrix() {
		return measurementNoise;
	}

	public void setMeasurementNoise(RealMatrix measurementNoise) {
		this.measurementNoise = sanitizeCovariance(measurementNoise);
	}

	/**
	 * Transverse closest-approach distance from {@code point3D} to the beamline
	 * passing through {@code (vx, vy)} parallel to the z axis.
	 */
	@Override
	public double distance(Point3D point3D) {
		return this.line.distance(point3D).length();
	}

	@Override
	public double getRadius() {
		return Math.hypot(vx, vy);
	}

	@Override
	public RealVector getProjectionVector(RealVector x) {
		return new ArrayRealVector(new double[]{x.getEntry(0), x.getEntry(1), x.getEntry(2)});
	}

	@Override
	public RealMatrix getProjectionMatrix(RealVector x) {
		return H_CARTESIAN.copy();
	}

	@Override
	public RealVector getInnovationVector(RealVector x) {
		return new ArrayRealVector(new double[]{
				vx - x.getEntry(0),
				vy - x.getEntry(1),
				vz - x.getEntry(2)
		});
	}

	/**
	 * Symmetrizes a 3x3 covariance matrix, enforces {@link #MIN_DIAG_VARIANCE_MM2}
	 * on diagonal entries, and shrinks off-diagonals if needed so the Cholesky
	 * factorization is strictly positive definite.
	 */
	public static RealMatrix sanitizeCovariance(RealMatrix raw) {
		double[][] s = extractFiniteSymm3x3(raw);
		if (s == null) {
			return MatrixUtils.createRealDiagonalMatrix(
					new double[]{DEFAULT_XY_VAR_MM2, DEFAULT_XY_VAR_MM2, DEFAULT_Z_VAR_MM2});
		}
		for (int i = 0; i < 3; i++) {
			s[i][i] = Math.max(MIN_DIAG_VARIANCE_MM2, s[i][i]);
		}
		double[] L = new double[6];
		if (choleskyFactor3x3(s, L)) {
			return MatrixUtils.createRealMatrix(s);
		}
		double lo = 0.0;
		double hi = 1.0;
		double[][] scaled = new double[3][3];
		for (int iter = 0; iter < 24; iter++) {
			double mid = 0.5 * (lo + hi);
			scaleOffDiag(s, mid, scaled);
			if (choleskyFactor3x3(scaled, L)) {
				lo = mid;
			} else {
				hi = mid;
			}
		}
		scaleOffDiag(s, lo, scaled);
		return MatrixUtils.createRealMatrix(scaled);
	}

	/**
	 * Inverts a 3x3 symmetric positive-definite matrix via exact 3x3 Cholesky
	 * factorization {@code S = L L^T}. If numerical drift violates strict positive
	 * definiteness, falls back to damped off-diagonals / relative diagonal jitter
	 * so the returned inverse is always finite and symmetric.
	 */
	public static RealMatrix invertSpd3x3(RealMatrix m) {
		double[][] s = sanitizeOrCopy(m);
		double[] L = new double[6];
		if (!choleskyFactor3x3(s, L)) {
			s = sanitizeCovariance(MatrixUtils.createRealMatrix(s)).getData();
			if (!choleskyFactor3x3(s, L)) {
				for (int i = 0; i < 3; i++) {
					s[i][0] = 0.0;
					s[i][1] = 0.0;
					s[i][2] = 0.0;
					s[i][i] = Math.max(MIN_DIAG_VARIANCE_MM2, s[i][i]);
				}
				choleskyFactor3x3(s, L);
			}
		}
		// L entries stored packed: l00=L[0], l10=L[1], l11=L[2], l20=L[3], l21=L[4], l22=L[5]
		double w00 = 1.0 / L[0];
		double w11 = 1.0 / L[2];
		double w22 = 1.0 / L[5];
		double w10 = -L[1] * w00 * w11;
		double w21 = -L[4] * w11 * w22;
		double w20 = -(L[3] * w00 + L[4] * w10) * w22;

		double inv00 = w00 * w00 + w10 * w10 + w20 * w20;
		double inv10 = w10 * w11 + w20 * w21;
		double inv20 = w20 * w22;
		double inv11 = w11 * w11 + w21 * w21;
		double inv21 = w21 * w22;
		double inv22 = w22 * w22;

		return MatrixUtils.createRealMatrix(new double[][]{
				{inv00, inv10, inv20},
				{inv10, inv11, inv21},
				{inv20, inv21, inv22}
		});
	}

	private static double[][] sanitizeOrCopy(RealMatrix m) {
		double[][] s = extractFiniteSymm3x3(m);
		if (s == null) {
			return new double[][]{
					{DEFAULT_XY_VAR_MM2, 0.0, 0.0},
					{0.0, DEFAULT_XY_VAR_MM2, 0.0},
					{0.0, 0.0, DEFAULT_Z_VAR_MM2}
			};
		}
		for (int i = 0; i < 3; i++) {
			s[i][i] = Math.max(MIN_DIAG_VARIANCE_MM2, s[i][i]);
		}
		return s;
	}

	private static double[][] extractFiniteSymm3x3(RealMatrix raw) {
		if (raw == null || raw.getRowDimension() != 3 || raw.getColumnDimension() != 3) {
			return null;
		}
		double[][] s = new double[3][3];
		for (int i = 0; i < 3; i++) {
			for (int j = 0; j < 3; j++) {
				double v = raw.getEntry(i, j);
				if (!Double.isFinite(v)) {
					return null;
				}
				s[i][j] = v;
			}
		}
		for (int i = 0; i < 3; i++) {
			for (int j = i + 1; j < 3; j++) {
				double avg = 0.5 * (s[i][j] + s[j][i]);
				s[i][j] = avg;
				s[j][i] = avg;
			}
		}
		return s;
	}

	private static void scaleOffDiag(double[][] src, double alpha, double[][] dst) {
		for (int i = 0; i < 3; i++) {
			dst[i][i] = src[i][i];
			for (int j = i + 1; j < 3; j++) {
				double v = alpha * src[i][j];
				dst[i][j] = v;
				dst[j][i] = v;
			}
		}
	}

	private static boolean choleskyFactor3x3(double[][] s, double[] L) {
		if (!(s[0][0] > 0.0)) {
			return false;
		}
		double l00 = Math.sqrt(s[0][0]);
		double l10 = s[1][0] / l00;
		double d1 = s[1][1] - l10 * l10;
		if (!(d1 > 1e-12 * s[1][1]) || !Double.isFinite(d1)) {
			return false;
		}
		double l11 = Math.sqrt(d1);
		double l20 = s[2][0] / l00;
		double l21 = (s[2][1] - l20 * l10) / l11;
		double d2 = s[2][2] - l20 * l20 - l21 * l21;
		if (!(d2 > 1e-12 * s[2][2]) || !Double.isFinite(d2)) {
			return false;
		}
		double l22 = Math.sqrt(d2);
		if (!Double.isFinite(l00) || !Double.isFinite(l10) || !Double.isFinite(l11)
				|| !Double.isFinite(l20) || !Double.isFinite(l21) || !Double.isFinite(l22)) {
			return false;
		}
		L[0] = l00;
		L[1] = l10;
		L[2] = l11;
		L[3] = l20;
		L[4] = l21;
		L[5] = l22;
		return true;
	}
}
