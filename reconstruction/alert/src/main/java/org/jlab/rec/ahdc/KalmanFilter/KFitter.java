package org.jlab.rec.ahdc.KalmanFilter;

import java.util.HashMap;

import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.RealVector;
import org.jlab.clas.pdg.PhysicsConstants;
import org.jlab.detector.base.AlertTier1;
import org.jlab.clas.tracking.kalmanfilter.Material;
import org.jlab.geom.prim.Line3D;
import org.jlab.geom.prim.Point3D;
import org.jlab.rec.ahdc.Hit.Hit;

/**
 * Implement the prediction and the correction stages of the Kalman Filter
 * 
 * @author Mathieu Ouillon
 * @author Éric Fuchey 
 * @author Felix Touchte Codjo
 */
public class KFitter {

	/** Enhanced fit (see KalmanFilter): fixed-path Jacobian, full MS noise, finite-state checks; on with the Tier-1 key. */
	static final boolean V2 = AlertTier1.on();
	/** Huber-robust measurement update, on with the Tier-1 key. */
	private static final boolean HUBER_ON = AlertTier1.on();
	private static final double HUBER_K = 2.5;
	private static final int HUBER_ITERS = 2;

	private       RealVector stateEstimation;
    private       RealMatrix errorCovariance;
	private       Stepper    stepper;
	private final Propagator propagator;
	private final HashMap<String, Material> materialHashMap;
	public        double     chi2 = 0;
    // masses/energies in MeV
	private final double     electron_mass_c2 = PhysicsConstants.massElectron() * 1000;
	private final double     proton_mass_c2   = PhysicsConstants.massProton() * 1000;

	public KFitter(final RealVector initialStateEstimate, final RealMatrix initialErrorCovariance, final Propagator propagator, final HashMap<String, Material> materialHashMap) {
		this.stateEstimation = initialStateEstimate.copy();
		this.errorCovariance = initialErrorCovariance.copy();
		this.stepper         = new Stepper(initialStateEstimate.toArray());
		this.propagator      = propagator;
		this.materialHashMap = materialHashMap;
	}

	public void predict(KFHit hit, boolean direction) throws Exception {
		// Initialization
		stepper.initialize(direction);
		Stepper stepper1 = new Stepper(stepper.y);
		stepper1.initialize(direction);

		// project the state estimation ahead (a priori state) : xHat(k)- = f(xHat(k-1))
		stateEstimation = propagator.f(stepper, hit, materialHashMap);

		// project the covariance matrix ahead
		RealMatrix transitionMatrix  = V2 ? Fv2(stepper1, stepper.s) : F(hit, stepper1);
		RealMatrix transitionMatrixT = transitionMatrix.transpose();

		double px            = Math.abs(stepper.y[3]);
		double py            = Math.abs(stepper.y[4]);
		double pz            = Math.abs(stepper.y[5]);
		double p             = Math.sqrt(px * px + py * py + pz * pz);
		double mass          = proton_mass_c2;
		double kineticEnergy = Math.sqrt(mass * mass + p * p) - mass;

		double ratio = electron_mass_c2 / mass;
		double tau   = kineticEnergy / mass;
		double tmax  = 2.0 * electron_mass_c2 * tau * (tau + 2.) / (1. + 2.0 * (tau + 1.) * ratio + ratio * ratio);

		double gam   = tau + 1.0;
		double bg2   = tau * (tau + 2.0);
		double beta2 = bg2 / (gam * gam);

		double s  = stepper.s;
		double E  = Math.sqrt(p * p + mass * mass);
		double dE = Math.abs(stepper.dEdx);

		double K           = 0.000307075;
		double sigma2_dE   = stepper.material.getDensity() * K * stepper.material.getZoverA() / beta2 * tmax * s / 10 * (1.0 - beta2 / 2) * 1000 * 1000;//in MeV^2
		double dp_prim_ddE = (E + dE) / Math.sqrt((E + dE) * (E + dE) - mass * mass);
		double sigma2_px   = Math.pow(px / p, 2) * Math.pow(dp_prim_ddE, 2) * sigma2_dE;
		double sigma2_py   = Math.pow(py / p, 2) * Math.pow(dp_prim_ddE, 2) * sigma2_dE;
		double sigma2_pz   = Math.pow(pz / p, 2) * Math.pow(dp_prim_ddE, 2) * sigma2_dE;

		double std = 1;
		RealMatrix processNoise = MatrixUtils.createRealMatrix(new double[][]{
				{0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, std * sigma2_px, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, std * sigma2_py, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, std * sigma2_pz}});

		if (V2 && stepper.sumRadLenFrac > 0.0) {
			addMultipleScattering(processNoise, p, E, s, direction);
		}

		// project the error covariance ahead P(k)- = F * P(k-1) * F' + Q
		errorCovariance = (transitionMatrix.multiply(errorCovariance.multiply(transitionMatrixT))).add(processNoise);
	}

	public static double huberWeight(double absNormResidual, double k) {
		if (Double.isNaN(absNormResidual) || absNormResidual <= k || !(k > 0.0)) return 1.0;
		return Math.max(1e-4, k / absNormResidual);
	}

	public void correct(KFHit hit) {

		RealMatrix measurementNoise = hit.getMeasurementNoiseMatrix();
		if (HUBER_ON && (hit instanceof Hit)
				&& measurementNoise.getRowDimension() == 1 && measurementNoise.getColumnDimension() == 1
				&& Double.isFinite(measurementNoise.getEntry(0, 0)) && measurementNoise.getEntry(0, 0) > 0.0) {
			RealVector priorState = stateEstimation.copy();
			RealMatrix priorCov = errorCovariance.copy();
			double r0 = measurementNoise.getEntry(0, 0);
			double sigma0 = Math.sqrt(r0);
			RealMatrix H0 = hit.getProjectionMatrix(priorState);
			RealMatrix H0T = H0.transpose();
			RealVector inn0 = hit.getInnovationVector(priorState);
			RealMatrix identity = MatrixUtils.createRealIdentityMatrix(priorCov.getRowDimension());
			double w = 1.0;
			for (int iter = 0; iter <= HUBER_ITERS; iter++) {
				double rEff = r0 / w;
				RealMatrix R = MatrixUtils.createRealMatrix(new double[][]{{rEff}});
				RealMatrix S = H0.multiply(priorCov).multiply(H0T).add(R);
				RealMatrix invS = MatrixUtils.inverse(S);
				RealMatrix K = priorCov.multiply(H0T).multiply(invS);
				RealVector candState = priorState.add(K.operate(inn0));
				boolean done = (iter == HUBER_ITERS);
				double nextW = w;
				if (!done) {
					double rPost = Math.abs(hit.getInnovationVector(candState).getEntry(0));
					nextW = huberWeight(rPost / sigma0, HUBER_K);
					if (Math.abs(nextW - w) < 1e-6) {
						done = true;
					}
				}
				if (done) {
					chi2 += inn0.dotProduct(invS.operate(inn0));
					stateEstimation = candState;
					RealMatrix tmpMatrix = identity.subtract(K.multiply(H0));
					errorCovariance = tmpMatrix.multiply(priorCov.multiply(tmpMatrix.transpose()))
							.add(K.multiply(R.multiply(K.transpose())));
					if (V2) {
						for (int i = 0; i < stateEstimation.getDimension(); i++) {
							if (!Double.isFinite(stateEstimation.getEntry(i))) throw new IllegalStateException("non-finite state after update: " + hit.getClass().getSimpleName());
						}
					}
					stepper.y = stateEstimation.toArray();
					return;
				}
				w = nextW;
			}
		}

		RealMatrix measurementMatrix = hit.getProjectionMatrix(stateEstimation);
		RealMatrix measurementMatrixT = measurementMatrix.transpose();

		// S = H * P(k) * H' + R
		RealMatrix S = measurementMatrix.multiply(errorCovariance).multiply(measurementMatrixT).add(measurementNoise);

		// Inn = z(k) - h(xHat(k)-)
		RealVector innovation = hit.getInnovationVector(stateEstimation);

		double chi2inc = innovation.dotProduct(MatrixUtils.inverse(S).operate(innovation));
		chi2 += chi2inc;

		RealMatrix kalmanGain = errorCovariance.multiply(measurementMatrixT).multiply(MatrixUtils.inverse(S));

		// update estimate with measurement z(k) xHat(k) = xHat(k)- + K * Inn
		stateEstimation = stateEstimation.add(kalmanGain.operate(innovation));
		// update covariance of prediction error P(k) = (I - K * H) * P(k)-
		// The Joseph's form is numerically more stable P(k) = (I - K * H) * P(k)- (I - K * H)' - H*R*K'
		RealMatrix identity = MatrixUtils.createRealIdentityMatrix(kalmanGain.getRowDimension());
		// Numerically more stable !!
		RealMatrix tmpMatrix = identity.subtract(kalmanGain.multiply(measurementMatrix));
		errorCovariance = tmpMatrix.multiply(errorCovariance.multiply(tmpMatrix.transpose())).add(kalmanGain.multiply(measurementNoise.multiply(kalmanGain.transpose())));
		
		if (V2) {
			for (int i = 0; i < stateEstimation.getDimension(); i++) {
				if (!Double.isFinite(stateEstimation.getEntry(i))) throw new IllegalStateException("non-finite state after update: " + hit.getClass().getSimpleName());
			}
		}

		// Give back to the stepper the new stateEstimation
		stepper.y = stateEstimation.toArray();
	}

	/**
	 * Highland multiple scattering over the step just propagated, for the full
	 * position-momentum block in the plane transverse to the track:
	 * Q_xx = s^2 theta0^2/3, Q_xp = +-s p theta0^2/2, Q_pp = p^2 theta0^2.
	 */
	private void addMultipleScattering(RealMatrix processNoise, double p, double E, double s, boolean direction) {
		double x = stepper.sumRadLenFrac;
		double beta = p / E;
		double theta0 = (13.6 / (beta * p)) * Math.sqrt(x) * (1.0 + 0.038 * Math.log(x / (beta * beta)));
		if (!Double.isFinite(theta0) || theta0 <= 0.0) return;
		double t2 = theta0 * theta0;
		double sign = direction ? 1.0 : -1.0;
		double[] u = {stepper.y[3] / p, stepper.y[4] / p, stepper.y[5] / p};
		for (int i = 0; i < 3; i++) {
			for (int j = 0; j < 3; j++) {
				double proj = (i == j ? 1.0 : 0.0) - u[i] * u[j];
				processNoise.addToEntry(i, j, s * s * t2 / 3.0 * proj);
				processNoise.addToEntry(i, j + 3, sign * s * p * t2 / 2.0 * proj);
				processNoise.addToEntry(i + 3, j, sign * s * p * t2 / 2.0 * proj);
				processNoise.addToEntry(i + 3, j + 3, p * p * t2 * proj);
			}
		}
	}

	/**
	 * Transport Jacobian by central differences of a fixed-path-length
	 * propagation (equal steps, no closest-approach search), so the map being
	 * differentiated is smooth.
	 */
	private RealMatrix Fv2(Stepper stepper1, double pathLength) {
		final double epsPos = 1e-3; // mm
		final double epsMom = 1e-3; // MeV/c
		double[][] jac = new double[6][6];
		for (int i = 0; i < 6; i++) {
			double eps = i < 3 ? epsPos : epsMom;
			Stepper plus  = new Stepper(stepper1.y);
			Stepper minus = new Stepper(stepper1.y);
			plus.initialize(stepper1.direction);
			minus.initialize(stepper1.direction);
			plus.y[i]  += eps;
			minus.y[i] -= eps;
			propagator.propagateFixedPath(plus, pathLength, materialHashMap);
			propagator.propagateFixedPath(minus, pathLength, materialHashMap);
			for (int j = 0; j < 6; j++) {
				jac[j][i] = (plus.y[j] - minus.y[j]) / (2 * eps);
			}
		}
		return MatrixUtils.createRealMatrix(jac);
	}

	// specific to AHDC hits
	public double residual(Hit hit) {
		double d = hit.distance( new Point3D( stateEstimation.getEntry(0), stateEstimation.getEntry(1), stateEstimation.getEntry(2) ) );
		return hit.getDoca()-d;
	}

	// specific to AHDC hits
	public double residual_LR(Hit hit) {
		Line3D line = hit.getLine().distance( new Point3D( stateEstimation.getEntry(0), stateEstimation.getEntry(1), stateEstimation.getEntry(2) ) );
		//Point3D A = line.origin(); // point on the wire line
		Point3D B = line.end(); // point on the track
		Point3D C = line.lerpPoint(hit.getDoca()/line.length()); // measurement point on [AB)

		double phiC = Math.atan2(C.y(), C.x()); // between -pi and pi rad
		double phiB = Math.atan2(B.y(), B.x());
		//double phiA = Math.atan2(A.y(), A.x());

		return Math.signum(phiC - phiB)*Math.abs(hit.getDoca()-line.length());
	}

    public void ResetErrorCovariance(final RealMatrix initialErrorCovariance){
        this.errorCovariance = AlertTier1.on() ? initialErrorCovariance.copy() : initialErrorCovariance;
    }
    
	private RealMatrix F(KFHit hit, Stepper stepper1) throws Exception {

		double[] dfdx  = subfunctionF(hit, stepper1, 0);
		double[] dfdy  = subfunctionF(hit, stepper1, 1);
		double[] dfdz  = subfunctionF(hit, stepper1, 2);
		double[] dfdpx = subfunctionF(hit, stepper1, 3);
		double[] dfdpy = subfunctionF(hit, stepper1, 4);
		double[] dfdpz = subfunctionF(hit, stepper1, 5);

		return MatrixUtils.createRealMatrix(new double[][]{
				{dfdx[0], dfdy[0], dfdz[0], dfdpx[0], dfdpy[0], dfdpz[0]}, {dfdx[1], dfdy[1], dfdz[1], dfdpx[1], dfdpy[1], dfdpz[1]}, {dfdx[2], dfdy[2], dfdz[2], dfdpx[2], dfdpy[2], dfdpz[2]}, {dfdx[3], dfdy[3], dfdz[3], dfdpx[3], dfdpy[3], dfdpz[3]}, {dfdx[4], dfdy[4], dfdz[4], dfdpx[4], dfdpy[4], dfdpz[4]}, {dfdx[5], dfdy[5], dfdz[5], dfdpx[5], dfdpy[5], dfdpz[5]}});
	}

	double[] subfunctionF(KFHit hit, Stepper stepper1, int i) throws Exception {
		double  h             = 1e-8;// in mm
		Stepper stepper_plus  = new Stepper(stepper1.y);
		Stepper stepper_minus = new Stepper(stepper1.y);

		stepper_plus.initialize(stepper1.direction);
		stepper_minus.initialize(stepper1.direction);

		stepper_plus.y[i]  = stepper_plus.y[i] + h;
		stepper_minus.y[i] = stepper_minus.y[i] - h;

		propagator.f(stepper_plus, hit, materialHashMap);
		propagator.f(stepper_minus, hit, materialHashMap);

		double dxdi  = (stepper_plus.y[0] - stepper_minus.y[0]) / (2 * h);
		double dydi  = (stepper_plus.y[1] - stepper_minus.y[1]) / (2 * h);
		double dzdi  = (stepper_plus.y[2] - stepper_minus.y[2]) / (2 * h);
		double dpxdi = (stepper_plus.y[3] - stepper_minus.y[3]) / (2 * h);
		double dpydi = (stepper_plus.y[4] - stepper_minus.y[4]) / (2 * h);
		double dpzdi = (stepper_plus.y[5] - stepper_minus.y[5]) / (2 * h);

		return new double[]{dxdi, dydi, dzdi, dpxdi, dpydi, dpzdi};
	}


	public RealVector getStateEstimationVector() {
		return stateEstimation.copy();
	}

	public RealMatrix getErrorCovarianceMatrix() {
		return errorCovariance.copy();
	}

	/** Return a copy of the stepper. It is like a snapshot of the propagation. */
	public Stepper getStepper() {return new Stepper(stepper);}

}
