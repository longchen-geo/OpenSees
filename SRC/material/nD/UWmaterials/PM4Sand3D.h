/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */

// Author: Long Chen
// Haley & Aldrich
// Date:           Sep 2026

// Description: This file contains the class definition for the PM4Sand3D class.
// PM4Sand3D(Version 1.0): A Sand Plasticity Model For Earthquake Engineering Applications
// by M.-P. Kippen, R.W.Boulanger, and K.Ziotopoulou
// Jan 2026
//
// The implementation follows the structure of the 2D PM4Sand (v3.1) class and
// uses the 6-component tensor algebra of the ManzariDafalias class.
// Tensor storage (OpenSees 3D Voigt order): 11, 22, 33, 12, 23, 13
//   stress-like (contravariant) tensors store tensor components,
//   strain-like (covariant) tensors store engineering shear strains.
// Sign convention inside the class: compression positive.
//
// STATUS: UNDER DEVELOPMENT (see PM4Sand3D.cpp). Results may change.

#ifndef PM4Sand3D_h
#define PM4Sand3D_h

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#include <NDMaterial.h>
#include <Matrix.h>
#include <Vector.h>
#include <Information.h>
#include <Parameter.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <elementAPI.h>

class PM4Sand3D : public NDMaterial
{
public:
	// full constructor
	// Secondary parameters: a negative value means "use the default value".
	PM4Sand3D(int tag, double Dr, double G0, double hp0, double mDen, double P_atm = 101.3, double h0 = -1,
		double emax = 0.8, double emin = 0.5, double nb = 0.5, double nd = 0.1, double Ado = -1,
		double z_max = -1, double cz = -1, double ce = -1, double phi_cv = 32.0, double nu = 0.3,
		double Cgd = 2.0, double Cdr = -1, double Ckaf = -1, double Q = 10, double R = 1.5,
		double m = 0.01, double Fsed_min = -1, double p_sedo = -1, double ng = -1, double c = -1,
		int integrationScheme = 5, int tangentType = 0, double TolF = 1.0e-8, double TolR = 1.0e-8);
	// null constructor
	PM4Sand3D();
	// destructor
	~PM4Sand3D();

	// send mass density to element in dynamic analysis
	double getRho(void) { return massDen; };
	double getVoidRatio(void) { return mVoidRatio; };

	int setTrialStrain(const Vector &v);
	int setTrialStrain(const Vector &v, const Vector &r);
	int initialize(Vector initStress);
	int initialize();

	NDMaterial *getCopy(const char *type);
	NDMaterial *getCopy(void);
	const char *getType(void) const;
	int getOrder(void) const;

	int commitState(void);
	int revertToLastCommit(void);
	int revertToStart(void);

	// Recorder functions
	const Vector getState();
	const Vector getAlpha();
	const Vector getFabric();
	const Vector getAlpha_in();
	const Vector getTracker();
	double getDGamma();
	double getG();
	double getKp();
	const Matrix &getTangent();
	const Matrix &getInitialTangent();
	const Vector &getStress();
	const Vector &getStrain();
	const Vector &getElasticStrain();

	Response *setResponse(const char **argv, int argc, OPS_Stream &output);
	int getResponse(int responseID, Information &matInformation);

	int sendSelf(int commitTag, Channel &theChannel);
	int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);

	void Print(OPS_Stream &s, int flag = 0);

	int setParameter(const char **argv, int argc, Parameter &param);
	int updateParameter(int responseID, Information &info);

protected:

	// ---------------- Material constants ----------------
	double m_Dr;        // apparent relative density (input, fraction)
	double m_G0;        // shear modulus coefficient
	double m_hpo;       // contraction rate parameter
	double massDen;     // mass density for dynamic analysis
	double m_P_atm;     // atmospheric pressure
	double m_h0;        // ratio of plastic to elastic modulus
	double m_emax;
	double m_emin;
	double m_e_init;
	double m_nb;
	double m_nd;
	double m_Ado;       // dilatancy parameter in use
	double m_Ado_in;    // user input for Ado (< 0: computed at initialization)
	double m_z_max;     // maximum fabric in use
	double m_z_max_in;  // user input for z_max (< 0: computed at initialization)
	double m_cz;
	double m_ce;        // C_epsilon
	double m_phicv;     // critical state friction angle in triaxial compression (degrees)
	double m_Mc;        // critical state stress ratio in triaxial compression
	double m_nu;
	double m_Cgd;
	double m_Cdr;
	double m_Ckaf;
	double m_Q;
	double m_R;
	double m_m;
	double m_Fsed_min;
	double m_p_sedo;
	double m_ng;        // Lode angle exponent on plastic modulus and dilatancy
	double m_c;         // user input Lode parameter c (< 0: c = 0.91 - 0.15 (Mb)_{b=0} >= 0.64)
	int m_FirstCall;
	int m_PostShake;

	// ---------------- Internal variables ----------------
	Vector mEpsilon;        // strain tensor
	Vector mEpsilon_n;      // strain tensor (last committed)
	Vector mEpsilon_r;      // strain tensor returned to the element
	Vector mSigma;          // stress tensor
	Vector mSigma_n;        // stress tensor (last committed)
	Vector mSigma_r;        // stress tensor returned to the element
	Vector mSigma_b;        // stress offset from initialization corrections
	Vector mEpsilonE;       // elastic strain tensor
	Vector mEpsilonE_n;     // elastic strain tensor (last committed)
	Vector mEpsilonE_r;     // elastic strain tensor returned to recorders
	Vector mAlpha;          // back-stress ratio
	Vector mAlpha_n;        // back-stress ratio (last committed)
	Vector mAlpha_in;       // apparent initial back-stress ratio
	Vector mAlpha_in_n;
	Vector mAlpha_in_p;     // previous initial back-stress ratio
	Vector mAlpha_in_p_n;
	Vector mAlpha_in_true;  // true initial back-stress ratio
	Vector mAlpha_in_true_n;
	Vector mAlpha_in_max;   // maximum (negative side) initial back-stress ratio
	Vector mAlpha_in_max_n;
	Vector mAlpha_in_min;   // minimum (positive side) initial back-stress ratio
	Vector mAlpha_in_min_n;
	Vector mFabric;         // fabric-dilatancy tensor
	Vector mFabric_n;
	Vector mFabric_in;      // fabric tensor at the last loading reversal
	Vector mFabric_in_n;
	Matrix mCe;             // elastic tangent
	Matrix mCep;            // continuum elastoplastic tangent
	Matrix mCep_Consistent; // consistent elastoplastic tangent (not implemented, elastic)
	double mDGamma;         // plastic multiplier
	double mDGamma_n;
	double mK;              // bulk modulus
	double mG;              // shear modulus
	double mVoidRatio;
	double mKp;             // plastic modulus
	double mzcum;           // cumulative fabric
	double mzpeak;          // peak fabric
	double mpzp;            // p at peak z*p
	double mzxp;            // peak product of |z| and p
	double mMb;             // bounding stress ratio (Lode dependent)
	double mMd;             // dilatancy stress ratio (Lode dependent)
	double mMcur;           // current stress ratio sqrt(3/2 r:r)
	double mKsi;            // relative state parameter index
	double mLodeG;          // current Lode angle factor g
	double mCsrInit;        // C_SR normalization value at initialization
	// committed copies of the state-dependent quantities that the trial integration overwrites
	// (restored at the start of every trial so the result does not depend on earlier iterations)
	Matrix mCe_n, mCep_n;
	double mK_n, mG_n, mpzp_n, mzxp_n, mMb_n, mMd_n, mMcur_n, mKsi_n, mLodeG_n;
	bool   m_pzpFlag_n;
	void   saveCommittedAux(void);
	void   restoreCommittedAux(void);
	Vector mTracker;        // internal parameter tracker
	Vector mDbg;            // last evaluated internal variables, for the "internal" response

	double mTolF;           // max drift from yield surface
	double mTolR;           // tolerance for Newton iterations (reserved)
	int    mScheme;         // integration scheme
	int    mTangType;       // 0: elastic, 1: continuum elastoplastic, 2: consistent (elastic)
	double m_Pmin;          // minimum allowable mean effective stress
	double m_Pmin2;         // minimum p used in Cpmin and Cpmin2
	bool   m_pzpFlag;       // flag for updating pzp
	int    me2p;            // 0: enforce elastic response, 1: elastoplastic

	static Vector mI1;      // 2nd order identity tensor
	static class initTensors {
	public:
		initTensors() {
			mI1.Zero();
			mI1(0) = 1.0;
			mI1(1) = 1.0;
			mI1(2) = 1.0;
		}
	} initTensorOps;

	// constant computation parameters
	static const double one3;
	static const double two3;
	static const double root23;
	static const double root32;
	static const double root2;
	static const double root6;
	static const double small;
	static const bool   debugFlag;
	static const double maxStrainInc;
	static const double m_ns;     // Lode angle shape exponent (0.25)
	static const double m_Csr0;   // C_SR,o (0.5)
	static const double m_msr;    // m_SR (4)
	static const double m_CD;     // C_D (0.1)

	// ---------------- Integration ----------------
	void integrate();
	void elastic_integrator(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
		const Vector& NextStrain, Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha,
		double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent);
	void explicit_integrator(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
		const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& alpha_in_p, const Vector& NextStrain,
		Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
		double& NextDGamma, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent);
	void ForwardEuler(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
		const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& alpha_in_p, const Vector& NextStrain,
		Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
		double& NextDGamma, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent);
	void ModifiedEuler(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
		const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& alpha_in_p, const Vector& NextStrain,
		Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
		double& NextDGamma, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent);
	void MaxStrainInc(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
		const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& alpha_in_p, const Vector& NextStrain,
		Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
		double& NextDGamma, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent);

	// computes the stress, back-stress, fabric and plastic strain increments for one sub-increment
	void PlasticIncrement(const Vector& stress, const Vector& alpha, const Vector& fabric, const Vector& alpha_in,
		const Vector& alpha_in_p, const double& Dr, const double& G, const double& K, const Vector& dStrain,
		Vector& dSigma, Vector& dAlpha, Vector& dFabric, Vector& dPStrain, double& L);

	double IntersectionFactor(const Vector& CurStress, const Vector& CurStrain, const Vector& NextStrain, const Vector& CurAlpha,
		double a0, double a1);
	double IntersectionFactor_Unloading(const Vector& CurStress, const Vector& CurStrain, const Vector& NextStrain, const Vector& CurAlpha);
	void Stress_Correction(Vector& NextStress, Vector& NextAlpha, const Vector& alpha_in, const Vector& alpha_in_p,
		const Vector& CurFabric, double& NextVoidRatio);

	// ---------------- Material specific methods ----------------
	double Macauley(double x);
	double MacauleyIndex(double x);
	double GetF(const Vector& nStress, const Vector& nAlpha);
	double GetKsi(const double& dr, const double& p);
	double GetLodeAngle(const Vector& n);                      // returns cos(3 theta)
	double GetLodeC(const double& ksi);                        // Lode parameter c
	double GetLodeG(const double& cos3theta, const double& c); // g(theta, c)
	void   GetSurfaces(const double& ksi, const double& g, double& Mb, double& Md);
	void   GetElasticModuli(const Vector& sigma, double &K, double &G, double &Mcur, const double& zcum);
	void   GetElasticModuli(const Vector& sigma, double &K, double &G);
	void   GetStiffness(const double& K, const double& G, Matrix& C);
	Matrix GetCompliance(const double& K, const double& G);
	void   GetStateDependent(const Vector &stress, const Vector &alpha, const Vector &alpha_in, const Vector& alpha_in_p
		, const Vector &fabric, const Vector &fabric_in, const double &G, const double &zcum, const double &zpeak
		, const double &pzp, const double &dr, Vector &n, double &D, Vector &R, Vector &Rdev
		, double &nRdev, double &K_p, Vector &alphaD, double &h, Vector &b, double &AlphaAlphaBDotN);
	Matrix GetElastoPlasticTangent(const Vector& NextStress, const Matrix& aCe, const Vector& R, const Vector& n, const double K_p);
	void   GetNormalToYield(const Vector &stress, const Vector &alpha, Vector &n);

	// ---------------- Symmetric tensor operations (6x1 storage) ----------------
	double GetTrace(const Vector& v);
	double GetDet(const Vector& v);
	double GetDevNorm(const Vector& v);  // norm of the deviatoric part, no temporaries
	Vector GetDevPart(const Vector& aV);
	Vector SingleDot(const Vector& v1, const Vector& v2);
	double DoubleDot2_2_Contr(const Vector& v1, const Vector& v2);
	double DoubleDot2_2_Cov(const Vector& v1, const Vector& v2);
	double DoubleDot2_2_Mixed(const Vector& v1, const Vector& v2);
	double GetNorm_Contr(const Vector& v);
	double GetNorm_Cov(const Vector& v);
	Matrix Dyadic2_2(const Vector& v1, const Vector& v2);
	Vector DoubleDot4_2(const Matrix& m1, const Vector& v1);
	Vector DoubleDot2_4(const Vector& v1, const Matrix& m1);
	Vector ToContraviant(const Vector& v1);
	Vector ToCovariant(const Vector& v1);

	// helper for sendSelf/recvSelf
	int  PackData(Vector& data, bool pack);
};
#endif
