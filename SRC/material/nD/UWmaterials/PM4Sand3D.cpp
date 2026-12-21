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

// Description: This file contains the implementation for the PM4Sand3D class.
// PM4Sand3D(Version 1.0): A Sand Plasticity Model For Earthquake Engineering Applications
// by M.-P. Kippen, R.W.Boulanger, and K.Ziotopoulou
// Jan 2026
//
// Equation numbers in the comments refer to the PM4Sand3D Version 1 manual
// (Report No. UCD/CGM-26/01).

#include <PM4Sand3D.h>
#include <MaterialResponse.h>
#include <OPS_Globals.h>
#include <classTags.h>

#if defined(_WIN32) || defined(_WIN64)
#include <algorithm>
#include <cstdlib>
#define fmax std::max
#define fmin std::min
#endif

#define INT_ModifiedEuler 1
#define INT_ForwardEuler  2
#define INT_RungeKutta4   3   // not available in 3D, falls back to Modified Euler
#define INT_MAXSTR_FE     4
#define INT_MAXSTR_ME     5

#define PM4SAND3D_DATASIZE 200

const double PM4Sand3D::one3 = 1.0 / 3.0;
const double PM4Sand3D::two3 = 2.0 / 3.0;
const double PM4Sand3D::root23 = sqrt(2.0 / 3.0);
const double PM4Sand3D::root32 = sqrt(3.0 / 2.0);
const double PM4Sand3D::root2 = sqrt(2.0);
const double PM4Sand3D::root6 = sqrt(6.0);
const double PM4Sand3D::small = 1e-10;
const double PM4Sand3D::maxStrainInc = 1e-5;
const bool   PM4Sand3D::debugFlag = false;
const double PM4Sand3D::m_ns = 0.25;
const double PM4Sand3D::m_Csr0 = 0.5;
const double PM4Sand3D::m_msr = 4.0;
const double PM4Sand3D::m_CD = 0.1;

Vector PM4Sand3D::mI1(6);
PM4Sand3D::initTensors PM4Sand3D::initTensorOps;

static int numPM4Sand3DMaterials = 0;

void *
OPS_PM4Sand3DMaterial(void)
{
	if (numPM4Sand3DMaterials == 0) {
		numPM4Sand3DMaterials++;
		opserr << "PM4Sand3D nDmaterial - Written: L.Chen, Haley & Aldrich\n";
	}

	NDMaterial *theMaterial = 0;

	int numArgs = OPS_GetNumRemainingInputArgs();

	if (numArgs < 5) {
		opserr << "Want: nDMaterial PM4Sand3D tag? Dr? G0? hpo? rho? <P_atm? h0? emax? emin? nb? nd? Ado? z_max? cz? ce? "
			<< "phi_cv? nu? Cgd? Cdr? Ckaf? Q? R? m? Fsed_min? p_sedo? ng? c? IntScheme? TanType? TolF? TolR?>" << endln;
		return 0;
	}

	int tag;
	double dData[4];
	const int maxOpt = 26;
	double oData[maxOpt];

	oData[0] = 101.3;    // P_atm
	oData[1] = -1;       // h0
	oData[2] = 0.8;      // emax
	oData[3] = 0.5;      // emin
	oData[4] = 0.5;      // nb
	oData[5] = 0.1;      // nd
	oData[6] = -1;       // Ado
	oData[7] = -1;       // z_max
	oData[8] = -1;       // cz
	oData[9] = -1;       // ce
	oData[10] = 32.0;    // phi_cv
	oData[11] = 0.3;     // nu
	oData[12] = 2.0;     // Cgd
	oData[13] = -1;      // Cdr
	oData[14] = -1;      // Ckaf
	oData[15] = 10.0;    // Q
	oData[16] = 1.5;     // R
	oData[17] = 0.01;    // m
	oData[18] = -1;      // Fsed_min
	oData[19] = -1;      // p_sedo
	oData[20] = -1;      // ng
	oData[21] = -1;      // c (Lode)
	oData[22] = 5;       // IntScheme
	oData[23] = 0;       // TanType
	oData[24] = 1.0e-8;  // TolF
	oData[25] = 1.0e-8;  // TolR

	int numData = 1;
	if (OPS_GetInt(&numData, &tag) != 0) {
		opserr << "WARNING invalid nDMaterial PM4Sand3D material tag" << endln;
		return 0;
	}

	numData = 4;
	if (OPS_GetDouble(&numData, dData) != 0) {
		opserr << "WARNING invalid material data for nDMaterial PM4Sand3D material with tag: " << tag << endln;
		return 0;
	}

	numData = numArgs - 5;
	if (numData > maxOpt) {
		opserr << "WARNING nDMaterial PM4Sand3D " << tag << ": too many input arguments, the last "
			<< numData - maxOpt << " are ignored" << endln;
		numData = maxOpt;
	}
	if (numData > 0)
		if (OPS_GetDouble(&numData, oData) != 0) {
			opserr << "WARNING invalid material data for nDMaterial PM4Sand3D material with tag: " << tag << endln;
			return 0;
		}

	// reject inputs that give a zero stiffness or a division by zero (negative optional inputs select defaults)
	{
		double emax = (oData[2] < 0.0) ? 0.8 : oData[2];
		double emin = (oData[3] < 0.0) ? 0.5 : oData[3];
		const char* err = 0;
		if (dData[0] <= 0.0) err = "Dr must be positive";
		else if (dData[1] <= 0.0) err = "G0 must be positive";
		else if (dData[2] <= 0.0) err = "hpo must be positive";
		else if (dData[3] < 0.0) err = "rho must not be negative";
		else if (emax <= emin) err = "emax must be larger than emin";
		else if (oData[7] == 0.0) err = "z_max must be positive (a negative value selects the default)";
		else if (oData[10] == 0.0 || oData[10] >= 90.0) err = "phi_cv must be between 0 and 90 degrees";
		else if (oData[11] >= 0.5) err = "nu must be less than 0.5";
		if (err) {
			opserr << "WARNING nDMaterial PM4Sand3D " << tag << ": " << err << endln;
			return 0;
		}
	}

	theMaterial = new PM4Sand3D(tag, dData[0], dData[1], dData[2], dData[3], oData[0], oData[1], oData[2],
		oData[3], oData[4], oData[5], oData[6], oData[7], oData[8], oData[9], oData[10], oData[11], oData[12],
		oData[13], oData[14], oData[15], oData[16], oData[17], oData[18], oData[19], oData[20], oData[21],
		(int)oData[22], (int)oData[23], oData[24], oData[25]);

	if (theMaterial == 0) {
		opserr << "WARNING ran out of memory for nDMaterial PM4Sand3D material with tag: " << tag << endln;
	}

	return theMaterial;
}

// full constructor
PM4Sand3D::PM4Sand3D(int tag, double Dr, double G0, double hp0, double mDen, double P_atm, double h0,
	double emax, double emin, double nb, double nd, double Ado, double z_max, double cz, double ce,
	double phi_cv, double nu, double Cgd, double Cdr, double Ckaf, double Q, double R, double m,
	double Fsed_min, double p_sedo, double ng, double c, int integrationScheme, int tangentType,
	double TolF, double TolR) : NDMaterial(tag, ND_TAG_PM4Sand3D),
	mEpsilon(6), mEpsilon_n(6), mEpsilon_r(6),
	mSigma(6), mSigma_n(6), mSigma_r(6), mSigma_b(6),
	mEpsilonE(6), mEpsilonE_n(6), mEpsilonE_r(6),
	mAlpha(6), mAlpha_n(6),
	mAlpha_in(6), mAlpha_in_n(6),
	mAlpha_in_p(6), mAlpha_in_p_n(6),
	mAlpha_in_true(6), mAlpha_in_true_n(6),
	mAlpha_in_max(6), mAlpha_in_max_n(6),
	mAlpha_in_min(6), mAlpha_in_min_n(6),
	mFabric(6), mFabric_n(6),
	mFabric_in(6), mFabric_in_n(6),
	mCe(6, 6), mCep(6, 6), mCep_Consistent(6, 6),
	mTracker(7), mDbg(42)
{
	if (Dr > 1.2)
		opserr << "WARNING PM4Sand3D " << tag << ": Dr = " << Dr << " is larger than 1.2; Dr should be input as a fraction." << endln;

	m_Dr = Dr;
	m_G0 = G0;
	m_hpo = hp0;
	massDen = mDen;
	m_P_atm = (P_atm <= 0) ? 101.3 : P_atm;
	m_h0 = (h0 < 0) ? fmax(0.3, (0.25 + m_Dr) / 2.0) : h0;
	m_emax = (emax < 0) ? 0.8 : emax;
	m_emin = (emin < 0) ? 0.5 : emin;
	m_nb = (nb < 0) ? 0.5 : nb;
	m_nd = (nd < 0) ? 0.1 : nd;
	m_Ado_in = Ado;
	m_Ado = Ado;
	m_z_max_in = z_max;
	m_z_max = z_max;
	// Table 4.2: cz = 100 for Dr <= 35%, increasing linearly to 400 at Dr = 75%
	if (cz < 0) {
		m_cz = 100.0 + 300.0 * (m_Dr - 0.35) / 0.40;
		m_cz = fmin(fmax(m_cz, 100.0), 400.0);
	}
	else
		m_cz = cz;
	// Table 4.2: C_epsilon = 50 exp(-11.5 (Dr - 0.35)) >= 0.3
	m_ce = (ce < 0) ? fmax(50.0 * exp(-11.5 * (m_Dr - 0.35)), 0.3) : ce;
	m_phicv = (phi_cv < 0) ? 32.0 : phi_cv;
	// Eq. 12: critical state stress ratio in triaxial compression
	double sinPhi = sin(m_phicv / 180.0 * 3.14159265358979);
	m_Mc = 6.0 * sinPhi / (3.0 - sinPhi);
	m_nu = (nu < 0) ? 0.3 : nu;
	m_Cgd = (Cgd < 0) ? 2.0 : Cgd;
	// Table 4.2: C_DR = 5 + 25 (Dr - 0.35) <= 10
	m_Cdr = (Cdr < 0) ? fmin(5.0 + 25.0 * (m_Dr - 0.35), 10.0) : Cdr;
	if (m_Cdr < 0.1) {
		// the default expression becomes non-positive for Dr < 0.154; keep C_DR positive
		m_Cdr = 0.1;
	}
	// Table 4.2: C_Kaf = 1 + 600 (Dr - 0.37)^3 within [3, 50]
	if (Ckaf < 0) {
		m_Ckaf = 1.0 + 600.0 * pow(m_Dr - 0.37, 3);
		m_Ckaf = fmin(fmax(m_Ckaf, 3.0), 50.0);
	}
	else
		m_Ckaf = Ckaf;
	m_Q = (Q < 0) ? 10.0 : Q;
	m_R = (R < 0) ? 1.5 : R;
	m_m = (m < 0) ? 0.01 : m;
	// Eq. 98: F_sed,min = 0.04 + 0.0625 (Dr - 0.35) <= 0.99
	m_Fsed_min = (Fsed_min < 0) ? fmax(0.04 + 0.0625 * (m_Dr - 0.35), 0.0) : Fsed_min;
	m_Fsed_min = fmin(m_Fsed_min, 0.99);
	// Eq. 99: p_sed,o = P_atm / 5 (compression positive in this implementation)
	m_p_sedo = (p_sedo < 0) ? (m_P_atm / 5.0) : p_sedo;
	// Table 4.2: ng = 0.5 (2.35 - Dr) <= 1.0
	m_ng = (ng < 0) ? fmin(0.5 * (2.35 - m_Dr), 1.0) : ng;
	m_c = c;
	if (m_c > 1.0) {
		opserr << "WARNING PM4Sand3D " << tag << ": c = " << m_c << " > 1.0, using c = 1.0" << endln;
		m_c = 1.0;
	}
	if (m_c > 0.0 && m_c < 0.64)
		opserr << "WARNING PM4Sand3D " << tag << ": c = " << m_c << " < 0.64, bounding surface may be non-convex" << endln;

	m_FirstCall = 0;
	m_PostShake = 0;
	mScheme = integrationScheme;
	mTangType = tangentType;
	mTolF = TolF;
	mTolR = TolR;
	me2p = 0;

	m_e_init = m_emax - (m_emax - m_emin) * m_Dr;

	this->initialize();
}

// null constructor
PM4Sand3D::PM4Sand3D()
	: NDMaterial(0, ND_TAG_PM4Sand3D),
	mEpsilon(6), mEpsilon_n(6), mEpsilon_r(6),
	mSigma(6), mSigma_n(6), mSigma_r(6), mSigma_b(6),
	mEpsilonE(6), mEpsilonE_n(6), mEpsilonE_r(6),
	mAlpha(6), mAlpha_n(6),
	mAlpha_in(6), mAlpha_in_n(6),
	mAlpha_in_p(6), mAlpha_in_p_n(6),
	mAlpha_in_true(6), mAlpha_in_true_n(6),
	mAlpha_in_max(6), mAlpha_in_max_n(6),
	mAlpha_in_min(6), mAlpha_in_min_n(6),
	mFabric(6), mFabric_n(6),
	mFabric_in(6), mFabric_in_n(6),
	mCe(6, 6), mCep(6, 6), mCep_Consistent(6, 6),
	mTracker(7), mDbg(42)
{
	m_Dr = 0.5;
	m_G0 = 0.0;
	m_hpo = 0.0;
	massDen = 0.0;
	m_P_atm = 101.3;
	m_h0 = 0.0;
	m_emax = 0.8;
	m_emin = 0.5;
	m_nb = 0.5;
	m_nd = 0.1;
	m_Ado = m_Ado_in = -1.0;
	m_z_max = m_z_max_in = -1.0;
	m_cz = 0.0;
	m_ce = 0.0;
	m_phicv = 32.0;
	m_Mc = 1.2872;
	m_nu = 0.3;
	m_Cgd = 2.0;
	m_Cdr = 1.0;
	m_Ckaf = 0.0;
	m_Q = 10.0;
	m_R = 1.5;
	m_m = 0.01;
	m_Fsed_min = 0.0;
	m_p_sedo = 0.0;
	m_ng = 0.0;
	m_c = -1.0;
	m_FirstCall = 0;
	m_PostShake = 0;
	mScheme = INT_MAXSTR_ME;
	mTangType = 0;
	mTolF = 1.0e-8;
	mTolR = 1.0e-8;
	me2p = 0;

	m_e_init = m_emax - (m_emax - m_emin) * m_Dr;

	this->initialize();
}

// destructor
PM4Sand3D::~PM4Sand3D()
{
}

NDMaterial*
PM4Sand3D::getCopy(const char *type)
{
	if (strcmp(type, "ThreeDimensional") == 0 || strcmp(type, "3D") == 0) {
		PM4Sand3D *clone;
		clone = new PM4Sand3D(this->getTag(), m_Dr, m_G0, m_hpo, massDen, m_P_atm, m_h0, m_emax,
			m_emin, m_nb, m_nd, m_Ado_in, m_z_max_in, m_cz, m_ce, m_phicv, m_nu, m_Cgd, m_Cdr, m_Ckaf, m_Q,
			m_R, m_m, m_Fsed_min, m_p_sedo, m_ng, m_c, mScheme, mTangType, mTolF, mTolR);
		return clone;
	}
	else if (strcmp(type, "PlaneStrain2D") == 0 || strcmp(type, "PlaneStrain") == 0) {
		opserr << "PM4Sand3D is a 3D model and it is not compatible with " << type << ". Use PM4Sand instead." << endln;
		return 0;
	}
	else {
		opserr << "PM4Sand3D::getCopy failed to get copy: " << type << endln;
		return 0;
	}
}

NDMaterial*
PM4Sand3D::getCopy(void)
{
	PM4Sand3D *clone;
	clone = new PM4Sand3D();
	*clone = *this;
	return clone;
}

const char*
PM4Sand3D::getType(void) const
{
	return "ThreeDimensional";
}

int
PM4Sand3D::getOrder(void) const
{
	return 6;
}

int
PM4Sand3D::commitState(void)
{
	Vector dFabric(6);
	this->GetElasticModuli(mSigma, mK, mG, mMcur, mzcum);

	if (me2p && mMcur > mMb && mMb > small) {
		// stress ratio outside the bounding surface: scale back onto it
		double p = one3 * GetTrace(mSigma);
		Vector r = GetDevPart(mSigma);
		r *= (mMb / mMcur / p);
		mSigma = mI1; mSigma *= p;
		mSigma.addVector(1.0, r, p);
		mAlpha = r; mAlpha *= ((mMb - m_m) / mMb);
		mMcur = mMb;
	}

	mAlpha_n = mAlpha;
	mAlpha_in_n = mAlpha_in;
	mAlpha_in_p_n = mAlpha_in_p;
	mAlpha_in_true_n = mAlpha_in_true;
	mAlpha_in_max_n = mAlpha_in_max;
	mAlpha_in_min_n = mAlpha_in_min;
	mSigma_n = mSigma;
	mEpsilon_n = mEpsilon;
	mEpsilonE_n = mEpsilonE;

	// Eqs. 65-66: cumulative and peak fabric
	dFabric = mFabric; dFabric -= mFabric_n;
	// zcum accumulates the absolute change in the fabric magnitude, |d|z||, rather than the norm
	// of dz. This follows FLAC3D's PM4Sand3D (inferred from its zp_zcum output: zcum grows by
	// exactly the zpeak increment while zpeak grows, and stalls where |z| passes its minimum);
	// the manual's Eq. 65 prints dzcum = |dz|.
	mzcum += fabs(GetNorm_Contr(mFabric) - GetNorm_Contr(mFabric_n));
	mzpeak = fmax(GetNorm_Contr(mFabric), mzpeak);
	mFabric_n = mFabric;
	mFabric_in_n = mFabric_in;
	mDGamma_n = mDGamma;
	mVoidRatio = m_e_init - (1 + m_e_init) * GetTrace(mEpsilon);

	GetStiffness(mK, mG, mCe);
	mCep = mCe;
	if (me2p) {
		// evaluate the state-dependent terms (ksi_R, Mb, Md, g) at the committed state for every tangent
		// type; they carry into the next step (C_SR in G), so they must not depend on mTangType
		Vector n(6), R(6), Rdev(6), alphaD(6), b(6);
		double D, nRdev, K_p, h, AlphaAlphaBDotN;
		double Dr = (m_emax - mVoidRatio) / (m_emax - m_emin);
		GetStateDependent(mSigma, mAlpha, mAlpha_in, mAlpha_in_p, mFabric, mFabric_in, mG, mzcum, mzpeak, mpzp,
			Dr, n, D, R, Rdev, nRdev, K_p, alphaD, h, b, AlphaAlphaBDotN);
		if (mTangType == 1 && mDGamma > 0.0)
			mCep = GetElastoPlasticTangent(mSigma, mCe, R, n, K_p);
	}
	mCep_Consistent = mCe;

	mTracker(0) = mMcur;
	mTracker(1) = mMb;
	mTracker(2) = mMd;
	mTracker(3) = mKsi;
	mTracker(4) = mLodeG;
	mTracker(5) = mzcum;
	mTracker(6) = mzpeak;
	saveCommittedAux();
	return 0;
}

// The trial integration updates the elastic moduli, the surface/state trackers and the pzp/zxp
// history in place. Keep committed copies and restore them before every trial, so that repeated
// setTrialStrain calls within one step (Newton iterations) give the same result as a single call.
void PM4Sand3D::saveCommittedAux(void)
{
	mCe_n = mCe;
	mCep_n = mCep;
	mK_n = mK; mG_n = mG;
	mpzp_n = mpzp; mzxp_n = mzxp; m_pzpFlag_n = m_pzpFlag;
	mMb_n = mMb; mMd_n = mMd; mMcur_n = mMcur; mKsi_n = mKsi; mLodeG_n = mLodeG;
}

void PM4Sand3D::restoreCommittedAux(void)
{
	mCe = mCe_n;
	mCep = mCep_n;
	mK = mK_n; mG = mG_n;
	mpzp = mpzp_n; mzxp = mzxp_n; m_pzpFlag = m_pzpFlag_n;
	mMb = mMb_n; mMd = mMd_n; mMcur = mMcur_n; mKsi = mKsi_n; mLodeG = mLodeG_n;
}

int PM4Sand3D::revertToLastCommit(void)
{
	restoreCommittedAux();
	mEpsilon = mEpsilon_n;
	mEpsilonE = mEpsilonE_n;
	mSigma = mSigma_n;
	mAlpha = mAlpha_n;
	mAlpha_in = mAlpha_in_n;
	mAlpha_in_p = mAlpha_in_p_n;
	mAlpha_in_true = mAlpha_in_true_n;
	mAlpha_in_max = mAlpha_in_max_n;
	mAlpha_in_min = mAlpha_in_min_n;
	mFabric = mFabric_n;
	mFabric_in = mFabric_in_n;
	mDGamma = mDGamma_n;
	return 0;
}

int PM4Sand3D::revertToStart(void)
{
	if (ops_InitialStateAnalysis) {
		// do nothing, keep state variables from last step
	}
	else {
		// normal call for revertToStart (not initialStateAnalysis)
		Vector sig(mSigma);
		sig += mSigma_b;
		this->initialize(sig);
	}
	return 0;
}

Response*
PM4Sand3D::setResponse(const char **argv, int argc, OPS_Stream &output)
{
	if (strcmp(argv[0], "stress") == 0 || strcmp(argv[0], "stresses") == 0)
		return new MaterialResponse(this, 1, this->getStress());
	else if (strcmp(argv[0], "strain") == 0 || strcmp(argv[0], "strains") == 0)
		return new MaterialResponse(this, 2, this->getStrain());
	else if (strcmp(argv[0], "state") == 0)
		return new MaterialResponse(this, 3, this->getState());
	else if (strcmp(argv[0], "alpha") == 0 || strcmp(argv[0], "backstressratio") == 0)
		return new MaterialResponse(this, 4, this->getAlpha());
	else if (strcmp(argv[0], "fabric") == 0)
		return new MaterialResponse(this, 5, this->getFabric());
	else if (strcmp(argv[0], "alpha_in") == 0 || strcmp(argv[0], "alphain") == 0)
		return new MaterialResponse(this, 6, this->getAlpha_in());
	else if (strcmp(argv[0], "trackers") == 0 || strcmp(argv[0], "tracker") == 0)
		return new MaterialResponse(this, 7, this->getTracker());
	else if (strcmp(argv[0], "internal") == 0)
		// D, Kp, L, g, c, Mcur, Mb, Md, MdR, hp, Cka, Cin, (a-ain):n, (ad-a):n,
		// ain_xx, ain_yy, ain_zz, ain_xz, a_xx, a_yy, a_zz, a_xz, ain_true_xz, ain_p_xz, zcum, zpeak,
		// C_rev, (a-ain_true):n, raw sqrt(6)tr(n^3), clamped cos3theta, n_xx, n_yy, n_zz, n_xz,
		// z_xx, z_yy, z_zz, z_xz, zIn_xx, zIn_xz, zxp, pzp
		return new MaterialResponse(this, 8, mDbg);
	else
		return 0;
}

int
PM4Sand3D::getResponse(int responseID, Information &matInfo)
{
	switch (responseID) {
	case -1:
		return -1;
	case 1:
		if (matInfo.theVector != 0)
			*(matInfo.theVector) = getStress();
		return 0;
	case 2:
		if (matInfo.theVector != 0)
			*(matInfo.theVector) = getStrain();
		return 0;
	case 3:
		if (matInfo.theVector != 0)
			*(matInfo.theVector) = getState();
		return 0;
	case 4:
		if (matInfo.theVector != 0)
			*(matInfo.theVector) = getAlpha();
		return 0;
	case 5:
		if (matInfo.theVector != 0)
			*(matInfo.theVector) = getFabric();
		return 0;
	case 6:
		if (matInfo.theVector != 0)
			*(matInfo.theVector) = getAlpha_in();
		return 0;
	case 7:
		if (matInfo.theVector != 0)
			*(matInfo.theVector) = getTracker();
		return 0;
	case 8:
		if (matInfo.theVector != 0) {
			// Voigt order 11 22 33 12 23 13: xx, yy, zz, xz
			const int idx[4] = { 0, 1, 2, 5 };
			for (int i = 0; i < 4; i++) {
				mDbg(14 + i) = mAlpha_in(idx[i]);
				mDbg(18 + i) = mAlpha(idx[i]);
			}
			mDbg(22) = mAlpha_in_true(5);
			mDbg(23) = mAlpha_in_p(5);
			mDbg(24) = mzcum;
			mDbg(25) = mzpeak;
			for (int i = 0; i < 4; i++)
				mDbg(34 + i) = mFabric(idx[i]);
			mDbg(38) = mFabric_in(0);
			mDbg(39) = mFabric_in(5);
			mDbg(40) = mzxp;
			mDbg(41) = mpzp;
			*(matInfo.theVector) = mDbg;
		}
		return 0;
	default:
		return -1;
	}
}

int
PM4Sand3D::PackData(Vector& data, bool pack)
{
	double* dbl[] = {
		&m_Dr, &m_G0, &m_hpo, &massDen, &m_P_atm, &m_h0, &m_emax, &m_emin, &m_e_init, &m_nb, &m_nd,
		&m_Ado, &m_Ado_in, &m_z_max, &m_z_max_in, &m_cz, &m_ce, &m_phicv, &m_Mc, &m_nu, &m_Cgd, &m_Cdr,
		&m_Ckaf, &m_Q, &m_R, &m_m, &m_Fsed_min, &m_p_sedo, &m_ng, &m_c,
		&mTolF, &mTolR, &m_Pmin, &m_Pmin2,
		&mDGamma, &mDGamma_n, &mK, &mG, &mVoidRatio, &mKp, &mzcum, &mzpeak, &mpzp, &mzxp,
		&mMb, &mMd, &mMcur, &mKsi, &mLodeG, &mCsrInit };
	int* ints[] = { &m_FirstCall, &m_PostShake, &mScheme, &mTangType, &me2p };
	Vector* vecs[] = {
		&mEpsilon, &mEpsilon_n, &mSigma, &mSigma_n, &mSigma_b, &mEpsilonE, &mEpsilonE_n,
		&mAlpha, &mAlpha_n, &mAlpha_in, &mAlpha_in_n, &mAlpha_in_p, &mAlpha_in_p_n,
		&mAlpha_in_true, &mAlpha_in_true_n, &mAlpha_in_max, &mAlpha_in_max_n,
		&mAlpha_in_min, &mAlpha_in_min_n, &mFabric, &mFabric_n, &mFabric_in, &mFabric_in_n };
	int nd = sizeof(dbl) / sizeof(double*);
	int ni = sizeof(ints) / sizeof(int*);
	int nv = sizeof(vecs) / sizeof(Vector*);

	int idx = 0;
	if (pack) {
		data(idx++) = this->getTag();
		for (int i = 0; i < nd; i++) data(idx++) = *dbl[i];
		for (int i = 0; i < ni; i++) data(idx++) = *ints[i];
		data(idx++) = m_pzpFlag ? 1.0 : 0.0;
		for (int i = 0; i < nv; i++)
			for (int j = 0; j < 6; j++) data(idx++) = (*vecs[i])(j);
	}
	else {
		this->setTag((int)data(idx++));
		for (int i = 0; i < nd; i++) *dbl[i] = data(idx++);
		for (int i = 0; i < ni; i++) *ints[i] = (int)data(idx++);
		m_pzpFlag = (data(idx++) != 0.0);
		for (int i = 0; i < nv; i++)
			for (int j = 0; j < 6; j++) (*vecs[i])(j) = data(idx++);
	}
	return idx;
}

int
PM4Sand3D::sendSelf(int commitTag, Channel &theChannel)
{
	static Vector data(PM4SAND3D_DATASIZE);
	data.Zero();
	PackData(data, true);

	int res = theChannel.sendVector(this->getDbTag(), commitTag, data);
	if (res < 0) {
		opserr << "WARNING: PM4Sand3D::sendSelf - failed to send vector to channel" << endln;
		return -1;
	}
	return 0;
}

int
PM4Sand3D::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
	static Vector data(PM4SAND3D_DATASIZE);

	int res = theChannel.recvVector(this->getDbTag(), commitTag, data);
	if (res < 0) {
		opserr << "WARNING: PM4Sand3D::recvSelf - failed to receive vector from channel" << endln;
		return -1;
	}
	PackData(data, false);

	GetStiffness(mK, mG, mCe);
	mCep = mCe;
	mCep_Consistent = mCe;
	saveCommittedAux();
	return 0;
}

void PM4Sand3D::Print(OPS_Stream &s, int flag)
{
	s << "PM4Sand3D Material, tag: " << this->getTag() << endln;
	s << "Type: " << this->getType() << endln;
	s << "  Dr = " << m_Dr << ", G0 = " << m_G0 << ", hpo = " << m_hpo << ", rho = " << massDen << endln;
	s << "  P_atm = " << m_P_atm << ", h0 = " << m_h0 << ", emax = " << m_emax << ", emin = " << m_emin << endln;
	s << "  nb = " << m_nb << ", nd = " << m_nd << ", Ado = " << m_Ado << ", z_max = " << m_z_max << endln;
	s << "  cz = " << m_cz << ", ce = " << m_ce << ", phi_cv = " << m_phicv << ", nu = " << m_nu << endln;
	s << "  Cgd = " << m_Cgd << ", Cdr = " << m_Cdr << ", Ckaf = " << m_Ckaf << ", Q = " << m_Q << ", R = " << m_R << endln;
	s << "  m = " << m_m << ", Fsed_min = " << m_Fsed_min << ", p_sedo = " << m_p_sedo << ", ng = " << m_ng
		<< ", c = " << (m_c > 0 ? m_c : -1.0) << endln;
}

int
PM4Sand3D::setParameter(const char **argv, int argc, Parameter &param)
{
	if (argc < 2)
		return -1;

	int theMaterialTag;
	theMaterialTag = atoi(argv[1]);

	if (theMaterialTag == this->getTag()) {

		if (strcmp(argv[0], "updateMaterialStage") == 0) {     // enforce elastic/elastoplastic response
			return param.addObject(1, this);
		}
		else if (strcmp(argv[0], "materialState") == 0) {      // enforce elastic/elastoplastic response
			return param.addObject(5, this);
		}
		else if (strcmp(argv[0], "IntegrationScheme") == 0) {  // change integration scheme
			return param.addObject(2, this);
		}
		else if ((strcmp(argv[0], "refShearModulus") == 0) ||
			(strcmp(argv[0], "ShearModulus") == 0)) {          // change G0
			param.setValue(m_G0);
			return param.addObject(6, this);
		}
		else if (strcmp(argv[0], "poissonRatio") == 0) {       // change nu
			param.setValue(m_nu);
			return param.addObject(7, this);
		}
		else if (strcmp(argv[0], "FirstCall") == 0) {          // re-initialize, erase fabric
			return param.addObject(8, this);
		}
		else if (strcmp(argv[0], "voidRatio") == 0) {          // change e_init
			return param.addObject(9, this);
		}
		else if (strcmp(argv[0], "PostShake") == 0) {          // activate post shaking reconsolidation
			return param.addObject(13, this);
		}
	}
	return -1;
}

int
PM4Sand3D::updateParameter(int responseID, Information &info)
{
	// called updateMaterialStage in tcl file
	if (responseID == 1) {
		me2p = info.theInt;
	}
	// called materialState in tcl file
	else if (responseID == 5) {
		me2p = (int)info.theDouble;
	}
	// called update IntegrationScheme
	else if (responseID == 2) {
		mScheme = (int)info.theDouble;
	}
	// called update refShearModulus
	else if (responseID == 6 || responseID == 7) {
		if (responseID == 6) m_G0 = info.theDouble;   // refShearModulus
		else m_nu = info.theDouble;                   // poissonRatio
		// refresh the committed moduli so the change applies from the next trial (they are restored there)
		GetElasticModuli(mSigma_n, mK, mG, mMcur, mzcum);
		GetStiffness(mK, mG, mCe);
		if (mTangType != 1 || !me2p) mCep = mCe;
		saveCommittedAux();
	}
	// called update FirstCall: re-initialize back-stress history and erase fabric
	else if (responseID == 8) {
		Vector sig(mSigma_n);
		sig += mSigma_b;
		initialize(sig);
		m_FirstCall = 1;
		if (debugFlag)
			opserr << this->getTag() << " initialize" << endln;
	}
	// called update voidRatio
	else if (responseID == 9) {
		double eps_v = GetTrace(mEpsilon);
		m_e_init = (info.theDouble + eps_v) / (1 - eps_v);
	}
	// called PostShake
	else if (responseID == 13) {
		m_PostShake = 1;
		GetElasticModuli(mSigma, mK, mG, mMcur, mzcum);
		GetStiffness(mK, mG, mCe);
		saveCommittedAux();
		if (debugFlag)
			opserr << this->getTag() << " activate post shaking reconsolidation" << endln;
	}
	else {
		return -1;
	}

	return 0;
}

// Initialize the state of the model from the current stress (Table 3.3)
int
PM4Sand3D::initialize(Vector initStress)
{
	double p0 = one3 * GetTrace(initStress);
	// minimum p' (Section 3.2)
	m_Pmin = fmax(p0 / 200.0, m_P_atm / 200.0);
	// p_min2 for C_pmin and C_pmin2
	m_Pmin2 = m_Pmin * 10.0;

	if (p0 < m_Pmin) {
		// initial p is small, set p to p_min and store the difference (mSigma_b),
		// the difference is added to the stress returned to the element
		mSigma_n = mI1; mSigma_n *= m_Pmin;
		mSigma_b = initStress; mSigma_b -= mSigma_n;
		p0 = m_Pmin;
		mAlpha_n.Zero();
	}
	else {
		mSigma_n = initStress;
		mSigma_b.Zero();
		mAlpha_n = GetDevPart(initStress); mAlpha_n /= p0;
	}

	double ksi = GetKsi(m_Dr, p0);
	mKsi = ksi;
	// Table 4.2: z_max = 0.7 exp(-6.1 ksi_Ro) <= 20
	m_z_max = (m_z_max_in < 0) ? fmin(0.7 * exp(-6.1 * ksi), 20.0) : m_z_max_in;

	// initial Lode angle from stress invariants
	Vector s = GetDevPart(mSigma_n);
	double sNorm = GetNorm_Contr(s);
	double cos3t = 1.0;
	if (sNorm > small * p0) {
		s /= sNorm;
		cos3t = GetLodeAngle(s);
	}
	double c = GetLodeC(ksi);
	mLodeG = GetLodeG(cos3t, c);
	GetSurfaces(ksi, mLodeG, mMb, mMd);

	if (m_Ado_in < 0) {
		// Eq. 56 is derived for triaxial (compression) loading, so it uses Mb and Md at g = 1 together with
		// Mc. Using the initial Lode angle here made Ado negative for Ko > 1 (initial state on the
		// extension side, Mb < Mc), which turned contraction into dilation. For Ko <= 1, g = 1 initially,
		// so this is unchanged.
		double MbTC, MdTC;
		GetSurfaces(ksi, 1.0, MbTC, MdTC);
		if (ksi < 0.0 && fabs(MbTC - MdTC) > small) {
			// dense of critical (Eq. 56)
			double sinb = fmin(3.0 * MbTC / (6.0 + MbTC), 1.0);
			double sinc = fmin(3.0 * m_Mc / (6.0 + m_Mc), 1.0);
			m_Ado = 3.125 * (asin(sinb) - asin(sinc)) / (MbTC - MdTC);
		}
		else {
			// loose of critical (Table 3.3)
			m_Ado = 1.04;
		}
	}
	else
		m_Ado = m_Ado_in;

	// check if initial stresses are inside the bounding/dilatancy surface
	double Mcut = fmax(mMb, mMd);
	double Mfin = root32 * GetNorm_Contr(GetDevPart(mSigma_n)) / p0;
	if (Mfin > Mcut)
	{
		Vector r = GetDevPart(mSigma_n);
		r *= (Mcut / Mfin / p0);
		// scale the shear stress and store the difference (mSigma_b) which is added
		// to the stress returned to the element to maintain global equilibrium
		mSigma_n = mI1; mSigma_n *= p0;
		mSigma_n.addVector(1.0, r, p0);
		mSigma_b = initStress; mSigma_b -= mSigma_n;
		mAlpha_n = r; mAlpha_n *= ((Mcut - m_m) / Mcut);
		Mfin = Mcut;
	}

	// normalization of C_SR (Eq. 31)
	double Mref = (ksi <= 0.0) ? mMb : mMd;
	mCsrInit = 1.0 - m_Csr0 * fmin(1.0, pow(Mfin / Mref, m_msr));
	mMcur = Mfin;

	mzcum = 0.0;
	mzpeak = m_z_max / 100000.0;
	mSigma = mSigma_n;
	GetElasticModuli(mSigma_n, mK, mG, mMcur, mzcum);
	GetStiffness(mK, mG, mCe);
	mCep = mCe;
	mCep_Consistent = mCe;
	mKp = 100.0 * mG;
	mDGamma = mDGamma_n = 0.0;
	mAlpha = mAlpha_n;
	mAlpha_in = mAlpha_in_n = mAlpha_n;
	mAlpha_in_p = mAlpha_in_p_n = mAlpha_n;
	mAlpha_in_true = mAlpha_in_true_n = mAlpha_n;
	mAlpha_in_max = mAlpha_in_max_n = mAlpha_n;
	mAlpha_in_min = mAlpha_in_min_n = mAlpha_n;
	mFabric.Zero();
	mFabric_n.Zero();
	mFabric_in.Zero();
	mFabric_in_n.Zero();
	mTracker.Zero();
	mpzp = fmax(p0, m_Pmin) / 100.0;
	mzxp = 0.0;
	m_pzpFlag = true;
	saveCommittedAux();
	return 0;
}

// Initialize PM4Sand3D material parameters at construction (stresses remain zero)
int
PM4Sand3D::initialize()
{
	m_Pmin = m_P_atm / 200.0;
	m_Pmin2 = m_Pmin * 10.0;

	double ksi = GetKsi(m_Dr, m_P_atm);
	mKsi = ksi;
	m_z_max = (m_z_max_in < 0) ? fmin(0.7 * exp(-6.1 * ksi), 20.0) : m_z_max_in;
	mLodeG = 1.0;
	GetSurfaces(ksi, mLodeG, mMb, mMd);
	m_Ado = (m_Ado_in < 0) ? 1.04 : m_Ado_in;
	mCsrInit = 1.0;
	mMcur = 0.0;

	mzcum = 0.0;
	mzpeak = m_z_max / 100000.0;
	mpzp = m_P_atm / 100.0;
	mzxp = 0.0;
	m_pzpFlag = true;
	mDGamma = mDGamma_n = 0.0;
	mKp = 0.0;
	mVoidRatio = m_e_init;
	mTracker.Zero();

	Vector sig(mI1);
	sig *= m_P_atm;
	GetElasticModuli(sig, mK, mG);
	GetStiffness(mK, mG, mCe);
	mCep = mCe;
	mCep_Consistent = mCe;
	saveCommittedAux();

	return 0;
}

int
PM4Sand3D::setTrialStrain(const Vector &strain_from_element)
{
	// -1.0 is for geotechnical sign convention
	mEpsilon = strain_from_element; mEpsilon *= (-1.0);
	integrate();
	return 0;
}

// unused trial strain functions
int
PM4Sand3D::setTrialStrain(const Vector &v, const Vector &r)
{
	return this->setTrialStrain(v);
}

// send back the state parameters to the recorders
const Vector
PM4Sand3D::getState()
{
	Vector result(28);
	result.Assemble(mEpsilonE_n, 0, 1.0);
	result.Assemble(mAlpha_n, 6, 1.0);
	result.Assemble(mFabric_n, 12, 1.0);
	result.Assemble(mAlpha_in_n, 18, 1.0);
	result(24) = mVoidRatio;
	result(25) = mDGamma_n;
	result(26) = mG;
	result(27) = mKp;
	return result;
}

const Vector
PM4Sand3D::getAlpha()
{
	return mAlpha_n;
}

const Vector
PM4Sand3D::getFabric()
{
	return mFabric_n;
}

const Vector
PM4Sand3D::getAlpha_in()
{
	return mAlpha_in_n;
}

// [Mcur, Mb, Md, ksi_R, g, z_cum, z_peak]
const Vector
PM4Sand3D::getTracker()
{
	return mTracker;
}

double
PM4Sand3D::getKp()
{
	return mKp;
}

double
PM4Sand3D::getG()
{
	return mG;
}

double
PM4Sand3D::getDGamma()
{
	return mDGamma_n;
}

const Matrix&
PM4Sand3D::getTangent()
{
	if (mTangType == 0)
		return mCe;
	else if (mTangType == 1)
		return mCep;
	else
		return mCep_Consistent;
}

const Matrix&
PM4Sand3D::getInitialTangent()
{
	return mCe;
}

const Vector&
PM4Sand3D::getStress()
{
	// -1.0 is for geotechnical sign convention
	mSigma_r = mSigma; mSigma_r += mSigma_b; mSigma_r *= (-1.0);
	return mSigma_r;
}

const Vector&
PM4Sand3D::getStrain()
{
	// -1.0 is for geotechnical sign convention
	mEpsilon_r = mEpsilon; mEpsilon_r *= (-1.0);
	return mEpsilon_r;
}

const Vector&
PM4Sand3D::getElasticStrain()
{
	// -1.0 is for geotechnical sign convention
	mEpsilonE_r = mEpsilonE; mEpsilonE_r *= (-1.0);
	return mEpsilonE_r;
}

// -------------------------------------------------------------------------------------------------------
/*************************************************************/
// Plastic Integrator
/*************************************************************/
void PM4Sand3D::integrate()
{
	// The first elastoplastic call initializes back-stress ratio history and fabric
	// terms from the current state of stress (Table 3.3, FirstCall = 0)
	if (me2p && m_FirstCall == 0) {
		Vector sig(mSigma_n);
		sig += mSigma_b;
		initialize(sig);
		m_FirstCall = 1;
	}
	restoreCommittedAux();

	mAlpha = mAlpha_n;
	mAlpha_in = mAlpha_in_n;
	mAlpha_in_true = mAlpha_in_true_n;
	mAlpha_in_p = mAlpha_in_p_n;
	mAlpha_in_max = mAlpha_in_max_n;
	mAlpha_in_min = mAlpha_in_min_n;
	mFabric = mFabric_n;
	mFabric_in = mFabric_in_n;

	Vector n_tr(6), tmp0(6), tmp1(6);
	// n_tr = GetNormalToYield(mSigma_n + mCe*(mEpsilon - mEpsilon_n), mAlpha);
	tmp0 = mSigma_n; tmp1 = mEpsilon; tmp1 -= mEpsilon_n;
	tmp0.addMatrixVector(1.0, mCe, tmp1, 1.0);
	GetNormalToYield(tmp0, mAlpha, n_tr);

	// loading reversal check (Eq. 26)
	tmp1 = mAlpha; tmp1 -= mAlpha_in_true;
	static double cR0 = -1.0;   // PM4_AINR (see below): the check ignores the offset it creates
	if (cR0 < 0.0) { const char* e = getenv("PM4_AINR"); cR0 = e ? atof(e) : 0.0; }
	if ((DoubleDot2_2_Contr(tmp1, n_tr) < -1.01 * cR0 * root23 * m_m) && me2p) {
		// DIAGNOSTIC (temporary): env PM4_AINC = c shifts the alpha used for alpha_in back
		// along (r - alpha) by c, to emulate FLAC3D's alpha_in lag at reversals.
		static double cLag = -1.0;
		if (cLag < 0.0) { const char* e = getenv("PM4_AINC"); cLag = e ? atof(e) : 0.0; }
		Vector aRev(mAlpha);
		// DIAGNOSTIC (temporary): env PM4_AINR = c sets alpha_in = alpha + c root23 m n_tr, i.e. c times
		// the yield surface radius along the new loading direction (FLAC3D's lag, step-size independent).
		static double cR = -1.0;
		if (cR < 0.0) { const char* e = getenv("PM4_AINR"); cR = e ? atof(e) : 0.0; }
		if (cR > 0.0)
			aRev.addVector(1.0, n_tr, cR * root23 * m_m);
		if (cLag > 0.0) {
			double pr = one3 * GetTrace(mSigma_n);
			if (pr > m_Pmin) {
				for (int ii = 0; ii < 6; ii++) {
					double rii = (ii < 3) ? (mSigma_n(ii) - pr) / pr : mSigma_n(ii) / pr;
					aRev(ii) = mAlpha(ii) - cLag * (rii - mAlpha(ii));
				}
			}
		}
		mAlpha_in_p = mAlpha_in;
		mAlpha_in_true = aRev;
		mFabric_in = mFabric;
		// update pzp at reversals: only when |z| p exceeds its previous peak and p > pzp (the
		// first reversal always sets it). In undrained loading pzp stays near the consolidation
		// p, which matches the FLAC3D implementation (zp_pzp in its zone output).
		double p = one3 * GetTrace(mSigma_n);
		p = (p <= m_Pmin) ? (m_Pmin) : p;
		double zxpTemp = GetNorm_Contr(mFabric_n) * p;
		if (((zxpTemp > mzxp) && (p > mpzp)) || m_pzpFlag) {
			mzxp = zxpTemp;
			mpzp = p;
			m_pzpFlag = false;
		}
		// track the initial back-stress ratio history (Section 2.5)
		for (int ii = 0; ii < 6; ii++) {
			if (mAlpha_in(ii) > 0.0)
				// minimum positive value
				mAlpha_in_min(ii) = fmin(mAlpha_in_min(ii), aRev(ii));
			else
				// maximum negative value
				mAlpha_in_max(ii) = fmax(mAlpha_in_max(ii), aRev(ii));
		}
		// apparent initial back-stress ratio (Fig. 2.11). A component loaded away from zero
		// follows the min/max history; a component loaded toward zero takes the current
		// value (alpha_in_true). This matches FLAC3D PM4Sand3D output.
		// The loading direction of each component is taken from how the stress ratio moves in this
		// step (r_trial - r_n). n_tr is used only for components that barely move: with small strain
		// steps the trial stress has not yet crossed the yield surface at the reversal step, so n_tr
		// still points along the previous loading direction and would misclassify components
		// (seen at Ko = 0.5, where the large normal terms of alpha - alpha_in_true trigger the
		// reversal on the first unloading step).
		Vector dirIn(n_tr);
		{
			double pt = one3 * GetTrace(tmp0), pn = one3 * GetTrace(mSigma_n);
			if (pt > m_Pmin && pn > m_Pmin) {
				Vector dr(6);
				for (int ii = 0; ii < 6; ii++)
					dr(ii) = (ii < 3) ? (tmp0(ii) - pt) / pt - (mSigma_n(ii) - pn) / pn : tmp0(ii) / pt - mSigma_n(ii) / pn;
				double drn = GetNorm_Contr(dr);
				if (drn > small)
					for (int ii = 0; ii < 6; ii++)
						if (fabs(dr(ii)) > 0.05 * drn) dirIn(ii) = dr(ii);
			}
		}
		for (int ii = 0; ii < 6; ii++) {
			if (dirIn(ii) * mAlpha(ii) > 0.0) {
				if (dirIn(ii) > 0.0)
					// positive loading direction
					mAlpha_in(ii) = fmax(0.0, mAlpha_in_min(ii));
				else
					// negative loading direction
					mAlpha_in(ii) = fmin(0.0, mAlpha_in_max(ii));
			}
			else
				mAlpha_in(ii) = aRev(ii);
		}
	}

	if (me2p == 0) {
		// Force elastic response
		elastic_integrator(mSigma_n, mEpsilon_n, mEpsilonE_n, mEpsilon, mEpsilonE, mSigma, mAlpha,
			mVoidRatio, mG, mK, mCe, mCep, mCep_Consistent);
	}
	else {
		// ElastoPlastic response, explicit schemes
		explicit_integrator(mSigma_n, mEpsilon_n, mEpsilonE_n, mAlpha_n, mFabric_n, mAlpha_in,
			mAlpha_in_p, mEpsilon, mEpsilonE, mSigma, mAlpha, mFabric, mDGamma, mVoidRatio, mG,
			mK, mCe, mCep, mCep_Consistent);
	}
	// DIAGNOSTIC (temporary): env PM4_NANCHK reports trials that end with a non-finite stress
	static int nanChk = -1, nanCount = 0;
	if (nanChk < 0) nanChk = getenv("PM4_NANCHK") ? 1 : 0;
	if (nanChk && nanCount < 20) {
		bool bad = false;
		for (int i = 0; i < 6; i++) if (!(fabs(mSigma(i)) < 1e30)) bad = true;
		if (bad) {
			nanCount++;
			Vector de(mEpsilon); de -= mEpsilon_n;
			opserr << "PM4Sand3D NaN #" << nanCount << " tag " << this->getTag() << " scheme " << (int)mScheme
				<< "\n  dEps   " << de << "  sig_n  " << mSigma_n << "  alpha_n " << mAlpha_n
				<< "  alphaIn " << mAlpha_in << "  fabric_n " << mFabric_n << "  G " << mG << " K " << mK
				<< " zcum " << mzcum << " zpeak " << mzpeak << " pzp " << mpzp << " Mb " << mMb << " Md " << mMd << endln;
		}
	}
}

// -------------------------------------------------------------------------------------------------------
/*************************************************************/
// Elastic Integrator
/*************************************************************/
void PM4Sand3D::elastic_integrator(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
	const Vector& NextStrain, Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha,
	double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent)
{
	Vector dStrain(6);

	dStrain = NextStrain; dStrain -= CurStrain;
	NextVoidRatio = m_e_init - (1 + m_e_init) * GetTrace(NextStrain);
	NextElasticStrain = CurElasticStrain; NextElasticStrain += dStrain;
	GetElasticModuli(CurStress, K, G);
	GetStiffness(K, G, aC);
	aCep = aC;
	aCep_Consistent = aC;
	NextStress = CurStress; NextStress.addMatrixVector(1.0, aC, dStrain, 1.0);
	double p = one3 * GetTrace(NextStress);
	if (p > m_Pmin) {
		NextAlpha = GetDevPart(NextStress); NextAlpha /= p;
	}
}

// -------------------------------------------------------------------------------------------------------
/*************************************************************/
// Explicit Integrator
/*************************************************************/
void PM4Sand3D::explicit_integrator(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
	const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& alpha_in_p, const Vector& NextStrain,
	Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
	double& NextL, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent)
{
	// function pointer to the integration scheme
	void (PM4Sand3D::*exp_int) (const Vector&, const Vector&, const Vector&, const Vector&, const Vector&, const Vector&,
		const Vector&, const Vector&, Vector&, Vector&, Vector&, Vector&, double&, double&, double&, double&,
		Matrix&, Matrix&, Matrix&);

	switch (mScheme) {
	case INT_ForwardEuler:
		exp_int = &PM4Sand3D::ForwardEuler;
		break;
	case INT_ModifiedEuler:
	case INT_RungeKutta4:
		exp_int = &PM4Sand3D::ModifiedEuler;
		break;
	case INT_MAXSTR_FE:
	case INT_MAXSTR_ME:
	default:
		exp_int = &PM4Sand3D::MaxStrainInc;
		break;
	}

	double elasticRatio, f, fn, dVolStrain;
	Vector dStrain(6), dSigma(6), dDevStrain(6), tmp(6), dElasStrain(6);

	NextVoidRatio = m_e_init - (1 + m_e_init) * GetTrace(NextStrain);
	dStrain = NextStrain; dStrain -= CurStrain;
	NextElasticStrain = CurElasticStrain; NextElasticStrain += dStrain;
	dVolStrain = GetTrace(dStrain);
	dDevStrain = mI1; dDevStrain *= (-one3 * dVolStrain); dDevStrain += dStrain;

	GetStiffness(K, G, aC);
	// dSigma = 2 G de + K dev I
	dSigma = dDevStrain;
	dSigma(3) *= 0.5; dSigma(4) *= 0.5; dSigma(5) *= 0.5;
	dSigma *= (2.0 * G);
	dSigma.addVector(1.0, mI1, K * dVolStrain);
	NextStress = CurStress; NextStress += dSigma;

	f = GetF(NextStress, CurAlpha);
	fn = GetF(CurStress, CurAlpha);

	if (f <= mTolF)
	{
		// This is a pure elastic loading/unloading
		NextAlpha = CurAlpha;
		NextFabric = CurFabric;
		NextL = 0;
		aCep_Consistent = aCep = aC;
		// DIAGNOSTIC (temporary): env PM4_DRAG = 1 emulates FLAC3D, where the yield surface is dragged
		// with the stress point when the stress moves inside it (alpha = r - root23 m (r - alpha)/|r - alpha|).
		static int drag = -1;
		if (drag < 0) { const char* e = getenv("PM4_DRAG"); drag = e ? atoi(e) : 0; }
		if (drag > 0 && f < -mTolF) {
			double p = one3 * GetTrace(NextStress);
			if (p > m_Pmin) {
				Vector d(6);
				for (int i = 0; i < 6; i++)
					d(i) = ((i < 3) ? (NextStress(i) - p) / p : NextStress(i) / p) - CurAlpha(i);
				double dn = GetNorm_Contr(d);
				if (dn > small) {
					for (int i = 0; i < 6; i++)
						NextAlpha(i) = CurAlpha(i) + d(i) * (1.0 - root23 * m_m / dn);
				}
			}
		}
		return;
	}
	else if (fn < -mTolF) {
		// This is a transition from elastic to plastic
		elasticRatio = IntersectionFactor(CurStress, CurStrain, NextStrain, CurAlpha, 0.0, 1.0);
		dElasStrain = dStrain; dElasStrain *= elasticRatio;
		dSigma = DoubleDot4_2(aC, dElasStrain);
		(this->*exp_int)(CurStress + dSigma, CurStrain + dElasStrain, CurElasticStrain + dElasStrain,
			CurAlpha, CurFabric, alpha_in, alpha_in_p, NextStrain, NextElasticStrain, NextStress, NextAlpha, NextFabric,
			NextL, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
		return;
	}
	else if (fabs(fn) < mTolF) {
		double dSigNorm = GetNorm_Contr(dSigma);
		GetNormalToYield(CurStress, CurAlpha, tmp);
		if (DoubleDot2_2_Contr(tmp, dSigma) / (dSigNorm == 0 ? 1.0 : dSigNorm) > (-sqrt(mTolF))) {
			// This is a pure plastic step
			(this->*exp_int)(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, alpha_in_p, NextStrain,
				NextElasticStrain, NextStress, NextAlpha, NextFabric, NextL, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
			return;
		}
		else {
			// This is an elastic unloading followed by plastic loading
			elasticRatio = IntersectionFactor_Unloading(CurStress, CurStrain, NextStrain, CurAlpha);
			dElasStrain = dStrain; dElasStrain *= elasticRatio;
			dSigma = DoubleDot4_2(aC, dElasStrain);
			(this->*exp_int)(CurStress + dSigma, CurStrain + dElasStrain, CurElasticStrain + dElasStrain,
				CurAlpha, CurFabric, alpha_in, alpha_in_p, NextStrain, NextElasticStrain, NextStress, NextAlpha, NextFabric,
				NextL, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
			return;
		}
	}
	else {
		// This is an illegal stress state! This shouldn't happen.
		if (debugFlag) opserr << "PM4Sand3D : Encountered an illegal stress state! Tag: " << this->getTag()
			<< ", f = " << fn << endln;
		(this->*exp_int)(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, alpha_in_p, NextStrain,
			NextElasticStrain, NextStress, NextAlpha, NextFabric, NextL, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
		return;
	}
}

// -------------------------------------------------------------------------------------------------------
/*************************************************************/
// Increments of stress, back-stress ratio, fabric and plastic strain
// for a strain increment dStrain starting from (stress, alpha, fabric)
/*************************************************************/
void PM4Sand3D::PlasticIncrement(const Vector& stress, const Vector& alpha, const Vector& fabric, const Vector& alpha_in,
	const Vector& alpha_in_p, const double& Dr, const double& G, const double& K, const Vector& dStrain,
	Vector& dSigma, Vector& dAlpha, Vector& dFabric, Vector& dPStrain, double& L)
{
	double D, nRdev, h, AlphaAlphaBDotN, dVolStrain, nr, temp4;
	// scratch storage reused between calls to avoid repeated allocation
	static Vector n(6), R(6), Rdev(6), alphaD(6), b(6), dDevStrain(6), dSigmaE(6), tmp(6);

	dSigma.Zero(); dAlpha.Zero(); dFabric.Zero(); dPStrain.Zero();
	L = 0.0;

	double p = one3 * GetTrace(stress);
	p = (p < m_Pmin) ? m_Pmin : p;

	GetStateDependent(stress, alpha, alpha_in, alpha_in_p, fabric, mFabric_in, G, mzcum, mzpeak, mpzp,
		Dr, n, D, R, Rdev, nRdev, mKp, alphaD, h, b, AlphaAlphaBDotN);

	dVolStrain = GetTrace(dStrain);
	dDevStrain = dStrain;
	dDevStrain.addVector(1.0, mI1, -one3 * dVolStrain);
	// elastic trial increment: 2 G de + K dev I
	dSigmaE = dDevStrain;
	dSigmaE(3) *= 0.5; dSigmaE(4) *= 0.5; dSigmaE(5) *= 0.5;
	dSigmaE *= (2.0 * G);
	dSigmaE.addVector(1.0, mI1, K * dVolStrain);

	// n is deviatoric, so n:r = n:sigma / p
	nr = DoubleDot2_2_Contr(n, stress) / p;
	// Eq. 40 denominator: Kp + 2G (B - C tr n^3) - K D n:r
	temp4 = mKp + 2.0 * G * nRdev - K * D * nr;
	if (fabs(temp4) < small) {
		// neutral loading
		dPStrain = dStrain;
		return;
	}

	// Eq. 40: loading index
	L = (2.0 * G * DoubleDot2_2_Mixed(n, dDevStrain) - nr * K * dVolStrain) / temp4;
	mDbg(2) = L;
	if (L < 0.0) {
		if (debugFlag)
			opserr << "PM4Sand3D: L = " << L << " is smaller than 0" << endln;
		dSigma = dSigmaE;
		return;
	}

	// Eq. 41: dSigma = 2G de + K dev I - <L> (2G R' + K D I)
	dSigma = dSigmaE;
	dSigma.addVector(1.0, Rdev, -L * 2.0 * G);
	dSigma.addVector(1.0, mI1, -L * K * D);

	// Eq. 64: fabric evolution, only when (alpha_d - alpha):n < 0 and dilating
	tmp = alphaD; tmp -= alpha;
	if (DoubleDot2_2_Contr(tmp, n) < 0.0) {
		dFabric = n; dFabric *= m_z_max; dFabric += fabric;
		// DIAGNOSTIC (temporary): env PM4_ZDEN = c replaces the Eq. 64 denominator by 1 + zcum/c
		static double zDen = -1.0;
		if (zDen < 0.0) { const char* e = getenv("PM4_ZDEN"); zDen = e ? atof(e) : 0.0; }
		double den = (zDen > 0.0) ? 1.0 + mzcum / zDen : 1.0 + Macauley(mzcum / (2.0 * root2 * m_z_max) - 1.0);
		dFabric *= (-1.0 * m_cz / den * L * MacauleyIndex(-D));
	}

	// plastic strain (covariant) and back-stress ratio increments (Eq. 42)
	dPStrain = R;
	dPStrain(3) *= 2.0; dPStrain(4) *= 2.0; dPStrain(5) *= 2.0;
	dPStrain *= L;
	dAlpha = b; dAlpha *= (two3 * L * h);
}

// -------------------------------------------------------------------------------------------------------
/*************************************************************/
// Forward-Euler Integrator
/*************************************************************/
void PM4Sand3D::ForwardEuler(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
	const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& alpha_in_p, const Vector& NextStrain,
	Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
	double& NextL, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent)
{
	// scratch storage reused between calls to avoid repeated allocation
	static Vector dStrain(6), dSigma(6), dAlpha(6), dFabric(6), dPStrain(6);

	this->GetElasticModuli(CurStress, K, G, mMcur, mzcum);
	double CurVoidRatio = m_e_init - (1 + m_e_init) * GetTrace(CurStrain);
	double CurDr = (m_emax - CurVoidRatio) / (m_emax - m_emin);
	NextVoidRatio = m_e_init - (1 + m_e_init) * GetTrace(NextStrain);
	dStrain = NextStrain; dStrain -= CurStrain;
	NextElasticStrain = CurElasticStrain; NextElasticStrain += dStrain;

	PlasticIncrement(CurStress, CurAlpha, CurFabric, alpha_in, alpha_in_p, CurDr, G, K, dStrain,
		dSigma, dAlpha, dFabric, dPStrain, NextL);
	mDGamma = NextL;

	NextFabric = CurFabric; NextFabric += dFabric;
	NextElasticStrain -= dPStrain;
	NextStress = CurStress; NextStress += dSigma;
	NextAlpha = CurAlpha; NextAlpha += dAlpha;
	Stress_Correction(NextStress, NextAlpha, alpha_in, alpha_in_p, NextFabric, NextVoidRatio);
}

// -------------------------------------------------------------------------------------------------------
/*************************************************************/
// Integrator Constraining Maximum Strain Increment
/*************************************************************/
void PM4Sand3D::MaxStrainInc(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
	const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& alpha_in_p, const Vector& NextStrain,
	Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
	double& NextL, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent)
{
	// function pointer to the integration scheme
	void (PM4Sand3D::*exp_int) (const Vector&, const Vector&, const Vector&, const Vector&, const Vector&, const Vector&,
		const Vector&, const Vector&, Vector&, Vector&, Vector&, Vector&, double&, double&, double&, double&,
		Matrix&, Matrix&, Matrix&);

	if (mScheme == INT_MAXSTR_FE)
		exp_int = &PM4Sand3D::ForwardEuler;
	else
		exp_int = &PM4Sand3D::ModifiedEuler;

	Vector StrainInc(6); StrainInc = NextStrain; StrainInc -= CurStrain;
	double maxInc = StrainInc(0);
	for (int ii = 1; ii < 6; ii++)
		if (fabs(StrainInc(ii)) > fabs(maxInc))
			maxInc = StrainInc(ii);

	if (fabs(maxInc) > maxStrainInc) {
		int numSteps = (int)floor(fabs(maxInc) / maxStrainInc) + 1;
		StrainInc /= (double)numSteps;

		Vector cStress(CurStress), cStrain(CurStrain), cAlpha(CurAlpha), cFabric(CurFabric), cEStrain(CurElasticStrain);
		Vector nStrain(6);

		for (int ii = 1; ii <= numSteps; ii++)
		{
			nStrain = cStrain; nStrain += StrainInc;
			(this->*exp_int)(cStress, cStrain, cEStrain, cAlpha, cFabric, alpha_in, alpha_in_p, nStrain, NextElasticStrain,
				NextStress, NextAlpha, NextFabric, NextL, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
			cStress = NextStress; cStrain = nStrain; cEStrain = NextElasticStrain; cAlpha = NextAlpha; cFabric = NextFabric;
		}
	}
	else {
		(this->*exp_int)(CurStress, CurStrain, CurElasticStrain, CurAlpha, CurFabric, alpha_in, alpha_in_p, NextStrain,
			NextElasticStrain, NextStress, NextAlpha, NextFabric, NextL, NextVoidRatio, G, K, aC, aCep, aCep_Consistent);
	}
}

// -------------------------------------------------------------------------------------------------------
/*************************************************************/
// Modified-Euler Integrator with error control
/*************************************************************/
void PM4Sand3D::ModifiedEuler(const Vector& CurStress, const Vector& CurStrain, const Vector& CurElasticStrain,
	const Vector& CurAlpha, const Vector& CurFabric, const Vector& alpha_in, const Vector& alpha_in_p, const Vector& NextStrain,
	Vector& NextElasticStrain, Vector& NextStress, Vector& NextAlpha, Vector& NextFabric,
	double& NextL, double& NextVoidRatio, double& G, double& K, Matrix& aC, Matrix& aCep, Matrix& aCep_Consistent)
{
	double NextDr, p, curStepError, q, stressNorm, L1, L2;
	// scratch storage reused between calls to avoid repeated allocation
	static Vector dStrain(6), dStrainFull(6), tmp0(6), tmp1(6), tmp2(6);
	static Vector nStress(6), nAlpha(6), nFabric(6);
	static Vector dSigma1(6), dSigma2(6), dAlpha1(6), dAlpha2(6), dFabric1(6), dFabric2(6), dPStrain1(6), dPStrain2(6);
	double T = 0.0, dT = 1.0, dT_min = 1e-4, TolE = 1e-5;

	dStrainFull = NextStrain; dStrainFull -= CurStrain;
	NextElasticStrain = CurElasticStrain; NextElasticStrain += dStrainFull;
	NextStress = CurStress;
	NextAlpha = CurAlpha;
	NextFabric = CurFabric;

	p = one3 * GetTrace(CurStress);
	if (p < m_Pmin / 5.0)
	{
		if (debugFlag)
			opserr << "Tag = " << this->getTag() << " : p < pmin / 5, should not happen" << endln;
		NextStress.addVector(1.0, mI1, m_Pmin / 5.0 - p);
	}

	while (T < 1.0)
	{
		this->GetElasticModuli(NextStress, K, G, mMcur, mzcum);

		tmp0 = dStrainFull; tmp0 *= T; tmp0 += CurStrain;
		NextVoidRatio = m_e_init - (1 + m_e_init) * GetTrace(tmp0);
		NextDr = (m_emax - NextVoidRatio) / (m_emax - m_emin);
		dStrain = dStrainFull; dStrain *= dT;
		// the last sub-step can be shorter than dT_min (dT = 1 - T); treat it as a minimum step, otherwise a
		// rejected step is retried with the same size forever
		bool atMin = (dT <= dT_min * (1.0 + 1.0e-10));

		// Calc Delta 1
		PlasticIncrement(NextStress, NextAlpha, NextFabric, alpha_in, alpha_in_p, NextDr, G, K, dStrain,
			dSigma1, dAlpha1, dFabric1, dPStrain1, L1);

		// Calc Delta 2
		tmp0 = NextStress; tmp0 += dSigma1;
		p = one3 * GetTrace(tmp0);
		if (p < 0) {
			if (atMin) {
				if (debugFlag)
					opserr << "PM4Sand3D Delta 1: p < 0" << endln;
				NextElasticStrain = CurElasticStrain; NextElasticStrain += dStrainFull;
				NextStress = CurStress;
				NextAlpha = CurAlpha;
				NextFabric = CurFabric;
				return;
			}
			dT = fmax(0.1 * dT, dT_min);
			dT = fmin(dT, 1 - T);
			continue;
		}
		tmp1 = NextAlpha; tmp1 += dAlpha1;
		tmp2 = NextFabric; tmp2 += dFabric1;
		PlasticIncrement(tmp0, tmp1, tmp2, alpha_in, alpha_in_p, NextDr, G, K, dStrain,
			dSigma2, dAlpha2, dFabric2, dPStrain2, L2);
		NextL = L2;
		mDGamma = L2;

		nStress = dSigma1; nStress += dSigma2; nStress *= 0.5; nStress += NextStress;
		nFabric = dFabric1; nFabric += dFabric2; nFabric *= 0.5; nFabric += NextFabric;
		nAlpha = dAlpha1; nAlpha += dAlpha2; nAlpha *= 0.5; nAlpha += NextAlpha;

		p = one3 * GetTrace(nStress);
		if (p < 0)
		{
			if (atMin) {
				if (debugFlag)
					opserr << "PM4Sand3D Delta 2: p < 0" << endln;
				NextElasticStrain = CurElasticStrain; NextElasticStrain += dStrainFull;
				NextStress = CurStress;
				NextAlpha = CurAlpha;
				NextFabric = CurFabric;
				return;
			}
			dT = fmax(0.1 * dT, dT_min);
			dT = fmin(dT, 1 - T);
			continue;
		}

		stressNorm = GetNorm_Contr(NextStress);
		tmp0 = dSigma2; tmp0 -= dSigma1;
		if (stressNorm < 0.5)
			curStepError = GetNorm_Contr(tmp0);
		else
			curStepError = GetNorm_Contr(tmp0) / (2 * stressNorm);

		if (curStepError > TolE) {
			q = fmax(0.8 * sqrt(TolE / curStepError), 0.1);
			if (atMin) {
				// accept the step at the minimum step size
				tmp0 = dPStrain1; tmp0 += dPStrain2; tmp0 *= 0.5;
				NextElasticStrain -= tmp0;
				NextStress = nStress;
				NextAlpha = nAlpha;
				NextFabric = nFabric;
				Stress_Correction(NextStress, NextAlpha, alpha_in, alpha_in_p, NextFabric, NextVoidRatio);
				T += dT;
			}
			dT = fmax(q * dT, dT_min);
			dT = fmin(dT, 1 - T);
		}
		else {
			tmp0 = dPStrain1; tmp0 += dPStrain2; tmp0 *= 0.5;
			NextElasticStrain -= tmp0;
			NextStress = nStress;
			NextAlpha = nAlpha;
			NextFabric = nFabric;
			Stress_Correction(NextStress, NextAlpha, alpha_in, alpha_in_p, NextFabric, NextVoidRatio);

			T += dT;
			q = fmax(0.8 * sqrt(TolE / (curStepError + small)), 0.5);
			dT = fmax(q * dT, dT_min);
			dT = fmin(dT, 1 - T);
		}
	}
}

// -------------------------------------------------------------------------------------------------------
/*************************************************************/
//            Pegasus Iterations                             //
/*************************************************************/
double
PM4Sand3D::IntersectionFactor(const Vector& CurStress, const Vector& CurStrain, const Vector& NextStrain, const Vector& CurAlpha,
	double a0, double a1)
{
	double a = a0;
	double f, f0, f1;
	Vector dSigma(6), strainInc(6), tmp(6);

	strainInc = NextStrain; strainInc -= CurStrain;
	dSigma = DoubleDot4_2(mCe, strainInc);

	tmp = CurStress; tmp.addVector(1.0, dSigma, a0);
	f0 = GetF(tmp, CurAlpha);
	tmp = CurStress; tmp.addVector(1.0, dSigma, a1);
	f1 = GetF(tmp, CurAlpha);

	for (int i = 1; i <= 10; i++)
	{
		a = a1 - f1 * (a1 - a0) / (f1 - f0);
		tmp = CurStress; tmp.addVector(1.0, dSigma, a);
		f = GetF(tmp, CurAlpha);
		if (fabs(f) < mTolF)
			break;
		if (f * f0 < 0)
		{
			a1 = a;
			f1 = f;
		}
		else {
			f1 = f1 * f0 / (f0 + f);
			a0 = a;
			f0 = f;
		}
		if (i == 10)
		{
			if (debugFlag) opserr << "PM4Sand3D: Didn't find alpha!" << endln;
			a = 0;
			break;
		}
	}
	if (a > 1 - small) a = 1.0;
	if (a < small) a = 0.0;
	if (a != a) {
		if (debugFlag)
			opserr << "PM4Sand3D: a is nan" << endln;
		a = 0.0;
	}
	return a;
}

/*************************************************************/
//      Pegasus Iterations  (ElastoPlastic Unloading)        //
/*************************************************************/
double
PM4Sand3D::IntersectionFactor_Unloading(const Vector& CurStress, const Vector& CurStrain, const Vector& NextStrain, const Vector& CurAlpha)
{
	double a = 0.0, a0 = 0.0, a1 = 1.0, da;
	double f, f0, fs;
	int nSub = 20;
	Vector dSigma(6), strainInc(6), tmp(6);
	bool flag = false;

	strainInc = NextStrain; strainInc -= CurStrain;

	f0 = GetF(CurStress, CurAlpha);
	fs = f0;

	dSigma = DoubleDot4_2(mCe, strainInc);

	for (int i = 1; i < 10; i++)
	{
		da = (a1 - a0) / nSub;
		for (int k = 1; k < nSub; k++) {
			a = a0 + da;
			tmp = CurStress; tmp.addVector(1.0, dSigma, a);
			f = GetF(tmp, CurAlpha);
			if (f > mTolF)
			{
				a1 = a;
				if (f0 < -mTolF) {
					flag = true;
					break;
				}
				else {
					a0 = 0.0;
					f0 = fs;
					break;
				}
			}
			else {
				a0 = a;
				f0 = f;
			}
		}
		if (flag) break;
	}
	if (!flag) {
		if (debugFlag)
			opserr << "PM4Sand3D: Didn't find alpha! - Unloading, a0 = " << a0 << ", a1 = " << a1 << endln;
		return 0.0;
	}
	return IntersectionFactor(CurStress, CurStrain, NextStrain, CurAlpha, a0, a1);
}

/*************************************************************/
//            Stress Correction                              //
/*************************************************************/
void
PM4Sand3D::Stress_Correction(Vector& NextStress, Vector& NextAlpha, const Vector& alpha_in, const Vector& alpha_in_p,
	const Vector& CurFabric, double& NextVoidRatio)
{
	// scratch storage reused between calls to avoid repeated allocation
	static Vector dSigmaP(6), dfrOverdSigma(6), dfrOverdAlpha(6), n(6), R(6), Rdev(6), alphaD(6), b(6), aBar(6);
	static Vector nAlpha(6), nStress(6), dSigma(6), tmp0(6), tmp1(6);
	static Matrix aC(6, 6);
	double lambda, D, nRdev, K_p, h, p, fr, AlphaAlphaBDotN;

	int maxIter = 25;
	p = one3 * GetTrace(NextStress);
	if (p < m_Pmin / 5.0) {
		fr = GetF(NextStress, NextAlpha);
		if (fr < mTolF) {
			// stress state inside yield surface
			NextStress.addVector(1.0, mI1, m_Pmin / 5.0 - p);
		}
		else {
			// stress state outside yield surface: keep the deviatoric direction and
			// place the stress ratio at 0.8 Mc
			Vector dir = GetDevPart(NextStress);
			double dirNorm = GetNorm_Contr(dir);
			if (dirNorm < small) {
				dir = NextAlpha;
				dirNorm = GetNorm_Contr(dir);
			}
			if (dirNorm < small) {
				dir.Zero();
				dir(3) = 1.0;
				dirNorm = GetNorm_Contr(dir);
			}
			dir /= dirNorm;
			NextAlpha = dir; NextAlpha *= (root23 * 0.8 * m_Mc);
			NextStress = mI1; NextStress.addVector(1.0, NextAlpha, 1.0);
			NextStress *= (m_Pmin / 5.0);
		}
		return;
	}

	fr = GetF(NextStress, NextAlpha);
	if (fr < mTolF) {
		// stress state inside yield surface
		return;
	}

	double CurDr = (m_emax - NextVoidRatio) / (m_emax - m_emin);
	nStress = NextStress;
	nAlpha = NextAlpha;
	for (int i = 1; i <= maxIter; i++) {
		GetStateDependent(nStress, nAlpha, alpha_in, alpha_in_p, CurFabric, mFabric_in, mG, mzcum, mzpeak, mpzp,
			CurDr, n, D, R, Rdev, nRdev, K_p, alphaD, h, b, AlphaAlphaBDotN);
		GetStiffness(mK, mG, aC);
		tmp0 = R;
		tmp0(3) *= 2.0; tmp0(4) *= 2.0; tmp0(5) *= 2.0;
		tmp0 *= mDGamma;
		dSigmaP.addMatrixVector(0.0, aC, tmp0, 1.0);
		aBar = b; aBar *= (two3 * h);
		// df/dsigma = n - 1/3 (n:r) I, with n:r = n:sigma / p since n is deviatoric
		dfrOverdSigma = n;
		dfrOverdSigma.addVector(1.0, mI1, -one3 * DoubleDot2_2_Contr(n, nStress) / p);
		// df/dalpha = -p n
		dfrOverdAlpha = n; dfrOverdAlpha *= (-p);
		lambda = fr / (DoubleDot2_2_Contr(dfrOverdSigma, dSigmaP) - DoubleDot2_2_Contr(dfrOverdAlpha, aBar));
		tmp0 = nStress; tmp0.addVector(1.0, dSigmaP, -lambda);
		tmp1 = nAlpha; tmp1.addVector(1.0, aBar, lambda);
		if (fabs(GetF(tmp0, tmp1)) < fabs(fr))
		{
			nStress = tmp0;
			nAlpha = tmp1;
		}
		else {
			lambda = fr / DoubleDot2_2_Contr(dfrOverdSigma, dfrOverdSigma);
			nStress.addVector(1.0, dfrOverdSigma, -lambda);
		}
		fr = GetF(nStress, nAlpha);
		if (fabs(fr) < mTolF) {
			NextStress = nStress;
			NextAlpha = nAlpha;
			return;
		}
		p = fmax(one3 * GetTrace(nStress), m_Pmin);
	}

	if (debugFlag) {
		opserr << "PM4Sand3D: Still outside with f = " << fr << endln;
	}
	// bisection between the trial state and the last committed stress state
	// (NextStress usually refers to mSigma itself, so mSigma_n is used as the reference)
	if (GetF(mSigma_n, NextAlpha) >= 0.0)
		return;
	dSigma = NextStress; dSigma -= mSigma_n;
	double alpha_up = 1.0;
	double alpha_mid = 0.5;
	double alpha_down = 0.0;
	tmp0 = mSigma_n; tmp0.addVector(1.0, dSigma, alpha_mid);
	double fr_old = GetF(tmp0, NextAlpha);
	for (int jj = 0; jj < maxIter; jj++) {
		if (fr_old < 0.0) {
			alpha_down = alpha_mid;
			alpha_mid = 0.5 * (alpha_up + alpha_mid);
		}
		else {
			alpha_up = alpha_mid;
			alpha_mid = 0.5 * (alpha_down + alpha_mid);
		}
		tmp0 = mSigma_n; tmp0.addVector(1.0, dSigma, alpha_mid);
		fr_old = GetF(tmp0, NextAlpha);
		if (fabs(fr_old) < mTolF)
			break;
	}
	if (fr_old > mTolF) {
		// use the last point found inside the yield surface
		tmp0 = mSigma_n; tmp0.addVector(1.0, dSigma, alpha_down);
	}
	NextStress = tmp0;
}

/*************************************************************/
/*************************************************************/
//            MATERIAL SPECIFIC METHODS                      //
/*************************************************************/
/*************************************************************/
double PM4Sand3D::Macauley(double x)
{
	// Macauley bracket
	return (x > 0 ? x : 0.0);
}

double PM4Sand3D::MacauleyIndex(double x)
{
	// Macauley index
	return (x > 0 ? 1.0 : 0.0);
}

// Eq. 22: f = |s - p alpha| - sqrt(2/3) m p
double
PM4Sand3D::GetF(const Vector& nStress, const Vector& nAlpha)
{
	// computed component-wise to avoid temporary tensors
	double p = one3 * GetTrace(nStress);
	double s, norm2 = 0.0;
	for (int i = 0; i < 3; i++) {
		s = nStress(i) - p - p * nAlpha(i);
		norm2 += s * s;
	}
	for (int i = 3; i < 6; i++) {
		s = nStress(i) - p * nAlpha(i);
		norm2 += 2.0 * s * s;
	}
	return sqrt(norm2) - root23 * m_m * p;
}

// Eqs. 10-11: relative state parameter index
double
PM4Sand3D::GetKsi(const double& dr, const double& p)
{
	double pn = (p <= m_Pmin) ? m_Pmin : p;
	return m_R / (m_Q - log(100.0 * pn / m_P_atm)) - dr;
}

// Eq. 17: cos(3 theta) = sqrt(6) tr(n^3); for a deviatoric n, tr(n^3) = 3 det(n)
double
PM4Sand3D::GetLodeAngle(const Vector& n)
{
	double cos3t = root6 * 3.0 * GetDet(n);
	cos3t = cos3t > 1.0 ? 1.0 : cos3t;
	cos3t = cos3t < -1.0 ? -1.0 : cos3t;
	return cos3t;
}

// Eq. 21: c = 0.91 - 0.15 (Mb)_{b=0} >= 0.64, unless c is given by the user
double
PM4Sand3D::GetLodeC(const double& ksi)
{
	if (m_c > 0.0)
		return m_c;
	double Mb0 = (ksi <= 0.0) ? m_Mc * exp(-1.0 * m_nb * ksi) : m_Mc * exp(-0.25 * m_nb * ksi);
	return fmin(fmax(0.91 - 0.15 * Mb0, 0.64), 1.0);
}

// Eq. 16: g(theta, c) after Loukidis and Salgado (2009), ns = 0.25
double
PM4Sand3D::GetLodeG(const double& cos3theta, const double& c)
{
	double cn = pow(c, 1.0 / m_ns);
	return pow(2.0, m_ns) * c / pow((1.0 + cn) - (1.0 - cn) * cos3theta, m_ns);
}

// Eqs. 13-14 and Table 2.1: bounding and dilatancy stress ratios
void
PM4Sand3D::GetSurfaces(const double& ksi, const double& g, double& Mb, double& Md)
{
	if (ksi <= 0.0) {
		// dense of critical
		Mb = m_Mc * g * exp(-1.0 * m_nb * ksi);
		Md = m_Mc * g * exp(m_nd * ksi);
	}
	else {
		// loose of critical
		Mb = m_Mc * g * exp(-0.25 * m_nb * ksi);
		Md = m_Mc * g * exp(4.0 * m_nd * ksi);
	}
}

// Eqs. 30-32, 93-99: elastic moduli including stress ratio, fabric and post-shaking effects
void
PM4Sand3D::GetElasticModuli(const Vector& sigma, double &K, double &G, double &Mcur, const double& zcum)
{
	double pn = one3 * GetTrace(sigma);
	pn = (pn <= m_Pmin) ? m_Pmin : pn;
	// Eq. 15
	Mcur = root32 * GetDevNorm(sigma) / pn;

	if (me2p == 0)
		G = m_G0 * m_P_atm;
	else {
		// Eq. 31: for loose of critical states Mb is replaced by Md
		double Mref = (mKsi <= 0.0) ? mMb : mMd;
		double Csr = 1.0;
		if (Mref > small) {
			Csr = 1.0 - m_Csr0 * fmin(1.0, pow(Mcur / Mref, m_msr));
			Csr = fmin(Csr / fmax(mCsrInit, small), 1.0);
		}
		double temp = zcum / m_z_max;
		G = m_G0 * m_P_atm * sqrt(pn / m_P_atm) * Csr * (1 + temp) / (1 + temp * m_Cgd);
		if (m_PostShake) {
			// Eqs. 94-97: reduce the elastic moduli for post-shaking reconsolidation
			double p = one3 * GetTrace(sigma);
			double p_sed = m_p_sedo * (zcum / (zcum + m_z_max)) * pow(Macauley(1.0 - Mcur / mMd), 0.25);
			double F_sed = fmin(m_Fsed_min + (1.0 - m_Fsed_min) * pow(p / (20.0 * p_sed + small), 2), 1.0);
			G = G * F_sed;
		}
	}
	double nu = (m_nu == 0.5) ? 0.4999 : m_nu;
	K = two3 * (1 + nu) / (1 - 2 * nu) * G;
}

void
PM4Sand3D::GetElasticModuli(const Vector& sigma, double &K, double &G)
{
	double pn = one3 * GetTrace(sigma);
	pn = (pn <= m_Pmin) ? m_Pmin : pn;

	if (me2p == 0)
		G = m_G0 * m_P_atm;
	else
		G = m_G0 * m_P_atm * sqrt(pn / m_P_atm);
	double nu = (m_nu == 0.5) ? 0.4999 : m_nu;
	K = two3 * (1 + nu) / (1 - 2 * nu) * G;
}

// fills C with the stiffness matrix in its contravariant-contravariant form
void
PM4Sand3D::GetStiffness(const double& K, const double& G, Matrix& C)
{
	C.Zero();
	double a = K + 4.0 * one3 * G;
	double b = K - 2.0 * one3 * G;
	C(0, 0) = C(1, 1) = C(2, 2) = a;
	C(3, 3) = C(4, 4) = C(5, 5) = G;
	C(0, 1) = C(0, 2) = C(1, 2) = b;
	C(1, 0) = C(2, 0) = C(2, 1) = b;
}

// returns the compliance matrix in its covariant-covariant form
Matrix
PM4Sand3D::GetCompliance(const double& K, const double& G)
{
	Matrix D(6, 6);
	double a = 1 / (9 * K) + 1 / (3 * G);
	double b = 1 / (9 * K) - 1 / (6 * G);
	double c = 1 / G;
	D(0, 0) = D(1, 1) = D(2, 2) = a;
	D(3, 3) = D(4, 4) = D(5, 5) = c;
	D(0, 1) = D(0, 2) = D(1, 2) = b;
	D(1, 0) = D(2, 0) = D(2, 1) = b;
	return D;
}

// continuum elastoplastic tangent: Cep = Ce - (Ce:R) x (df:Ce) / (df:Ce:R + Kp)
Matrix
PM4Sand3D::GetElastoPlasticTangent(const Vector& NextStress, const Matrix& aCe, const Vector& R,
	const Vector& n, const double K_p)
{
	double p = one3 * GetTrace(NextStress);
	if (p < m_Pmin) p = m_Pmin;
	Vector r = GetDevPart(NextStress); r /= p;

	Vector df(mI1);
	df *= (-one3 * DoubleDot2_2_Contr(n, r));
	df += n;

	Vector temp1 = DoubleDot4_2(aCe, ToCovariant(R));
	Vector temp2 = DoubleDot2_4(ToCovariant(df), aCe);
	double temp3 = DoubleDot2_2_Mixed(ToCovariant(df), temp1) + K_p;

	Matrix aCep(aCe);
	if (temp3 > small) {
		aCep.addMatrix(1.0, Dyadic2_2(temp1, temp2), -1.0 / temp3);
	}
	return aCep;
}

// Eq. 18: unit normal to the yield surface, n = (s - p alpha) / |s - p alpha|
void
PM4Sand3D::GetNormalToYield(const Vector &stress, const Vector &alpha, Vector &n)
{
	double p = one3 * GetTrace(stress);
	if (fabs(p) < small) {
		// change loading direction to simple shear when p is small
		n.Zero();
		n(3) = sqrt(0.5);
	}
	else {
		for (int i = 0; i < 3; i++)
			n(i) = stress(i) - p - p * alpha(i);
		for (int i = 3; i < 6; i++)
			n(i) = stress(i) - p * alpha(i);
		double normN = GetNorm_Contr(n);
		normN = (normN < small) ? 1.0 : normN;
		n /= normN;
	}
}

/*************************************************************/
// GetStateDependent() ----------------------------------------
// Computes n, the image back-stress ratios, plastic modulus, dilatancy
// and the plastic flow direction for the given state.
/*************************************************************/
void
PM4Sand3D::GetStateDependent(const Vector &stress, const Vector &alpha, const Vector &alpha_in, const Vector &alpha_in_p
	, const Vector &fabric, const Vector &fabric_in, const double &G, const double &zcum, const double &zpeak
	, const double &pzp, const double &CurDr, Vector &n, double &D, Vector &R, Vector &Rdev
	, double &nRdev, double &K_p, Vector &alphaD, double &h, Vector &b, double &AlphaAlphaBDotN)
{
	// scratch storage reused between calls to avoid repeated allocation
	static Vector alphaB(6), alphaD_alpha(6), alphaDr_alpha(6), tmp(6);
	double p = one3 * GetTrace(stress);
	if (p <= m_Pmin) p = m_Pmin;
	double ksi = GetKsi(CurDr, p);
	mKsi = ksi;

	GetNormalToYield(stress, alpha, n);

	// Lode angle dependence (Eqs. 16-17, 21)
	double cos3t = GetLodeAngle(n);
	double c = GetLodeC(ksi);
	double g = GetLodeG(cos3t, c);
	mLodeG = g;
	// Lode angle check: raw sqrt(6) tr(n^3) before clamping, clamped value, and n
	mDbg(28) = root6 * 3.0 * GetDet(n);
	mDbg(29) = cos3t;
	mDbg(30) = n(0); mDbg(31) = n(1); mDbg(32) = n(2); mDbg(33) = n(5);
	double gng = pow(g, -m_ng);

	// bounding and dilatancy stress ratios (Eqs. 13-14) and image back-stress ratios (Eqs. 24-25)
	GetSurfaces(ksi, g, mMb, mMd);
	double Mcur = root32 * GetDevNorm(stress) / p;

	alphaB = n; alphaB *= (root23 * (mMb - m_m));
	alphaD = n; alphaD *= (root23 * (mMd - m_m));

	// ---------------- plastic modulus (Eqs. 46-47, 67-71) ----------------
	double Czpk1 = zpeak / (zcum + m_z_max / 5.0);
	double Czpk2 = zpeak / (zcum + m_z_max / 100.0);
	if (Czpk2 > 1.0 - small)
		Czpk2 = 1.0 - small;
	double Cpzp2 = Macauley(pzp - p) / (Macauley(pzp - p) + m_Pmin);
	double Cg1 = m_h0 / 200.0;
	double Ckp = root2;

	b = alphaB; b -= alpha;
	AlphaAlphaBDotN = DoubleDot2_2_Contr(b, n);

	tmp = alpha; tmp -= alpha_in;
	double AlphaAlphaInDotNraw = DoubleDot2_2_Contr(tmp, n);
	double AlphaAlphaInDotN = Macauley(AlphaAlphaInDotNraw);
	tmp = alpha; tmp -= mAlpha_in_true;
	double AlphaAlphaInTrueDotN = Macauley(DoubleDot2_2_Contr(tmp, n));
	mDbg(27) = AlphaAlphaInTrueDotN;
	mDbg(26) = 1.0;
	double Cka = 1.0 + m_Ckaf / (1.0 + pow(2.5 * AlphaAlphaInTrueDotN, 2)) * Cpzp2 * Czpk1;

	if (fabs(AlphaAlphaBDotN) < small) {
		// avoid division by zero
		h = 1.0e10;
	}
	else {
		// h = 3/2 Kp / (p (alpha_b - alpha):n)
		h = 1.5 * G * m_h0 * gng / p / (exp(AlphaAlphaInDotN) - 1.0 + Cg1) / sqrt(fabs(AlphaAlphaBDotN)) *
			Cka / (1.0 + Ckp * zpeak / m_z_max * Macauley(AlphaAlphaBDotN) * sqrt(1.0 - Czpk2));
		tmp = alpha; tmp -= alpha_in_p;
		if (DoubleDot2_2_Contr(tmp, n) <= 0.0) {
			// Eq. 47: C_rev
			h = h * (AlphaAlphaInDotN + Cg1) / (AlphaAlphaInTrueDotN + Cg1);
			mDbg(26) = (AlphaAlphaInDotN + Cg1) / (AlphaAlphaInTrueDotN + Cg1);
		}
	}
	K_p = two3 * h * p * AlphaAlphaBDotN;

	// ---------------- dilatancy (Eqs. 72-92) ----------------
	double zn = DoubleDot2_2_Contr(fabric, n);
	double zin_n = DoubleDot2_2_Contr(fabric_in, n);
	double Czin1 = Macauley(1.0 - exp(-2.0 * fabs((zin_n - zn) / m_z_max)));
	// rotated dilatancy surface (Eqs. 72-75)
	double Crot1 = fmax(1.0 + root2 * Macauley(-zn) / m_z_max * (1.0 - Czin1), 1.0);
	double Mdr = mMd / Crot1;
	alphaDr_alpha = n; alphaDr_alpha *= (root23 * (Mdr - m_m)); alphaDr_alpha -= alpha;
	alphaD_alpha = alphaD; alphaD_alpha -= alpha;
	double adn = DoubleDot2_2_Contr(alphaD_alpha, n);
	double adrn = DoubleDot2_2_Contr(alphaDr_alpha, n);

	if (adrn <= 0.0) {
		// dilation
		double Cpzp = (pzp == 0.0) ? 1.0 : 1.0 / (1.0 + pow(2.5 * p / pzp, 5.0));
		double Cpmin = 1.0 / (1.0 + pow(m_Pmin2 / p, 2));
		double Czin2 = (1.0 + Czin1 * (zcum - zpeak) / (3.0 * m_z_max)) / (1.0 + 3.0 * Czin1 * (zcum - zpeak) / (3.0 * m_z_max));
		// zpeak is the peak |z| to date; within a step the trial fabric can exceed the committed peak, which would
		// make the base negative and the Eq. 79 denominator zero or negative, so use max(zpeak, |z|)
		double zpk = fmax(zpeak, GetNorm_Contr(fabric));
		double temp = pow(fmax(0.0, 1.0 - Macauley(-zn) / zpk), 3);
		// Eq. 79 with the g^-ng factor of Table 2.1
		double Ad = m_Ado * gng * Czin2 /
			((zcum * zcum / (2.0 * m_z_max)) * temp * pow(m_ce, 2) * Cpzp * Cpmin * Czin1 + 1.0);
		// Eq. 77
		double Dnonrot = -Ad * Macauley(-adn);
		// Eq. 76
		double Drot = Ad * Macauley(-zn) / m_z_max * adrn / m_Cdr;
		// Eq. 78
		if (Dnonrot < Drot)
			D = Dnonrot;
		else
			D = Dnonrot + (Drot - Dnonrot) * Macauley(mMb - Mcur) / (Macauley(mMb - Mcur) + 0.01);
		// Eq. 84
		if (m_Pmin <= p && p <= 2.0 * m_Pmin) {
			D = fmin(D, -3.5 * m_Ado * Macauley(mMb - mMd) * (2.0 * m_Pmin - p) / m_Pmin);
		}
	}
	else {
		// contraction
		// bound K_p to non-negative values (Section 2.7)
		K_p = fmax(0.0, K_p);
		// Eqs. 60-61
		double hp = (ksi <= 0.5) ? m_hpo * exp(0.9 + 6.1 * pow(0.5 - ksi, 2.1)) : m_hpo * exp(0.9);
		// Eqs. 90-91 (the 3D manual has no sqrt(2) on zpeak/zmax, unlike the 2D model)
		double Crot2 = 1.0 - Czpk2;
		double Cdz = fmax((1.0 - Crot2 * zpeak / m_z_max) * (m_z_max / (m_z_max + Crot2 * zcum)),
			1.0 / (1.0 + m_z_max / 2.0));
		// Eq. 87 with the g^-ng factor of Eq. 59
		double Adc = m_Ado * gng * (1.0 + Macauley(zn)) / hp / Cdz;
		// Eq. 89
		double Cin = root2 * Macauley(zn) / m_z_max;
		// Eq. 92
		double C_pmin2;
		if (p <= 2.0 * m_Pmin)
			C_pmin2 = 0.0;
		else if (p >= 18.0 * m_Pmin)
			C_pmin2 = 1.0;
		else
			C_pmin2 = (p - 2.0 * m_Pmin) / (16.0 * m_Pmin);
		// Eqs. 62, 86
		double ratio = adn / (adn + m_CD);
		D = fmin(Adc * pow(AlphaAlphaInDotNraw + Cin, 2) * ratio * C_pmin2, 1.5 * m_Ado * ratio);
	}

	// values reported by the "internal" response (last evaluation)
	mDbg(0) = D;
	mDbg(1) = K_p;
	mDbg(3) = g;
	mDbg(4) = c;
	mDbg(5) = Mcur;
	mDbg(6) = mMb;
	mDbg(7) = mMd;
	mDbg(8) = Mdr;
	mDbg(9) = (ksi <= 0.5) ? m_hpo * exp(0.9 + 6.1 * pow(0.5 - ksi, 2.1)) : m_hpo * exp(0.9);
	mDbg(10) = Cka;
	mDbg(11) = root2 * Macauley(zn) / m_z_max;
	mDbg(12) = AlphaAlphaInDotNraw;
	mDbg(13) = adn;

	// ---------------- plastic flow direction (Eqs. 35-37) ----------------
	// Eqs. 36-37 as printed, with (c^4 - 1). This matches the FLAC3D implementation: with the
	// same compression-positive n, it gives out-of-plane stresses in plane-strain DSS that move
	// the Lode angle toward extension, as in the FLAC3D results.
	double c4 = pow(c, 4);
	double kc = (c4 - 1.0) / c4 * pow(g, 4);
	double B = 1.0 + 3.0 / 8.0 * kc * cos3t;
	double C = 3.0 * root6 / 8.0 * kc;
	// tmp = n.n - 1/3 I (n is symmetric and stored in contravariant form)
	tmp(0) = n(0) * n(0) + n(3) * n(3) + n(5) * n(5) - one3;
	tmp(1) = n(3) * n(3) + n(1) * n(1) + n(4) * n(4) - one3;
	tmp(2) = n(5) * n(5) + n(4) * n(4) + n(2) * n(2) - one3;
	tmp(3) = n(0) * n(3) + n(3) * n(1) + n(5) * n(4);
	tmp(4) = n(3) * n(5) + n(1) * n(4) + n(4) * n(2);
	tmp(5) = n(0) * n(5) + n(3) * n(4) + n(5) * n(2);
	// tr(n^3) = 3 det(n) for deviatoric n
	double trn3 = 3.0 * GetDet(n);
	// R' = B n - C (n^2 - 1/3 I)
	Rdev = n; Rdev *= B;
	Rdev.addVector(1.0, tmp, -C);
	nRdev = B - C * trn3;
	// R = R' + 1/3 D I
	R = Rdev;
	R.addVector(1.0, mI1, one3 * D);
}

/*************************************************************/
/*************************************************************/
//            SYMMETRIC TENSOR OPERATIONS                    //
/*************************************************************/
/*************************************************************/
// In all the functions below, contravariant means a stress-like tensor
// and covariant means a strain-like tensor.
// aV(i) -> T(i,j): 0 = 11, 1 = 22, 2 = 33, 3 = 12, 4 = 23, 5 = 13

double
PM4Sand3D::GetTrace(const Vector& v)
{
	return (v(0) + v(1) + v(2));
}

double
PM4Sand3D::GetDet(const Vector& v)
// determinant of a contravariant (stress-like) tensor
{
	return (v(0) * v(1) * v(2)
		+ 2.0 * v(3) * v(4) * v(5)
		- v(0) * v(4) * v(4)
		- v(1) * v(5) * v(5)
		- v(2) * v(3) * v(3));
}

double
PM4Sand3D::GetDevNorm(const Vector& v)
// norm of the deviatoric part of a contravariant (stress-like) tensor
{
	double p = one3 * GetTrace(v);
	double d0 = v(0) - p, d1 = v(1) - p, d2 = v(2) - p;
	return sqrt(d0 * d0 + d1 * d1 + d2 * d2 + 2.0 * (v(3) * v(3) + v(4) * v(4) + v(5) * v(5)));
}

Vector
PM4Sand3D::GetDevPart(const Vector& aV)
{
	Vector result(aV);
	double p = one3 * GetTrace(aV);
	result(0) -= p;
	result(1) -= p;
	result(2) -= p;
	return result;
}

Vector
PM4Sand3D::SingleDot(const Vector& v1, const Vector& v2)
// computes v1.v2, v1 and v2 should be both in their "contravariant" form
{
	Vector result(6);
	result(0) = v1(0) * v2(0) + v1(3) * v2(3) + v1(5) * v2(5);
	result(1) = v1(3) * v2(3) + v1(1) * v2(1) + v1(4) * v2(4);
	result(2) = v1(5) * v2(5) + v1(4) * v2(4) + v1(2) * v2(2);
	result(3) = 0.5 * (v1(0) * v2(3) + v1(3) * v2(0) + v1(3) * v2(1) + v1(1) * v2(3) + v1(5) * v2(4) + v1(4) * v2(5));
	result(4) = 0.5 * (v1(3) * v2(5) + v1(5) * v2(3) + v1(1) * v2(4) + v1(4) * v2(1) + v1(4) * v2(2) + v1(2) * v2(4));
	result(5) = 0.5 * (v1(0) * v2(5) + v1(5) * v2(0) + v1(3) * v2(4) + v1(4) * v2(3) + v1(5) * v2(2) + v1(2) * v2(5));
	return result;
}

double
PM4Sand3D::DoubleDot2_2_Contr(const Vector& v1, const Vector& v2)
// doubledot product, both "contravariant"
{
	double result = 0.0;
	for (int i = 0; i < 6; i++)
		result += v1(i) * v2(i) + (i > 2) * v1(i) * v2(i);
	return result;
}

double
PM4Sand3D::DoubleDot2_2_Cov(const Vector& v1, const Vector& v2)
// doubledot product, both "covariant"
{
	double result = 0.0;
	for (int i = 0; i < 6; i++)
		result += v1(i) * v2(i) - (i > 2) * 0.5 * v1(i) * v2(i);
	return result;
}

double
PM4Sand3D::DoubleDot2_2_Mixed(const Vector& v1, const Vector& v2)
// doubledot product, one "covariant" and the other "contravariant"
{
	double result = 0.0;
	for (int i = 0; i < 6; i++)
		result += v1(i) * v2(i);
	return result;
}

double
PM4Sand3D::GetNorm_Contr(const Vector& v)
{
	return sqrt(DoubleDot2_2_Contr(v, v));
}

double
PM4Sand3D::GetNorm_Cov(const Vector& v)
{
	return sqrt(DoubleDot2_2_Cov(v, v));
}

Matrix
PM4Sand3D::Dyadic2_2(const Vector& v1, const Vector& v2)
{
	Matrix result(6, 6);
	for (int i = 0; i < 6; i++)
		for (int j = 0; j < 6; j++)
			result(i, j) = v1(i) * v2(j);
	return result;
}

Vector
PM4Sand3D::DoubleDot4_2(const Matrix& m1, const Vector& v1)
// caution: second coordinate of the matrix should be in opposite variant form of vector
{
	return m1 * v1;
}

Vector
PM4Sand3D::DoubleDot2_4(const Vector& v1, const Matrix& m1)
// caution: first coordinate of the matrix should be in opposite variant form of vector
{
	return m1 ^ v1;
}

Vector
PM4Sand3D::ToContraviant(const Vector& v1)
{
	Vector res(v1);
	res(3) *= 0.5;
	res(4) *= 0.5;
	res(5) *= 0.5;
	return res;
}

Vector
PM4Sand3D::ToCovariant(const Vector& v1)
{
	Vector res(v1);
	res(3) *= 2.0;
	res(4) *= 2.0;
	res(5) *= 2.0;
	return res;
}
