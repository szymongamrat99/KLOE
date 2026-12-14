#ifndef KINFITTER_H
#define KINFITTER_H

#include <vector> // for std::vector and other dynamic stuff
#include <algorithm>
#include <utility> // for std::swap
#include <cmath>

#include <TMath.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>
#include <TError.h>
#include <TF1.h>
#include <TLorentzVector.h>

#include <const.h>

// Inclusion of base classes

#include <ConstraintsOmega.h>
#include <ConstraintsTrilateration.h>
#include <ConstraintsSignal.h>
#include <ConstraintsTest.h>
#include <ConstraintsPM.h>
#include <ConstraintsNeutral.h>
#include <Constraints3pi0.h>
#include <ConstraintsSignalChargedSeparate.h>
#include <ConstraintsPMDouble.h>

namespace KLOE
{
  class KinFitter
  {
  private:
    Double_t
        _CHISQR,
        _FUNVAL,
        _CHISQRTMP,
        _FUNVALTMP,
        _CHISQRSTEP,
        _det;

    TMatrixD
        _V,
        _V_real,
        _D,
        _D_T,
        _D_real,
        _D_T_real,
        _V_T,
        _V_final,
        _V_aux,
        _V_min,
        _Aux,
        _Aux_real,
        _V_invert,
        _V_init;

    TVectorD
        _X,
        _X_real,
        _C,
        _X_final,
        _X_final_real,
        _L,
        _CORR,
        _CORR_real,
        _X_init,
        _X_min,
        _C_min,
        _L_min,
        _C_aux,
        _L_aux,
        _X_init_min,
        _X_init_aux;

    std::unique_ptr<KinFit> _baseObj;
    std::unique_ptr<ConstraintsSignal> _objSignal;
    std::unique_ptr<Constraints3PI0> _obj3PI0;
    std::unique_ptr<ConstraintsTrilateration> _objTrilateration;
    std::unique_ptr<ConstraintsOmega> _objOmega;
    std::unique_ptr<ConstraintsPM> _objPM;
    std::unique_ptr<ConstraintsNeutral> _objNeutral;
    std::unique_ptr<ConstraintsSignalChargedSeparate> _objSignalChargedSeparate;
    std::unique_ptr<ConstraintsPMDouble> _objPMDouble;

    std::map<std::string, Double_t (KinFit::*)(Double_t *, Double_t *)>
        constraintMap = {
            {"energyconsvlab", &KinFit::EnergyConsvLAB},
            {"pxconsvlab", &KinFit::PxConsvLAB},
            {"pyconsvlab", &KinFit::PyConsvLAB},
            {"pzconsvlab", &KinFit::PzConsvLAB},
            {"photon1pathlab", &KinFit::Photon1PathConsvLAB},
            {"photon2pathlab", &KinFit::Photon2PathConsvLAB},
            {"photon3pathlab", &KinFit::Photon3PathConsvLAB},
            {"photon4pathlab", &KinFit::Photon4PathConsvLAB},
            {"energyconsvcm", &KinFit::EnergyConsvCM},
            {"minvconsv", &KinFit::MinvConsv},
            {"minvconsvneutralkaon", &KinFit::MinvConsvNeuKaon},
            {"minvconsvchargedkaon", &KinFit::MinvConsvChKaon},
            {"minvconsvomega", &KinFit::MinvConsvOmega},
            {"neutralxpathconsvlab", &KinFit::NeutralXPathConsvLAB},
            {"neutralypathconsvlab", &KinFit::NeutralYPathConsvLAB},
            {"neutralzpathconsvlab", &KinFit::NeutralZPathConsvLAB}};

    std::map<std::string, Double_t (ConstraintsSignal::*)(Double_t *, Double_t *)>
        constraintMapSignal = {
            {"energyconsvlab", &ConstraintsSignal::EnergyConsvLAB},
            {"pxconsvlab", &ConstraintsSignal::PxConsvLAB},
            {"pyconsvlab", &ConstraintsSignal::PyConsvLAB},
            {"pzconsvlab", &ConstraintsSignal::PzConsvLAB},
            {"photon1pathlab", &ConstraintsSignal::Photon1PathConsvLAB},
            {"photon2pathlab", &ConstraintsSignal::Photon2PathConsvLAB},
            {"photon3pathlab", &ConstraintsSignal::Photon3PathConsvLAB},
            {"photon4pathlab", &ConstraintsSignal::Photon4PathConsvLAB},
            {"minvconsvneutralkaon", &ConstraintsSignal::MinvConsvNeuKaon},
            {"minvconsvchargedkaon", &ConstraintsSignal::MinvConsvChKaon}};

    std::map<std::string, Double_t (Constraints3PI0::*)(Double_t *, Double_t *)>
        constraintMap3PI0 = {
            {"energyconsvlab", &Constraints3PI0::EnergyConsvLAB},
            {"pxconsvlab", &Constraints3PI0::PxConsvLAB},
            {"pyconsvlab", &Constraints3PI0::PyConsvLAB},
            {"pzconsvlab", &Constraints3PI0::PzConsvLAB},
            {"photon1pathlab", &Constraints3PI0::Photon1PathConsvLAB},
            {"photon2pathlab", &Constraints3PI0::Photon2PathConsvLAB},
            {"photon3pathlab", &Constraints3PI0::Photon3PathConsvLAB},
            {"photon4pathlab", &Constraints3PI0::Photon4PathConsvLAB},
            {"photon5pathlab", &Constraints3PI0::Photon5PathConsvLAB},
            {"photon6pathlab", &Constraints3PI0::Photon6PathConsvLAB},
            {"minvconsvneutralkaon", &Constraints3PI0::MinvConsvNeuKaon},
            {"minvconsvchargedkaon", &Constraints3PI0::MinvConsvChKaon}};
    
    std::map<std::string, Double_t (ConstraintsSignalChargedSeparate::*)(Double_t *, Double_t *)>
        constraintMapSignalChargedSeparate = {
            {"energyconsvlab", &ConstraintsSignalChargedSeparate::EnergyConsvLAB},
            {"pxconsvlab", &ConstraintsSignalChargedSeparate::PxConsvLAB},
            {"pyconsvlab", &ConstraintsSignalChargedSeparate::PyConsvLAB},
            {"pzconsvlab", &ConstraintsSignalChargedSeparate::PzConsvLAB},
            {"photon1pathlab", &ConstraintsSignalChargedSeparate::Photon1PathConsvLAB},
            {"photon2pathlab", &ConstraintsSignalChargedSeparate::Photon2PathConsvLAB},
            {"photon3pathlab", &ConstraintsSignalChargedSeparate::Photon3PathConsvLAB},
            {"photon4pathlab", &ConstraintsSignalChargedSeparate::Photon4PathConsvLAB},
            {"minvconsvneutralkaon", &ConstraintsSignalChargedSeparate::MinvConsvNeuKaon},
            {"minvconsvchargedkaon", &ConstraintsSignalChargedSeparate::MinvConsvChKaon}};

    std::map<std::string, Double_t (ConstraintsPMDouble::*)(Double_t *, Double_t *)>
        constraintMapPMDouble = {
            {"energyconsvlab", &ConstraintsPMDouble::EnergyConsvLAB},
            {"pxconsvlab", &ConstraintsPMDouble::PxConsvLAB},
            {"pyconsvlab", &ConstraintsPMDouble::PyConsvLAB},
            {"pzconsvlab", &ConstraintsPMDouble::PzConsvLAB},
            {"minvconsvkaonks", &ConstraintsPMDouble::MinvConsvChKaonKS},
            {"minvconsvkaonkl", &ConstraintsPMDouble::MinvConsvChKaonKL}};

    std::map<std::string, Double_t (ConstraintsTrilateration::*)(Double_t *, Double_t *)>
        constraintMapTrilateration = {
            {"energyconsvcm", &ConstraintsTrilateration::EnergyConsvCM},
            {"minvconsv", &ConstraintsTrilateration::MinvConsv},
            {"neutralxpathconsvlab", &ConstraintsTrilateration::NeutralXPathConsvLAB},
            {"neutralypathconsvlab", &ConstraintsTrilateration::NeutralYPathConsvLAB},
            {"neutralzpathconsvlab", &ConstraintsTrilateration::NeutralZPathConsvLAB}};

    std::map<std::string, Double_t (ConstraintsOmega::*)(Double_t *, Double_t *)>
        constraintMapOmega = {
            {"energyconsvlab", &ConstraintsOmega::EnergyConsvLAB},
            {"pxconsvlab", &ConstraintsOmega::PxConsvLAB},
            {"pyconsvlab", &ConstraintsOmega::PyConsvLAB},
            {"pzconsvlab", &ConstraintsOmega::PzConsvLAB},
            {"photon1pathlab", &ConstraintsOmega::Photon1PathConsvLAB},
            {"photon2pathlab", &ConstraintsOmega::Photon2PathConsvLAB},
            {"photon3pathlab", &ConstraintsOmega::Photon3PathConsvLAB},
            {"photon4pathlab", &ConstraintsOmega::Photon4PathConsvLAB},
            {"minvconsvomega", &ConstraintsOmega::MinvConsvOmega}};

    std::map<std::string, Double_t (ConstraintsPM::*)(Double_t *, Double_t *)>
        constraintMapPM = {
            {"energyconsvcm", &ConstraintsPM::EnergyConsvCMChKaon},
            {"minvconsvchargedkaon", &ConstraintsPM::MinvConsvChKaon}};

    std::map<std::string, Double_t (ConstraintsNeutral::*)(Double_t *, Double_t *)>
        constraintMapNeutral = {
            {"energyconsvcm", &ConstraintsNeutral::EnergyConsvCM},
            {"photon1pathlab", &ConstraintsNeutral::Photon1PathConsvLAB},
            {"photon2pathlab", &ConstraintsNeutral::Photon2PathConsvLAB},
            {"photon3pathlab", &ConstraintsNeutral::Photon3PathConsvLAB},
            {"photon4pathlab", &ConstraintsNeutral::Photon4PathConsvLAB},
            {"minvconsvneutralkaon", &ConstraintsNeutral::MinvConsvNeuKaon}};

  protected:
    void SetPMDoubleKSVertex(const std::vector<Double_t> &vertex)
    {
      for (std::size_t i = 0; i < 3; ++i)
        _objPMDouble->fKchrecKS.fourPos[i] = vertex[i];
    }
    Int_t
        _N_free,
        _N_const,
        _M,
        _M_act;
    Bool_t
        _err_flag,
        _fail;
    Int_t
        *_selected,
        _counter = 0,
        _jmin,
        _jmax,
        _loopcount,
        _N_clus;
    ErrorHandling::ErrorLogs &_logger;

    ErrorHandling::ErrorCodes _err_code = ErrorHandling::ErrorCodes::NO_ERROR;
    ErrorHandling::ErrorCodes _initializationError = ErrorHandling::ErrorCodes::NO_ERROR;
    Bool_t _lastFitConverged = false;
    ErrorHandling::ErrorCodes _lastFitError = ErrorHandling::ErrorCodes::NO_ERROR;

    std::vector<TF1> _constraints;
    Double_t _value_min;

    std::vector<Int_t> _chosen;

    std::string
        _mode;

    bool HasValidConvergenceThreshold() const
    {
      return std::isfinite(_CHISQRSTEP) && _CHISQRSTEP > 0.;
    }

    Double_t AdjustCyclicalVar(Double_t angleCorrected, Double_t angleOriginal);

  public:
    KinFitter(std::string mode, Int_t N_free, Int_t N_const, Int_t M, Int_t M_active, Int_t loopcount, Double_t chisqrstep, ErrorHandling::ErrorLogs &logger);

    KinFitter(std::string mode, Int_t N_free, Int_t N_const, Int_t M, Int_t M_active, Int_t loopcount, Int_t jmin, Int_t jmax, Double_t chisqrstep, ErrorHandling::ErrorLogs &logger);

    ~KinFitter();

    Int_t ParameterInitialization(Float_t *Params, Float_t *Errors);
    Int_t ParameterInitialization(Double_t *Params, Double_t *Errors);

    Int_t ConstraintSet(std::vector<std::string> ConstrSet);
    Int_t ConstraintSet(std::vector<TF1 *> ConstrSet);

    Double_t FitFunction(Double_t bunchCorr = 0);
    Bool_t LastFitConverged() const { return _lastFitConverged; }
    ErrorHandling::ErrorCodes LastFitError() const { return _lastFitError; }

    void GetResults(TVectorD &X, TMatrixD &V, TVectorD &X_init, TMatrixD &V_init, std::vector<Double_t> &ipFit, std::vector<Double_t> photonFit[4], std::vector<Double_t> &KnerecFit, std::vector<Double_t> &phiFit);
    void GetResults(TVectorD &X, TMatrixD &V, TVectorD &X_init, TMatrixD &V_init, std::vector<Double_t> trkFit[2], std::vector<Double_t> &KchrecFit, std::vector<Double_t> &KchboostFit, std::vector<Double_t> &ipFit, std::vector<Double_t> photonFit[4], std::vector<Double_t> &KnerecFit, std::vector<Double_t> &KnereclorFit);
    void GetResultsSignalChargedSeparate(TVectorD &X, TMatrixD &V, TVectorD &X_init, TMatrixD &V_init,  std::vector<Double_t> &KchrecFit, std::vector<Double_t> &KchboostFit, std::vector<Double_t> &ipFit, std::vector<Double_t> photonFit[4], std::vector<Double_t> &KnerecFit, std::vector<Double_t> &KnereclorFit);
    void GetResultsThreePi0(TVectorD &X, TMatrixD &V, TVectorD &X_init, TMatrixD &V_init, std::vector<Double_t> trkFit[2], std::vector<Double_t> &KchrecFit, std::vector<Double_t> &KchboostFit, std::vector<Double_t> &ipFit, std::vector<Double_t> photonFit[6], std::vector<Double_t> &KnerecFit, std::vector<Double_t> &KnereclorFit);
    void GetResults(TVectorD &X, TMatrixD &V, TVectorD &X_init, TMatrixD &V_init, std::vector<Double_t> trkFit[2], std::vector<Double_t> &OmegaFit, std::vector<Double_t> &ipFit, std::vector<Double_t> photonFit[4], std::vector<Double_t> Pi0OmegaFit[2], std::vector<Double_t> &PhiMomFit);
    void GetResults(TVectorD &X, TMatrixD &V, TVectorD &X_init, TMatrixD &V_init);

    void GetResults(TVectorD &X, TMatrixD &V, TVectorD &X_init, TMatrixD &V_init, std::vector<Double_t> trkFit[2], std::vector<Double_t> &KchrecFit, std::vector<Double_t> &KchboostFit, std::vector<Double_t> &ipFit, std::vector<Double_t> &PhiMomFit);

    void GetResults(TVectorD &X, TMatrixD &V, TVectorD &X_init, TMatrixD &V_init, std::vector<Double_t> trkKSFit[2], std::vector<Double_t> &KchrecKSFit, std::vector<Double_t> &KchboostKSFit, std::vector<Double_t> trkKLFit[2], std::vector<Double_t> &KchrecKLFit, std::vector<Double_t> &KchboostKLFit, std::vector<Double_t> &ipFit, std::vector<Double_t> &PhiMomFit);

    void GetResults(TVectorD &X, TMatrixD &V, TVectorD &X_init, TMatrixD &V_init, std::vector<Double_t> &ipFit, std::vector<Double_t> photonFit[4], std::vector<Double_t> &KnerecFit, std::vector<Double_t> &KnereclorFit, std::vector<Double_t> &phiMomFit);

    Double_t EnergyCalc(Double_t *p, Double_t mass);

    Double_t DerivativeCalc(Int_t i, Int_t j);

    Double_t EnergyCalc(TLorentzVector p, Double_t mass);

    Bool_t CheckMatrixNan(TMatrixD &matrix);

    ErrorHandling::ErrorCodes GetErrorCode() { return _err_code; }

  };

}

#endif
