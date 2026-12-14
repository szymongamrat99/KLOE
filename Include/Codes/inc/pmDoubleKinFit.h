#pragma once

#include <TVectorD.h>
#include <TMatrixD.h>
#include <TMath.h>
#include <ConfigManager.h>
#include <charged_mom.h>
#include <neutral_mom.h>

#include <KinFitter.h>
#include <kloe_class.h>

namespace KLOE
{
  class PMDoubleKinFit : public KinFitter
  {
  private:
    TVectorD
        _X,
        _C,
        _X_final,
        _L,
        _CORR,
        _X_init,
        _X_min,
        _C_min,
        _L_min,
        _C_aux,
        _L_aux,
        _X_init_min,
        _X_init_aux;

    TMatrixD
        _V,
        _D,
        _D_T,
        _V_final,
        _V_aux,
        _V_min,
        _Aux,
        _V_invert,
        _V_init;

    Double_t
        _min_value_def,
        _CHISQRMIN,
        _Chi2PMDoubleKinFit;

    Bool_t
        _isConverged;

    std::array<std::vector<Double_t>, 4>
        _trkKSFit,
        _trkKLFit;

    std::vector<Double_t>
        _trackKSParameters[2],
        _trackKSParametersErr[2],
        _trackKLParameters[2],
        _trackKLParametersErr[2],
        _chargedKSVtx,
        _chargedVtx,
        _chargedVtxErr,
        _bhabha_mom,
        _bhabha_mom_err,
        _bhabha_vtx,
        _bhabhaVtxErr,
        _Param,
        _Errors,
        _KchrecKSFit,
        _KchboostKSFit,
        _KchrecKLFit,
        _KchboostKLFit,
        _ipFit,
        _phiMomFit;
        
    Int_t
        _offset;

    ConfigManager
        &_config = ConfigManager::getInstance();

  public:
    PMDoubleKinFit(Int_t N_free, Int_t N_const, Int_t M, Int_t loopcount, Double_t chiSqrStep, ErrorHandling::ErrorLogs &logger);
    ~PMDoubleKinFit();

    void SetParameters(const std::vector<Double_t> trackKSParameters[2], const std::vector<Double_t> trackKSParametersErr[2], const std::vector<Double_t> trackKLParameters[2], const std::vector<Double_t> trackKLParametersErr[2], const std::vector<Double_t> chargedKSVtx, const std::vector<Double_t> chargedVtx, const std::vector<Double_t> chargedVtxErr, const std::vector<Double_t> bhabha_mom, const std::vector<Double_t> bhabha_mom_err, const std::vector<Double_t> bhabha_vtx, const std::vector<Double_t> bhabhaVtxErr)
    {
      for (Int_t i = 0; i < 2; i++)
      {
        _trackKSParameters[i] = trackKSParameters[i];
        _trackKSParametersErr[i] = trackKSParametersErr[i];
        _trackKLParameters[i] = trackKLParameters[i];
        _trackKLParametersErr[i] = trackKLParametersErr[i];
      }

      _chargedKSVtx = chargedKSVtx;
      _chargedVtx = chargedVtx;
      _chargedVtxErr = chargedVtxErr;

      _bhabha_mom = bhabha_mom;
      _bhabha_mom_err = bhabha_mom_err;


      _bhabha_vtx = bhabha_vtx;
      _bhabhaVtxErr = bhabhaVtxErr;
    }

    void GetResults(std::vector<Double_t> &Param, std::vector<Double_t> &Errors, std::vector<Double_t> &ParamFit, std::vector<Double_t> &ErrorsFit, std::vector<Double_t> trkKSFit[2], std::vector<Double_t> trkKLFit[2], std::vector<Double_t> &KchrecKSFit, std::vector<Double_t> &KchboostKSFit, std::vector<Double_t> &KchrecKLFit, std::vector<Double_t> &KchboostKLFit, std::vector<Double_t> &ipFit, std::vector<Double_t> &phiMomFit, Double_t &Chi2PMDoubleKinFit, std::vector<Double_t> &pulls)
    {
      Param = _Param;
      Errors = _Errors;
      ParamFit.resize(_X_min.GetNrows());
      ErrorsFit.resize(_X_min.GetNrows());

      for (Int_t i = 0; i < _X_min.GetNrows(); i++)
      {
        ParamFit[i] = _X_min[i];
        ErrorsFit[i] = std::sqrt(_V_min[i][i]);
      }

      for (Int_t i = 0; i < 2; i++)
      {
        trkKSFit[i] = _trkKSFit[i];
        trkKLFit[i] = _trkKLFit[i];
      }

      KchrecKSFit = _KchrecKSFit;
      KchboostKSFit = _KchboostKSFit;
      KchrecKLFit = _KchrecKLFit;
      KchboostKLFit = _KchboostKLFit;

      ipFit = _ipFit;
      phiMomFit = _phiMomFit;

      Chi2PMDoubleKinFit = _CHISQRMIN;

      pulls.clear(); // caller-owned vector persists across events; must reset before filling
      for (Int_t i = 0; i < _X_min.GetNrows(); i++)
      {
        pulls.push_back((_X_init_min[i] - _X_min[i]) / std::sqrt(_V_init[i][i] - _V_min[i][i]));
      }
    }

    ErrorHandling::ErrorCodes Reconstruct();
  };

} // namespace KLOE
