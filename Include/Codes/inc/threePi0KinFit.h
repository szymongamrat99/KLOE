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
  class ThreePi0KinFit : public KinFitter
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
        _Chi2TriKinFit;

    Bool_t
        _isConverged;

    std::array<std::vector<Double_t>, 2>
        _trackParameters,
        _trackParametersErr,
        _trkFit;

    std::array<std::vector<Double_t>, 6>
        _cluster,
        _photonFit;

    std::vector<Double_t>
        _chargedVtx,
        _chargedVtxErr,
        _neuVtx,
        _neuVtxErr,
        _bhabha_mom,
        _bhabha_mom_err,
        _bhabha_vtx,
        _bhabhaVtxErr,
        _Param,
        _Errors,
        _KchrecFit,
        _KchboostFit,
        _ipFit,
        _KnereclorFit,
        _KnerecFit;
        
    Int_t
        _offset;

    ConfigManager
        &_config = ConfigManager::getInstance();

  public:
    ThreePi0KinFit(Int_t N_free, Int_t N_const, Int_t M, Int_t loopcount, Double_t chiSqrStep, ErrorHandling::ErrorLogs &logger);
    ~ThreePi0KinFit();

    bool HasValidLayout() const
    {
      return _N_free > 0 && _N_const >= 0 && _N_free + _N_const == 49 &&
             _M == 12 && _constraints.size() == 12 && _loopcount > 0 &&
             HasValidConvergenceThreshold();
    }

    void SetParameters(const std::vector<Double_t> trackParameters[2], const std::vector<Double_t> trackParametersErr[2], const std::vector<Double_t> cluster[6], const std::vector<Double_t> chargedVtx, const std::vector<Double_t> chargedVtxErr, const std::vector<Double_t> bhabha_mom, const std::vector<Double_t> bhabha_mom_err, const std::vector<Double_t> neuVtx, const std::vector<Double_t> neuVtxErr, const std::vector<Double_t> bhabha_vtx, const std::vector<Double_t> bhabhaVtxErr)
    {
      for (Int_t i = 0; i < 2; i++)
      {
        _trackParameters[i] = trackParameters[i];
        _trackParametersErr[i] = trackParametersErr[i];
      }

      for (Int_t i = 0; i < 6; i++)
        _cluster[i].assign(cluster[i].begin(), cluster[i].end());

      _chargedVtx = chargedVtx;
      _chargedVtxErr = chargedVtxErr;

      _bhabha_mom = bhabha_mom;
      _bhabha_mom_err = bhabha_mom_err;

      _neuVtx = neuVtx;
      _neuVtxErr = neuVtxErr;

      _bhabha_vtx = bhabha_vtx;
      _bhabhaVtxErr = bhabhaVtxErr;
    }

    void GetResults(std::vector<Double_t> &Param, std::vector<Double_t> &Errors, std::vector<Double_t> &ParamFit, std::vector<Double_t> &ErrorsFit, std::vector<Double_t> trkFit[2], std::vector<Double_t> &KchrecFit, std::vector<Double_t> &KchboostFit, std::vector<Double_t> &ipFit, std::vector<Double_t> photonFit[6], std::vector<Double_t> &KnerecFit, std::vector<Double_t> &KnereclorFit, Double_t &Chi2ThreePi0KinFit, std::vector<Double_t> &pulls)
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
        trkFit[i] = _trkFit[i];

      KchrecFit = _KchrecFit;
      KchboostFit = _KchboostFit;

      ipFit = _ipFit;

      KnereclorFit = _KnereclorFit;
      KnerecFit = _KnerecFit;

      for (Int_t i = 0; i < 6; i++)
      {
        photonFit[i] = _photonFit[i];
      }

      Chi2ThreePi0KinFit = _CHISQRMIN;

      pulls.clear(); // caller-owned vector persists across events; must reset before filling
      for (Int_t i = 0; i < _X_min.GetNrows(); i++)
      {
        pulls.push_back((_X_init_min[i] - _X_min[i]) / std::sqrt(_V_init[i][i] - _V_min[i][i]));
      }
    }

    ErrorHandling::ErrorCodes Reconstruct();
  };

} // namespace KLOE
