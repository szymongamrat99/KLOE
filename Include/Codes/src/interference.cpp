#include <algorithm>
#include <random>

#include <TH1.h>
#include <TMath.h>
#include <TLorentzVector.h>
#include <Math/Minimizer.h>
#include <Math/Factory.h>
#include <Math/Functor.h>
#include <TRatioPlot.h>
#include <TDecompChol.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>

#include <interference.h>

namespace KLOE
{
  Double_t interference::interf_function(const Double_t x, Int_t check, const Double_t *par)
  {
    Double_t Value = 0;
    Double_t Epsilon = 0, RePart = 0, Dphi = 0, TauKs = 0, TauKl = 0, MassDiff = 0;
    Double_t ImPart = 0, GammaKl = 0, GammaKs = 0, Gamma = 0, DMass = 0;

    Double_t dt = x;

    // Parameters from PDG2023

    Epsilon = PhysicsConstants::mod_epsilon;
    Dphi = PhysicsConstants::phi_pm_nonCPT - PhysicsConstants::phi_00_nonCPT; // phi(+-)-phi(00) (degrees)
    TauKs = PhysicsConstants::tau_S_nonCPT;                                   // PDG fit not assuming CPT (s)
    TauKl = PhysicsConstants::tau_L;                                          // Kl mean life (s)
    MassDiff = PhysicsConstants::delta_mass_nonCPT;                           // M(Kl)-M(Ks) ( (h/2pi)s-1 ):

    if (check == 0)
    {
      // Pobieramy indeksy
      Int_t idxRe = fParamIndices["Re"];
      Int_t idxIm = fParamIndices["Im"];

      // Jeśli indeks jest poprawny (nie -1), bierzemy wartość z minimizera.
      // W przeciwnym razie bierzemy 0.0 (lub inną wartość domyślną).
      RePart = (idxRe != -1) ? par[idxRe] : 0.0;
      ImPart = (idxIm != -1) ? par[idxIm] : 0.0;
    }
    else
    {
      RePart = PhysicsConstants::Re;
      ImPart = PhysicsConstants::Im_nonCPT; // M_PI * (Dphi / 3.) / 180.; // Im(epsilon'/epsilon) = Dphi/3;
    }

    // All parameters are calculated taking into account that DT is in TauKs units
    GammaKs = 1.;
    GammaKl = TauKs / TauKl;
    Gamma = GammaKs + GammaKl;
    DMass = MassDiff * TauKs;

    if (dt >= 0.)
    {
      Value = (1. + 2. * RePart) * exp(-GammaKl * dt) +
              (1. - 4. * RePart) * exp(-GammaKs * dt) -
              2. * exp(-0.5 * Gamma * dt) *
                  ((1. - RePart) * cos(DMass * dt) +
                   3. * ImPart * sin(DMass * dt));
    }
    else
    {
      Value = (1. + 2. * RePart) * exp(-GammaKs * std::abs(dt)) +
              (1. - 4. * RePart) * exp(-GammaKl * std::abs(dt)) -
              2. * exp(-0.5 * Gamma * std::abs(dt)) *
                  ((1. - RePart) * cos(DMass * std::abs(dt)) -
                   3. * ImPart * sin(DMass * std::abs(dt)));
    }

    return (std::pow(Epsilon, 2) / (2. * Gamma)) * Value * 100000;
  }

  Double_t interference::interf_function_symmetric(const Double_t x, Int_t check, const Double_t *par)
  {
    Double_t Value = 0;
    Double_t Epsilon = 0, RePart = 0, Dphi = 0, TauKs = 0, TauKl = 0, MassDiff = 0;
    Double_t ImPart = 0, GammaKl = 0, GammaKs = 0, Gamma = 0, DMass = 0;

    Double_t dt = x;

    // Parameters from PDG2023

    Epsilon = PhysicsConstants::mod_epsilon;
    TauKs = PhysicsConstants::tau_S_nonCPT;                                   // PDG fit not assuming CPT (s)
    TauKl = PhysicsConstants::tau_L;                                          // Kl mean life (s)
    MassDiff = PhysicsConstants::delta_mass_nonCPT;                           // M(Kl)-M(Ks) ( (h/2pi)s-1 ):

    if (check == 0)
    {
      // Pobieramy indeksy
      Int_t idxRe = fParamIndices["Re"];

      // Jeśli indeks jest poprawny (nie -1), bierzemy wartość z minimizera.
      // W przeciwnym razie bierzemy 0.0 (lub inną wartość domyślną).
      RePart = (idxRe != -1) ? par[idxRe] : 0.0;
    }
    else
    {
      RePart = PhysicsConstants::Re;
    }

    // All parameters are calculated taking into account that DT is in TauKs units
    GammaKs = 1.;
    GammaKl = TauKs / TauKl;
    Gamma = GammaKs + GammaKl;
    DMass = MassDiff * TauKs;


    Value = (1. + 2. * RePart) * (exp(-GammaKl * abs(dt)) +
                                  exp(-GammaKs * abs(dt)) -
              2. * exp(-0.5 * Gamma * abs(dt)) * cos(DMass * abs(dt)));

    return (std::pow(Epsilon, 2) / (2. * Gamma)) * Value * 100000;
  }

  Double_t interference::double_exponential(const Double_t x, Int_t check, const Double_t *par)
  {
    // Constants taken from mdfign.cin --> geanfi
    Double_t tau_S_org = 0.0587;
    Double_t tau_L_org = 49.75;

    Double_t gammaS = 1.0;                   // Wartość gamma_S do ustawienia zakresów
    Double_t gammaL = tau_S_org / tau_L_org; // Wartość gamma_L do ustawienia zakresów
    Double_t gamma = gammaS + gammaL;

    Double_t br_ks_00 = 0.30687;
    Double_t br_ks_pm = 0.69196;
    Double_t br_kl_00 = 0.000883;
    Double_t br_kl_pm = 0.001963;

    Double_t br_ks_pm_kl_00 = br_ks_pm * br_kl_00;
    Double_t br_ks_00_kl_pm = br_ks_00 * br_kl_pm;

    Double_t weight_A = br_ks_pm_kl_00 / (br_ks_pm_kl_00 + br_ks_00_kl_pm);
    Double_t weight_B = br_ks_00_kl_pm / (br_ks_pm_kl_00 + br_ks_00_kl_pm);

    Double_t dt = x * PhysicsConstants::tau_S_nonCPT / tau_S_org;

    Double_t value = 0.;

    if (dt >= 0)
    {
      value = ( weight_A * exp(-dt * gammaS) + 
                weight_B * exp(-dt * gammaL));
    }
    else
    {
      value = exp(-gammaS * std::abs(dt)) * weight_B +
              exp(-gammaL * std::abs(dt)) * weight_A;
    }

    return (gammaS * gammaL / gamma) * value;
  }

  Double_t interference::double_exponential_symmetric(const Double_t x, Int_t check, const Double_t *par)
  {
    // Constants taken from mdfign.cin --> geanfi
    Double_t tau_S_org = 0.0587;
    Double_t tau_L_org = 49.75;

    Double_t gammaS = 1.0;                   // Wartość gamma_S do ustawienia zakresów
    Double_t gammaL = tau_S_org / tau_L_org; // Wartość gamma_L do ustawienia zakresów
    Double_t gamma = gammaS + gammaL;

    Double_t weight_A = 0.5;
    Double_t weight_B = 0.5;

    Double_t dt = x * PhysicsConstants::tau_S_nonCPT / tau_S_org;

    Double_t value = 0.;

    if (dt >= 0)
    {
      value = ( weight_A * exp(-dt * gammaS) + 
                weight_B * exp(-dt * gammaL));
    }
    else
    {
      value = exp(-gammaS * std::abs(dt)) * weight_B +
              exp(-gammaL * std::abs(dt)) * weight_A;
    }

    return (gammaS * gammaL / gamma) * value;
  }

  Double_t interference::fit_function(const Double_t x, Int_t check, const Double_t *par)
  {
    return interf_function(x, check, par) / double_exponential(x, 1, par);
  }

  Double_t interference::fit_function_symmetric(const Double_t x, Int_t check, const Double_t *par)
  {
    return interf_function_symmetric(x, check, par) / double_exponential_symmetric(x, 1, par);
  }

  ////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////////////////////////////////////////////

  void interference::bin_extraction(TString channel, TH1 *histogram)
  {
    for (Int_t i = 0; i < _bin_number; i++)
      b[channel][i] = (histogram->GetBinContent(i + 1));

    for (Int_t i = 0; i < _bin_number; i++)
      e[channel][i] = (histogram->GetBinError(i + 1));
  };

  ////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////////////////////////////////////////////

  void interference::mc_randomize()
  {
    UInt_t rnd_ind;
    srand(time(NULL));

    for (Int_t i = 0; i < KLOE::channNum; i++)
    {
      for (Int_t j = 0; j < time_diff[i].size(); j++)
      {
        rnd_ind = rand() % 2;

        if (rnd_ind == 0)
        {
          if (i == 0)
          {
            time_diff_rand_mc[i].push_back(time_diff[i][j]);
            time_diff_gen_rand_mc.push_back(time_diff_gen[j]);
          }
          else
            time_diff_rand_mc[i].push_back(time_diff[i][j]);
        }
        else if (rnd_ind == 1)
        {
          if (i == 0)
          {
            time_diff_rand_data[i].push_back(time_diff[i][j]);
            time_diff_gen_rand_data.push_back(time_diff_gen[j]);
          }
          else
            time_diff_rand_data[i].push_back(time_diff[i][j]);
        }
      }
    }
  }

  ////////////////////////////////////////////////////////////////////////////////////////////////////////
  ////////////////////////////////////////////////////////////////////////////////////////////////////////

  //! Fitting with splitted regeneration into 4 parts
  Double_t interference::interf_chi2_split(const Double_t *xx)
  {
    /////////////////////////////////////////////////////////////////////////////////////////////
    signal_event_weights_sum = 0.0;
    const std::size_t nCorrections = propagateSignalCorrectionErrors ? signalCorrectionErrors.size() : 0;
    std::vector<Double_t> dSum(nCorrections, 0.0), dIntegral(nCorrections, 0.0);
    std::vector<Double_t> rawSignal(_bin_number, 0.0);
    std::vector<std::vector<Double_t>> dSignal;
    Double_t signalIntegral = 0.0;
    if (propagateSignalCorrectionErrors)
    {
      if (signalCorrectionDerivatives.size() != signal_event_weights.size())
        throw std::runtime_error("Signal correction derivatives do not match selected events");
      dSignal.assign(_bin_number, std::vector<Double_t>(nCorrections, 0.0));
    }

    for (const auto &name : KLOE::channName)
    {
      if (ToLower(name.second) == "data")
        goto skip_data;

      if (channOmit(name.second))
        continue;

      for (UInt_t j = 0; j < time_diff[name.second].size(); j++)
      {
        if (ToLower(name.second) == "signal")
        {
          const double interferenceWeight = fit_function(time_diff_gen[j], 0, xx);
          double weight = interferenceWeight * signal_event_weights[j];
          const Double_t dt_reco = time_diff[name.second][j];
          const bool inNormRange = !signal_norm_in_range_only || (dt_reco >= _x_min && dt_reco < _x_max);
          if (inNormRange)
            signal_event_weights_sum += signal_event_weights[j];

          _frac_tmp[name.second]->Fill(time_diff[name.second][j], weight); //! Filling Signal
          if (propagateSignalCorrectionErrors)
          {
            const int bin = _frac_tmp[name.second]->FindFixBin(dt_reco);
            for (const auto &derivative : signalCorrectionDerivatives[j])
            {
              const std::size_t k = derivative.parameter;
              if (k >= nCorrections)
                throw std::runtime_error("Invalid signal correction parameter index");
              if (inNormRange)
              {
                dSum[k] += derivative.value;
                dIntegral[k] += interferenceWeight * derivative.value;
              }
              if (bin >= 1 && bin <= static_cast<int>(_bin_number))
                dSignal[bin - 1][k] += interferenceWeight * derivative.value;
            }
          }
        }
        else if (name.second == "Regeneration" && !regen_event_weights.empty())
        {
          _frac_tmp[name.second]->Fill(time_diff[name.second][j], regen_event_weights[j]);
        }
        else if (name.second == "3pi0" && !three_pi0_weights.empty())
          _frac_tmp[name.second]->Fill(time_diff[name.second][j], three_pi0_weights[j]);
        else if (name.second == "Semileptonic" && !semileptonic_weights.empty())
          _frac_tmp[name.second]->Fill(time_diff[name.second][j], semileptonic_weights[j]);
        else
          _frac_tmp[name.second]->Fill(time_diff[name.second][j]); //! Filling MC
      }

      //! Using correction factor and efficiency
      if (ToLower(name.second) == "signal")
      {
        const Double_t integral = signal_norm_in_range_only
                                      ? _frac_tmp[name.second]->Integral(1, _bin_number)
                                      : _frac_tmp[name.second]->Integral(0, _bin_number + 1);
        if (!std::isfinite(integral) || integral <= 0.0)
          throw std::runtime_error("Invalid signal integral in CP fit");
        signalIntegral = integral;
        if (propagateSignalCorrectionErrors)
          for (UInt_t j = 0; j < _bin_number; ++j)
            rawSignal[j] = _frac_tmp[name.second]->GetBinContent(j + 1);
        _frac_tmp[name.second]->Scale(signal_event_weights_sum / integral);

        for (UInt_t j = 0; j < _bin_number; j++)
        {
          _frac_tmp[name.second]->SetBinContent(j + 1, _frac_tmp[name.second]->GetBinContent(j + 1) * corr_vals[j]);
        }
      }

      _frac_tmp[name.second]->Scale(luminosity_factor);

      interference::bin_extraction(name.second, _frac_tmp[name.second]);
      /////////////////////////////////////////////////////////////////////////////////////////////

    skip_data:

      if (ToLower(name.second) != "data")
        continue;

      for (Int_t j = 0; j < time_diff[name.second].size(); j++)
        _frac_tmp[name.second]->Fill(time_diff[name.second][j]); //! Filling DATA

      interference::bin_extraction(name.second, _frac_tmp[name.second]);
    }

    /////////////////////////////////////////////////////////////////////////////////////////////

    Double_t value = 0;

    //! Sum of bins and errors for the fitting further

    b["MC sum"].clear();
    e["MC sum"].clear();

    b["MC sum"].resize(_bin_number, 0.0);
    e["MC sum"].resize(_bin_number, 0.0);

    for (const auto &name : KLOE::channName)
    {
      if (channOmit(name.second))
        continue;

      for (Int_t j = 0; j < _bin_number; j++)
      {
        // Pobieramy dt środka binu, aby wiedzieć w którym przedziale splitu jesteśmy
        Double_t dt_bin = _frac_tmp[name.second]->GetBinCenter(j + 1);

        // Magia: get_weight sam wie, czy użyć parametru pojedynczego, czy splitu
        Double_t weight = 1.0;
        weight = get_weight(name.second, dt_bin, xx);


        const Bool_t apply_br = ApplyBrCorrection(name.second);
        Double_t brcf_val = apply_br ? BRCF.BRcorrectionFactors[name.second] : 1.0;
        Double_t brcf_err = apply_br ? BRCF.BRcorrectionFactors_err[name.second] : 0.0;

        // Zewnętrzna stała skalująca per-split dla regeneracji
        Double_t s_val = 1.0, s_err = 0.0;
        if (name.second == "Regeneration")
        {
          const RegenSplitScaling &rs = _regenScaling[getSplitIndex(dt_bin)];
          s_val = rs.val;
          s_err = rs.err;
        }

        // k = BRCF * 1.09 * weight * s_val
        Double_t k = brcf_val * weight * s_val;

        // Propagacja błędu: dk^2 = (brcf_err * 1.09 * weight * s_val)^2
        //                         + (brcf_val * 1.09 * weight * s_err)^2
        // (błąd wagi pochodzi z minimizera, nie propagujemy go tu ręcznie)
        Double_t dk = weight * std::sqrt(std::pow(brcf_err * s_val, 2) +
                                         std::pow(brcf_val * s_err, 2));

        Double_t b_val = k * b[name.second][j];
        Double_t e_val = std::sqrt(std::pow(k * e[name.second][j], 2) + std::pow(dk * b[name.second][j], 2));

        b["MC sum"][j] += b_val;
        e["MC sum"][j] += std::pow(e_val, 2);

        _frac_tmp[name.second]->SetBinContent(j + 1, b_val);
        _frac_tmp[name.second]->SetBinError(j + 1, e_val);
      }
    }

    if (propagateSignalCorrectionErrors)
    {
      signalCorrectionCovariance.assign(_bin_number, std::vector<Double_t>(_bin_number, 0.0));
      std::vector<std::vector<Double_t>> jacobian(_bin_number, std::vector<Double_t>(nCorrections, 0.0));
      const Double_t br = ApplyBrCorrection("Signal") ? BRCF.BRcorrectionFactors["Signal"] : 1.0;
      for (UInt_t i = 0; i < _bin_number; ++i)
      {
        const Double_t dt = _frac_tmp["Signal"]->GetBinCenter(i + 1);
        const Double_t scale = luminosity_factor * br * get_weight("Signal", dt, xx) * corr_vals[i];
        for (std::size_t k = 0; k < nCorrections; ++k)
          jacobian[i][k] = scale * (
              signal_event_weights_sum / signalIntegral * dSignal[i][k] +
              rawSignal[i] / signalIntegral * dSum[k] -
              signal_event_weights_sum * rawSignal[i] / (signalIntegral * signalIntegral) * dIntegral[k]);
      }
      for (UInt_t i = 0; i < _bin_number; ++i)
        for (UInt_t j = 0; j <= i; ++j)
        {
          Double_t covariance = 0.0;
          for (std::size_t k = 0; k < nCorrections; ++k)
            covariance += jacobian[i][k] * jacobian[j][k] *
                          signalCorrectionErrors[k] * signalCorrectionErrors[k];
          signalCorrectionCovariance[i][j] = covariance;
          signalCorrectionCovariance[j][i] = covariance;
        }
    }

    std::vector<Int_t> activeBins;
    std::vector<Double_t> residuals(_bin_number, 0.0), variances(_bin_number, 0.0);
    for (Int_t i = 0; i < _bin_number; i++)
    {
      const Double_t variance = std::pow(e["Data"][i], 2) + e["MC sum"][i];
      const Double_t residual = b["Data"][i] - b["MC sum"][i];
      const Double_t totalVariance = variance +
          (propagateSignalCorrectionErrors ? signalCorrectionCovariance[i][i] : 0.0);
      if (!std::isfinite(totalVariance) || totalVariance < 0.0 || !std::isfinite(residual))
        throw std::runtime_error("Invalid variance in CP fit bin " + std::to_string(i + 1));
      if (totalVariance > 0.0)
      {
        if (propagateSignalCorrectionErrors)
        {
          activeBins.push_back(i);
          residuals[i] = residual;
          variances[i] = variance;
        }
        else
          value += residual * residual / variance;
      }
      else if (residual != 0.0)
        throw std::runtime_error("Invalid variance in CP fit bin " + std::to_string(i + 1));

      _frac_tmp["Data"]->SetBinContent(i + 1, b["Data"][i]);
      _frac_tmp["Data"]->SetBinError(i + 1, e["Data"][i]);

      _frac_tmp["MC sum"]->SetBinContent(i + 1, b["MC sum"][i]);
      _frac_tmp["MC sum"]->SetBinError(i + 1, std::sqrt(e["MC sum"][i]));
    }
    if (propagateSignalCorrectionErrors && !activeBins.empty())
    {
      TMatrixDSym covariance(activeBins.size());
      TVectorD residual(activeBins.size());
      for (std::size_t i = 0; i < activeBins.size(); ++i)
      {
        residual[i] = residuals[activeBins[i]];
        for (std::size_t j = 0; j <= i; ++j)
        {
          covariance(i, j) = signalCorrectionCovariance[activeBins[i]][activeBins[j]];
          if (i == j)
            covariance(i, j) += variances[activeBins[i]];
          covariance(j, i) = covariance(i, j);
        }
      }
      TDecompChol decomposition(covariance);
      TVectorD solution(residual);
      if (!decomposition.Decompose() || !decomposition.Solve(solution))
        throw std::runtime_error("CP fit covariance matrix is not positive definite");
      value = residual * solution;
    }

    for (const auto &name : KLOE::channName)
    {
      _frac[name.second] = (TH1D *)_frac_tmp[name.second]->Clone("Fitted histo " + name.second);

      // 1. Czyszczenie zawartości i błędów
      _frac_tmp[name.second]->Reset("ICESM");

      // 2. KLUCZOWE: Całkowite wyczyszczenie i odświeżenie struktury Sumw2
      if (_frac_tmp[name.second]->GetSumw2N() > 0)
      {
        _frac_tmp[name.second]->GetSumw2()->Set(0); // Zerowanie alokacji tablicy wag
        _frac_tmp[name.second]->Sumw2();            // Re-inicjalizacja czystej struktury
      }
    }

    return value;
  };

  //! Fitting with excluded regeneration peaks
  Double_t interference::interf_chi2_excluded(const Double_t *xx)
  {
    // Exclusion of regeneration peaks - to be defined in a class' constructor

    Double_t ReFit = xx[0];
    Double_t ImFit = xx[1];
    Double_t Norm[6] = {xx[2], xx[3], xx[4], xx[5], xx[6], xx[7]};

    /////////////////////////////////////////////////////////////////////////////////////////////
    for (Int_t i = 0; i < KLOE::channNum; i++)
    {
      for (Int_t j = 0; j < time_diff[i].size(); j++)
      {
        if (time_diff[i][j] < exclusions[0] && time_diff[i][j] > exclusions[1] &&
            time_diff[i][j] < exclusions[2] && time_diff[i][j] > exclusions[3])
        {
          if (i == 0)
            _frac[i]->Fill(time_diff[i][j], fit_function(time_diff_gen[j], 0, xx));
          else
            _frac[i]->Fill(time_diff[i][j]);
        }
      }

      if (i == 0)
      {
        _frac[i]->Scale(_frac[i]->GetEntries() / _frac[i]->Integral(0, _bin_number + 1));
        interference::bin_extraction(i, _frac[i]);
      }
      else
        interference::bin_extraction(i, _frac[i]);
    }

    for (Int_t i = 0; i < KLOE::channNum - 2; i++)
      _frac[i]->Reset("ICESM");
    /////////////////////////////////////////////////////////////////////////////////////////////

    Double_t value = 0, *bin_sum, *err_sum;

    bin_sum = new Double_t[_bin_number];
    err_sum = new Double_t[_bin_number];

    for (Int_t i = 0; i < _bin_number; i++)
    {
      bin_sum[i] = 0.;
      err_sum[i] = 0.;
    }

    for (Int_t i = 0; i < KLOE::channNum - 3; i++)
      for (Int_t j = 0; j < _bin_number; j++)
      {
        bin_sum[j] += Norm[i] * b[i][j];
        err_sum[j] += std::pow(Norm[i] * e[i][j], 2);
      }

    for (Int_t i = 0; i < _bin_number; i++)
      value += std::pow(b[6][i] - bin_sum[i], 2) / (std::pow(e[6][i], 2) + err_sum[i] / 2.);

    return value;
  };

  //! Fitting 1/2 signal MC to 1/2 'DATA'
  Double_t interference::interf_chi2_mc(const Double_t *xx)
  {

    //* Fitting interference for MC splitted in half

    Double_t ReFit = xx[0];
    Double_t ImFit = xx[1];
    Double_t Norm = xx[2];

    /////////////////////////////////////////////////////////////////////////////////////////////

    for (Int_t j = 0; j < time_diff_rand_mc["Signal"].size(); j++)
      _frac["Signal"]->Fill(time_diff_rand_mc["Signal"][j], fit_function(time_diff_gen_rand_mc[j], 0, xx));

    for (Int_t j = 0; j < time_diff_rand_data["Signal"].size(); j++)
      _frac["Data"]->Fill(time_diff_rand_data["Signal"][j], fit_function(time_diff_gen_rand_data[j], 0, xx));

    _frac["Signal"]->Scale(_frac["Signal"]->GetEntries() / _frac["Signal"]->Integral(0, _bin_number + 1));
    interference::bin_extraction("Signal", _frac["Signal"]);

    _frac["Data"]->Scale(_frac["Data"]->GetEntries() / _frac["Data"]->Integral(0, _bin_number + 1));
    interference::bin_extraction("Data", _frac["Data"]);

    _frac["Signal"]->Reset("ICESM");
    _frac["Data"]->Reset("ICESM");

    /////////////////////////////////////////////////////////////////////////////////////////////

    Double_t value = 0;

    for (Int_t i = 0; i < _bin_number; i++)
    {
      b["MC sum"][i] = 0.;
      e["MC sum"][i] = 0.;
    }

    for (Int_t j = 0; j < _bin_number; j++)
    {
      b["MC sum"][j] += Norm * b["Signal"][j];
      e["MC sum"][j] += std::pow(Norm * e["Signal"][j], 2);
    }

    for (Int_t i = 0; i < _bin_number; i++)
      value += std::pow(b["Data"][i] - b["MC sum"][i], 2) / (std::pow(e["Data"][i], 2) + e["MC sum"][i]);

    return value;
  };

  //! Fitting signal MC to DATA after efficiency correction
  Double_t interference::interf_chi2_mc_data(const Double_t *xx)
  {
    Double_t ReFit = xx[0];
    Double_t ImFit = xx[1];
    std::map<TString, std::vector<Double_t>> Norm;

    for (const auto &name : KLOE::channName)
    {
      if (name.second == "Signal")
      {
        Norm[name.second].push_back(xx[2]); // Signal norm
      }

      if (name.second == "Regeneration")
      {
        Norm[name.second].push_back(tmp_norm[name.second][0]); // Left DC Wall
        Norm[name.second].push_back(tmp_norm[name.second][1]); // Left beam pipe Wall
        Norm[name.second].push_back(tmp_norm[name.second][2]); // Right beam pipe Wall
        Norm[name.second].push_back(tmp_norm[name.second][3]); // Right DC Wall
      }

      if (name.second == "Omega")
        Norm[name.second].push_back(tmp_norm[name.second][4]); // Background norms

      if (name.second == "3pi0")
        Norm[name.second].push_back(tmp_norm[name.second][5]); // Background norms

      if (name.second == "Semileptonic")
        Norm[name.second].push_back(tmp_norm[name.second][6]); // Background norms

      if (name.second == "Other")
        Norm[name.second].push_back(tmp_norm[name.second][7]); // Background norms
    }

    /////////////////////////////////////////////////////////////////////////////////////////////
    for (const auto &name : KLOE::channName)
    {
      for (Int_t j = 0; j < time_diff[name.second].size(); j++)
      {
        if (name.second == "Signal")
          _frac[name.second]->Fill(time_diff[name.second][j], Norm[name.second][0] * interf_function(time_diff[name.second][j], 0, xx)); //! Filling Signal
        else if (name.second == "Regeneration")
        {
          if (time_diff[name.second][j] < left_x_split)
            _frac[name.second]->Fill(time_diff[name.second][j], Norm[name.second][0]);
          else if (time_diff[name.second][j] > left_x_split && time_diff[name.second][j] < center_x_split)
            _frac[name.second]->Fill(time_diff[name.second][j], Norm[name.second][1]);
          else if (time_diff[name.second][j] > center_x_split && time_diff[name.second][j] < right_x_split)
            _frac[name.second]->Fill(time_diff[name.second][j], Norm[name.second][2]);
          else if (time_diff[name.second][j] > right_x_split)
            _frac[name.second]->Fill(time_diff[name.second][j], Norm[name.second][3]);
        }
        else
        {
          _frac[name.second]->Fill(time_diff[name.second][j], Norm[name.second][0]); //! Filling background
        }
      }

      //! Using correction factor and efficiency
      if (name.second == "Signal")
      {
        _frac[name.second]->Scale(_frac[name.second]->GetEntries() / _frac[name.second]->Integral(0, _bin_number + 1));

        for (Int_t k = 1; k <= _bin_number; k++)
          _frac[name.second]->SetBinContent(k, _frac[name.second]->GetBinContent(k) / corr_vals[k - 1]);

        interference::bin_extraction(name.second, _frac[name.second]);
      }

      /////////////////////////////////////////////////////////////////////////////////////////////

      if (name.second != "Data")
        continue;

      for (Int_t j = 0; j < time_diff[name.second].size(); j++)
        _frac[name.second]->Fill(time_diff[name.second][j]); //! Filling DATA

      for (const auto &name1 : KLOE::channName)
      {
        _frac[name.second]->Add(_frac[name1.second], -1.);
      }

      for (Int_t k = 1; k <= _bin_number; k++)
        _frac[name.second]->SetBinContent(k, _frac[name.second]->GetBinContent(k) / corr_vals[k - 1]);

      interference::bin_extraction(6, _frac[name.second]);
    }

    /////////////////////////////////////////////////////////////////////////////////////////////

    for (const auto &name : KLOE::channName)
      _frac[name.second]->Reset("ICESM");

    /////////////////////////////////////////////////////////////////////////////////////////////

    Double_t value = 0;

    //! Sum of bins and errors for the fitting further

    b["MC sum"].resize(_bin_number, 0.0);
    e["MC sum"].resize(_bin_number, 0.0);

    for (Int_t j = 0; j < _bin_number; j++)
    {
      b["MC sum"][j] += Norm["Signal"][0] * b["Signal"][j];
      e["MC sum"][j] += std::pow(Norm["Signal"][0] * e["Signal"][j], 2);
    }

    for (Int_t i = 0; i < _bin_number; i++)
    {
      value += std::pow(b["Data"][i] - b["MC sum"][i], 2) / (std::pow(e["Data"][i], 2) + e["MC sum"][i]);
    }

    return value;
  };

  //! Fitting 1/2 total MC to 1/2 'DATA'
  Double_t interference::interf_chi2_bcg(const Double_t *xx)
  {

    //* Fitting interference for MC splitted in half

    Double_t ReFit = xx[0];
    Double_t ImFit = xx[1];
    Double_t Norm[6] = {xx[2], xx[3], xx[4], xx[5], xx[6], xx[7]};

    /////////////////////////////////////////////////////////////////////////////////////////////

    for (auto const &name : KLOE::channName)
    {
      for (Int_t j = 0; j < time_diff_rand_mc[name.second].size(); j++)
      {
        if (name.second == "Signal")
          _frac[name.second]->Fill(time_diff_rand_mc[name.second][j], interf_function(time_diff_gen_rand_mc[j], 0, xx));
        else
          _frac[name.second]->Fill(time_diff_rand_mc[name.second][j]);
      }

      for (Int_t j = 0; j < time_diff_rand_data[name.second].size(); j++)
      {
        if (name.second == "Signal")
          _frac_data[name.second]->Fill(time_diff_rand_data[name.second][j], interf_function(time_diff_gen_rand_data[j]));
        else
          _frac_data[name.second]->Fill(time_diff_rand_data[name.second][j]);
      }

      _frac[name.second]->Scale(_frac[name.second]->GetEntries() / _frac[name.second]->Integral(0, _bin_number + 1));
      interference::bin_extraction(name.second, _frac[name.second]);

      _frac_data[name.second]->Scale(_frac_data[name.second]->GetEntries() / _frac_data[name.second]->Integral(0, _bin_number + 1));
      _frac["Data"]->Add(_frac_data[name.second]);

      interference::bin_extraction("Data", _frac["Data"]);

      _frac[name.second]->Reset("ICESM");
      _frac_data[name.second]->Reset("ICESM");
    }

    /////////////////////////////////////////////////////////////////////////////////////////////

    Double_t value = 0;

    for (Int_t i = 0; i < _bin_number; i++)
    {
      b["MC sum"][i] = 0.;
      e["MC sum"][i] = 0.;
    }

    for (Int_t i = 0; i < KLOE::channNum; i++)
      for (Int_t j = 0; j < _bin_number; j++)
      {
        b["MC sum"][j] += Norm[i] * b[i][j];
        e["MC sum"][j] += std::pow(Norm[i] * e[i][j], 2);
      }

    for (Int_t i = 0; i < _bin_number; i++)
      value += std::pow(b["Data"][i] - b["MC sum"][i], 2) / (std::pow(e["Data"][i], 2) + e["MC sum"][i]);

    return value;
  };

  //! Auxillary function to use any of the others
  Double_t interference::interf_chi2(const Double_t *xx)
  {
    if (_mode == "split")
      return interf_chi2_split(xx);
    else if (_mode == "excluded")
      return interf_chi2_excluded(xx);
    else if (_mode == "mc")
      return interf_chi2_mc(xx);
    else if (_mode == "bcg")
      return interf_chi2_bcg(xx);
    else if (_mode == "final")
      return interf_chi2_mc_data(xx);
    else
      return -999.0;
  };

  void interference::ClearVectors()
  {
    for (const auto &name : KLOE::channName)
    {
      time_diff[name.second].clear();
      time_diff[name.second].shrink_to_fit();
    }

    time_diff_gen.clear();
    time_diff_gen.shrink_to_fit();
  }

  /// Returns the regeneration split-region index for a given Delta-t:
  ///   0 = far_left   (dt < left_x_split)
  ///   1 = near_left  (left_x_split <= dt < center_x_split)
  ///   2 = near_right (center_x_split <= dt < right_x_split)
  ///   3 = far_right  (dt >= right_x_split)
  Int_t interference::getSplitIndex(Double_t dt) const
  {
    if (dt < left_x_split)
      return 0;
    if (dt < center_x_split)
      return 1;
    if (dt < right_x_split)
      return 2;
    return 3;
  }

  Double_t KLOE::interference::get_weight(TString channel, Double_t dt, const Double_t *xx)
  {
    auto it = channel_to_indices.find(channel);
    if (it == channel_to_indices.end() || it->second.empty())
      return 0.0;

    const std::vector<Int_t> &indices = it->second;

    // SCENARIUSZ A: Kanał ma tylko jeden parametr (Signal, Omega, lub grupa A_bcg)
    if (indices.size() == 1)
    {
      Int_t idx = indices[0];
      return (idx != -1) ? xx[idx] : 1.0;
    }

    // SCENARIUSZ B: Kanał ma wiele parametrów (Regeneracja ze splitem)
    if (channel == "Regeneration" && indices.size() >= 4)
    {
      if (dt < left_x_split)
        return (indices[0] != -1) ? xx[indices[0]] : 1.0;
      else if (dt < center_x_split)
        return (indices[1] != -1) ? xx[indices[1]] : 1.0;
      else if (dt < right_x_split)
        return (indices[2] != -1) ? xx[indices[2]] : 1.0;
      else
        return (indices[3] != -1) ? xx[indices[3]] : 1.0;
    }

    return 1.0;
  }
}
