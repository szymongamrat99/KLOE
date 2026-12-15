#ifndef INTERFERENCE_H
#define INTERFERENCE_H

#include "kloe_class.h"
#include <const.h>
#include "TMath.h"
#include "TString.h"
#include "TH1.h"
#include "TGraph.h"
#include <string>
#include <iostream>
#include <TGraphErrors.h>
#include <TFile.h>
#include <vector>
#include <array>
#include <BRCorrectionFactors.h>
#include <TH2.h>
#include <TMatrixD.h>

#ifndef REGEN_KIN_RANGE_DEFINED
#define REGEN_KIN_RANGE_DEFINED
struct RegenKinRange
{
  std::string variable;
  std::string histName;
  Double_t rangeMin;
  Double_t rangeMax;
};
#endif

namespace KLOE
{
  class interference
  {
  public:
    std::map<TString, std::vector<Double_t>> time_diff;
    std::vector<Double_t> time_diff_gen, regen_event_weights, regen_weight_errors;
    std::vector<Double_t> three_pi0_weights, semileptonic_weights, signal_event_weights;
    struct SignalCorrectionDerivative
    {
      std::size_t parameter;
      Double_t value;
    };
    bool propagateSignalCorrectionErrors = false;
    std::vector<Double_t> signalCorrectionErrors;
    std::vector<std::vector<SignalCorrectionDerivative>> signalCorrectionDerivatives;
    std::vector<std::vector<Double_t>> signalCorrectionCovariance;
    std::map<TString, std::vector<Double_t>> time_diff_rand_mc, time_diff_rand_data;
    std::vector<Double_t> time_diff_gen_rand_mc, time_diff_gen_rand_data;

    TH1 *weightErrorSignal;

    Double_t *exclusions, left_x_split, center_x_split, right_x_split;
    Double_t signal_event_weights_sum;
    Double_t luminosity_factor = 1.07906;
    Bool_t signal_norm_in_range_only = false;
    std::map<TString, Bool_t> apply_br_correction; // per channel; missing channel = applied
    Bool_t ApplyBrCorrection(const TString &channel) const
    {
      const auto it = apply_br_correction.find(channel);
      return it == apply_br_correction.end() || it->second;
    }

    std::vector<Double_t> init_vars, step;

    Double_t *corr_vals, *eff_vals, *resi_vals;

    std::map<TString, std::vector<Double_t>> tmp_norm;

    // Mapa przechowująca indeksy parametrów z minimizera dla każdego kanału
    std::map<TString, std::vector<Int_t>> channel_to_indices;

    //////////////////////////////////////////////////////////////////////////////////////////////////////

    interference() {};

    interference(TString mode, Bool_t corr_check, UInt_t bin_number, Double_t x_min, Double_t x_max, Double_t *split) : _mode(mode), _corr_check(corr_check), _bin_number(bin_number), _x_min(x_min), _x_max(x_max)
    {

      if (_mode == "split")
        num_of_vars = 11;
      else if (_mode == "exclude")
        num_of_vars = 8;
      else if (_mode == "mc")
        num_of_vars = 3;
      else if (_mode == "bcg")
        num_of_vars = 8;
      else if (_mode == "final")
        num_of_vars = 3;

      //////////////////////////////////////////////////////////////////////////////////

      left_x_split = split[0];
      center_x_split = split[1];
      right_x_split = split[2];

      for (const auto &name : KLOE::channName)
      {
        e[name.second] = std::vector<Double_t>(bin_number, 0.);
        b[name.second] = std::vector<Double_t>(bin_number, 0.);
      }

      //////////////////////////////////////////////////////////////////////////////////

      resi_vals = new Double_t[bin_number];

      // Channels of MC: pm00, regen, omega, three, semi, other bcg (6)

      for (const auto &name : KLOE::channName)
      {
        _frac[name.second] = new TH1D("Fitted histo " + name.second,
                                      "",
                                      bin_number,
                                      x_min,
                                      x_max);
        _frac_tmp[name.second] = new TH1D("Fitted histo tmp " + name.second,
                                      "",
                                      bin_number,
                                      x_min,
                                      x_max);

        _frac[name.second]->SetLineColor(KLOE::channColor.at(name.second));
        _frac_tmp[name.second]->SetLineColor(KLOE::channColor.at(name.second));
      }

      // Covariance matrix for weight signal
      weightErrorSignal = new TH1D("Weight error signal", "", bin_number, x_min, x_max);

      // Fractions of MC for 1/2 MC - 1/2 fake DATA fit
      if (_mode == "mc" || _mode == "bcg")
      {
        for (const auto &name : KLOE::channName)
        {
          _frac_data[name.second] = new TH1D("MC 'data' fracs " + name.second,
                                             "",
                                             bin_number,
                                             x_min,
                                             x_max);

          _frac_data[name.second]->SetLineColor(KLOE::channColor.at(name.second));
        }
      }

      _data_sub = new TH1D("DATA subtraction histogram", "", _bin_number, _x_min, _x_max);

      _mc_sub = new TH1D("MC subtraction histogram", "", _bin_number, _x_min, _x_max);

      for (const auto &name : KLOE::channName)
      {
        b[name.second] = std::vector<Double_t>(_bin_number, 0.);
        e[name.second] = std::vector<Double_t>(_bin_number, 0.);
      }

      //////////////////////////////////////////////////////////////////////////////////////////////////

      corr_vals = new Double_t[_bin_number];

      if (_corr_check == true)
      {
        TFile file("../Efficiency_analysis/correction_factor.root");

        corr_factor = (TGraphErrors *)file.Get("correction_factor");
        corr_vals = corr_factor->GetY();

        file.Close();
      }
      else
      {
        for (Int_t i = 0; i < bin_number; i++)
          corr_vals[i] = 1.;
      }

      ///////////////////////////////////////////////////////////////////////////////////
      ///////////////////////////////////////////////////////////////////////////////////

      eff_vals = new Double_t[bin_number];

      ///////////////////////////////////////////////////////////////////////////////////
    };

    //! Overloading of constructor for exclusion method

    //////////////////////////////////////////////////////////////////////////////////////////////////////

    void bin_extraction(TString channel, TH1 *histogram);

    void mc_randomize();

    //////////////////////////////////////////////////////////////////////////////////////////////////////

    Double_t interf_function(const Double_t x, Int_t check = 1, const Double_t *par = 0);
    Double_t interf_function_symmetric(const Double_t x, Int_t check = 1, const Double_t *par = 0);
    Double_t double_exponential(const Double_t x, Int_t check = 1, const Double_t *par = 0);
    Double_t double_exponential_symmetric(const Double_t x, Int_t check = 1, const Double_t *par = 0);

    Double_t fit_function(const Double_t x, Int_t check = 1, const Double_t *par = 0);
    Double_t fit_function_symmetric(const Double_t x, Int_t check = 1, const Double_t *par = 0);

    Double_t interf_chi2_split(const Double_t *xx);
    Double_t interf_chi2_excluded(const Double_t *xx);

    Double_t interf_chi2_mc(const Double_t *xx);
    Double_t interf_chi2_mc_data(const Double_t *xx);
    Double_t interf_chi2_bcg(const Double_t *xx);

    Double_t interf_chi2(const Double_t *xx);

    void ClearVectors();

    ////////////////////////////////////////////////////////////////////////////////////////////////////
    /////////////////////////////////////////////////////////////////////////////////////////////////////
    /////////////////////////////////////////////////////////////////////////////////////////////////////

    TH1 *getFracHistogram(TString channel)
    {
      return _frac[channel];
    };

    Int_t getBinNumber()
    {
      return _bin_number;
    };

    Bool_t channOmit(TString channel)
    {
      if (ToLower(channel) == "data" || ToLower(channel) == "mc sum" || ToLower(channel) == "pi+pi-pi+pi-")
        return true;
      else
        return false;
    };

    void SetParamIndex(TString name, Int_t index) { fParamIndices[name] = index; }

    // -------------------------------------------------------------------------
    // External per-split scaling constants for the Regeneration histogram.
    // Order: [0]=far_left, [1]=near_left, [2]=near_right, [3]=far_right.
    // These are NOT fit parameters – they are fixed, externally determined
    // factors (e.g. from a data/MC ratio in a control region) with their own
    // statistical uncertainties that are propagated into the chi2 bin errors.
    struct RegenSplitScaling
    {
      Double_t val = 1.0; ///< Scaling factor
      Double_t err = 0.0; ///< Absolute uncertainty on val
    };

    void SetRegenScaling(const std::array<RegenSplitScaling, 4> &s) { _regenScaling = s; }
    // -------------------------------------------------------------------------

    void SetRegenCorrMatrices(const std::vector<RegenKinRange> &ranges,
                              const std::map<std::string, TH2 *> &matrices)
    {
      _regenKinRanges = ranges;
      _regenCorrMatrices = matrices;
    }

    const std::map<std::string, TH2 *> &GetRegenCorrMatrices() const { return _regenCorrMatrices; }
    const std::vector<RegenKinRange> &GetRegenKinRanges() const { return _regenKinRanges; }

  private:
    TString _mode; //! "split", "window", "excluded, "mc", "bcg", "all"
    TGraphErrors *corr_factor, *eff_factor;

    std::array<RegenSplitScaling, 4> _regenScaling; // [far_left, near_left, near_right, far_right]

    /// Returns the split-region index (0-3) for a given Delta-t value.
    Int_t getSplitIndex(Double_t dt) const;

    Int_t _bin_number;
    Double_t _x_min, _x_max;

    /////////////////////////////////////////////////////////////////////////////////////////////////////

    std::map<TString, std::vector<Double_t>> b, e;

    std::map<TString, TH1 *> _frac, _frac_data, _frac_tmp;

    TH1 *_data_sub, *_mc_sub;

    std::vector<Double_t> fit_pars;

    UInt_t num_of_vars;

    Bool_t _corr_check;

    std::map<TString, Int_t> fParamIndices;

    // Macierze korekcji 2D: histName → TH2* (wczytane z pliku, SetDirectory(0))
    std::map<std::string, TH2 *> _regenCorrMatrices;
    // Definicje zakresów kinematycznych dla każdej macierzy
    std::vector<RegenKinRange> _regenKinRanges; // wymaga #include fit_setter.h lub własnej kopii struktury

    KLOE::BRCorrectionFactors BRCF;

    // Funkcja pomocnicza do pobierania wagi (dodaj w pliku .cpp klasy)
    Double_t get_weight(TString channel, Double_t dt, const Double_t *xx);

    /////////////////////////////////////////////////////////////////////////////////////////////////////
  };
} // namespace KLOE

#endif