#include <ctime>
#include <iostream>
#include <limits>
#include <fstream>
#include <memory>
#include <stdexcept>

#include <TROOT.h>
#include <TDirectory.h>
#include <TTree.h>
#include <TFile.h>
#include <TChain.h>
#include <Math/Minimizer.h>
#include <Math/Factory.h>
#include <Math/Functor.h>
#include <TCanvas.h>
#include <TProfile.h>
#include <TMath.h>
#include <TRatioPlot.h>
#include <TStyle.h>
#include <TGraphAsymmErrors.h>
#include <TEfficiency.h>
#include <TLegend.h>
#include <TBufferJSON.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TTreeReaderArray.h>
#include <TSpline.h>
#include <boost/progress.hpp>
#include <boost/filesystem.hpp>
#include <TF1.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TVectorD.h>
#include <set>
#include <TFitResultPtr.h>
#include <TFitResult.h>

#include <BRCorrectionFactors.h>

#include "../inc/fit_setter.h"
#include "../../RegenerationAnalysis/inc/regen_frac_fit.h"

#include "../inc/cpfit.hpp"

struct SignalWeightPlotEvent
{
  double dt;
  double total;
  double chargedMode;
  double neutralMode;
  double fallback;
};

static double evaluateCorrectionSpline(const TSpline3 &spline, double x)
{
  if (!std::isfinite(x) || x < spline.GetXmin() || x > spline.GetXmax())
    return 1.0;
  const double value = spline.Eval(x);
  return std::isfinite(value) ? value : 1.0;
}

static json saveSignalWeightPlots(const std::vector<SignalWeightPlotEvent> &events,
                                  const std::string &outputPath, int weightBins,
                                  int dtBins, double dtMin, double dtMax)
{
  if (events.empty())
    throw std::runtime_error("Cannot plot signal weights without selected Signal events");

  const boost::filesystem::path output(outputPath);
  const std::string prefix = (output.parent_path() / (output.stem().string() + "_signal_weights")).string();
  const std::string rootPath = prefix + ".root";
  const std::string distributionPath = prefix + "_1d.pdf";
  const std::string dtPath = prefix + "_dt.pdf";
  for (const auto &path : {rootPath, distributionPath, dtPath})
    if (boost::filesystem::exists(path))
      throw std::runtime_error("Signal weight plot output already exists: " + path);

  double minWeight = 0.0, maxWeight = 0.0;
  for (const auto &entry : events)
  {
    if (!std::isfinite(entry.dt) || !std::isfinite(entry.total) ||
        !std::isfinite(entry.chargedMode) || !std::isfinite(entry.neutralMode) ||
        !std::isfinite(entry.fallback))
      throw std::runtime_error("Non-finite signal weight diagnostic input");
    minWeight = std::min({minWeight, entry.total, entry.chargedMode, entry.neutralMode, entry.fallback});
    maxWeight = std::max({maxWeight, entry.total, entry.chargedMode, entry.neutralMode, entry.fallback});
  }
  const double margin = std::max((maxWeight - minWeight) * 0.05, 0.05);
  minWeight -= margin;
  maxWeight += margin;
  if (!std::isfinite(minWeight) || !std::isfinite(maxWeight) || !(maxWeight > minWeight))
    throw std::runtime_error("Invalid range for signal weight plots");

  TDirectory::TContext directoryContext;
  TH1D total("signal_weight_total", "Signal event corrections;Correction weight;Events", weightBins, minWeight, maxWeight);
  TH1D chargedMode("signal_weight_pm", "#pi^{+}#pi^{-} mode factor;Correction weight;Events",
                   weightBins, minWeight, maxWeight);
  TH1D neutralMode("signal_weight_00", "#pi^{0}#pi^{0} mode factor;Correction weight;Events",
                   weightBins, minWeight, maxWeight);
  TH1D fallback("signal_weight_fallback", "Whole-weight fallback contribution;Correction weight;Events",
                weightBins, minWeight, maxWeight);
  TH2D dtWeights("signal_weight_vs_dt", "Signal event corrections;#Delta t_{boostlor} [#tau_{S}];Correction weight",
                 dtBins, dtMin, dtMax, weightBins, minWeight, maxWeight);
  TProfile mean("signal_weight_mean_vs_dt", "Mean signal correction;#Delta t_{boostlor} [#tau_{S}];Mean correction weight",
                dtBins, dtMin, dtMax);
  total.SetDirectory(nullptr);
  chargedMode.SetDirectory(nullptr);
  neutralMode.SetDirectory(nullptr);
  fallback.SetDirectory(nullptr);
  dtWeights.SetDirectory(nullptr);
  mean.SetDirectory(nullptr);
  for (const auto &entry : events)
  {
    total.Fill(entry.total);
    chargedMode.Fill(entry.chargedMode);
    neutralMode.Fill(entry.neutralMode);
    fallback.Fill(entry.fallback);
    dtWeights.Fill(entry.dt, entry.total);
    mean.Fill(entry.dt, entry.total);
  }

  {
    TFile file(rootPath.c_str(), "CREATE");
    if (file.IsZombie())
      throw std::runtime_error("Could not create signal weight ROOT file: " + rootPath);
    if (total.Write() <= 0 || chargedMode.Write() <= 0 || neutralMode.Write() <= 0 || fallback.Write() <= 0 ||
        dtWeights.Write() <= 0 || mean.Write() <= 0)
      throw std::runtime_error("Could not write signal weight ROOT histograms: " + rootPath);
    file.Close();
    if (file.TestBit(TFile::kWriteError))
      throw std::runtime_error("Could not finish signal weight ROOT file: " + rootPath);
  }

  {
    TCanvas canvas("signal_weight_distribution_canvas", "Signal correction weights", 900, 900);
    total.SetLineColor(kBlack);
    chargedMode.SetLineColor(kBlue + 1);
    neutralMode.SetLineColor(kRed + 1);
    total.SetLineWidth(2);
    chargedMode.SetLineWidth(2);
    neutralMode.SetLineWidth(2);
    total.SetMaximum(1.15 * std::max({total.GetMaximum(), chargedMode.GetMaximum(), neutralMode.GetMaximum()}));
    total.Draw("HIST");
    chargedMode.Draw("HIST SAME");
    neutralMode.Draw("HIST SAME");
    TLegend legend(0.65, 0.7, 0.88, 0.88);
    legend.AddEntry(&total, "Total applied", "l");
    legend.AddEntry(&chargedMode, "#pi^{+}#pi^{-} factor", "l");
    legend.AddEntry(&neutralMode, "#pi^{0}#pi^{0} factor", "l");
    legend.Draw();
    canvas.SaveAs(distributionPath.c_str());
  }
  {
    TCanvas canvas("signal_weight_dt_canvas", "Signal correction versus delta t", 900, 900);
    canvas.SetRightMargin(0.14);
    dtWeights.Draw("COLZ");
    mean.SetLineColor(kBlack);
    mean.SetMarkerColor(kBlack);
    mean.SetMarkerStyle(20);
    mean.Draw("E1 SAME");
    canvas.SaveAs(dtPath.c_str());
  }
  for (const auto &path : {distributionPath, dtPath})
    if (!boost::filesystem::is_regular_file(path) || boost::filesystem::file_size(path) == 0)
      throw std::runtime_error("Could not save signal weight plot: " + path);

  return {{"root", rootPath}, {"distribution", distributionPath}, {"deltaT", dtPath}};
}

static json saveSignalCorrectionUncertainty(KLOE::interference &event,
                                            const std::string &outputPath,
                                            int nBins, double xMin, double xMax)
{
  const boost::filesystem::path output(outputPath);
  const std::string prefix = (output.parent_path() /
      (output.stem().string() + "_signal_correction_uncertainty")).string();
  const std::string rootPath = prefix + ".root";
  const std::string correctionPath = prefix + "_correction.pdf";
  const std::string errorsPath = prefix + "_errors.pdf";
  for (const auto &path : {rootPath, correctionPath, errorsPath})
    if (boost::filesystem::exists(path))
      throw std::runtime_error("Signal correction uncertainty output already exists: " + path);

  const auto &times = event.time_diff.at("Signal");
  if (times.size() != event.signal_event_weights.size() ||
      times.size() != event.signalCorrectionDerivatives.size())
    throw std::runtime_error("Signal correction diagnostic inputs have inconsistent sizes");

  TDirectory::TContext directoryContext;
  TH1D sum("signal_correction_sum",
           "Sum of signal correction weights;#Delta t_{boostlor} [#tau_{S}];Sum of weights",
           nBins, xMin, xMax);
  TH1D entries("signal_correction_entries",
               "Selected signal events;#Delta t_{boostlor} [#tau_{S}];Events",
               nBins, xMin, xMax);
  TH1D mean("signal_correction_mean",
            "Mean signal correction (correction uncertainty only);#Delta t_{boostlor} [#tau_{S}];Mean correction weight",
            nBins, xMin, xMax);
  TH1D statError("signal_correction_sum_stat_error",
                 "Statistical uncertainty of sum;#Delta t_{boostlor} [#tau_{S}];Absolute uncertainty",
                 nBins, xMin, xMax);
  TH1D correctionError("signal_correction_sum_correction_error",
                       "Correction uncertainty of sum;#Delta t_{boostlor} [#tau_{S}];Absolute uncertainty",
                       nBins, xMin, xMax);
  TH1D totalError("signal_correction_sum_total_error",
                  "Total uncertainty of sum;#Delta t_{boostlor} [#tau_{S}];Absolute uncertainty",
                  nBins, xMin, xMax);
  for (TH1 *histogram : {&sum, &entries, &mean, &statError, &correctionError, &totalError})
  {
    histogram->SetDirectory(nullptr);
    histogram->SetStats(false);
  }
  sum.Sumw2();
  std::vector<std::vector<double>> derivatives(
      nBins + 2, std::vector<double>(event.signalCorrectionErrors.size(), 0.0));
  for (std::size_t i = 0; i < times.size(); ++i)
  {
    if (!std::isfinite(times[i]) || !std::isfinite(event.signal_event_weights[i]))
      throw std::runtime_error("Non-finite signal correction diagnostic input");
    const int bin = sum.FindFixBin(times[i]);
    sum.Fill(times[i], event.signal_event_weights[i]);
    entries.Fill(times[i]);
    for (const auto &derivative : event.signalCorrectionDerivatives[i])
      derivatives.at(bin).at(derivative.parameter) += derivative.value;
  }

  double maxError = 0.0;
  for (int bin = 0; bin <= nBins + 1; ++bin)
  {
    double correctionVariance = 0.0;
    for (std::size_t k = 0; k < event.signalCorrectionErrors.size(); ++k)
      correctionVariance += std::pow(derivatives[bin][k] * event.signalCorrectionErrors[k], 2);
    const double statistical = sum.GetBinError(bin);
    const double correction = std::sqrt(correctionVariance);
    const double total = std::hypot(statistical, correction);
    if (!std::isfinite(total))
      throw std::runtime_error("Non-finite signal correction diagnostic uncertainty");
    sum.SetBinError(bin, total);
    statError.SetBinContent(bin, statistical);
    correctionError.SetBinContent(bin, correction);
    totalError.SetBinContent(bin, total);
    statError.SetBinError(bin, 0.0);
    correctionError.SetBinError(bin, 0.0);
    totalError.SetBinError(bin, 0.0);
    const double count = entries.GetBinContent(bin);
    if (count > 0.0)
    {
      mean.SetBinContent(bin, sum.GetBinContent(bin) / count);
      mean.SetBinError(bin, correction / count);
      if (bin >= 1 && bin <= nBins)
        maxError = std::max(maxError, total);
    }
  }
  TH1D errorDistribution("signal_correction_sum_error_distribution",
                          "Total uncertainties of populated bins;Absolute uncertainty;Bins",
                          50, 0.0, maxError > 0.0 ? 1.05 * maxError : 1.0);
  errorDistribution.SetDirectory(nullptr);
  errorDistribution.SetStats(false);
  for (int bin = 1; bin <= nBins; ++bin)
    if (entries.GetBinContent(bin) > 0.0)
      errorDistribution.Fill(totalError.GetBinContent(bin));

  TH1 *signal = event.getFracHistogram("Signal");
  std::unique_ptr<TH1> corrected(dynamic_cast<TH1 *>(signal->Clone("signal_corrected")));
  if (!corrected)
    throw std::runtime_error("Could not clone fitted signal histogram");
  corrected->SetDirectory(nullptr);
  TH2D covariance("signal_correction_covariance",
                  "Signal correction covariance;#Delta t_{boostlor};#Delta t_{boostlor}",
                  nBins, xMin, xMax, nBins, xMin, xMax);
  covariance.SetDirectory(nullptr);
  for (int i = 0; i < nBins; ++i)
  {
    const double fittedError = signal->GetBinError(i + 1);
    corrected->SetBinError(i + 1, std::sqrt(fittedError * fittedError +
                                             event.signalCorrectionCovariance.at(i).at(i)));
    for (int j = 0; j < nBins; ++j)
      covariance.SetBinContent(i + 1, j + 1, event.signalCorrectionCovariance.at(i).at(j));
  }
  {
    TFile file(rootPath.c_str(), "CREATE");
    if (file.IsZombie())
      throw std::runtime_error("Could not create signal correction uncertainty file: " + rootPath);
    for (TH1 *histogram : std::array<TH1 *, 9>{corrected.get(), &covariance, &sum, &entries, &mean,
                                                &statError, &correctionError, &totalError, &errorDistribution})
      if (histogram->Write() <= 0)
        throw std::runtime_error("Could not write signal correction uncertainty file: " + rootPath);
    file.Close();
    if (file.TestBit(TFile::kWriteError))
      throw std::runtime_error("Could not finish signal correction uncertainty file: " + rootPath);
  }
  {
    TCanvas canvas("signal_correction_canvas", "Signal correction", 900, 900);
    canvas.Divide(1, 2);
    canvas.cd(1);
    sum.SetMarkerStyle(20);
    sum.Draw("E1");
    canvas.cd(2);
    mean.SetMarkerStyle(20);
    mean.Draw("E1");
    canvas.SaveAs(correctionPath.c_str());
  }
  {
    TCanvas canvas("signal_correction_errors_canvas", "Signal correction uncertainties", 900, 900);
    canvas.Divide(1, 2);
    canvas.cd(1);
    totalError.SetLineColor(kBlack);
    statError.SetLineColor(kBlue + 1);
    correctionError.SetLineColor(kRed + 1);
    totalError.SetLineWidth(2);
    statError.SetLineWidth(2);
    correctionError.SetLineWidth(2);
    totalError.SetMinimum(0.0);
    if (maxError > 0.0)
      totalError.SetMaximum(1.15 * maxError);
    totalError.Draw("HIST");
    statError.Draw("HIST SAME");
    correctionError.Draw("HIST SAME");
    TLegend legend(0.65, 0.7, 0.88, 0.88);
    legend.AddEntry(&totalError, "Total", "l");
    legend.AddEntry(&statError, "Statistical", "l");
    legend.AddEntry(&correctionError, "Correction", "l");
    legend.Draw();
    canvas.cd(2);
    errorDistribution.Draw("HIST");
    canvas.SaveAs(errorsPath.c_str());
  }
  for (const auto &path : {correctionPath, errorsPath})
    if (!boost::filesystem::is_regular_file(path) || boost::filesystem::file_size(path) == 0)
      throw std::runtime_error("Could not save signal correction uncertainty plot: " + path);
  return {{"root", rootPath}, {"correction", correctionPath}, {"errors", errorsPath},
          {"assumption", "independent histogram bins"}};
}

static int cp_fit_execute(TChain &chain, TString mode, bool check_corr, KLOE::pm00 &Obj,
                          const std::string &config_path, const std::string &output_path,
                          bool standaloneRun = false)
{
  gErrorIgnoreLevel = kBreak;

  int mcFiles = 0, dataFiles = 0;

  mcFiles = Utils::CountFiles(&chain, true);
  dataFiles = Utils::CountFiles(&chain, false);

  std::cout << "INFO: Number of MC files: " << mcFiles << std::endl;
  std::cout << "INFO: Number of Data files: " << dataFiles << std::endl;

  // =============================================================================
  KLOE::BaseKinematics
      baseKin;
  Int_t
      file_num;
  TFile
      *file_corr;
  // =============================================================================
  const TString cpfit_res_dir = Paths::cpfit_dir + Paths::result_dir;

  FitSetter setter(config_path);
  FitConfig cfg = setter.getFitConfig();
  if (cfg.eventWeights.propagateSignalCorrectionErrors && mode != "split")
    throw std::runtime_error("Signal correction error propagation is only available in split mode");
  const json diagnosticsConfig = setter.getRawConfig().value("diagnostics", json::object());
  const json weightPlotConfig = diagnosticsConfig.value("signalWeightPlots", json::object());
  const bool plotSignalWeights = weightPlotConfig.value("enabled", false);
  const int weightPlotBins = weightPlotConfig.value("weightBins", 100);
  const int weightPlotDtBins = weightPlotConfig.value("deltaTBins", 100);
  if (plotSignalWeights && (weightPlotBins <= 0 || weightPlotBins > 1000 ||
                            weightPlotDtBins <= 0 || weightPlotDtBins > 1000))
    throw std::runtime_error("Signal weight plot bin counts must be between 1 and 1000");
  if (plotSignalWeights && output_path.empty())
    throw std::runtime_error("Signal weight plots require an output path");
  std::vector<SignalWeightPlotEvent> signalWeightPlotEvents;

  const double lumiFactor = setter.getRawConfig().value("luminosityFactor", 1.07906);
  if (!std::isfinite(lumiFactor) || lumiFactor <= 0.0)
    throw std::runtime_error("Invalid luminosityFactor in CP fit configuration");
  std::cout << "INFO: Luminosity factor: " << lumiFactor << std::endl;

  Double_t *eff_vals;

  if (check_corr == true)
  {
    file_corr = new TFile("../Efficiency_analysis/correction_factor.root");
    TGraphAsymmErrors *eff_signal = (TGraphAsymmErrors *)file_corr->Get("correction_factor");
    eff_vals = eff_signal->GetY();

    delete eff_signal;
  }

  const double avgThreePi0Weight = cfg.eventWeights.threePi0;
  std::cout << "INFO: Average weighting factor for three pi0 events: " << avgThreePi0Weight << std::endl;

  const double avgSemileptonicWeight = cfg.eventWeights.semileptonic;
  std::cout << "INFO: Average weighting factor for semileptonic events: " << avgSemileptonicWeight << std::endl;

  struct SignalWeightObjects
  {
    std::unique_ptr<TH1> correction;
    std::unique_ptr<TSpline3> correctionSpline;
    std::unique_ptr<TSpline3> ratio;
    bool useCorrectionSpline = false;
    bool useCorrectionBin = false;
    bool applyToSignal = false;
    std::vector<std::size_t> correctionParameters;
  };
  std::map<std::string, SignalWeightObjects> signalWeightObjects;
  std::vector<double> signalCorrectionErrors;
  std::map<std::pair<std::string, std::string>, std::vector<std::size_t>> correctionParameters;
  const bool needsKsPmMean = cfg.eventWeights.scaleThreePi0ByKsPmMean;
  const bool needsKs00Mean = cfg.eventWeights.scaleSemileptonicByKs00Mean;
  const auto resolveCPFitPath = [](const std::string &configuredPath)
  {
    const boost::filesystem::path path(configuredPath);
    return (path.is_absolute() ? path : boost::filesystem::path(Paths::cpfit_dir.Data()) / path).string();
  };
  for (const auto &component : cfg.eventWeights.signalComponents)
  {
    const bool neededForMean =
        (component.first == "ks_pm" && needsKsPmMean) ||
        (component.first == "ks_00" && needsKs00Mean);
    if ((!cfg.eventWeights.applySignal || !component.second.enabled) && !neededForMean)
      continue;

    SignalWeightObjects objects;
    objects.useCorrectionSpline = component.second.useCorrectionSpline;
    objects.useCorrectionBin = component.second.useCorrectionBin;
    objects.applyToSignal = cfg.eventWeights.applySignal && component.second.enabled;
    const std::string correctionPath = resolveCPFitPath(component.second.correctionFile);
    {
      TDirectory::TContext directoryContext;
      std::unique_ptr<TFile> correctionFile(TFile::Open(correctionPath.c_str(), "READ"));
      if (!correctionFile || correctionFile->IsZombie())
        throw std::runtime_error("Could not open signal correction file for " + component.first + ": " +
                                 correctionPath);
      TH1 *source = dynamic_cast<TH1 *>(correctionFile->Get(component.second.correctionHistogram.c_str()));
      if (!source)
        throw std::runtime_error("Could not find signal correction histogram for " + component.first + ": " +
                                 component.second.correctionHistogram);
      objects.correction.reset(dynamic_cast<TH1 *>(source->Clone(("cpfit_" + component.first + "_correction").c_str())));
      if (!objects.correction)
        throw std::runtime_error("Could not clone signal correction histogram for " + component.first);
      objects.correction->SetDirectory(nullptr);
      if (cfg.eventWeights.propagateSignalCorrectionErrors && objects.applyToSignal)
      {
        const auto key = std::make_pair(boost::filesystem::canonical(correctionPath).string(),
                                        component.second.correctionHistogram);
        auto found = correctionParameters.find(key);
        if (found == correctionParameters.end())
        {
          std::vector<std::size_t> indices;
          for (int bin = 1; bin <= objects.correction->GetNbinsX(); ++bin)
          {
            const double error = objects.correction->GetBinError(bin);
            if (!std::isfinite(error) || error < 0.0)
            {
              indices.push_back(std::numeric_limits<std::size_t>::max());
              continue;
            }
            indices.push_back(signalCorrectionErrors.size());
            signalCorrectionErrors.push_back(error);
          }
          found = correctionParameters.emplace(key, std::move(indices)).first;
        }
        objects.correctionParameters = found->second;
      }
      if (component.second.useCorrectionSpline)
      {
        TSpline3 *spline = dynamic_cast<TSpline3 *>(correctionFile->Get(component.second.correctionSpline.c_str()));
        if (!spline)
          throw std::runtime_error("Could not find signal correction spline for " + component.first + ": " +
                                   component.second.correctionSpline);
        objects.correctionSpline.reset(dynamic_cast<TSpline3 *>(
            spline->Clone(("cpfit_" + component.first + "_correction_spline").c_str())));
        if (!objects.correctionSpline)
          throw std::runtime_error("Could not clone signal correction spline for " + component.first);
      }
    }

    if (!component.second.ratioFile.empty())
    {
      const std::string ratioPath = resolveCPFitPath(component.second.ratioFile);
      TDirectory::TContext directoryContext;
      std::unique_ptr<TFile> ratioFile(TFile::Open(ratioPath.c_str(), "READ"));
      if (!ratioFile || ratioFile->IsZombie())
        throw std::runtime_error("Could not open signal ratio file for " + component.first + ": " + ratioPath);
      TSpline3 *source = dynamic_cast<TSpline3 *>(ratioFile->Get(component.second.ratioSpline.c_str()));
      if (!source)
        throw std::runtime_error("Could not find signal ratio spline for " + component.first + ": " +
                                 component.second.ratioSpline);
      objects.ratio.reset(dynamic_cast<TSpline3 *>(source->Clone(("cpfit_" + component.first + "_ratio").c_str())));
      if (!objects.ratio)
        throw std::runtime_error("Could not clone signal ratio spline for " + component.first);
    }
    signalWeightObjects.emplace(component.first, std::move(objects));
  }

  // Preparation of the RegenerationFractionFit object to calculate regeneration weights
  std::unique_ptr<RegenerationFractionFit> regen_weights;
  if (cfg.eventWeights.applyRegeneration)
  {
    const boost::filesystem::path configuredPath(cfg.regenShapeCorrection.weightFunctionsFile);
    std::string weightsFilePath = (configuredPath.is_absolute()
        ? configuredPath : boost::filesystem::path((Paths::regen_analysis_dir +
                                                    Paths::result_dir).Data()) / configuredPath).string();
    regen_weights = std::make_unique<RegenerationFractionFit>(weightsFilePath);
  }

  // ===========================================================================

  TTreeReader reader(&chain);

  TTreeReaderValue<Int_t> mcflag(reader, "mcflag");
  TTreeReaderValue<Int_t> mctruth(reader, "mctruth");

  TTreeReaderValue<Double_t> minv4gam(reader, "minv4gam");

  TTreeReaderValue<Double_t> Bx(reader, "Bx");
  TTreeReaderValue<Double_t> By(reader, "By");
  TTreeReaderValue<Double_t> Bz(reader, "Bz");

  TTreeReaderValue<Double_t> KaonChTimeCMMC(reader, "KaonChTimeCMMC");
  TTreeReaderValue<Double_t> KaonNeTimeCMMC(reader, "KaonNeTimeCMMC");
  TTreeReaderValue<Double_t> KaonChTimeCMSignalFit(reader, "KaonChTimeCMSignalFit");
  TTreeReaderValue<Double_t> KaonNeTimeCMSignalFit(reader, "KaonNeTimeCMSignalFit");
  TTreeReaderValue<Double_t> KaonChTimeCMBoostTriFit(reader, "KaonChTimeCMBoostTriFit");
  TTreeReaderValue<Double_t> KaonNeTimeCMBoostTriFit(reader, "KaonNeTimeCMBoostTriFit");


  TTreeReaderArray<Double_t> Knerec(reader, "Knerec");
  TTreeReaderArray<Double_t> KnerecSix(reader, "KnerecSix");
  TTreeReaderArray<Double_t> KchrecClosest(reader, "KchrecClosest");

  TTreeReaderArray<Double_t> KnerecFit(reader, "KnerecFit");
  TTreeReaderArray<Double_t> KchrecFit(reader, "KchrecFit");
  TTreeReaderArray<Double_t> Kchrec(reader, "Kchrec");
  TTreeReaderArray<Double_t> ip(reader, "ip");

  TTreeReaderArray<Double_t> trk1Fit(reader, "trk1Fit");
  TTreeReaderArray<Double_t> trk2Fit(reader, "trk2Fit");

  // ===========================================================================

  ///////////////////////////////////////
  Double_t
      x_min = cfg.deltaTConfig.xRange[0],
      x_max = cfg.deltaTConfig.xRange[1],
      res_deltaT = cfg.deltaTConfig.resolution;
  UInt_t
      nbins = Int_t((x_max - x_min) / res_deltaT);

  std::cout << "INFO: Fit settings loaded successfully." << std::endl;

  if (nbins % 2 == 0)
    nbins += 1; // Ensure an odd number of bins for symmetry around zero

  // Splits related to regeneration
  // Single mode: jeden parametr A_regen bez parameter_ranges → granice z regenerationSplit
  // Split mode:  4 parametry A_regen_far_left/near_left/near_right/far_right → granice z ich parameter_ranges
  bool regenSplitMode = cfg.parameters.count("A_regen_far_left") &&
                        cfg.parameters.at("A_regen_far_left").enabled;

  Double_t left_split, center_split, right_split;
  if (regenSplitMode)
  {
    left_split = cfg.parameters.at("A_regen_far_left").parameter_ranges[0][1];
    center_split = cfg.parameters.at("A_regen_near_left").parameter_ranges[0][1];
    right_split = cfg.parameters.at("A_regen_near_right").parameter_ranges[0][1];
  }
  else
  {
    left_split = cfg.regenerationSplit[0];
    center_split = cfg.regenerationSplit[1];
    right_split = cfg.regenerationSplit[2];
  }

  Double_t split[3] = {left_split, center_split, right_split};

  const RegenerationExclusionConfig &regenerationExclusion = cfg.regenerationExclusion;

  std::cout << "INFO: Fit settings loaded successfully." << std::endl;

  // Pobranie zakresów wyświetlania (używane później w rysowaniu)
  const Double_t xMinRangeDisplay = cfg.deltaTConfig.xRangeDisplay[0];
  const Double_t xMaxRangeDisplay = cfg.deltaTConfig.xRangeDisplay[1];

  // Profile of relative errors
  TH2 *hEffErrorProfile = new TH2D("hEffErrorProfile", "Regen corr factor relative errors vs. deltaT;#Deltat [#tau_{S}];Relative error on weight [-]", nbins, x_min, x_max, 50, 0, 3);
  TH2 *hEffWeightVsRelErr = new TH2D("hEffWeightVsRelErr", "Regen corr factor weights vs. relative errors;Weight [-];Relative error on weight [-]", 50, 0, 7.0, 50, 0, 3);

  KLOE::interference event(mode, check_corr, nbins, x_min, x_max, split);
  event.luminosity_factor = lumiFactor;
  {
    const json brConfig = setter.getRawConfig().value("branchingRatioCorrection", json(true));
    const KLOE::BRCorrectionFactors knownChannels;
    for (const auto &entry : knownChannels.BRcorrectionFactors)
    {
      const std::string channelName = entry.first.Data();
      bool apply = true;
      if (brConfig.is_boolean())
        apply = brConfig.get<bool>();
      else if (brConfig.is_object() && brConfig.contains(channelName))
        apply = brConfig.at(channelName).get<bool>();
      else if (!brConfig.is_object())
        throw std::runtime_error("branchingRatioCorrection must be a boolean or an object of booleans per channel");
      event.apply_br_correction[entry.first] = apply;
    }
    if (brConfig.is_object())
      for (auto it = brConfig.begin(); it != brConfig.end(); ++it)
        if (!knownChannels.BRcorrectionFactors.count(it.key().c_str()))
          throw std::runtime_error("Unknown channel in branchingRatioCorrection: " + it.key());
  }
  event.signal_norm_in_range_only = setter.getRawConfig().value("signalNormalizationInRangeOnly", false);
  event.propagateSignalCorrectionErrors = cfg.eventWeights.propagateSignalCorrectionErrors;
  event.signalCorrectionErrors = std::move(signalCorrectionErrors);

  // -------------------------------------------------------------------------
  // Zewnętrzne stałe skalujące histogram regeneracji (per split).
  // Kolejność: [0]=far_left, [1]=near_left, [2]=near_right, [3]=far_right.
  // Dostępne w całej funkcji – używane zarówno w chi2 jak i histogramach
  // prezentacyjnych (spójna propagacja błędów).
  std::array<KLOE::interference::RegenSplitScaling, 4> regenScaling = {{
      {1.0, 0.0}, // [0] far_left
      {1.0, 0.0}, // [1] near_left
      {1.0, 0.0}, // [2] near_right
      {1.0, 0.0}, // [3] far_right
  }};
  event.SetRegenScaling(regenScaling);
  // -------------------------------------------------------------------------
  // Get settings

  UInt_t num_of_vars = cfg.getNumOfEnabledParameters(); // Default number of variables (can be adjusted based on mode)
  ROOT::Math::Minimizer *minimum =
      ROOT::Math::Factory::CreateMinimizer(cfg.minimizer_type, cfg.minimizer_algorithm);
  if (!minimum)
    throw std::runtime_error("Cannot create requested minimizer: " + cfg.minimizer_type +
                             "/" + cfg.minimizer_algorithm);

  // set tolerance , etc...
  minimum->SetMaxFunctionCalls(cfg.max_function_calls); // for Minuit/Minuit2
  minimum->SetTolerance(cfg.tolerance);
  minimum->SetPrintLevel(cfg.print_level);
  minimum->SetStrategy(cfg.strategy);

  std::cout << "INFO: Fit settings loaded successfully." << std::endl;

  std::map<TString, Int_t> param_index_map;
  Int_t par_num = 0; // Licznik parametrów faktycznie przekazanych do minimizera

  for (auto it = cfg.parameters.begin(); it != cfg.parameters.end(); ++it)
  {
    const TString &pName = it->first;
    const Parameter &p = it->second;

    if (!p.enabled)
    {
      // Parametr całkowicie pominięty w minimizerze
      event.SetParamIndex(pName, -1);
      param_index_map[pName] = -1;
      std::cout << "INFO: Parameter " << pName << " is DISABLED (omitted from fit)." << std::endl;
      continue;
    }

    // Rejestrujemy indeks w minimizerze
    event.SetParamIndex(pName, par_num);
    param_index_map[pName] = par_num;

    std::cout << "INFO: Parameter " << pName << " is ENABLED with initial value " << p.initial_value
              << ", step " << p.step
              << (p.fixed ? ", FIXED." : (p.limit_lower > 0.0 || p.limit_upper > 0.0 ? ", LIMITED." : ", UNLIMITED."))
              << std::endl;

    if (p.fixed)
    {
      // Parametr jest w fitowaniu, ale ma stałą wartość (nie zmienia się)
      if (!minimum->SetFixedVariable(par_num, pName.Data(), p.initial_value))
        throw std::runtime_error("Cannot configure fixed fit parameter: " + std::string(pName.Data()));
    }
    else
    {
      auto lims = p.limits();
      if (p.limit_lower > 0.0 || p.limit_upper > 0.0)
      {
        if (lims[0] >= lims[1] ||
            !minimum->SetLimitedVariable(par_num, pName.Data(), p.initial_value, p.step, lims[0], lims[1]))
          throw std::runtime_error("Cannot configure limits for fit parameter: " + std::string(pName.Data()));
      }
      else
      {
        if (!minimum->SetVariable(par_num, pName.Data(), p.initial_value, p.step))
          throw std::runtime_error("Cannot configure fit parameter: " + std::string(pName.Data()));
      }
    }
    par_num++; // Zwiększamy tylko jeśli parametr został dodany do minimum
  }

  // Czyścimy i wypełniamy powiązania kanał -> parametry
  event.channel_to_indices.clear();
  for (auto const &ch : KLOE::channName)
  {
    TString chName = ch.second;
    std::vector<std::pair<Double_t, Int_t>> range_based;

    for (auto const &pEntry : cfg.parameters)
    {
      const auto &p = pEntry.second;
      if (!p.enabled)
        continue; // ← FIX 1: pomiń wyłączone
      if (std::find(p.channels.begin(), p.channels.end(), std::string(chName.Data())) == p.channels.end())
        continue;

      Int_t idx = param_index_map[pEntry.first];
      if (!p.parameter_ranges.empty())
        range_based.push_back({p.parameter_ranges[0][0], idx}); // ← zbieramy z rangą
      else
        event.channel_to_indices[chName].push_back(idx);
    }

    // FIX 2: sortowanie po dolnej granicy zakresu → gwarantuje kolejność far_left, near_left, near_right, far_right
    if (!range_based.empty())
    {
      std::sort(range_based.begin(), range_based.end());
      for (const auto &pr : range_based)
        event.channel_to_indices[chName].push_back(pr.second);
    }
  }

  ROOT::Math::Functor minimized_function(&event, &KLOE::interference::interf_chi2, num_of_vars);
  minimum->SetFunction(minimized_function);
  ////////////////////////////////////

  TH1 *sig_total = new TH1D("sig_tot", ";#Delta t;Counts", nbins, x_min, x_max);
  TH1 *sig_pass = new TH1D("sig_pass", ";#Delta t;Counts", nbins, x_min, x_max);

  std::vector<Double_t> no_cuts_sig[2];

  Long64_t nentries = reader.GetEntries(true);

  boost::progress_display display(nentries);
  Long64_t entriesRead = 0;
  size_t signalInvalidWeightCount = 0, signalOutsideRadiusCount = 0, signalLargeErrorCount = 0;
  std::map<std::string, size_t> signalLargeErrorCountByComponent;
  std::map<std::string, size_t> crossChannelMeanErrorCountByComponent;
  std::map<std::string, std::map<std::string, size_t>> signalInvalidCorrectionCounts;
  std::map<std::string, std::map<std::string, size_t>> crossChannelInvalidCorrectionCounts;
  double threePi0KsPmMeanWeightSum = 0.0, semileptonicKs00MeanWeightSum = 0.0;
  size_t threePi0MeanSampleCount = 0, semileptonicMeanSampleCount = 0;
  std::map<std::string, double> crossChannelMeanWeights;
  struct CorrectionEvaluation
  {
    double value;
    int bin;
    const char *invalidReason;
  };
  const auto evaluateCorrection = [&cfg](const SignalWeightObjects &component, double dt) -> CorrectionEvaluation
  {
    if (component.useCorrectionSpline)
      return {evaluateCorrectionSpline(*component.correctionSpline, dt), -1, nullptr};
    if (!component.useCorrectionBin)
      return {component.correction->Interpolate(dt), -1, nullptr};
    if (!std::isfinite(dt))
      return {1.0, -1, "nonFiniteCoordinate"};
    const int bin = component.correction->FindFixBin(dt);
    if (bin < 1 || bin > component.correction->GetNbinsX())
      return {1.0, bin, "outsideHistogram"};
    const double value = component.correction->GetBinContent(bin);
    if (!std::isfinite(value) || value <= 0.0)
      return {1.0, bin, "invalidBinContent"};
    if (cfg.eventWeights.propagateSignalCorrectionErrors ||
        cfg.eventWeights.signalMaxRelativeError > 0.0)
    {
      const double error = component.correction->GetBinError(bin);
      if (!std::isfinite(error) || error < 0.0)
        return {1.0, bin, "invalidBinError"};
    }
    return {value, bin, nullptr};
  };
  const auto evaluateCrossChannelMeanWeight =
      [&signalWeightObjects, &cfg, &crossChannelMeanErrorCountByComponent,
       &crossChannelInvalidCorrectionCounts, &evaluateCorrection](
          const std::string &name, double dttri, double rCharged)
  {
    const auto component = signalWeightObjects.find(name);
    if (component == signalWeightObjects.end())
      throw std::runtime_error("Signal weight component is not loaded for cross-channel mean: " + name);
    const auto lookup = evaluateCorrection(component->second, dttri);
    double correction = lookup.value;
    if (lookup.invalidReason)
      ++crossChannelInvalidCorrectionCounts[name][lookup.invalidReason];
    const double ratio = component->second.ratio ? component->second.ratio->Eval(rCharged) : 1.0;
    if (!lookup.invalidReason && cfg.eventWeights.signalMaxRelativeError > 0.0)
    {
      const int bin = component->second.correction->FindFixBin(dttri);
      const double content = component->second.correction->GetBinContent(bin);
      const double error = component->second.correction->GetBinError(bin);
      const double relativeError = content > 0.0 && std::isfinite(content) &&
                                           std::isfinite(error) && error >= 0.0
                                       ? error / content
                                       : std::numeric_limits<double>::infinity();
      if (!std::isfinite(relativeError) || relativeError > cfg.eventWeights.signalMaxRelativeError)
      {
        correction = 1.0;
        ++crossChannelMeanErrorCountByComponent[name];
      }
    }
    const double weight = ratio * correction;
    return std::isfinite(weight) && weight > 0.0 ? weight : 1.0;
  };

  struct RegenKinVars
  {
    Double_t rhoCharged, rhoNeutral, rCharged, rNeutral, dt;
  };
  std::vector<RegenKinVars> regen_kin_vars;

  while (reader.Next())
  {
    if (Knerec.GetSize() < 9 || KnerecSix.GetSize() < 6 || KchrecClosest.GetSize() < 9 ||
        KnerecFit.GetSize() < 9 || KchrecFit.GetSize() < 9 || Kchrec.GetSize() < 9 ||
        ip.GetSize() < 3 || trk1Fit.GetSize() < 3 || trk2Fit.GetSize() < 3)
      throw std::runtime_error("Input event contains a kinematic array shorter than required");
    // Cut setting
    std::array<Double_t, 3> distNeutralCharged = {KchrecFit[6] - KnerecFit[6],
                                                  KchrecFit[7] - KnerecFit[7],
                                                  KchrecFit[8] - KnerecFit[8]},
                            distNeutralIP = {Knerec[6] - *Bx,
                                             Knerec[7] - *By,
                                             Knerec[8] - KchrecClosest[8]},
                            distChargedIP = {KchrecClosest[6] - *Bx,
                                             KchrecClosest[7] - *By,
                                             KchrecClosest[8] - *Bz};

    Float_t
        rho_pm = std::sqrt(distChargedIP[0] * distChargedIP[0] + distChargedIP[1] * distChargedIP[1]),
        rho_00 = std::sqrt(distNeutralIP[0] * distNeutralIP[0] + distNeutralIP[1] * distNeutralIP[1]),
        rho = std::sqrt(std::pow(rho_pm, 2) + std::pow(rho_00, 2));

    Double_t radius00 = std::sqrt(std::pow(Knerec[6] - *Bx, 2) +
                                  std::pow(Knerec[7] - *By, 2)),
             radiuspm = std::sqrt(std::pow(KchrecClosest[6] - *Bx, 2) +
                                  std::pow(KchrecClosest[7] - *By, 2)),
             zdist00 = std::abs(Knerec[8] - KchrecClosest[8]),
             zdistpm = std::abs(KchrecClosest[8] - *Bz);

    Bool_t fiducialVolume = std::sqrt(std::pow(distNeutralCharged[0], 2) + std::pow(distNeutralCharged[1], 2)) < cfg.cuts.vertexDistanceXY && std::abs(distNeutralCharged[2]) < cfg.cuts.vertexDistanceZ,
           fiducialVolumeClose = radius00 < cfg.cuts.neutralRadius && radiuspm < cfg.cuts.chargedRadius && zdist00 < cfg.cuts.neutralZ && zdistpm < cfg.cuts.chargedZ;

    TVector3 KchrecVec = {KchrecFit[0], KchrecFit[1], KchrecFit[2]};
    TVector3 trk1VecFit = {trk1Fit[0], trk1Fit[1], trk1Fit[2]};
    TVector3 trk2VecFit = {trk2Fit[0], trk2Fit[1], trk2Fit[2]};

    Double_t phiTrk1Angle = cos(trk1VecFit.Angle(KchrecVec)),
             phiTrk2Angle = cos(trk2VecFit.Angle(KchrecVec));

    Bool_t global_cut =
        (!cfg.cuts.trackAngleEnabled || !fiducialVolume ||
         std::abs(phiTrk1Angle) < cfg.cuts.maxTrackCosine ||
         std::abs(phiTrk2Angle) < cfg.cuts.maxTrackCosine) &&
        (!cfg.cuts.closeVertexEnabled || !fiducialVolumeClose || rho > cfg.cuts.minCombinedRadius) &&
        (!cfg.cuts.ellipseEnabled ||
         cfg.cuts.outsideEllipse(*minv4gam - PhysicsConstants::mK0, KnerecSix[5] - PhysicsConstants::mK0));

    // Regeneration cut
    TVector3 ipVector, neutralVtxVector, chargedVtxVector;

    // Set up geometry vectors
    ipVector.SetXYZ(0, 0, 0); // ip[0], ip[1], ip[2]);
    neutralVtxVector.SetXYZ(Knerec[6], Knerec[7], Knerec[8]);
    chargedVtxVector.SetXYZ(Kchrec[6], Kchrec[7], Kchrec[8]);

    // Calculate radius vectors
    TVector3 ipToCharged = chargedVtxVector - ipVector;
    TVector3 ipToNeutral = neutralVtxVector - ipVector;

    // Cylindrical radius (rho) to charged and neutral vertices
    double rhoCharged = ipToCharged.Perp();
    double rhoNeutral = ipToNeutral.Perp();

    // Spherical radius to charged and neutral vertices
    double rCharged = ipToCharged.Mag();
    double rNeutral = ipToNeutral.Mag();

    std::map<HistogramType, double> radiusMap = {
        {HistogramType::RHO_CHARGED, rhoCharged},
        {HistogramType::RHO_NEUTRAL, rhoNeutral},
        {HistogramType::R_CHARGED, rCharged},
        {HistogramType::R_NEUTRAL, rNeutral}};

    Bool_t regeneration_cut = true; // Domyślnie przepuszczamy wszystkie zdarzenia, jeśli flaga jest wyłączona

    if (regenerationExclusion.enabled)
    {
      Bool_t regeneration_cut_ch = false, regeneration_cut_ne = false;

      if (rhoCharged > regenerationExclusion.beamPipeBoundary)
        regeneration_cut_ch = std::abs(rCharged - regenerationExclusion.meanCharged) <
                              regenerationExclusion.sigmaMultiplier * regenerationExclusion.sigmaCharged;

      if (rhoNeutral > regenerationExclusion.beamPipeBoundary)
        regeneration_cut_ne = std::abs(rNeutral - regenerationExclusion.meanNeutral) <
                              regenerationExclusion.sigmaMultiplier * regenerationExclusion.sigmaNeutral;

      regeneration_cut = !(regeneration_cut_ch || regeneration_cut_ne);
    }

    const Bool_t event_passes_cuts = global_cut && regeneration_cut;

    baseKin.Dtmc = *KaonChTimeCMMC - *KaonNeTimeCMMC;
    baseKin.Dtboostlor = *KaonChTimeCMSignalFit - *KaonNeTimeCMSignalFit;

    double Dttri = *KaonChTimeCMBoostTriFit - *KaonNeTimeCMBoostTriFit;

    if (*mcflag == 1)
    {
      if (*mctruth == 1 || *mctruth == 0)
      {
        no_cuts_sig[0].push_back(baseKin.Dtmc);
        no_cuts_sig[1].push_back(baseKin.Dtboostlor);
      }

      if (event_passes_cuts)
      {
        if (*mctruth == 1)
        {
          event.time_diff_gen.push_back(baseKin.Dtmc);
          event.time_diff["Signal"].push_back(baseKin.Dtboostlor);
          double weight = 1.0;
          double chargedModeWeight = 1.0, neutralModeWeight = 1.0;
          bool usedComponents = false;
          std::vector<KLOE::interference::SignalCorrectionDerivative> derivatives;
          if (cfg.eventWeights.applySignal)
          {
            double chargedModeSum = 0.0, neutralModeSum = 0.0;
            bool hasChargedMode = false, hasNeutralMode = false;
            bool hasAppliedComponent = false;
            bool hasExcessiveRelativeError = false;
            std::vector<KLOE::interference::SignalCorrectionDerivative> chargedDerivatives, neutralDerivatives;
            const double rCharged = std::sqrt(std::pow(Kchrec[6] - ip[0], 2) +
                                              std::pow(Kchrec[7] - ip[1], 2) +
                                              std::pow(Kchrec[8] - ip[2], 2));
            const double rNeutral = std::sqrt(std::pow(Knerec[6] - ip[0], 2) +
                                              std::pow(Knerec[7] - ip[1], 2) +
                                              std::pow(Knerec[8] - ip[2], 2));
            for (const auto &component : signalWeightObjects)
            {
              if (!component.second.applyToSignal)
                continue;
              const auto lookup = evaluateCorrection(component.second, Dttri);
              double correction = lookup.value;
              double ratio = 1.0;
              bool substituted = lookup.invalidReason != nullptr;
              if (substituted)
                ++signalInvalidCorrectionCounts[component.first][lookup.invalidReason];
              
              if (component.first == "ks_pm" || component.first == "kl_pm")
                ratio = component.second.ratio ? component.second.ratio->Eval(rCharged) : 1.0;
              if (component.first == "ks_00" || component.first == "kl_00")
                ratio = component.second.ratio ? component.second.ratio->Eval(rNeutral) : 1.0;

              if (!substituted && cfg.eventWeights.signalMaxRelativeError > 0.0)
              {
                const int weightBin = component.second.correction->FindFixBin(Dttri);
                const double binContent = component.second.correction->GetBinContent(weightBin);
                const double binError = component.second.correction->GetBinError(weightBin);
                const double relativeError = binContent > 0.0 && std::isfinite(binContent) &&
                                                     std::isfinite(binError) && binError >= 0.0
                                                 ? binError / binContent
                                                 : std::numeric_limits<double>::infinity();
                if (!std::isfinite(relativeError) ||
                    relativeError > cfg.eventWeights.signalMaxRelativeError)
                {
                  correction = 1.0;
                  substituted = true;
                  hasExcessiveRelativeError = true;
                  ++signalLargeErrorCountByComponent[component.first];
                }
              }

              const double componentWeight = ratio * correction;
              if (cfg.eventWeights.propagateSignalCorrectionErrors && !substituted)
              {
                const auto parameter = component.second.correctionParameters.at(lookup.bin - 1);
                if (parameter == std::numeric_limits<std::size_t>::max())
                  throw std::runtime_error("Invalid signal correction error parameter");
                auto &modeDerivatives = (component.first == "ks_pm" || component.first == "kl_pm")
                                            ? chargedDerivatives : neutralDerivatives;
                modeDerivatives.push_back({parameter, ratio});
              }
              if (component.second.applyToSignal)
              {
                hasAppliedComponent = true;
                if (component.first == "ks_pm" || component.first == "kl_pm")
                {
                  chargedModeSum += componentWeight;
                  hasChargedMode = true;
                }
                else
                {
                  neutralModeSum += componentWeight;
                  hasNeutralMode = true;
                }
              }
            }

            if (hasExcessiveRelativeError)
              ++signalLargeErrorCount;

            chargedModeWeight = hasChargedMode ? chargedModeSum : 1.0;
            neutralModeWeight = hasNeutralMode ? neutralModeSum : 1.0;
            const double composedWeight = chargedModeWeight * neutralModeWeight;
            if (cfg.eventWeights.applySignal && hasAppliedComponent &&
                (!std::isfinite(composedWeight) || composedWeight <= 0.0))
            {
              ++signalInvalidWeightCount;
              weight = 1.0;
            }
            else if (cfg.eventWeights.applySignal && hasAppliedComponent &&
                     rhoCharged > cfg.eventWeights.signalMaxChargedRadius)
            {
              ++signalOutsideRadiusCount;
              weight = 1.0;
            }
            else if (cfg.eventWeights.applySignal && hasAppliedComponent)
            {
              weight = composedWeight;
              usedComponents = true;
              for (auto derivative : chargedDerivatives)
              {
                derivative.value *= neutralModeWeight;
                derivatives.push_back(derivative);
              }
              for (auto derivative : neutralDerivatives)
              {
                derivative.value *= chargedModeWeight;
                derivatives.push_back(derivative);
              }
            }
          }

          event.signal_event_weights.push_back(weight);
          if (cfg.eventWeights.propagateSignalCorrectionErrors)
            event.signalCorrectionDerivatives.push_back(std::move(derivatives));
          if (plotSignalWeights)
          {
            if (!usedComponents)
              chargedModeWeight = neutralModeWeight = 0.0;
            signalWeightPlotEvents.push_back(
                {Dttri, weight, chargedModeWeight, neutralModeWeight,
                 usedComponents ? 0.0 : weight});
          }

          sig_pass->Fill(baseKin.Dtboostlor);
        }

        if (*mctruth == 2)
        {
          event.time_diff["Regeneration"].push_back(baseKin.Dtboostlor);
          double weight = cfg.eventWeights.applyRegeneration
                                    ? regen_weights->GetContinuousRegenerationWeight(baseKin.Dtboostlor, radiusMap)
                                    : 1.0;
          if (!std::isfinite(weight) || weight < 0.0)
            weight = 0.0;
            // throw std::runtime_error("Invalid regeneration weight");
          event.regen_event_weights.push_back(weight);
        }

        if (*mctruth == 3)
        {
          event.time_diff["Omega"].push_back(baseKin.Dtboostlor);
        }

        if (*mctruth == 4)
        {
          event.time_diff["3pi0"].push_back(baseKin.Dtboostlor);
          event.three_pi0_weights.push_back(cfg.eventWeights.applyThreePi0 ? avgThreePi0Weight : 1.0);
          if (needsKsPmMean)
          {
            const double rCharged = std::sqrt(std::pow(Kchrec[6] - ip[0], 2) +
                                              std::pow(Kchrec[7] - ip[1], 2) +
                                              std::pow(Kchrec[8] - ip[2], 2));

            double tmpWeight = std::min(evaluateCrossChannelMeanWeight("ks_pm", Dttri, rCharged), 1.0);
            threePi0KsPmMeanWeightSum += tmpWeight;
            ++threePi0MeanSampleCount;
          }
        }

        if (*mctruth == 5)
        {
          event.time_diff["Semileptonic"].push_back(baseKin.Dtboostlor);
          event.semileptonic_weights.push_back(cfg.eventWeights.applySemileptonic ? avgSemileptonicWeight : 1.0);
          if (needsKs00Mean)
          {
            const double rNeutral = std::sqrt(std::pow(Knerec[6] - ip[0], 2) +
                                              std::pow(Knerec[7] - ip[1], 2) +
                                              std::pow(Knerec[8] - ip[2], 2));
            semileptonicKs00MeanWeightSum += evaluateCrossChannelMeanWeight("ks_00", Dttri, rNeutral);
            ++semileptonicMeanSampleCount;
          }
        }

        if (*mctruth == 6 || *mctruth == 9)
        {
          event.time_diff["Other"].push_back(baseKin.Dtboostlor);
        }
      }
    }

    if (*mcflag == 0 && event_passes_cuts)
    {
      event.time_diff["Data"].push_back(baseKin.Dtboostlor);
    }

    ++display;
    ++entriesRead;
  }

  if (entriesRead != nentries ||
      (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd &&
       reader.GetEntryStatus() != TTreeReader::kEntryNotFound))
    throw std::runtime_error("Could not read the complete input chain (TTreeReader status " +
                             std::to_string(reader.GetEntryStatus()) + ")");

  if (needsKsPmMean || needsKs00Mean)
  {
    if (needsKsPmMean)
    {
      if (threePi0MeanSampleCount == 0)
        throw std::runtime_error("Cannot calculate ks_pm mean weight: no selected 3pi0 events");
      const double mean = threePi0KsPmMeanWeightSum / threePi0MeanSampleCount;
      if (!std::isfinite(mean) || mean <= 0.0)
        throw std::runtime_error("Invalid selected-3pi0 mean weight for ks_pm");
      crossChannelMeanWeights["threePi0FromKsPm"] = mean;
      for (double &weight : event.three_pi0_weights)
        weight *= mean;
      std::cout << "INFO: Applying selected-3pi0 ks_pm mean weight " << mean << std::endl;
    }
    if (needsKs00Mean)
    {
      if (semileptonicMeanSampleCount == 0)
        throw std::runtime_error("Cannot calculate ks_00 mean weight: no selected Semileptonic events");
      const double mean = semileptonicKs00MeanWeightSum / semileptonicMeanSampleCount;
      if (!std::isfinite(mean) || mean <= 0.0)
        throw std::runtime_error("Invalid selected-Semileptonic mean weight for ks_00");
      crossChannelMeanWeights["semileptonicFromKs00"] = mean;
      for (double &weight : event.semileptonic_weights)
        weight *= mean;
      std::cout << "INFO: Applying selected-Semileptonic ks_00 mean weight " << mean << std::endl;
    }
  }

  const auto validateWeightCount = [&event](const TString &channel, const std::vector<Double_t> &weights)
  {
    const size_t eventCount = event.time_diff[channel].size();
    if (eventCount != weights.size())
    {
      throw std::runtime_error("Weight count for channel " + std::string(channel.Data()) +
                               " does not match its selected event count.");
    }
  };
  validateWeightCount("Signal", event.signal_event_weights);
  validateWeightCount("3pi0", event.three_pi0_weights);
  validateWeightCount("Semileptonic", event.semileptonic_weights);
  validateWeightCount("Regeneration", event.regen_event_weights);
  if (event.signal_event_weights.empty() || event.time_diff["Data"].empty())
    throw std::runtime_error("CP fit requires selected Signal MC and Data events");
  std::cout << "INFO: Signal weight fallbacks/substitutions: invalid composed weights="
            << signalInvalidWeightCount << ", outside charged-radius limit=" << signalOutsideRadiusCount
            << ", events with high-error component substitutions=" << signalLargeErrorCount;
  for (const auto &component : signalLargeErrorCountByComponent)
    std::cout << ", " << component.first << "=" << component.second;
  std::cout << std::endl;
  const auto reportInvalidCorrections = [](const char *context,
      const std::map<std::string, std::map<std::string, size_t>> &counts)
  {
    for (const auto &component : counts)
      for (const auto &reason : component.second)
        std::cerr << "WARNING: " << context << " correction " << component.first
                  << " replaced by 1: " << reason.first << "=" << reason.second << std::endl;
  };
  reportInvalidCorrections("Signal", signalInvalidCorrectionCounts);
  reportInvalidCorrections("Cross-channel mean", crossChannelInvalidCorrectionCounts);

  const bool fitSucceeded = minimum->Minimize();
  if (!fitSucceeded || minimum->Status() != 0)
    throw std::runtime_error("CP fit failed: minimizer status " + std::to_string(minimum->Status()));

  std::vector<Double_t> par(num_of_vars), parErr(num_of_vars);

  // Wypełnij par/parErr tylko dla aktywnych parametrów
  for (const auto &pm : param_index_map)
  {
    if (pm.second < 0)
      continue;
    par[pm.second] = minimum->X()[pm.second];
    parErr[pm.second] = minimum->Errors()[pm.second];
  }

  json signalWeightPlotOutputs;
  if (plotSignalWeights)
    signalWeightPlotOutputs = saveSignalWeightPlots(signalWeightPlotEvents, output_path,
                                                    weightPlotBins, weightPlotDtBins, x_min, x_max);

  if (!output_path.empty())
  {
    const double chi2 = event.interf_chi2(par.data());
    if (!std::isfinite(chi2))
      throw std::runtime_error("CP fit returned a non-finite chi-square");

    json result;
    result["configuration"] = setter.getRawConfig();
    result["physicsConstants"] = {
        {"source", "PDG 2025 local cache"},
        {"cacheDirectory", Paths::pdgCachePath},
        {"mK0", PhysicsConstants::mK0},
        {"tau_S_nonCPT", PhysicsConstants::tau_S_nonCPT},
        {"tau_L", PhysicsConstants::tau_L},
        {"delta_mass_nonCPT", PhysicsConstants::delta_mass_nonCPT},
        {"mod_epsilon", PhysicsConstants::mod_epsilon},
        {"phi_pm_nonCPT", PhysicsConstants::phi_pm_nonCPT},
        {"phi_00_nonCPT", PhysicsConstants::phi_00_nonCPT}};
    const KLOE::BRCorrectionFactors branchingRatios;
    for (const auto &entry : branchingRatios.BRcorrectionFactors)
    {
      result["branchingRatioCorrectionApplied"][entry.first.Data()] = event.ApplyBrCorrection(entry.first);
      result["branchingRatioCorrections"][entry.first.Data()] = event.ApplyBrCorrection(entry.first) ? entry.second : 1.0;
    }
    result["luminosityFactor"] = lumiFactor;
    result["signalNormalizationInRangeOnly"] = event.signal_norm_in_range_only;
    result["fit"]["success"] = fitSucceeded;
    result["fit"]["status"] = minimum->Status();
    result["fit"]["chi2"] = chi2;
    if (cfg.eventWeights.propagateSignalCorrectionErrors)
      result["signalCorrectionUncertainty"] =
          saveSignalCorrectionUncertainty(event, output_path, nbins, x_min, x_max);
    result["fit"]["parameters"] = json::object();
    for (const auto &pm : param_index_map)
    {
      if (pm.second < 0)
        continue;
      const std::string name = pm.first.Data();
      result["fit"]["parameters"][name] = {
          {"value", par.at(pm.second)},
          {"error", parErr.at(pm.second)},
          {"fixed", cfg.parameters.at(name).fixed}};
      for (const auto &other : param_index_map)
        if (other.second >= 0)
          result["fit"]["correlation"][name][other.first.Data()] =
              minimum->Correlation(pm.second, other.second);
    }

    for (const auto &channel : KLOE::channName)
    {
      const std::string name = channel.second.Data();
      size_t selected = event.time_diff[channel.second].size();
      if (name == "MC sum")
        for (const auto &mcChannel : KLOE::channName)
          if (mcChannel.first > 0 && mcChannel.second != "MC sum")
            selected += event.time_diff[mcChannel.second].size();
      result["channels"][name]["selected"] = selected;
      result["channels"][name]["fittedIntegral"] =
          event.getFracHistogram(channel.second)->Integral(0, nbins + 1);
    }
    try
    {
      std::vector<std::pair<std::string, int>> freeParams;
      for (const auto &pm : param_index_map)
      {
        if (pm.second < 0)
          continue;
        const std::string name = pm.first.Data();
        const auto &p = cfg.parameters.at(name);
        auto &entry = result["diagnostics"]["parameters"][name];
        entry["atLowerBound"] = false;
        entry["atUpperBound"] = false;
        if (p.fixed)
          continue;
        freeParams.emplace_back(name, pm.second);
        if (p.limit_lower > 0.0 || p.limit_upper > 0.0)
        {
          const auto lims = p.limits();
          const double tol = 1e-3 * (lims[1] - lims[0]);
          entry["atLowerBound"] = par.at(pm.second) - lims[0] < tol;
          entry["atUpperBound"] = lims[1] - par.at(pm.second) < tol;
        }
      }

      const size_t nFree = freeParams.size();
      if (nFree > 1)
      {
        TMatrixDSym corr(nFree);
        for (size_t a = 0; a < nFree; ++a)
          for (size_t b = 0; b < nFree; ++b)
            corr(a, b) = minimum->Correlation(freeParams[a].second, freeParams[b].second);
        TMatrixDSymEigen eigen(corr);
        const TVectorD &values = eigen.GetEigenValues();
        const TMatrixD &vectors = eigen.GetEigenVectors();
        double minEigen = values(0), maxEigen = values(0);
        size_t weakest = 0;
        for (size_t a = 0; a < nFree; ++a)
        {
          if (values(a) < minEigen)
          {
            minEigen = values(a);
            weakest = a;
          }
          maxEigen = std::max(maxEigen, values(a));
        }
        auto &deg = result["diagnostics"]["degeneracy"];
        deg["minEigenvalue"] = minEigen;
        deg["maxEigenvalue"] = maxEigen;
        deg["conditionNumber"] = minEigen > 1e-12 ? json(maxEigen / minEigen) : json(nullptr);
        for (size_t a = 0; a < nFree; ++a)
          deg["weakestDirection"][freeParams[a].first] = vectors(a, weakest);
        for (size_t a = 0; a < nFree; ++a)
          for (size_t b = a + 1; b < nFree; ++b)
            if (std::abs(corr(a, b)) > 0.9)
              deg["strongCorrelations"].push_back(
                  {{"a", freeParams[a].first}, {"b", freeParams[b].first}, {"correlation", corr(a, b)}});
      }

      const json &diagCfg = setter.getRawConfig().value("diagnostics", json::object());
      const json profCfg = diagCfg.value("profile", json::object());
      if (profCfg.value("enabled", false))
      {
        const int points = std::max(3, profCfg.value("points", 11));
        const double nSigma = profCfg.value("nSigma", 3.0);
        for (const auto &fp : freeParams)
        {
          const auto &p = cfg.parameters.at(fp.first);
          const int idx = fp.second;
          const double best = par.at(idx);
          const double halfWidth = nSigma * (parErr.at(idx) > 0.0 ? parErr.at(idx) : p.step);
          double lo = best - halfWidth, hi = best + halfWidth;
          if (p.limit_lower > 0.0 || p.limit_upper > 0.0)
          {
            const auto lims = p.limits();
            lo = std::max(lo, lims[0]);
            hi = std::min(hi, lims[1]);
          }
          json scan = json::array();
          for (int k = 0; k < points; ++k)
          {
            const double v = lo + (hi - lo) * k / (points - 1);
            if (nFree == 1)
            {
              std::vector<Double_t> shifted(par);
              shifted.at(idx) = v;
              scan.push_back({{"value", v}, {"deltaChi2", event.interf_chi2(shifted.data()) - chi2}, {"converged", true}});
              continue;
            }
            for (const auto &q : param_index_map)
              if (q.second >= 0 && !cfg.parameters.at(q.first.Data()).fixed)
                minimum->SetVariableValue(q.second, par.at(q.second));
            minimum->SetVariableValue(idx, v);
            minimum->FixVariable(idx);
            const bool ok = minimum->Minimize();
            scan.push_back({{"value", v}, {"deltaChi2", minimum->MinValue() - chi2}, {"converged", ok}});
            minimum->ReleaseVariable(idx);
          }
          result["diagnostics"]["profile"][fp.first] = scan;
        }
        event.interf_chi2(par.data());
      }
    }
    catch (const std::exception &e)
    {
      result["diagnostics"]["error"] = e.what();
    }

    double sumWeights = 0.0, sumWeightsSquared = 0.0;
    for (const double weight : event.signal_event_weights)
    {
      sumWeights += weight;
      sumWeightsSquared += weight * weight;
    }
    result["signalWeights"]["count"] = event.signal_event_weights.size();
    result["signalWeights"]["sum"] = sumWeights;
    result["signalWeights"]["sumSquares"] = sumWeightsSquared;
    result["signalWeights"]["invalidReplaced"] = signalInvalidWeightCount;
    result["signalWeights"]["outsideRadiusReplaced"] = signalOutsideRadiusCount;
    result["signalWeights"]["largeRelativeErrorReplaced"] = signalLargeErrorCount;
    result["signalWeights"]["largeRelativeErrorReplacedByComponent"] = signalLargeErrorCountByComponent;
    result["signalWeights"]["invalidCorrectionReplacedByComponent"] = signalInvalidCorrectionCounts;
    if (plotSignalWeights)
      result["signalWeights"]["plots"] = signalWeightPlotOutputs;
    result["crossChannelMeanWeights"]["values"] = crossChannelMeanWeights;
    result["crossChannelMeanWeights"]["relativeErrorReplacementsByComponent"] =
        crossChannelMeanErrorCountByComponent;
    result["crossChannelMeanWeights"]["invalidCorrectionReplacedByComponent"] =
        crossChannelInvalidCorrectionCounts;
    result["signalWeights"]["mean"] = event.signal_event_weights.empty()
                                            ? json(nullptr)
                                            : json(sumWeights / event.signal_event_weights.size());

    std::ofstream output(output_path);
    if (!output || !(output << result.dump(2) << '\n'))
      throw std::runtime_error("Could not write CP fit results: " + output_path);
    output.close();
    if (!output)
      throw std::runtime_error("Could not close CP fit results: " + output_path);
    if (standaloneRun)
      return 0;
  }

  std::cout << "INFO: Parameters" << std::endl;
  std::cout << "------------------------" << std::endl;
  for (const auto &pm : param_index_map)
  {
    if (pm.second < 0)
      continue;
    std::cout << pm.first << ": " << par[pm.second] << " ± " << parErr[pm.second] << std::endl;
  }

  Double_t sum_of_events = 0.;
  std::map<TString, Double_t> fractions;

  for (const auto &c : KLOE::channName)
    sum_of_events += event.time_diff[c.second].size();

  for (const auto &c : KLOE::channName)
    fractions[c.second] = 100 * event.time_diff[c.second].size() / sum_of_events;
  std::ofstream myfile_num;
  myfile_num.open(cpfit_res_dir + "num_of_events.csv");
  myfile_num << "Channel,Number of events,Fraction\n";
  myfile_num << "Signal," << event.time_diff["Signal"].size() << "," << fractions["Signal"] << "%,\n";
  myfile_num << "Regeneration," << event.time_diff["Regeneration"].size() << "," << fractions["Regeneration"] << "%,\n";
  myfile_num << "Omega," << event.time_diff["Omega"].size() << "," << fractions["Omega"] << "%,\n";
  myfile_num << "Three," << event.time_diff["3pi0"].size() << "," << fractions["3pi0"] << "%,\n";
  myfile_num << "Semi," << event.time_diff["Semileptonic"].size() << "," << fractions["Semileptonic"] << "%,\n";
  myfile_num << "Other bcg," << event.time_diff["Other"].size() << "," << fractions["Other"] << "%,\n";
  myfile_num.close();

  for (UInt_t i = 0; i < no_cuts_sig[1].size(); i++)
  {
    sig_total->Fill(no_cuts_sig[1][i]);
  }

  std::cout << "Integral of Regeneration: " << event.getFracHistogram("Regeneration")->Integral(0, nbins + 1) << std::endl;
  std::cout << "Integral of Omega: " << event.getFracHistogram("Omega")->Integral(0, nbins + 1) << std::endl;
  std::cout << "Integral of 3pi0: " << event.getFracHistogram("3pi0")->Integral(0, nbins + 1) << std::endl;
  std::cout << "Integral of Semileptonic: " << event.getFracHistogram("Semileptonic")->Integral(0, nbins + 1) << std::endl;
  std::cout << "Integral of Other: " << event.getFracHistogram("Other")->Integral(0, nbins + 1) << std::endl;
  std::cout << "Integral of Signal: " << event.getFracHistogram("Signal")->Integral(0, nbins + 1) << std::endl;
  std::cout << "Integral of MC sum: " << event.getFracHistogram("MC sum")->Integral(0, nbins + 1) << std::endl;

  // ─── Purity & Efficiency calculations ────────────────────────────────────────

  const Double_t range_lo = -20.0, range_hi = 20.0;
  Int_t bin_lo = event.getFracHistogram("Signal")->FindBin(range_lo);
  Int_t bin_hi = event.getFracHistogram("Signal")->FindBin(range_hi);

  // Całkowita wydajność
  Double_t pass_total = sig_pass->Integral(0, nbins + 1);
  Double_t total_total = sig_total->Integral(0, nbins + 1);
  Double_t total_eff = (total_total > 0.0) ? pass_total / total_total : 0.0;

  // Całkowita czystość
  Double_t sig_total_integral = event.getFracHistogram("Signal")->Integral(0, nbins + 1);
  Double_t mc_sum_total_integral = event.getFracHistogram("MC sum")->Integral(0, nbins + 1);
  Double_t total_purity = (mc_sum_total_integral > 0.0) ? sig_total_integral / mc_sum_total_integral : 0.0;

  // Czystość w [-20, 20]
  Double_t sig_range_integral = event.getFracHistogram("Signal")->Integral(bin_lo, bin_hi);
  Double_t mc_sum_range_integral = event.getFracHistogram("MC sum")->Integral(bin_lo, bin_hi);
  Double_t purity_range = (mc_sum_range_integral > 0.0) ? sig_range_integral / mc_sum_range_integral : 0.0;

  // Wydajność w [-20, 20]
  Int_t bin_lo_raw = sig_total->FindBin(range_lo);
  Int_t bin_hi_raw = sig_total->FindBin(range_hi);
  Double_t pass_range = sig_pass->Integral(bin_lo_raw, bin_hi_raw);
  Double_t total_range = sig_total->Integral(bin_lo_raw, bin_hi_raw);
  Double_t eff_range = (total_range > 0.0) ? pass_range / total_range : 0.0;

  // std::cout << "Branching Ratios:" << std::endl;
  // for (const auto &br : BRCF.BranchingRatios)
  // {
  //   std::cout << "  " << br.first << ": (" << br.second * 100 << " ± " << BRCF.BranchingRatios_err[br.first] * 100 << ") %" << std::endl;
  // }

  // std::cout << std::endl;
  // std::cout << "Old Branching Ratios:" << std::endl;
  // for (const auto &br : BRCF.BranchingRatios_old)
  // {
  //   std::cout << "  " << br.first << ": " << br.second * 100 << " %" << std::endl;
  // }
  // std::cout << std::endl;

  // std::cout << "BR Correction factors: " << std::endl;
  // for (const auto &factor : BRCF.BRcorrectionFactors)
  // {
  //   std::cout << "  " << factor.first << ": " << factor.second << " ± " << BRCF.BRcorrectionFactors_err[factor.first] << std::endl;
  // }
  std::cout << std::endl;

  std::cout << "=== Purity & Efficiency ===" << std::endl;
  std::cout << "Total efficiency:              " << total_eff * 100.0 << " %" << std::endl;
  std::cout << "Efficiency in [-20, 20] tau_S: " << eff_range * 100.0 << " %" << std::endl;
  std::cout << "===========================" << std::endl;
  std::cout << "Total purity:                  " << total_purity * 100.0 << " %" << std::endl;
  std::cout << "Purity in [-20, 20] tau_S:     " << purity_range * 100.0 << " %" << std::endl;
  std::cout << "===========================" << std::endl;

  TCanvas *c1 = new TCanvas("c1", "", 790, 1200);

  c1->SetBottomMargin(0.5);
  c1->Draw();

  TPad *padup_c1 = new TPad("pad_up_c1", "", 0.0, 0.3, 1.0, 1.0);
  TPad *paddown_c1 = new TPad("pad_down_c1", "", 0.0, 0.0, 1.0, 0.3);
  paddown_c1->SetBottomMargin(0.3);
  paddown_c1->SetRightMargin(0.10);

  gStyle->SetOptStat(0);

  TGraphAsymmErrors *sig_eff = new TGraphAsymmErrors();

  sig_eff->Divide(sig_pass, sig_total, "cl=0.683 b(1,1) mode");

  Double_t
      *yArr = sig_eff->GetY(),
      *yErrLArr = sig_eff->GetEYlow(),
      *yErrHArr = sig_eff->GetEYhigh();

  Int_t n_bins = sig_eff->GetN();
  std::vector<Double_t>
      y(yArr, yArr + n_bins),
      eyl(yErrLArr, yErrLArr + n_bins),
      eyh(yErrHArr, yErrHArr + n_bins);

  Double_t
      weightedMean = Obj.WeightedAverageAsymmetric(y, eyl, eyh),
      weightedMeanErr = Obj.WAvgAsymmError(eyl, eyh);

  TLine
      *lineAvg = new TLine(xMinRangeDisplay, weightedMean, xMaxRangeDisplay, weightedMean),
      *lineDown = new TLine(xMinRangeDisplay, weightedMean - weightedMeanErr, xMaxRangeDisplay, weightedMean - weightedMeanErr),
      *lineUp = new TLine(xMinRangeDisplay, weightedMean + weightedMeanErr, xMaxRangeDisplay, weightedMean + weightedMeanErr);

  lineAvg->SetLineColor(kRed);
  lineDown->SetLineColor(kRed);
  lineUp->SetLineColor(kRed);
  lineAvg->SetLineStyle(2); // np. przerywana
  lineDown->SetLineStyle(2);
  lineUp->SetLineStyle(2);
  lineAvg->SetLineWidth(2);
  lineDown->SetLineWidth(2);
  lineUp->SetLineWidth(2);

  c1->cd();
  paddown_c1->Draw();
  paddown_c1->cd();
  sig_eff->GetXaxis()->SetRangeUser(xMinRangeDisplay, xMaxRangeDisplay);
  sig_eff->GetYaxis()->SetRangeUser(0.0, 1.0);
  sig_eff->GetXaxis()->SetTitle("#Deltat [#tau_{S}]");
  sig_eff->GetYaxis()->SetTitle("#varepsilon(#Deltat)");

  sig_eff->GetYaxis()->SetTitleSize(0.1);
  sig_eff->GetYaxis()->SetTitleOffset(0.5);
  sig_eff->GetXaxis()->SetTitleSize(0.1);
  sig_eff->GetYaxis()->SetLabelSize(0.05);
  sig_eff->GetXaxis()->SetLabelSize(0.08);

  sig_eff->Draw("APE");
  lineAvg->Draw("SAME");
  lineDown->Draw("SAME");
  lineUp->Draw("SAME");

  event.getFracHistogram("Data")->GetXaxis()->SetRangeUser(xMinRangeDisplay, xMaxRangeDisplay);
  event.getFracHistogram("MC sum")->GetXaxis()->SetRangeUser(xMinRangeDisplay, xMaxRangeDisplay);
  event.getFracHistogram("Signal")->GetXaxis()->SetRangeUser(xMinRangeDisplay, xMaxRangeDisplay);

  // Set marker style for Data
  event.getFracHistogram("Data")->SetMarkerStyle(20);
  event.getFracHistogram("Data")->SetMarkerSize(0.8);
  event.getFracHistogram("Data")->SetLineColor(kBlack);

  // Calculate chi2 between Data and MC sum
  Double_t chi2 = event.getFracHistogram("Data")->Chi2Test(event.getFracHistogram("MC sum"), "WW CHI2/NDF");
  std::cout << "Chi2/NDF between Data and MC sum: " << chi2 << " (NDF = " << event.getFracHistogram("Data")->GetNbinsX() - 1 << ")" << std::endl;

  // Get correlations between parameters
  for (const auto &p1 : param_index_map)
  {
    if (p1.second < 0)
      continue; // Skip disabled parameters
    for (const auto &p2 : param_index_map)
    {
      if (p2.second < 0)
        continue; // Skip disabled parameters
      Double_t corr = minimum->Correlation(p1.second, p2.second);
      std::cout << "Correlation between " << p1.first << " and " << p2.first << ": " << corr << std::endl;
    }
  }

  TRatioPlot *rp = new TRatioPlot(event.getFracHistogram("MC sum"), event.getFracHistogram("Data"), "diffsig");

  c1->cd();
  padup_c1->Draw();
  padup_c1->cd();

  event.getFracHistogram("MC sum")->SetDrawOption("HIST E2");

  rp->Draw();

  rp->SetSplitFraction(0.2);

  rp->GetLowerRefGraph()->SetMinimum(-5);
  rp->GetLowerRefGraph()->SetMaximum(5);
  rp->GetLowerRefGraph()->SetLineWidth(3);

  rp->SetLowBottomMargin(0.02);
  rp->SetLeftMargin(0.15);

  rp->GetLowerRefYaxis()->SetLabelSize(0.02);
  rp->GetLowerRefXaxis()->SetLabelSize(0.0);

  Double_t max_height = event.getFracHistogram("Data")->GetMaximum();

  rp->GetUpperRefYaxis()->SetRangeUser(0.0, 1.2 * max_height);
  rp->GetUpperRefYaxis()->SetTitle(Form("Counts / %.2f #tau_{S}", res_deltaT));

  rp->GetLowerRefYaxis()->SetTitleSize(0.03);
  rp->GetLowerRefYaxis()->SetTitle("Residuals");

  rp->GetUpperPad()->cd();

  // Draw Signal as separate line
  event.getFracHistogram("Signal")->Draw("HIST SAME");

  // Draw other background channels
  for (auto const &name : KLOE::channName)
  {
    if (name.second == "Data" || name.second == "MC sum" || name.second == "Signal")
      continue;

    event.getFracHistogram(name.second)->Draw("HIST SAME");
  }

  TLegend *legend_chann = new TLegend(0.17, 0.68, 0.88, 0.88);
  legend_chann->SetNColumns(2);
  legend_chann->SetColumnSeparation(0.04);
  legend_chann->SetMargin(0.14);
  legend_chann->SetEntrySeparation(0.015);
  legend_chann->SetBorderSize(0);
  legend_chann->SetFillStyle(0);
  legend_chann->SetTextFont(42);
  legend_chann->SetTextSize(0.033);
  legend_chann->SetFillColor(kWhite);
  legend_chann->AddEntry(event.getFracHistogram("Data"), KLOE::channTitle.at("Data"), "pe");
  legend_chann->AddEntry(event.getFracHistogram("MC sum"), KLOE::channTitle.at("MC sum"), "l");

  for (auto const &name : KLOE::channName)
  {
    if (name.second == "Data" || name.second == "pi+pi-pi+pi-" || name.second == "MC sum")
      continue;

    legend_chann->AddEntry(event.getFracHistogram(name.second), KLOE::channTitle.at(name.second), "l");
  }

  legend_chann->Draw();

  c1->Print(Paths::cpfit_dir + Paths::img_dir + "split_fit_with_corr" + Paths::ext_img);

  // Residuals graph
  TCanvas *c2 = new TCanvas("c2", "", 790, 790);
  TH1 *residuals_hist = new TH1D("Residuals hist", "", 51, -5., 5.);

  event.resi_vals = rp->GetLowerRefGraph()->GetY();

  for (Int_t i = 0; i < event.getBinNumber(); i++)
  {
    residuals_hist->Fill(event.resi_vals[i]);
  }

  residuals_hist->GetYaxis()->SetRangeUser(0, 1.2 * residuals_hist->GetMaximum());
  residuals_hist->Fit("gaus");

  c2->cd();

  residuals_hist->SetXTitle("Residuals");
  residuals_hist->SetYTitle("Counts");
  residuals_hist->SetLineWidth(5);
  residuals_hist->Draw();
  residuals_hist->SetStats(1);
  gStyle->SetOptStat(1);
  gStyle->SetOptFit(1);

  residuals_hist->Draw();

  c2->Print(Paths::cpfit_dir + Paths::img_dir + "residuals_hist" + Paths::ext_img);

  TCanvas *c3 = new TCanvas("c3", "", 790, 790);
  hEffWeightVsRelErr->Draw("COLZ");
  c3->Print(Paths::cpfit_dir + Paths::img_dir + "eff_weight_vs_relerr" + Paths::ext_img);

  TCanvas *c4 = new TCanvas("c4", "", 790, 790);
  hEffErrorProfile->GetXaxis()->SetRangeUser(xMinRangeDisplay, xMaxRangeDisplay);
  hEffErrorProfile->Draw("COLZ");
  c4->Print(Paths::cpfit_dir + Paths::img_dir + "eff_error_profile" + Paths::ext_img);

  const auto parameterValue = [&](const std::string &name)
  {
    const auto index = param_index_map.find(TString(name.c_str()));
    if (index != param_index_map.end() && index->second >= 0)
      return par.at(index->second);

    const auto configured = cfg.parameters.find(name);
    return configured != cfg.parameters.end() ? configured->second.initial_value : 0.0;
  };
  const auto parameterError = [&](const std::string &name)
  {
    const auto index = param_index_map.find(TString(name.c_str()));
    return index != param_index_map.end() && index->second >= 0 ? parErr.at(index->second) : 0.0;
  };
  const auto regenParameterName = [&](const std::string &splitName)
  {
    return regenSplitMode ? splitName : std::string("A_regen");
  };

  Utils::properties["variables"]["CPFit"]["result"]["value"]["Re"] = parameterValue("Re");
  Utils::properties["variables"]["CPFit"]["result"]["value"]["Im"] = parameterValue("Im");
  Utils::properties["variables"]["CPFit"]["result"]["value"]["Norm"]["Signal"] = parameterValue("A_signal");
  Utils::properties["variables"]["CPFit"]["result"]["value"]["Norm"]["Regeneration"]["FarLeft"] = parameterValue(regenParameterName("A_regen_far_left"));
  Utils::properties["variables"]["CPFit"]["result"]["value"]["Norm"]["Regeneration"]["CloseLeft"] = parameterValue(regenParameterName("A_regen_near_left"));
  Utils::properties["variables"]["CPFit"]["result"]["value"]["Norm"]["Regeneration"]["CloseRight"] = parameterValue(regenParameterName("A_regen_near_right"));
  Utils::properties["variables"]["CPFit"]["result"]["value"]["Norm"]["Regeneration"]["FarRight"] = parameterValue(regenParameterName("A_regen_far_right"));
  Utils::properties["variables"]["CPFit"]["result"]["value"]["Norm"]["Omegapi0"] = parameterValue("A_omega");
  Utils::properties["variables"]["CPFit"]["result"]["value"]["Norm"]["Threepi0"] = parameterValue("A_three");
  Utils::properties["variables"]["CPFit"]["result"]["value"]["Norm"]["Semileptonic"] = parameterValue("A_semileptonic");
  Utils::properties["variables"]["CPFit"]["result"]["value"]["Norm"]["Other"] = parameterValue("A_other");

  Utils::properties["variables"]["CPFit"]["result"]["error"]["PhysicsConstants::Re"] = parameterError("Re");
  Utils::properties["variables"]["CPFit"]["result"]["error"]["Im"] = parameterError("Im");
  Utils::properties["variables"]["CPFit"]["result"]["error"]["Norm"]["Signal"] = parameterError("A_signal");
  Utils::properties["variables"]["CPFit"]["result"]["error"]["Norm"]["Regeneration"]["FarLeft"] = parameterError(regenParameterName("A_regen_far_left"));
  Utils::properties["variables"]["CPFit"]["result"]["error"]["Norm"]["Regeneration"]["CloseLeft"] = parameterError(regenParameterName("A_regen_near_left"));
  Utils::properties["variables"]["CPFit"]["result"]["error"]["Norm"]["Regeneration"]["CloseRight"] = parameterError(regenParameterName("A_regen_near_right"));
  Utils::properties["variables"]["CPFit"]["result"]["error"]["Norm"]["Regeneration"]["FarRight"] = parameterError(regenParameterName("A_regen_far_right"));
  Utils::properties["variables"]["CPFit"]["result"]["error"]["Norm"]["Omegapi0"] = parameterError("A_omega");
  Utils::properties["variables"]["CPFit"]["result"]["error"]["Norm"]["Threepi0"] = parameterError("A_three");
  Utils::properties["variables"]["CPFit"]["result"]["error"]["Norm"]["Semileptonic"] = parameterError("A_semileptonic");
  Utils::properties["variables"]["CPFit"]["result"]["error"]["Norm"]["Other"] = parameterError("A_other");

  Utils::properties["variables"]["CPFit"]["result"]["chi2"] = event.getFracHistogram("Data")->Chi2Test(event.getFracHistogram("MC sum"), "UW CHI2");
  Utils::properties["variables"]["CPFit"]["result"]["normChi2"] = event.getFracHistogram("Data")->Chi2Test(event.getFracHistogram("MC sum"), "UW CHI2/NDF");

  // delete residuals_hist;
  // delete c1;
  // delete c2;

  // delete rp;

  Utils::properties["lastScript"] = "Final CP Parameters normalization";
  Utils::properties["lastUpdate"] = Obj.getCurrentTimestamp();

  std::ofstream outfile(Paths::propName);
  outfile << Utils::properties.dump(4);
  outfile.close();

  return 0;
}

int cp_fit_final(TChain &chain, TString mode, bool check_corr, Controls::DataType &data_type,
                 ErrorHandling::ErrorLogs &logger, KLOE::pm00 &Obj, ConfigWatcher &cfgWatcher)
{
  const boost::filesystem::path resultsDir = boost::filesystem::path(Paths::customRootResultsPath) / "cpfit_results";
  boost::filesystem::create_directories(resultsDir);
  char stamp[32];
  const std::time_t now = std::time(nullptr);
  std::strftime(stamp, sizeof(stamp), "%Y%m%d_%H%M%S", std::localtime(&now));
  const std::string outputPath = (resultsDir / (std::string("cpfit_result_") + stamp + ".json")).string();
  std::cout << "INFO: CP fit result and diagnostics will be written to " << outputPath << std::endl;
  return cp_fit_execute(chain, mode, check_corr, Obj,
                        (Paths::cpfit_dir + "config/config.json").Data(), outputPath);
}

int cp_fit_run(TChain &chain, const char *config_path, const char *output_path)
{
  if (!config_path || !*config_path || !output_path || !*output_path)
    throw std::invalid_argument("CP fit requires a configuration and output path");
  if (boost::filesystem::exists(output_path))
    throw std::runtime_error("Output file already exists: " + std::string(output_path));
  for (const char *id : {"S011", "S012", "S013"})
  {
    const std::string path = Paths::pdgCachePath + "/pdg_cache_" + id + "_2025.json";
    if (!boost::filesystem::is_regular_file(path))
      throw std::runtime_error("Missing local PDG cache file: " + path);
  }
  if (!boost::filesystem::is_regular_file(Paths::pathsExtensionsPath))
    throw std::runtime_error("Missing path configuration: " + Paths::pathsExtensionsPath);
  const boost::filesystem::path logs = boost::filesystem::path(output_path).parent_path() / "cpfit_logs";
  ErrorHandling::ErrorLogs logger(logs.string() + "/");
  Utils::InitializeVariables(logger);
  if (!std::isfinite(PhysicsConstants::mK0) || PhysicsConstants::mK0 < 100.0)
    throw std::runtime_error("Failed to initialize the neutral-kaon mass from the local PDG cache");
  KLOE::pm00 object;
  return cp_fit_execute(chain, "split", false, object, config_path, output_path, true);
}