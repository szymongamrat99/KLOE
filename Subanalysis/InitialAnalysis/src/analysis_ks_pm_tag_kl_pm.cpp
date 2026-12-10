#include "../inc/initialanalysis.hpp"
#include "../inc/AnalysisSegments.h"
#include "../inc/auxiliary_methods.h"
#include "../inc/KsTagFlow.h"
#include "../inc/KsTagThreePi0.h"

#include <AnalysisManager.h>
#include <ConfigManager.h>
#include <SplitFileWriter.h>
#include <StatisticalCutter.h>
#include <TFile.h>
#include <boost/progress.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <memory>

namespace
{
struct ChargedSide
{
  ChargedCandidate candidate;
  StageResult boostStage, ipStage, qmissStage;
  ChargedFitResult fit;
  std::vector<Double_t> boost, ip;
  Double_t qmiss = 0.;
};

struct TimeResult
{
  StageResult stage;
  Double_t lab = -999., cm = -999.;
};

TimeResult calculateTime(KLOE::pm00 &obj, const StageResult &momentumStage,
                         const std::vector<Double_t> &kaon, const StageResult &ipStage,
                         const std::vector<Double_t> &ip)
{
  TimeResult result;
  if (momentumStage.status != StageStatus::PASSED || ipStage.status != StageStatus::PASSED)
    return result;
  if (kaon.size() < 9 || ip.size() < 3)
  {
    result.stage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
    return result;
  }
  obj.CalculateSingleKaonTime({kaon[0], kaon[1], kaon[2], kaon[3]},
                              {kaon[6], kaon[7], kaon[8]}, ip, result.lab, result.cm);
  result.stage = result.lab == -999. || result.cm == -999.
                     ? StageResult{StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE}
                     : StageResult{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  return result;
}

void addStage(std::map<std::string, Int_t> &vars, const std::string &name, const StageResult &stage)
{
  vars[name + "Status"] = static_cast<Int_t>(stage.status);
  vars[name + "Error"] = static_cast<Int_t>(stage.error);
}

void addSide(const std::string &name, const ChargedSide &side,
             std::map<std::string, Int_t> &ints, std::map<std::string, Double_t> &floats,
             std::map<std::string, std::vector<Int_t>> &intArrays,
             std::map<std::string, std::vector<Double_t>> &floatArrays, bool savePulls)
{
  addStage(ints, name + "Candidate", side.candidate.stage);
  addStage(ints, name + "Boost", side.boostStage);
  addStage(ints, name + "IP", side.ipStage);
  addStage(ints, name + "Qmiss", side.qmissStage);
  addStage(ints, name + "PMFit", side.fit.stage);
  addStage(ints, name + "PMFitPulls", side.fit.pullsStage);
  intArrays["vtaken" + name] = side.candidate.indices;
  floats["Qmiss" + name] = side.qmissStage.status == StageStatus::PASSED ? side.qmiss : -999.;
  floats["Chi2PM" + name + "KinFit"] = side.fit.stage.status == StageStatus::PASSED ? side.fit.chi2 : -999.;
  floatArrays["Kchrec" + name] = side.candidate.stage.status == StageStatus::PASSED
                                     ? side.candidate.kaon : std::vector<Double_t>{};
  floatArrays["trk1" + name] = side.candidate.stage.status == StageStatus::PASSED
                                  ? side.candidate.tracks[0] : std::vector<Double_t>{};
  floatArrays["trk2" + name] = side.candidate.stage.status == StageStatus::PASSED
                                  ? side.candidate.tracks[1] : std::vector<Double_t>{};
  floatArrays["Kchboost" + name] = side.boost;
  floatArrays["ip" + name] = side.ip;
  floatArrays["ParamPM" + name] = side.fit.parameters;
  floatArrays["ErrorsPM" + name] = side.fit.errors;
  floatArrays["ParamPMFit" + name] = side.fit.fittedParameters;
  floatArrays["ErrorsPMFit" + name] = side.fit.fittedErrors;
  floatArrays["trk1PMFit" + name] = side.fit.tracks[0];
  floatArrays["trk2PMFit" + name] = side.fit.tracks[1];
  floatArrays["KchrecPMFit" + name] = side.fit.kaon;
  floatArrays["KchboostPMFit" + name] = side.fit.boost;
  floatArrays["ipPMFit" + name] = side.fit.ip;
  floatArrays["phiPMMomFit" + name] = side.fit.phi;
  floatArrays["pullsPMFit" + name] = savePulls ? side.fit.pulls : std::vector<Double_t>{};
}
}

int RunKsTagFlow(TChain &chain, Controls::FileType &fileTypeOpt,
                 ErrorHandling::ErrorLogs &logger, KLOE::pm00 &obj,
                 bool singleFile, Int_t jobNumber, bool threePi0)
{
  auto &config = KLOE::AnalysisConfig::getInstance();
  const auto &active = config.GetActiveHypothesisConfig();
  const auto selection = active.cuts.cutSet;
  const bool signalSelection = threePi0
      ? selection == KLOE::SelectionCode::KS_PM_TAG_KL_3PI0_SIGNAL_FINAL_AFTER_TAG
      : selection == KLOE::SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG;
  const bool tagSelection = selection == KLOE::SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG;
  const bool isMC = fileTypeOpt != Controls::FileType::DATA;
  if (config.activeHypothesis != KLOE::HypothesisCode::TAG_KS_PM || (!tagSelection && !signalSelection))
  {
    std::cerr << "ERROR: TAG_KS_PM requires a DOUBLE_PICH_KL tag or signal cut set." << std::endl;
    return 1;
  }
  if (active.modules.momentumSmearing || (active.modules.signalOnly && (!isMC || !active.modules.classifyMCVariables)))
  {
    std::cerr << "ERROR: TAG_KS_PM does not support momentum smearing; signalOnly requires classified MC." << std::endl;
    return 1;
  }

  KLOE::DataAccessWrapper data(chain, logger, false, true);
  if (!data.Initialize())
  {
    std::cerr << "ERROR: Failed to initialize TAG_KS_PM input." << std::endl;
    return 1;
  }

  std::unique_ptr<StatisticalCutter> tagCutter, signalCuts;
  try
  {
    tagCutter = std::make_unique<StatisticalCutter>(Paths::cutlimitsName, active.signal,
        KLOE::SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG, logger);
    if (signalSelection)
      signalCuts = std::make_unique<StatisticalCutter>(Paths::cutlimitsName, active.signal, selection, logger);
  }
  catch (const std::exception &error)
  {
    std::cerr << "ERROR: Cannot load cuts from " << Paths::cutlimitsName << ": " << error.what() << std::endl;
    return 1;
  }
  auto &tagCuts = *tagCutter;

  ChargedSide ks, kl;
  std::unique_ptr<KsTagThreePi0> neutral;
  const double invalid = std::numeric_limits<double>::quiet_NaN();
  const auto registerCuts = [&](StatisticalCutter &cutter)
  {
    cutter.RegisterVariableGetter("InvMassKch", [&]() {
      return ks.candidate.stage.status == StageStatus::PASSED ? ks.candidate.kaon[5] : invalid;
    });
    cutter.RegisterVariableGetter("InvMassKch2", [&]() {
      return kl.candidate.stage.status == StageStatus::PASSED ? kl.candidate.kaon[5] : invalid;
    });
    cutter.RegisterCentralValueGetter("InvMassKch", []() { return PhysicsConstants::mK0; });
    cutter.RegisterCentralValueGetter("InvMassKch2", []() { return PhysicsConstants::mK0; });
    cutter.RegisterVariableGetter("QmissKS", [&]() { return ks.qmissStage.status == StageStatus::PASSED ? ks.qmiss : invalid; });
    cutter.RegisterVariableGetter("QmissKL", [&]() { return kl.qmissStage.status == StageStatus::PASSED ? kl.qmiss : invalid; });
    cutter.RegisterVariableGetter("Chi2PMKSKinFit", [&]() { return ks.fit.stage.status == StageStatus::PASSED ? ks.fit.chi2 : invalid; });
    cutter.RegisterVariableGetter("Chi2PMKLKinFit", [&]() { return kl.fit.stage.status == StageStatus::PASSED ? kl.fit.chi2 : invalid; });
    if (threePi0)
    {
      cutter.RegisterVariableGetter("bestErrorSixGamma", [&]() {
        return neutral && neutral->stages.sixGamma.status == StageStatus::PASSED ? neutral->bestError() : invalid;
      });
      cutter.RegisterVariableGetter("InvMassKne", [&]() {
        return neutral && neutral->stages.sixGamma.status == StageStatus::PASSED ? neutral->six.total[5] : invalid;
      });
      cutter.RegisterCentralValueGetter("InvMassKne", []() { return PhysicsConstants::mK0 - 17.2374; });
    }
    cutter.SetStrictMode(true);
  };
  registerCuts(tagCuts);
  if (signalCuts)
    registerCuts(*signalCuts);
  if (tagCuts.GetCuts().empty() || !tagCuts.ValidateConfiguration() ||
      (signalCuts && (signalCuts->GetCuts().empty() || !signalCuts->ValidateConfiguration())))
  {
    std::cerr << "ERROR: Missing or invalid TAG_KS_PM cuts in " << Paths::cutlimitsName << std::endl;
    return 1;
  }
  for (const auto &cut : tagCuts.GetCuts())
  {
    if (cut.isComplexCut || !cut.condition.empty() || !cut.groupCondition.empty() ||
        (cut.cutId != "InvMassKch" && cut.cutId != "QmissKS" && cut.cutId != "Chi2PMKSKinFit"))
    {
      std::cerr << "ERROR: Unsupported or non-KS-only tag cut: " << cut.cutId << std::endl;
      return 1;
    }
  }

  std::unique_ptr<KLOE::PMKinFit> fit;
  if (active.modules.pmKinFit)
  {
    int freeVars, fixedVars, constraints, loops;
    double step;
    try
    {
      const auto &settings = Utils::properties.at("variables").at("KinFit").at("PM");
      freeVars = settings.at("freeVars").get<int>();
      fixedVars = settings.at("fixedVars").get<int>();
      constraints = settings.at("numOfConstraints").get<int>();
      loops = settings.at("loopCount").get<int>();
      step = settings.at("chiSqrStep").get<double>();
    }
    catch (const nlohmann::json::exception &error)
    {
      std::cerr << "ERROR: Invalid PM fit configuration: " << error.what() << std::endl;
      return 1;
    }
    if (freeVars + fixedVars != 16 || freeVars <= 0 || fixedVars < 0 ||
        constraints != 2 || loops <= 0 || !std::isfinite(step) || step <= 0.)
    {
      std::cerr << "ERROR: Invalid PM fit configuration." << std::endl;
      return 1;
    }
    fit.reset(new KLOE::PMKinFit(freeVars, fixedVars, constraints, loops, step, logger));
  }

  std::ifstream rootFiles(Paths::rootfilesName);
  if (!rootFiles)
  {
    std::cerr << "ERROR: Cannot open " << Paths::rootfilesName << std::endl;
    return 1;
  }
  std::vector<std::string> baseNames;
  try
  {
    nlohmann::json files;
    rootFiles >> files;
    baseNames = {files.at("Data").at("filenameBase").get<std::string>(),
        files.at("MC").at("filenameBase").at(0).get<std::string>(),
        files.at("MC").at("filenameBase").at(1).get<std::string>(),
        files.at("MC").at("filenameBase").at(2).get<std::string>()};
  }
  catch (const nlohmann::json::exception &error)
  {
    std::cerr << "ERROR: Invalid " << Paths::rootfilesName << ": " << error.what() << std::endl;
    return 1;
  }
  const int fileIndex = static_cast<int>(fileTypeOpt);
  if (fileIndex < 0 || static_cast<size_t>(fileIndex) >= baseNames.size())
  {
    std::cerr << "ERROR: Unsupported input file type." << std::endl;
    return 1;
  }
  const std::string fileType = fileIndex == 0 ? "DATA" : fileIndex == 1 ? "ALL_PHYS" :
                               fileIndex == 2 ? "ALL_PHYS2" : "ALL_PHYS3";
  const std::string selectionName = obj.SelectionCodeToString(selection);
  const std::string modeName = threePi0 ? "TAG_KS_PM_KL_3PI0" : "TAG_KS_PM";
  const std::string outputBase = baseNames[fileIndex] + "_" + modeName + "_NoSmearing_" +
                                 KLOE::channName.at(active.signal).Data() + "_" + selectionName;
  const std::string rootDir = Paths::customRootResultsPath;
  const std::string outputDir = (singleFile ? rootDir : obj.CreateDatedFolder(rootDir)) +
                                "/" + fileType + "_" + modeName + "_NoSmearing";
  SplitFileWriter writer(outputBase, 1.5 * 1024 * 1024 * 1024 * 0.01, false, outputDir,
                         "file_lumi_" + fileType + "_" + modeName + "_" + selectionName + ".log",
                         fileTypeOpt, singleFile, jobNumber);
  KLOE::BaseKinematics base;
  AnalysisSegments segments(data, base, obj, logger);
  if (threePi0)
  {
    try
    {
      neutral = std::make_unique<KsTagThreePi0>(segments, base, data, logger, active.modules);
    }
    catch (const std::exception &error)
    {
      std::cerr << "ERROR: Cannot initialize KS tag 3pi0 reconstruction: " << error.what() << std::endl;
      return 1;
    }
  }
  int treeNumber = -1;
  std::string inputFile;
  Long64_t read = 0, tagPreselected = 0, tags = 0, signalPreselected = 0, selected = 0;
  boost::progress_display show_progress(data.GetEntries());

  for (; data.Next(); ++show_progress)
  {
    if (chain.GetTreeNumber() != treeNumber)
    {
      treeNumber = chain.GetTreeNumber();
      if (!chain.GetTree() || !chain.GetTree()->GetBranch("QuaLv"))
      {
        std::cerr << "ERROR: Missing QuaLv in " << (chain.GetFile() ? chain.GetFile()->GetName() : "<unknown>") << std::endl;
        return 1;
      }
    }
    if (chain.GetFile() && inputFile != chain.GetFile()->GetName())
    {
      inputFile = chain.GetFile()->GetName();
      writer.SetCurrentInputFile(inputFile, chain.GetTree()->GetEntries(), 0.000908);
    }
    writer.PrepareEvent();
    ++read;
    base.resize();
    ks = ChargedSide{};
    kl = ChargedSide{};
    if (neutral) neutral->reset();
    base.bhabha_vtx = {data.GetBx(), data.GetBy(), data.GetBz()};
    base.bhabha_mom = {data.GetBpx(), data.GetBpy(), data.GetBpz(), data.GetBRoots()};
    base.bhabha_mom_err = {data.GetBpxErr(), data.GetBpyErr(), data.GetBpzErr(), data.GetBRootsErr()};
    base.ntmc = data.GetNTMC(); base.nvtxmc = data.GetNVtxMC();
    base.nclu = data.GetNClu(); base.ntcl = data.GetNTCl();
    base.pidmc = data.GetPidMC(); base.vtxmc = data.GetVtxMC(); base.mother = data.GetMother();
    const auto copyArray = [](const auto &source, auto &destination) {
      destination.assign(source.begin(), source.end());
    };
    copyArray(data.GetXvMC(), base.xvmc); copyArray(data.GetYvMC(), base.yvmc);
    copyArray(data.GetZvMC(), base.zvmc); copyArray(data.GetPxMC(), base.pxmc);
    copyArray(data.GetPyMC(), base.pymc); copyArray(data.GetPzMC(), base.pzmc);
    copyArray(data.GetXCl(), base.cluster[0]); copyArray(data.GetYCl(), base.cluster[1]);
    copyArray(data.GetZCl(), base.cluster[2]); copyArray(data.GetTCl(), base.cluster[3]);
    copyArray(data.GetEneCl(), base.cluster[4]);
    base.mcflag = isMC ? 1 : 0;
    KLOE::KaonProperTimes mcTimes;
    std::vector<std::vector<Double_t>> generatedPhotons;
    RegenerationTruth regeneration;
    auto generatedError = ErrorHandling::ErrorCodes::NO_ERROR;
    if (isMC && active.modules.classifyMCVariables)
    {
      segments.MCTruthClassification();
      generatedError = segments.GeneratedVariablesFetch(mcTimes, threePi0 ? 6 : 0, regeneration,
                                                        threePi0 ? &generatedPhotons : nullptr);
      if (generatedError != ErrorHandling::ErrorCodes::NO_ERROR)
        LOG_PHYSICS_ERROR(logger, generatedError, base.mctruth, ErrorHandling::LogFiles::LogType::ERROR);
    }
    StageResult generatedPhotonStage;
    if (threePi0 && isMC && active.modules.classifyMCVariables && base.mctruth == 4)
    {
      const bool valid = generatedError == ErrorHandling::ErrorCodes::NO_ERROR && generatedPhotons.size() == 6 &&
          std::all_of(generatedPhotons.begin(), generatedPhotons.end(), [](const auto &photon) {
            return photon.size() >= 4 &&
                   std::all_of(photon.begin(), photon.begin() + 4, [](double x) { return std::isfinite(x); });
          });
      generatedPhotonStage = {valid ? StageStatus::PASSED : StageStatus::ERROR,
                              valid ? ErrorHandling::ErrorCodes::NO_ERROR : ErrorHandling::ErrorCodes::IMPROPER_MCTRUTH};
      if (!valid)
        LOG_PHYSICS_ERROR(logger, generatedPhotonStage.error, base.mctruth, ErrorHandling::LogFiles::LogType::ERROR);
    }
    const std::map<std::string, Int_t> truthFlags = {
        {"hasKsPM", base.has_ks_pm}, {"hasKlPM", base.has_kl_pm}, {"has000", base.has_000},
        {"hasSemileptonic", base.has_semileptonic}, {"has_ks_00", base.has_ks_00}, {"has_kl_00", base.has_kl_00}};
    const auto count = [&](const std::string &stage) {
      writer.CountStage(stage, isMC, base.mctruth, truthFlags, isMC && active.modules.classifyMCVariables);
    };
    const auto neutralStage = segments.CollectNeutralClusters(20.);
    ChargedInputs inputs;
    const auto inputsStage = segments.PrepareChargedInputs(inputs);
    if (inputsStage.status == StageStatus::PASSED)
      base.chargedVtxList = AuxiliaryMethods::CheckVtxWithTwoTracks(inputs.iv, inputs.curvature, data.GetQualv());
    StageResult tagPreselection = inputsStage.status == StageStatus::ERROR ? inputsStage :
        StageResult{base.chargedVtxList.empty() ? StageStatus::FAILED : StageStatus::PASSED,
                    base.chargedVtxList.empty() ? ErrorHandling::ErrorCodes::NO_VTX_WITH_OPPOSITE_TRACKS
                                                : ErrorHandling::ErrorCodes::NO_ERROR};
    StageResult signalPreselection, tagCutStage, signalCutStage;
    TimeResult ksRecTime, ksBoostTime, ksFitTime, klRecTime, klBoostTime, klFitTime;
    TimeResult ksCombinedTime, klCombinedTime, klLorTime, klTriangleSixTime;
    std::map<std::string, Int_t> ints;
    std::map<std::string, Double_t> floats;
    std::map<std::string, std::vector<Int_t>> intArrays;
    std::map<std::string, std::vector<Double_t>> floatArrays;
    const auto updateOutput = [&]()
    {
      ints = {{"nrun", data.GetNRun()}, {"nev", data.GetNEv()}, {"mcflag", base.mcflag},
              {"nv", data.GetNV()}, {"ntv", data.GetNTV()}, {"nclu", base.nclu}, {"ntcl", base.ntcl},
              {"mctruth", base.mctruth}, {"generatedErrorCode", static_cast<Int_t>(generatedError)},
              {"hasKsPM", base.has_ks_pm}, {"hasKlPM", base.has_kl_pm},
              {"has000", base.has_000}, {"hasSemileptonic", base.has_semileptonic},
              {"has_ks_00", base.has_ks_00}, {"has_kl_00", base.has_kl_00}};
      addStage(ints, "neutralClusters", neutralStage);
      addStage(ints, "chargedInputs", inputsStage);
      addStage(ints, "tagPreselection", tagPreselection);
      addStage(ints, "signalPreselection", signalPreselection);
      addStage(ints, "tagCuts", tagCutStage);
      addStage(ints, "signalCuts", signalCutStage);
      addSide("KS", ks, ints, floats, intArrays, floatArrays, config.output.savePulls);
      addSide("KL", kl, ints, floats, intArrays, floatArrays, config.output.savePulls);
      const auto addTime = [&](const std::string &name, const TimeResult &time)
      {
        addStage(ints, name, time.stage);
        floats[name + "LAB"] = time.lab;
        floats[name + "CM"] = time.cm;
      };
      addTime("KSRecTime", ksRecTime); addTime("KSBoostTime", ksBoostTime); addTime("KSFitTime", ksFitTime);
      addTime("KLRecTime", klRecTime); addTime("KLBoostTime", klBoostTime); addTime("KLFitTime", klFitTime);
      if (neutral)
      {
        neutral->addOutput(ints, floats, intArrays, floatArrays, config.output.savePulls);
        addTime("KSCombinedFitTime", ksCombinedTime);
        addTime("KLCombinedFitTime", klCombinedTime);
        addTime("KLLorTime", klLorTime);
        addTime("KLTriangleSixTime", klTriangleSixTime);
        floats["deltaTimeBoostLorCM"] = ksBoostTime.stage.status == StageStatus::PASSED &&
            klLorTime.stage.status == StageStatus::PASSED ? klLorTime.cm - ksBoostTime.cm : -999.;
        floats["deltaTimeBoostLorLAB"] = ksBoostTime.stage.status == StageStatus::PASSED &&
            klLorTime.stage.status == StageStatus::PASSED ? klLorTime.lab - ksBoostTime.lab : -999.;
        floats["deltaTimeCombinedFitCM"] = ksCombinedTime.stage.status == StageStatus::PASSED &&
            klCombinedTime.stage.status == StageStatus::PASSED ? klCombinedTime.cm - ksCombinedTime.cm : -999.;
        floats["deltaTimeCombinedFitLAB"] = ksCombinedTime.stage.status == StageStatus::PASSED &&
            klCombinedTime.stage.status == StageStatus::PASSED ? klCombinedTime.lab - ksCombinedTime.lab : -999.;
      }
      floats["deltaTimeRecCM"] = ksRecTime.stage.status == StageStatus::PASSED && klRecTime.stage.status == StageStatus::PASSED
                                      ? klRecTime.cm - ksRecTime.cm : -999.;
      floats["deltaTimeBoostCM"] = ksBoostTime.stage.status == StageStatus::PASSED && klBoostTime.stage.status == StageStatus::PASSED
                                        ? klBoostTime.cm - ksBoostTime.cm : -999.;
      floats["deltaTimeFitCM"] = ksFitTime.stage.status == StageStatus::PASSED && klFitTime.stage.status == StageStatus::PASSED
                                      ? klFitTime.cm - ksFitTime.cm : -999.;
      floats["deltaTimeRecLAB"] = ksRecTime.stage.status == StageStatus::PASSED && klRecTime.stage.status == StageStatus::PASSED
                                       ? klRecTime.lab - ksRecTime.lab : -999.;
      floats["deltaTimeBoostLAB"] = ksBoostTime.stage.status == StageStatus::PASSED && klBoostTime.stage.status == StageStatus::PASSED
                                         ? klBoostTime.lab - ksBoostTime.lab : -999.;
      floats["deltaTimeFitLAB"] = ksFitTime.stage.status == StageStatus::PASSED && klFitTime.stage.status == StageStatus::PASSED
                                       ? klFitTime.lab - ksFitTime.lab : -999.;
      const bool validMcTimes = isMC && active.modules.classifyMCVariables && active.modules.kaonProperTimes &&
                                (threePi0 ? base.mctruth == 4 && base.has_ks_pm : base.mctruth == 7) &&
                                generatedError == ErrorHandling::ErrorCodes::NO_ERROR;
      floats["KaonKSTimeCMMC"] = validMcTimes ? mcTimes.kaon1TimeCM : -999.;
      floats["KaonKLTimeCMMC"] = validMcTimes ? mcTimes.kaon2TimeCM : -999.;
      intArrays["chargedVtxList"] = base.chargedVtxList;
      intArrays["neutralCluList"] = base.neutralCluList;
      intArrays["iv"] = data.GetIv(); intArrays["qualv"] = data.GetQualv();
      intArrays["Asscl"] = data.GetAssCl();
      floatArrays["bhabha_vtx"] = base.bhabha_vtx; floatArrays["bhabha_mom"] = base.bhabha_mom;
      floatArrays["Xcl"] = base.cluster[0]; floatArrays["Ycl"] = base.cluster[1];
      floatArrays["Zcl"] = base.cluster[2]; floatArrays["Tcl"] = base.cluster[3]; floatArrays["Enecl"] = base.cluster[4];
      floatArrays["Kchmc"] = base.Kchmc; floatArrays["Knemc"] = base.Knemc;
      floatArrays["ipmc"] = base.ipmc;
      copyArray(data.GetCurv(), floatArrays["Curv"]);
      copyArray(data.GetPxtv(), floatArrays["pxtv"]);
      copyArray(data.GetPytv(), floatArrays["pytv"]);
      copyArray(data.GetPztv(), floatArrays["pztv"]);
      copyArray(data.GetXv(), floatArrays["xv"]);
      copyArray(data.GetYv(), floatArrays["yv"]);
      copyArray(data.GetZv(), floatArrays["zv"]);
      floatArrays["trk1KSmc"] = base.trkKSmc[0]; floatArrays["trk2KSmc"] = base.trkKSmc[1];
      floatArrays["trk1KLmc"] = base.trkKLmc[0]; floatArrays["trk2KLmc"] = base.trkKLmc[1];
      if (neutral)
      {
        const bool validTracks = isMC && active.modules.classifyMCVariables && base.mctruth == 4 &&
                                 generatedError == ErrorHandling::ErrorCodes::NO_ERROR;
        floatArrays["trk1MC"] = validTracks ? base.trk1MC : std::vector<Double_t>{};
        floatArrays["trk2MC"] = validTracks ? base.trk2MC : std::vector<Double_t>{};
        addStage(ints, "generatedPhotons", generatedPhotonStage);
        ints["generatedPhotonCount"] = static_cast<Int_t>(generatedPhotons.size());
        for (size_t i = 0; i < 6; ++i)
          floatArrays["photonMC" + std::to_string(i + 1)] = generatedPhotonStage.status == StageStatus::PASSED
              ? std::vector<Double_t>(generatedPhotons[i].begin(), generatedPhotons[i].begin() + 4)
              : std::vector<Double_t>{};
      }
      regeneration.AddTo(ints, floats, floatArrays, active.modules.kaonProperTimes);
    };
    count("input");
    updateOutput();
    if (config.output.saveBeforePreselection)
      writer.FillSnapshot("BeforePreselection", ints, floats, intArrays, floatArrays);
    if (active.modules.signalOnly && base.mctruth != active.signal)
      continue;
    count("afterSignalOnly");
    if (tagPreselection.status != StageStatus::PASSED)
      continue;
    ++tagPreselected;
    count("tagPreselection");

    for (auto &vertex : inputs.iv)
      if (std::find(base.chargedVtxList.begin(), base.chargedVtxList.end(), vertex) == base.chargedVtxList.end())
        vertex = 0;
    ks.candidate = segments.ReconstructKClosest(inputs);
    if (ks.candidate.stage.status != StageStatus::PASSED)
      continue;
    count("tagCandidate");
    ks.boostStage = segments.ChargedBoost(ks.candidate, ks.boost);
    ks.ipStage = segments.ChargedIP(ks.boostStage, ks.boost, ks.ip);
    ks.qmissStage = segments.ChargedQmiss(ks.candidate, ks.boostStage, ks.boost, ks.qmiss);
    if (fit)
      ks.fit = segments.FitChargedPM(*fit, ks.candidate);
    if (active.modules.kaonProperTimes)
    {
      ksRecTime = calculateTime(obj, ks.candidate.stage, ks.candidate.kaon, ks.ipStage, ks.ip);
      ksBoostTime = calculateTime(obj, ks.boostStage, ks.boost, ks.ipStage, ks.ip);
      ksFitTime = calculateTime(obj, ks.fit.stage, ks.fit.boost, ks.fit.stage, ks.fit.ip);
    }
    updateOutput();
    if (config.output.saveBeforeCuts)
      writer.FillSnapshot("BeforeTagCuts", ints, floats, intArrays, floatArrays);
    tagCuts.UpdateStats(base.mctruth);
    std::vector<size_t> tagPrefix;
    for (const auto index : tagCuts.GetVisibleCuts())
    {
      tagPrefix.push_back(index);
      if (!tagCuts.PassCuts(tagPrefix))
        break;
      count("tagCut/" + tagCuts.GetCuts()[index].cutId);
    }
    const bool tagPassed = tagCuts.PassAllCuts();
    tagCutStage = {tagPassed ? StageStatus::PASSED : StageStatus::FAILED, ErrorHandling::ErrorCodes::NO_ERROR};
    if (!tagPassed)
      continue;
    ++tags;
    count("tagCuts");

    if (neutral)
    {
      neutral->reconstruct(neutralStage);
      signalPreselection = neutral->stages.preselection;
      if (signalPreselection.status == StageStatus::PASSED)
      {
        ++signalPreselected;
        count("signalPreselection");
      }
      if (neutral->stages.sixGamma.status == StageStatus::PASSED)
      {
        count("signalCandidate");
        if (active.modules.kaonProperTimes)
        {
          klRecTime = calculateTime(obj, neutral->stages.sixGamma, neutral->six.total, ks.ipStage, ks.ip);
          if (ks.boostStage.status == StageStatus::PASSED && neutral->six.total.size() >= 9)
          {
            auto lorentzKaon = neutral->six.total;
            for (size_t i = 0; i < 4; ++i)
              lorentzKaon[i] = base.bhabha_mom[i] - ks.boost[i];
            klLorTime = calculateTime(obj, ks.boostStage, lorentzKaon, ks.ipStage, ks.ip);
          }
        }
      }
    }
    else
    {
    signalPreselection = {base.chargedVtxList.size() >= 2 ? StageStatus::PASSED : StageStatus::FAILED,
                          base.chargedVtxList.size() >= 2 ? ErrorHandling::ErrorCodes::NO_ERROR
                                                          : ErrorHandling::ErrorCodes::NO_VTX_WITH_OPPOSITE_TRACKS};
    if (signalPreselection.status == StageStatus::PASSED)
    {
      ++signalPreselected;
      count("signalPreselection");
      kl.candidate = segments.ReconstructKlPm(inputs, ks.candidate);
      if (kl.candidate.stage.status == StageStatus::PASSED)
      {
        count("signalCandidate");
        kl.boostStage = segments.ChargedBoost(kl.candidate, kl.boost);
        kl.ipStage = segments.ChargedIP(kl.boostStage, kl.boost, kl.ip);
        kl.qmissStage = segments.ChargedQmiss(kl.candidate, kl.boostStage, kl.boost, kl.qmiss);
        if (fit)
          kl.fit = segments.FitChargedPM(*fit, kl.candidate);
        if (active.modules.kaonProperTimes)
        {
          klRecTime = calculateTime(obj, kl.candidate.stage, kl.candidate.kaon, ks.ipStage, ks.ip);
          klBoostTime = calculateTime(obj, kl.boostStage, kl.boost, ks.ipStage, ks.ip);
          klFitTime = calculateTime(obj, kl.fit.stage, kl.fit.boost, ks.fit.stage, ks.fit.ip);
        }
      }
      }
    }
    updateOutput();
    if (signalCuts)
    {
      if (config.output.saveBeforeCuts)
        writer.FillSnapshot("BeforeSignalCuts", ints, floats, intArrays, floatArrays);
      if (signalPreselection.status != StageStatus::PASSED ||
          (neutral ? neutral->stages.sixGamma.status != StageStatus::PASSED
                   : kl.candidate.stage.status != StageStatus::PASSED))
        continue;
      signalCuts->UpdateStats(base.mctruth);
      std::vector<size_t> signalPrefix;
      for (const auto index : signalCuts->GetVisibleCuts())
      {
        signalPrefix.push_back(index);
        if (!signalCuts->PassCuts(signalPrefix))
          break;
        count("signalCut/" + signalCuts->GetCuts()[index].cutId);
      }
      const bool signalPassed = signalCuts->PassAllCuts();
      signalCutStage = {signalPassed ? StageStatus::PASSED : StageStatus::FAILED, ErrorHandling::ErrorCodes::NO_ERROR};
      if (!signalPassed)
        continue;
    }
    if (neutral)
    {
      neutral->reconstructCombined(ks.candidate, ks.boostStage, ks.boost, ks.ipStage, ks.ip, ks.fit);
      if (active.modules.kaonProperTimes)
      {
        const auto &combined = neutral->threePi0Fit;
        klTriangleSixTime = calculateTime(obj, neutral->triangleSix.stage, neutral->triangleSix.kaon, ks.ipStage, ks.ip);
        ksCombinedTime = calculateTime(obj, combined.stage, combined.chargedKaonBoost, combined.stage, combined.ip);
        klCombinedTime = calculateTime(obj, combined.stage, combined.neutralKaon, combined.stage, combined.ip);
      }
    }
    ++selected;
    count("selected");
    updateOutput();
    writer.Fill(ints, floats, intArrays, floatArrays);
  }
  writer.Close();
  if (read != data.GetEntries())
  {
    std::cerr << "ERROR: Input reading stopped after " << read << " of " << data.GetEntries() << " events." << std::endl;
    return 1;
  }
  std::cout << "KS tag flow: read=" << read << " tag preselection=" << tagPreselected
            << " tag cuts=" << tags << " signal preselection=" << signalPreselected
            << " selected=" << selected << std::endl;
  tagCuts.CutSummary();
  if (signalCuts)
    signalCuts->CutSummary();
  return 0;
}

int InitialAnalysis_ks_pm_tag_kl_pm(TChain &chain, Controls::FileType &fileTypeOpt,
                                   ErrorHandling::ErrorLogs &logger, KLOE::pm00 &obj,
                                   bool singleFile, Int_t jobNumber)
{
  return RunKsTagFlow(chain, fileTypeOpt, logger, obj, singleFile, jobNumber, false);
}
