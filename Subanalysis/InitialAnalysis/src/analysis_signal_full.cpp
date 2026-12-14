#include "../inc/AnalysisSegments.h"
#include "../inc/KsTagThreePi0.h"
#include "../inc/auxiliary_methods.h"
#include "../inc/initialanalysis.hpp"

#include <AnalysisManager.h>
#include <ConfigManager.h>
#include <SplitFileWriter.h>
#include <StatisticalCutter.h>
#include <TMatrixD.h>
#include <boost/progress.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <set>

namespace
{
void addStage(std::map<std::string, Int_t> &ints, const std::string &name, const StageResult &stage)
{
  ints[name + "Status"] = static_cast<Int_t>(stage.status);
  ints[name + "Error"] = static_cast<Int_t>(stage.error);
}

struct TimePair
{
  StageResult stage;
  KLOE::KaonProperTimes times{-999., -999., -999., -999., -999., -999.};
};

TimePair calculateTimes(KLOE::pm00 &obj, const StageResult &chargedStage,
                        const std::vector<Double_t> &charged,
                        const StageResult &neutralStage, const std::vector<Double_t> &neutral,
                        const StageResult &ipStage, const std::vector<Double_t> &ip)
{
  TimePair result;
  if (chargedStage.status != StageStatus::PASSED || neutralStage.status != StageStatus::PASSED ||
      ipStage.status != StageStatus::PASSED)
    return result;
  if (charged.size() < 9 || neutral.size() < 9 || ip.size() < 3)
  {
    result.stage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
    return result;
  }
  result.times = obj.CalculateKaonProperTimes(
      {charged[0], charged[1], charged[2], charged[3]}, {charged[6], charged[7], charged[8]},
      {neutral[0], neutral[1], neutral[2], neutral[3]}, {neutral[6], neutral[7], neutral[8]}, ip);
  const bool valid = result.times.kaon1TimeLAB != -999. && result.times.kaon1TimeCM != -999. &&
                     result.times.kaon2TimeLAB != -999. && result.times.kaon2TimeCM != -999.;
  result.stage = {valid ? StageStatus::PASSED : StageStatus::ERROR,
                  valid ? ErrorHandling::ErrorCodes::NO_ERROR : ErrorHandling::ErrorCodes::RANGE};
  return result;
}

void addTimes(std::map<std::string, Int_t> &ints, std::map<std::string, Double_t> &floats,
              const std::string &suffix, const TimePair &result)
{
  addStage(ints, "kaonTimes" + suffix, result.stage);
  floats["KaonChTimeLAB" + suffix] = result.times.kaon1TimeLAB;
  floats["KaonChTimeCM" + suffix] = result.times.kaon1TimeCM;
  floats["KaonNeTimeLAB" + suffix] = result.times.kaon2TimeLAB;
  floats["KaonNeTimeCM" + suffix] = result.times.kaon2TimeCM;
  floats["deltaTimeLAB" + suffix] = result.times.deltaTimeLAB;
  floats["deltaTimeCM" + suffix] = result.times.deltaTimeCM;
}

// Maps the names produced by the shared reconstruction output to the initanalysis_full names.
const std::map<std::string, std::string> &branchNames()
{
  static const std::map<std::string, std::string> names = []() {
    std::map<std::string, std::string> result = {
        {"signalFitChi2", "Chi2SignalKinFit"}, {"signalFitParameters", "ParamSignal"},
        {"signalFitErrors", "ErrorsSignal"}, {"signalFitFittedParameters", "ParamSignalFit"},
        {"signalFitFittedErrors", "ErrorsSignalFit"}, {"signalFitPulls", "pullsSignalFit"},
        {"signalFitChargedKaon", "KchrecFit"}, {"signalFitChargedKaonBoost", "KchboostFit"},
        {"signalFitNeutralKaon", "KnerecFit"}, {"signalFitNeutralKaonLorentz", "KnereclorFit"},
        {"signalFitIP", "ipFit"}, {"signalFitTrack1", "trk1Fit"}, {"signalFitTrack2", "trk2Fit"},
        {"triangleSelectedKaon", "Knerec"}, {"triangleSelectedResiduals", "trcfinal"},
        {"triangleSelectedResidualSum", "TrcSum"}, {"triangleAllKaon", "KnerecTriangle"},
        {"triangleAllResidualSum", "TrcSumTriangle"}, {"KnerecTriKinFit", "KnetriKinFit"},
        {"neutralVertexTriKinFit", "neuVtxTriKinFit"}, {"neutralCluList", "neutralClustersList"},
        {"pairTrianglePi0Pion1", "pi01"}, {"pairTrianglePi0Pion2", "pi02"},
        {"pairSignalFitPi0Pion1", "pi01Fit"}, {"pairSignalFitPi0Pion2", "pi02Fit"}};
    for (int i = 1; i <= 4; ++i)
    {
      const std::string n = std::to_string(i);
      result["photonTriKinFit" + n] = "gammaMomTriKinFit" + n;
      result["triangleSelectedPhoton" + n] = "gammaMomTriangle" + n;
      result["triangleAllPhoton" + n] = "gammaMomTriangleTotal" + n;
      result["signalFitPhoton" + n] = "photonFit" + n;
    }
    return result;
  }();
  return names;
}

// Reconstruction phase after which a required status can be checked (see KsTagThreePi0::stopAfterPhase);
// 1 = charged/preselection stages, 8 = pairings and times, 9 = cuts.
int requiredStatusPhase(const std::string &name)
{
  static const std::map<std::string, int> phases = []() {
    std::map<std::string, int> result;
    for (const auto *n : {"neutralPreselection", "chargedInputs", "chargedPreselection", "signalPreselection",
                          "chargedCandidate", "chargedClosest", "chargedElectron", "chargedMuon", "chargedBoost",
                          "chargedElectronBoost", "chargedMuonBoost", "chargedIP", "chargedQmiss", "chargedPMFit",
                          "classification", "generated", "generatedPhotons"})
      result[n] = 1;
    for (const auto *n : {"neutralSixGamma", "neutralSixGammaTruthMatch"})
      result[n] = 2;
    for (const auto *n : {"neutralFourGammaFit", "neutralFourGammaFitPulls", "neutralSixGammaWithFourTaken",
                          "neutralFourGammaTruthMatch", "neutralSixFourTakenTruthMatch"})
      result[n] = 3;
    for (const auto *n : {"triangleSelected", "triangleAll", "triangleSix", "trianglePMFit"})
      result[n] = 4;
    for (const auto *n : {"omegaFit", "omegaFitPulls", "neutralFit", "neutralFitPulls"})
      result[n] = 5;
    for (const auto *n : {"signalFit", "signalFitPulls"})
      result[n] = 6;
    for (const auto *n : {"threePi0Fit", "threePi0FitPulls"})
      result[n] = 7;
    for (const auto *n : {"pairSixPi0", "pairSixFourTakenPi0", "pairTriFitPi0", "pairTriFitOmega",
                          "pairTrianglePi0", "pairTriangleOmega", "pairTriangleAllPi0", "pairTriangleAllOmega",
                          "pairTriangleSixPi0", "pairPMFitPi0", "pairPMFitOmega", "pairNeutralFitPi0",
                          "pairNeutralFitOmega", "pairOmegaFitPi0", "pairOmegaFitOmega", "pairSignalFitPi0",
                          "pairSignalFitOmega", "pairThreePi0FitPi0", "KL3Pi0Preselection", "KL3Pi0RecTime",
                          "KL3Pi0LorTime", "KL3Pi0TriangleTime", "KSCombinedFitTime", "KLCombinedFitTime"})
      result[n] = 8;
    for (const auto *v : {"RecRec", "BoostRec", "RecLor", "BoostLor", "RecTriFit", "BoostTriFit", "SignalFit", "MC"})
      result[std::string("kaonTimes") + v] = 8;
    result["signalCuts"] = 9;
    return result;
  }();
  const auto phase = phases.find(name);
  return phase == phases.end() ? -1 : phase->second;
}

template <typename Map>
void renameBranches(Map &values)
{
  for (const auto &name : branchNames())
  {
    const auto old = values.find(name.first);
    if (old == values.end())
      continue;
    if (values.find(name.second) == values.end())
      values.emplace(name.second, std::move(old->second));
    values.erase(name.first);
  }
}
}

int InitialAnalysis_signal_full(TChain &chain, Controls::FileType &fileTypeOpt,
                                ErrorHandling::ErrorLogs &logger, KLOE::pm00 &obj,
                                bool singleFile, Int_t jobNumber)
{
  auto &config = KLOE::AnalysisConfig::getInstance();
  const auto &active = config.GetActiveHypothesisConfig();
  const auto selection = active.cuts.cutSet;
  const bool isMC = fileTypeOpt != Controls::FileType::DATA;
  const bool readMC = isMC && active.modules.classifyMCVariables;
  if (config.activeHypothesis != KLOE::HypothesisCode::SIGNAL ||
      selection != KLOE::SelectionCode::SIGNAL_FULL)
  {
    std::cerr << "ERROR: SIGNAL_FULL requires the SIGNAL hypothesis and SIGNAL_FULL cut set." << std::endl;
    return 1;
  }
  if (active.modules.momentumSmearing || active.modules.signalOnly)
  {
    std::cerr << "ERROR: SIGNAL_FULL does not support momentum smearing or signalOnly." << std::endl;
    return 1;
  }

  KLOE::DataAccessWrapper data(chain, logger, false, true, readMC);
  if (!data.Initialize())
  {
    std::cerr << "ERROR: Failed to initialize SIGNAL_FULL input." << std::endl;
    return 1;
  }

  std::unique_ptr<StatisticalCutter> cutter;
  try
  {
    cutter = std::make_unique<StatisticalCutter>(Paths::cutlimitsName, active.signal, selection, logger);
  }
  catch (const std::exception &error)
  {
    std::cerr << "ERROR: Cannot load SIGNAL_FULL cuts from " << Paths::cutlimitsName << ": "
              << error.what() << std::endl;
    return 1;
  }
  KLOE::BaseKinematics base;
  AnalysisSegments segments(data, base, obj, logger, readMC);
  std::unique_ptr<KsTagThreePi0> neutral;
  try
  {
    neutral = std::make_unique<KsTagThreePi0>(segments, base, data, obj, logger, active.modules, 4, true);
  }
  catch (const std::exception &error)
  {
    std::cerr << "ERROR: Cannot initialize SIGNAL_FULL reconstruction: " << error.what() << std::endl;
    return 1;
  }

  const double invalid = std::numeric_limits<double>::quiet_NaN();
  ChargedCandidate chargedCandidate;
  StageResult signalCutsStage, chargedQmissStage;
  Double_t chargedQmiss = -999.;
  cutter->RegisterVariableGetter("InvMassKne", [&]() {
    return neutral->triangle.stage.status == StageStatus::PASSED && neutral->triangle.kaon.size() > 5
               ? neutral->triangle.kaon[5]
               : invalid;
  });
  cutter->RegisterCentralValueGetter("InvMassKne", []() { return PhysicsConstants::mK0; });
  cutter->RegisterVariableGetter("InvMassKch", [&]() {
    return chargedCandidate.stage.status == StageStatus::PASSED && chargedCandidate.kaon.size() > 5
               ? chargedCandidate.kaon[5]
               : invalid;
  });
  cutter->RegisterCentralValueGetter("InvMassKch", []() { return PhysicsConstants::mK0; });
  cutter->RegisterVariableGetter("Chi2SignalKinFit", [&]() {
    return neutral->signalFit.stage.status == StageStatus::PASSED ? neutral->signalFit.chi2 : invalid;
  });
  cutter->RegisterVariableGetter("Chi2KinFit", [&]() {
    return neutral->signalFit.stage.status == StageStatus::PASSED ? neutral->signalFit.chi2 : invalid;
  });
  const auto fittedPi0Masses = [&]() {
    const auto pairing = neutral->pairings.find("pairSignalFitPi0");
    if (pairing == neutral->pairings.end() || pairing->second.stage.status != StageStatus::PASSED ||
        pairing->second.pions.size() != 2)
      return invalid;
    const Double_t first = pairing->second.pions[0].mass;
    const Double_t second = pairing->second.pions[1].mass;
    if (!std::isfinite(first) || !std::isfinite(second))
      return invalid;
    return std::hypot(first - PhysicsConstants::mPi0, second - PhysicsConstants::mPi0);
  };
  cutter->RegisterVariableGetter("FittedPi0Masses", fittedPi0Masses);
  const auto pi0MassPlane = [&](bool difference) {
    const auto pairing = neutral->pairings.find("pairSignalFitPi0");
    if (pairing == neutral->pairings.end() || pairing->second.stage.status != StageStatus::PASSED ||
        pairing->second.pions.size() != 2)
      return invalid;
    const auto &first = pairing->second.pions[0].fourMom;
    const auto &second = pairing->second.pions[1].fourMom;
    if (first.size() < 4 || second.size() < 4)
      return invalid;
    const Double_t firstMass2 = first[3] * first[3] - first[0] * first[0] -
                                first[1] * first[1] - first[2] * first[2];
    const Double_t secondMass2 = second[3] * second[3] - second[0] * second[0] -
                                 second[1] * second[1] - second[2] * second[2];
    if (firstMass2 < 0. || secondMass2 < 0. || !std::isfinite(firstMass2) ||
        !std::isfinite(secondMass2))
      return invalid;
    const Double_t firstDifference = std::sqrt(firstMass2) - 134.83240924168848;
    const Double_t secondDifference = std::sqrt(secondMass2) - 134.87134080668446;
    return (firstDifference + (difference ? -secondDifference : secondDifference)) / std::sqrt(2.);
  };
  cutter->RegisterVariableGetter("Pi0MassPlane_u", [&]() { return pi0MassPlane(false); });
  cutter->RegisterCentralValueGetter("Pi0MassPlane_u", []() { return 0.; });
  cutter->RegisterVariableGetter("Pi0MassPlane_v", [&]() { return pi0MassPlane(true); });
  cutter->RegisterCentralValueGetter("Pi0MassPlane_v", []() { return 0.; });
  cutter->RegisterVariableGetter("Chi2TriKinFit", [&]() {
    return neutral->stages.fourGammaFit.status == StageStatus::PASSED ? base.Chi2TriKinFit : invalid;
  });
  cutter->RegisterVariableGetter("TrcvSum", [&]() {
    return neutral->triangle.stage.status == StageStatus::PASSED ? neutral->triangle.residualSum : invalid;
  });
  cutter->RegisterVariableGetter("bestErrorSixGamma", [&]() {
    return neutral->stages.sixGamma.status == StageStatus::PASSED ? neutral->bestError() : invalid;
  });
  cutter->RegisterVariableGetter("bestErrorSixFourTaken", [&]() {
    return neutral->stages.sixGammaWithFourTaken.status == StageStatus::PASSED
               ? base.bestErrorFourTaken : invalid;
  });
  cutter->RegisterVariableGetter("Qmiss", [&]() {
    return chargedQmissStage.status == StageStatus::PASSED ? chargedQmiss : invalid;
  });
  cutter->SetStrictMode(true);
  if (cutter->GetCuts().empty() || !cutter->ValidateConfiguration())
  {
    std::cerr << "ERROR: Missing or invalid SIGNAL_FULL cuts in " << Paths::cutlimitsName << std::endl;
    return 1;
  }
  std::set<std::string> cutIds;
  for (const auto &cut : cutter->GetCuts())
  {
    if (!cutIds.insert(cut.cutId).second || cut.isComplexCut || cut.isBackgroundRejection ||
        cut.conditionCut || !cut.condition.empty() || !cut.groupCondition.empty() ||
        (cut.cutId != "InvMassKne" && cut.cutId != "InvMassKch" &&
         cut.cutId != "Chi2SignalKinFit" && cut.cutId != "Pi0MassPlane_u" &&
         cut.cutId != "Pi0MassPlane_v" && cut.cutId != "Chi2TriKinFit" &&
         cut.cutId != "bestErrorSixGamma" && cut.cutId != "bestErrorSixFourTaken" &&
         cut.cutId != "Chi2KinFit" && cut.cutId != "FittedPi0Masses" &&
         cut.cutId != "TrcvSum" && cut.cutId != "Qmiss"))
    {
      std::cerr << "ERROR: Unsupported SIGNAL_FULL cut: " << cut.cutId << std::endl;
      return 1;
    }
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
  const std::string modeName = "SIGNAL_FULL";
  const std::string outputBase = baseNames[fileIndex] + "_" + modeName + "_NoSmearing_" + selectionName;
  const std::string rootDir = Paths::customRootResultsPath;
  const std::string outputDir = (singleFile ? rootDir : obj.CreateDatedFolder(rootDir)) +
                                "/" + fileType + "_" + modeName + "_NoSmearing";
  SplitFileWriter writer(outputBase, 1.5 * 1024 * 1024 * 1024 * 0.01, false, outputDir,
                         "file_lumi_" + fileType + "_" + modeName + "_" + selectionName + ".log",
                         fileTypeOpt, singleFile, jobNumber);

  std::unique_ptr<KLOE::PMKinFit> pmFit;
  if (active.modules.pmKinFit)
  {
    try
    {
      const auto &settings = Utils::properties.at("variables").at("KinFit").at("PM");
      const int freeVars = settings.at("freeVars").get<int>();
      const int fixedVars = settings.at("fixedVars").get<int>();
      const int constraints = settings.at("numOfConstraints").get<int>();
      const int loops = settings.at("loopCount").get<int>();
      const double step = settings.at("chiSqrStep").get<double>();
      if (freeVars + fixedVars != 16 || freeVars <= 0 || fixedVars < 0 ||
          constraints != 2 || loops <= 0 || !std::isfinite(step) || step <= 0.)
        throw std::invalid_argument("Invalid PM fit configuration");
      pmFit = std::make_unique<KLOE::PMKinFit>(freeVars, fixedVars, constraints, loops, step, logger);
    }
    catch (const std::exception &error)
    {
      std::cerr << "ERROR: Invalid PM fit configuration: " << error.what() << std::endl;
      return 1;
    }
  }

  std::vector<std::vector<std::string>> requiredByPhase(10);
  for (const auto &name : config.output.requiredStatuses)
  {
    const int phase = requiredStatusPhase(name);
    if (phase < 0)
    {
      std::cerr << "ERROR: Unknown required status: " << name << std::endl;
      return 1;
    }
    requiredByPhase[phase].push_back(name);
  }
  const auto emit = [&](const std::map<std::string, Int_t> &i, const std::map<std::string, Double_t> &f,
                        const std::map<std::string, std::vector<Int_t>> &ia,
                        const std::map<std::string, std::vector<Double_t>> &fa, const std::string &snapshot) {
    auto ints = i;
    auto floats = f;
    auto intArrays = ia;
    auto floatArrays = fa;
    renameBranches(ints);
    renameBranches(floats);
    renameBranches(intArrays);
    renameBranches(floatArrays);
    if (snapshot.empty())
      writer.Fill(ints, floats, intArrays, floatArrays);
    else
      writer.FillSnapshot(snapshot, ints, floats, intArrays, floatArrays);
  };

  int treeNumber = -1;
  std::string inputFile;
  Long64_t read = 0, preselected = 0, selected = 0;
  boost::progress_display show_progress(data.GetEntries());
  for (; data.Next(); ++show_progress)
  {
    if (chain.GetTreeNumber() != treeNumber)
    {
      treeNumber = chain.GetTreeNumber();
      if (!chain.GetTree() || !chain.GetTree()->GetBranch("QuaLv"))
      {
        std::cerr << "ERROR: Missing QuaLv in "
                  << (chain.GetFile() ? chain.GetFile()->GetName() : "<unknown>") << std::endl;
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
    neutral->reset();
    ChargedInputs inputs;
    chargedCandidate = {};
    ChargedCandidate chargedClosest, chargedElectron, chargedMuon;
    ChargedFitResult chargedFit;
    StageResult chargedInputsStage, chargedPreselection, chargedBoostStage, chargedIpStage;
    StageResult electronBoostStage, muonBoostStage;
    std::vector<Double_t> chargedBoost, chargedIp;
    std::vector<Double_t> electronBoost, muonBoost;
    std::vector<Double_t> trackClusters[3][2], trackTimes[3][2];
    chargedQmiss = -999.;
    chargedQmissStage = {};
    signalCutsStage = {};

    base.bhabha_vtx = {data.GetBx(), data.GetBy(), data.GetBz()};
    base.bhabha_mom = {data.GetBpx(), data.GetBpy(), data.GetBpz(), data.GetBRoots()};
    base.bhabha_mom_err = {data.GetBpxErr(), data.GetBpyErr(), data.GetBpzErr(), data.GetBRootsErr()};
    base.nclu = data.GetNClu();
    base.ntcl = data.GetNTCl();
    base.mcflag = isMC ? 1 : 0;
    const auto copyArray = [](const auto &source, auto &destination) {
      destination.assign(source.begin(), source.end());
    };
    copyArray(data.GetXCl(), base.cluster[0]);
    copyArray(data.GetYCl(), base.cluster[1]);
    copyArray(data.GetZCl(), base.cluster[2]);
    copyArray(data.GetTCl(), base.cluster[3]);
    copyArray(data.GetEneCl(), base.cluster[4]);
    KLOE::KaonProperTimes mcTimes;
    RegenerationTruth regeneration;
    StageResult classificationStage, generatedStage, generatedPhotonStage;
    std::vector<std::vector<Double_t>> generatedPhotons;
    if (readMC)
    {
      base.ntmc = data.GetNTMC();
      base.nvtxmc = data.GetNVtxMC();
      base.pidmc = data.GetPidMC();
      base.vtxmc = data.GetVtxMC();
      base.mother = data.GetMother();
      copyArray(data.GetXvMC(), base.xvmc);
      copyArray(data.GetYvMC(), base.yvmc);
      copyArray(data.GetZvMC(), base.zvmc);
      copyArray(data.GetPxMC(), base.pxmc);
      copyArray(data.GetPyMC(), base.pymc);
      copyArray(data.GetPzMC(), base.pzmc);
      const auto enough = [](size_t size, Int_t count) {
        return count >= 0 && size >= static_cast<size_t>(count);
      };
      const bool validArrays =
          enough(base.pidmc.size(), base.ntmc) && enough(base.vtxmc.size(), base.ntmc) &&
          enough(base.pxmc.size(), base.ntmc) && enough(base.pymc.size(), base.ntmc) &&
          enough(base.pzmc.size(), base.ntmc) && enough(data.GetKine().size(), base.ntmc) &&
          enough(base.mother.size(), base.nvtxmc) && enough(data.GetKinMom().size(), base.nvtxmc) &&
          enough(base.xvmc.size(), base.nvtxmc) && enough(base.yvmc.size(), base.nvtxmc) &&
          enough(base.zvmc.size(), base.nvtxmc) &&
          std::all_of(base.vtxmc.begin(), base.vtxmc.begin() + std::max(0, base.ntmc),
                      [&](Int_t vertex) { return vertex > 0 && vertex <= base.nvtxmc; });
      if (!validArrays)
      {
        classificationStage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::IMPROPER_MCTRUTH};
        LOG_PHYSICS_ERROR(logger, classificationStage.error, base.mctruth, ErrorHandling::LogFiles::LogType::ERROR);
      }
      else
      {
        segments.MCTruthClassification();
        classificationStage = {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
        auto error = segments.GeneratedVariablesFetch(mcTimes, 4, regeneration, &generatedPhotons);
        generatedStage = {error == ErrorHandling::ErrorCodes::NO_ERROR ? StageStatus::PASSED : StageStatus::ERROR, error};
        if (error != ErrorHandling::ErrorCodes::NO_ERROR)
          LOG_PHYSICS_ERROR(logger, error, base.mctruth, ErrorHandling::LogFiles::LogType::ERROR);
        if (base.mctruth == 2 && regeneration.status == 1 && regeneration.photons.size() == 16)
          for (size_t i = 0; i < 4; ++i)
            generatedPhotons.emplace_back(regeneration.photons.begin() + 4 * i,
                                          regeneration.photons.begin() + 4 * (i + 1));
        if (base.mctruth == 1 || base.mctruth == 2)
        {
          const bool valid = generatedStage.status == StageStatus::PASSED && generatedPhotons.size() == 4 &&
              std::all_of(generatedPhotons.begin(), generatedPhotons.end(), [](const auto &photon) {
                return photon.size() >= 4 &&
                       std::all_of(photon.begin(), photon.begin() + 4, [](double x) { return std::isfinite(x); });
              });
          generatedPhotonStage = {valid ? StageStatus::PASSED : StageStatus::ERROR,
                                  valid ? ErrorHandling::ErrorCodes::NO_ERROR : ErrorHandling::ErrorCodes::IMPROPER_MCTRUTH};
          if (!valid)
            LOG_PHYSICS_ERROR(logger, generatedPhotonStage.error, base.mctruth, ErrorHandling::LogFiles::LogType::ERROR);
        }
      }
    }

    std::map<std::string, TimePair> times;
    for (const auto *name : {"RecRec", "BoostRec", "RecLor", "BoostLor",
                             "RecTriFit", "BoostTriFit", "SignalFit", "MC"})
      times.emplace(name, TimePair{});
    if (readMC && active.modules.kaonProperTimes && generatedStage.status == StageStatus::PASSED &&
        (base.mctruth == 1 || base.mctruth == 2))
    {
      times["MC"].times = mcTimes;
      const bool valid = mcTimes.kaon1TimeLAB != -999. && mcTimes.kaon1TimeCM != -999. &&
                         mcTimes.kaon2TimeLAB != -999. && mcTimes.kaon2TimeCM != -999.;
      times["MC"].stage = {valid ? StageStatus::PASSED : StageStatus::ERROR,
                            valid ? ErrorHandling::ErrorCodes::NO_ERROR : ErrorHandling::ErrorCodes::RANGE};
    }

    const auto neutralPreselection = segments.NeutralPartPreselectionChecks(4, 20.);
    chargedInputsStage = segments.PrepareChargedInputs(inputs);
    if (chargedInputsStage.status == StageStatus::PASSED)
    {
      base.chargedVtxList = AuxiliaryMethods::CheckVtxWithTwoTracks(
          inputs.iv, inputs.curvature, data.GetQualv());
      chargedPreselection = {
          base.chargedVtxList.empty() ? StageStatus::FAILED : StageStatus::PASSED,
          base.chargedVtxList.empty() ? ErrorHandling::ErrorCodes::NO_VTX_WITH_OPPOSITE_TRACKS
                                      : ErrorHandling::ErrorCodes::NO_ERROR};
    }
    else
      chargedPreselection = chargedInputsStage;

    const StageResult signalPreselection =
        neutralPreselection.status != StageStatus::PASSED ? neutralPreselection :
        chargedPreselection.status != StageStatus::PASSED ? chargedPreselection :
        StageResult{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};

    const std::map<std::string, Int_t> truthFlags = {
        {"hasKsPM", base.has_ks_pm}, {"hasKlPM", base.has_kl_pm}, {"has000", base.has_000},
        {"hasPM0", base.has_pm0},
        {"hasSemileptonic", base.has_semileptonic}, {"has_ks_00", base.has_ks_00},
        {"has_kl_00", base.has_kl_00}};
    const auto count = [&](const std::string &stage) {
      writer.CountStage(stage, isMC, base.mctruth, truthFlags, readMC);
    };
    // Required statuses are checked as soon as their phase is done; a failing event jumps to
    // eventRejected, skipping all later stages, and is only recorded in EventCounts.
    std::string rejectedBy, notReachedCutsBy;
    const StageResult notRun;
    const auto stageOf = [&](const std::string &name) -> const StageResult & {
      const std::map<std::string, const StageResult *> stages = {
          {"neutralPreselection", &neutralPreselection}, {"chargedInputs", &chargedInputsStage},
          {"chargedPreselection", &chargedPreselection}, {"signalPreselection", &signalPreselection},
          {"chargedCandidate", &chargedCandidate.stage}, {"chargedClosest", &chargedClosest.stage},
          {"chargedElectron", &chargedElectron.stage}, {"chargedMuon", &chargedMuon.stage},
          {"chargedBoost", &chargedBoostStage}, {"chargedElectronBoost", &electronBoostStage},
          {"chargedMuonBoost", &muonBoostStage}, {"chargedIP", &chargedIpStage},
          {"chargedQmiss", &chargedQmissStage}, {"chargedPMFit", &chargedFit.stage},
          {"classification", &classificationStage}, {"generated", &generatedStage},
          {"generatedPhotons", &generatedPhotonStage},
          {"neutralSixGamma", &neutral->stages.sixGamma},
          {"neutralSixGammaTruthMatch", &neutral->stages.truthSixGamma},
          {"neutralFourGammaFit", &neutral->stages.fourGammaFit},
          {"neutralFourGammaFitPulls", &neutral->fourGammaPulls},
          {"neutralSixGammaWithFourTaken", &neutral->stages.sixGammaWithFourTaken},
          {"neutralFourGammaTruthMatch", &neutral->stages.truthFourGamma},
          {"neutralSixFourTakenTruthMatch", &neutral->stages.truthSixGammaWithFourTaken},
          {"triangleSelected", &neutral->triangle.stage}, {"triangleAll", &neutral->triangleAll.stage},
          {"triangleSix", &neutral->triangleSix.stage}, {"trianglePMFit", &neutral->pmTriangle.stage},
          {"omegaFit", &neutral->omegaFit.stage}, {"omegaFitPulls", &neutral->omegaFit.pullsStage},
          {"neutralFit", &neutral->neutralFit.stage}, {"neutralFitPulls", &neutral->neutralFit.pullsStage},
          {"signalFit", &neutral->signalFit.stage}, {"signalFitPulls", &neutral->signalFit.pullsStage},
          {"threePi0Fit", &neutral->threePi0Fit.stage}, {"threePi0FitPulls", &neutral->threePi0Fit.pullsStage},
          {"KL3Pi0Preselection", &neutral->stages.preselection},
          {"KL3Pi0RecTime", &neutral->recTimeStage}, {"KL3Pi0LorTime", &neutral->lorTimeStage},
          {"KL3Pi0TriangleTime", &neutral->triangleTimeStage},
          {"KSCombinedFitTime", &neutral->ksCombinedTimeStage},
          {"KLCombinedFitTime", &neutral->klCombinedTimeStage}, {"signalCuts", &signalCutsStage}};
      const auto found = stages.find(name);
      if (found != stages.end())
        return *found->second;
      if (name.rfind("kaonTimes", 0) == 0)
        return times.at(name.substr(9)).stage;
      const auto pairing = neutral->pairings.find(name);
      return pairing == neutral->pairings.end() ? notRun : pairing->second.stage;
    };
    const auto checkPhase = [&](int phase) {
      for (const auto &name : requiredByPhase[phase])
      {
        if (stageOf(name).status != StageStatus::PASSED)
        {
          rejectedBy = name;
          return true;
        }
        count("requiredStatus/" + name);
      }
      return false;
    };
    neutral->stopAfterPhase = [&](int phase) { return checkPhase(phase); };
    std::map<std::string, Int_t> ints;
    std::map<std::string, Double_t> floats;
    std::map<std::string, std::vector<Int_t>> intArrays;
    std::map<std::string, std::vector<Double_t>> floatArrays;
    std::map<std::string, Int_t> signalCutStatusVars;
    for (const auto index : cutter->GetVisibleCuts())
      signalCutStatusVars["signalCut_" + cutter->GetCuts()[index].cutId + "Passed"] = -1;
    const auto updateOutput = [&]() {
      ints = {{"nrun", data.GetNRun()}, {"nev", data.GetNEv()}, {"mcflag", base.mcflag},
              {"nv", data.GetNV()}, {"ntv", data.GetNTV()}, {"nclu", base.nclu},
              {"ntcl", base.ntcl}, {"mctruth", base.mctruth}, {"hasKsPM", base.has_ks_pm},
              {"hasKlPM", base.has_kl_pm}, {"has000", base.has_000},
              {"hasPM0", base.has_pm0},
              {"hasSemileptonic", base.has_semileptonic}, {"has_ks_00", base.has_ks_00},
              {"has_kl_00", base.has_kl_00}};
      addStage(ints, "neutralPreselection", neutralPreselection);
      addStage(ints, "chargedInputs", chargedInputsStage);
      addStage(ints, "chargedPreselection", chargedPreselection);
      addStage(ints, "signalPreselection", signalPreselection);
      addStage(ints, "chargedCandidate", chargedCandidate.stage);
      addStage(ints, "chargedClosest", chargedClosest.stage);
      addStage(ints, "chargedElectron", chargedElectron.stage);
      addStage(ints, "chargedMuon", chargedMuon.stage);
      addStage(ints, "chargedElectronBoost", electronBoostStage);
      addStage(ints, "chargedMuonBoost", muonBoostStage);
      addStage(ints, "chargedBoost", chargedBoostStage);
      addStage(ints, "chargedIP", chargedIpStage);
      addStage(ints, "chargedQmiss", chargedQmissStage);
      addStage(ints, "chargedPMFit", chargedFit.stage);
      addStage(ints, "classification", classificationStage);
      addStage(ints, "generated", generatedStage);
      addStage(ints, "generatedPhotons", generatedPhotonStage);
      ints["generatedPhotonCount"] = static_cast<Int_t>(generatedPhotons.size());
      addStage(ints, "signalCuts", {});
      ints["chargedVtxCount"] = static_cast<Int_t>(base.chargedVtxList.size());
      ints["neutralClusterCount"] = static_cast<Int_t>(base.neutralCluList.size());
      intArrays["chargedVtxList"] = base.chargedVtxList;
      intArrays["neutralClustersList"] = base.neutralCluList;
      intArrays["vtakenElectron"] = chargedElectron.indices;
      intArrays["vtakenMuon"] = chargedMuon.indices;
      intArrays["vtaken"] = chargedCandidate.indices;
      intArrays["vtakenClosest"] = chargedClosest.indices;
      intArrays["iv"] = data.GetIv();
      intArrays["qualv"] = data.GetQualv();
      intArrays["Asscl"] = data.GetAssCl();
      floats["InvMassKne"] = neutral->triangle.stage.status == StageStatus::PASSED &&
                                      neutral->triangle.kaon.size() > 5
                                  ? neutral->triangle.kaon[5] : -999.;
      floats["InvMassKch"] = chargedCandidate.stage.status == StageStatus::PASSED &&
                                      chargedCandidate.kaon.size() > 5
                                  ? chargedCandidate.kaon[5] : -999.;
      floats["Qmiss"] = chargedQmiss;
      floats["Bx"] = base.bhabha_vtx[0];
      floats["By"] = base.bhabha_vtx[1];
      floats["Bz"] = base.bhabha_vtx[2];
      floats["Bpx"] = base.bhabha_mom[0];
      floats["Bpy"] = base.bhabha_mom[1];
      floats["Bpz"] = base.bhabha_mom[2];
      floats["Broots"] = base.bhabha_mom[3];
      floatArrays["bhabha_mom_err"] = base.bhabha_mom_err;
      floatArrays["Kchmc"] = base.Kchmc;
      floatArrays["Knemc"] = base.Knemc;
      floatArrays["ipmc"] = base.ipmc;
      floatArrays["trk1MC"] = base.trk1MC;
      floatArrays["trk2MC"] = base.trk2MC;
      floatArrays["trk1KSmc"] = base.trkKSmc[0];
      floatArrays["trk2KSmc"] = base.trkKSmc[1];
      floatArrays["trk1KLmc"] = base.trkKLmc[0];
      floatArrays["trk2KLmc"] = base.trkKLmc[1];
      floatArrays["CurvMC"] = base.CurvMC;
      floatArrays["PhivMC"] = base.PhivMC;
      floatArrays["CotvMC"] = base.CotvMC;
      for (size_t i = 0; i < 4; ++i)
        floatArrays["photonMC" + std::to_string(i + 1)] =
            generatedPhotonStage.status == StageStatus::PASSED
                ? std::vector<Double_t>(generatedPhotons[i].begin(), generatedPhotons[i].begin() + 4)
                : std::vector<Double_t>{};
      floatArrays["Xcl"] = base.cluster[0];
      floatArrays["Ycl"] = base.cluster[1];
      floatArrays["Zcl"] = base.cluster[2];
      floatArrays["Tcl"] = base.cluster[3];
      floatArrays["Enecl"] = base.cluster[4];
      copyArray(data.GetCurv(), floatArrays["Curv"]);
      copyArray(data.GetPhiv(), floatArrays["Phiv"]);
      copyArray(data.GetCotv(), floatArrays["Cotv"]);
      copyArray(data.GetPxtv(), floatArrays["pxtv"]);
      copyArray(data.GetPytv(), floatArrays["pytv"]);
      copyArray(data.GetPztv(), floatArrays["pztv"]);
      copyArray(data.GetXv(), floatArrays["xv"]);
      copyArray(data.GetYv(), floatArrays["yv"]);
      copyArray(data.GetZv(), floatArrays["zv"]);
      floatArrays["Kchrec"] = chargedCandidate.stage.status == StageStatus::PASSED
                                  ? chargedCandidate.kaon : std::vector<Double_t>{};
      floatArrays["KchrecClosest"] = chargedClosest.stage.status == StageStatus::PASSED
                                         ? chargedClosest.kaon : std::vector<Double_t>{};
      floatArrays["KchrecElectron"] = chargedElectron.stage.status == StageStatus::PASSED
                                          ? chargedElectron.kaon : std::vector<Double_t>{};
      floatArrays["KchrecMuon"] = chargedMuon.stage.status == StageStatus::PASSED
                                      ? chargedMuon.kaon : std::vector<Double_t>{};
      floatArrays["Knerec"] = neutral->triangle.stage.status == StageStatus::PASSED
                                  ? neutral->triangle.kaon : std::vector<Double_t>{};
      for (size_t track = 0; track < 2; ++track)
      {
        const std::string index = std::to_string(track + 1);
        floatArrays["trk" + index] = chargedCandidate.stage.status == StageStatus::PASSED
                                         ? chargedCandidate.tracks[track] : std::vector<Double_t>{};
        floatArrays["trk" + index + "Closest"] = chargedClosest.stage.status == StageStatus::PASSED
                                                     ? chargedClosest.tracks[track] : std::vector<Double_t>{};
        floatArrays["trk" + index + "Electron"] = chargedElectron.stage.status == StageStatus::PASSED
                                                      ? chargedElectron.tracks[track] : std::vector<Double_t>{};
        floatArrays["trk" + index + "Muon"] = chargedMuon.stage.status == StageStatus::PASSED
                                                  ? chargedMuon.tracks[track] : std::vector<Double_t>{};
        for (size_t hypothesis = 0; hypothesis < 3; ++hypothesis)
        {
          const std::string suffix = hypothesis == 0 ? "" : hypothesis == 1 ? "Electron" : "Muon";
          floatArrays["trk" + index + suffix + "Cluster"] = trackClusters[hypothesis][track];
          floatArrays["trk" + index + suffix + "DT"] = trackTimes[hypothesis][track];
        }
      }
      floatArrays["Kchboost"] = chargedBoost;
      floatArrays["KchboostElectron"] = electronBoost;
      floatArrays["KchboostMuon"] = muonBoost;
      floatArrays["ip"] = chargedIp;
      floatArrays["ParamPM"] = chargedFit.parameters;
      floatArrays["ErrorsPM"] = chargedFit.errors;
      floatArrays["ParamPMFit"] = chargedFit.fittedParameters;
      floatArrays["ErrorsPMFit"] = chargedFit.fittedErrors;
      floatArrays["pullsPMKinFit"] = config.output.savePulls ? chargedFit.pulls : std::vector<Double_t>{};
      floatArrays["KchrecPMFit"] = chargedFit.kaon;
      floatArrays["KchboostPMFit"] = chargedFit.boost;
      floatArrays["ipPMFit"] = chargedFit.ip;
      floatArrays["phiMomPMFit"] = chargedFit.phi;
      floatArrays["trk1PMFit"] = chargedFit.tracks[0];
      floatArrays["trk2PMFit"] = chargedFit.tracks[1];
      floats["Chi2PMKinFit"] = chargedFit.stage.status == StageStatus::PASSED ? chargedFit.chi2 : -999.;
      neutral->addOutput(ints, floats, intArrays, floatArrays, config.output.savePulls);
      addStage(ints, "neutralPreselection", neutralPreselection);
      for (const auto &entry : times)
        addTimes(ints, floats, entry.first, entry.second);
      regeneration.AddTo(ints, floats, floatArrays, active.modules.kaonProperTimes);
      ints.insert(signalCutStatusVars.begin(), signalCutStatusVars.end());
      addStage(ints, "signalCuts", signalCutsStage);
    };

    {
    count("input");
    updateOutput();
    if (config.output.saveBeforePreselection)
      emit(ints, floats, intArrays, floatArrays, "BeforePreselection");
    if (signalPreselection.status != StageStatus::PASSED)
    {
      notReachedCutsBy = neutralPreselection.status != StageStatus::PASSED ? "neutralPreselection" :
                         chargedInputsStage.status != StageStatus::PASSED ? "chargedInputs" :
                                                                            "chargedPreselection";
      goto eventRejected;
    }
    ++preselected;
    count("signalPreselection");

    for (auto &vertex : inputs.iv)
      if (std::find(base.chargedVtxList.begin(), base.chargedVtxList.end(), vertex) ==
          base.chargedVtxList.end())
        vertex = 0;
    chargedCandidate = segments.ReconstructCharged(inputs, ChargedHypothesis::PION_PION, isMC, false,
                                                    TMatrixD());
    chargedElectron = segments.ReconstructCharged(inputs, ChargedHypothesis::PION_ELECTRON, isMC, false, TMatrixD());
    chargedMuon = segments.ReconstructCharged(inputs, ChargedHypothesis::PION_MUON, isMC, false, TMatrixD());
    chargedClosest = segments.ReconstructKClosest(inputs);
    electronBoostStage = segments.ChargedBoost(chargedElectron, electronBoost);
    muonBoostStage = segments.ChargedBoost(chargedMuon, muonBoost);
    if (base.ntcl >= 0 && static_cast<size_t>(base.ntcl) <= data.GetAssTr().size() &&
        static_cast<size_t>(base.ntcl) <= data.GetAssCl().size() &&
        static_cast<size_t>(base.ntcl) <= data.GetAssLenG().size())
    {
      std::vector<Int_t> associatedTracks(data.GetAssTr().begin(), data.GetAssTr().begin() + base.ntcl);
      std::vector<Int_t> associatedClusters(data.GetAssCl().begin(), data.GetAssCl().begin() + base.ntcl);
      std::vector<Double_t> lengths(data.GetAssLenG().begin(), data.GetAssLenG().begin() + base.ntcl);
      KLOE::ChargedVtxRec<> chargedRec(logger);
      ChargedCandidate *candidates[] = {&chargedCandidate, &chargedElectron, &chargedMuon};
      for (size_t i = 0; i < 3; ++i)
        if (candidates[i]->stage.status == StageStatus::PASSED)
          chargedRec.calculateTrackTOF(candidates[i]->indices, associatedTracks, associatedClusters, lengths,
                                       base.cluster[4], base.cluster[0], base.cluster[1], base.cluster[2],
                                       base.cluster[3], candidates[i]->tracks, trackClusters[i], trackTimes[i]);
    }
    else
    {
      auto error = ErrorHandling::ErrorCodes::RANGE;
      LOG_PHYSICS_ERROR(logger, error, base.mctruth, ErrorHandling::LogFiles::LogType::ERROR);
    }
    if (chargedCandidate.stage.status == StageStatus::PASSED)
    {
      chargedBoostStage = segments.ChargedBoost(chargedCandidate, chargedBoost);
      chargedIpStage = segments.ChargedIP(chargedBoostStage, chargedBoost, chargedIp);
      chargedQmissStage = segments.ChargedQmiss(chargedCandidate, chargedBoostStage, chargedBoost, chargedQmiss);
      if (active.modules.pmKinFit)
        chargedFit = segments.FitChargedPM(*pmFit, chargedCandidate);
    }
    if (checkPhase(1))
      goto eventRejected;
    neutral->reconstruct(inputs, chargedCandidate, chargedBoostStage, chargedBoost,
                         chargedIpStage, chargedIp, chargedFit, neutralPreselection, chargedClosest);
    if (!rejectedBy.empty())
      goto eventRejected;
    if (active.modules.kaonProperTimes)
    {
      auto lorentzKaon = neutral->triangle.kaon;
      if (neutral->triangle.stage.status == StageStatus::PASSED && chargedBoostStage.status == StageStatus::PASSED)
        for (size_t i = 0; i < 4; ++i)
          lorentzKaon[i] = base.bhabha_mom[i] - chargedBoost[i];
      const auto calculate = [&](const StageResult &chStage, const std::vector<Double_t> &ch,
                                 const StageResult &neStage, const std::vector<Double_t> &ne,
                                 const StageResult &ipStage, const std::vector<Double_t> &ip) {
        return calculateTimes(obj, chStage, ch, neStage, ne, ipStage, ip);
      };
      times["RecRec"] = calculate(chargedCandidate.stage, chargedCandidate.kaon, neutral->triangle.stage,
                                   neutral->triangle.kaon, chargedIpStage, chargedIp);
      times["BoostRec"] = calculate(chargedBoostStage, chargedBoost, neutral->triangle.stage,
                                     neutral->triangle.kaon, chargedIpStage, chargedIp);
      times["RecLor"] = calculate(chargedBoostStage, chargedCandidate.kaon, neutral->triangle.stage,
                                   lorentzKaon, chargedIpStage, chargedIp);
      times["BoostLor"] = calculate(chargedBoostStage, chargedBoost, neutral->triangle.stage,
                                     lorentzKaon, chargedIpStage, chargedIp);
      times["RecTriFit"] = calculate(chargedCandidate.stage, chargedCandidate.kaon, neutral->stages.fourGammaFit,
                                      base.KnetriKinFit, neutral->stages.fourGammaFit, base.ipTriKinFit);
      times["BoostTriFit"] = calculate(chargedBoostStage, chargedBoost, neutral->stages.fourGammaFit,
                                        base.KnetriKinFit, neutral->stages.fourGammaFit, base.ipTriKinFit);
      times["SignalFit"] = calculate(neutral->signalFit.stage, neutral->signalFit.chargedKaonBoost,
                                      neutral->signalFit.stage, neutral->signalFit.neutralKaon,
                                      neutral->signalFit.stage, neutral->signalFit.ip);
    }
    if (checkPhase(8))
      goto eventRejected;
    updateOutput();

    cutter->UpdateStats(base.mctruth);
    std::vector<size_t> cutPrefix;
    for (const auto index : cutter->GetVisibleCuts())
    {
      const auto &cut = cutter->GetCuts()[index];
      signalCutStatusVars["signalCut_" + cut.cutId + "Passed"] =
          cutter->PassCuts({index}) ? 1 : 0;
    }
    for (const auto index : cutter->GetVisibleCuts())
    {
      const auto &cut = cutter->GetCuts()[index];
      cutPrefix.push_back(index);
      if (!cutter->PassCuts(cutPrefix))
        break;
      count("signalCut/" + cut.cutId);
    }
    const bool cutsPassed = cutter->PassAllCuts();
    signalCutsStage = {cutsPassed ? StageStatus::PASSED : StageStatus::FAILED,
                       ErrorHandling::ErrorCodes::NO_ERROR};
    updateOutput();
    addStage(ints, "signalCuts", signalCutsStage);
    if (config.output.saveBeforeCuts)
      emit(ints, floats, intArrays, floatArrays, "BeforeCuts");
    if (!cutsPassed)
      continue;
    if (checkPhase(9))
      goto eventRejected;
    ++selected;
    count("selected");
    emit(ints, floats, intArrays, floatArrays, "");
    }
  eventRejected:
    if (!rejectedBy.empty())
    {
      count("requiredStatusFailed/" + rejectedBy);
      notReachedCutsBy = rejectedBy;
    }
    if (!notReachedCutsBy.empty())
      count("notReachedCuts/" + notReachedCutsBy);
  }

  writer.Close();
  if (read != data.GetEntries())
  {
    std::cerr << "ERROR: Input reading stopped after " << read << " of " << data.GetEntries() << " events."
              << std::endl;
    return 1;
  }
  std::cout << "SIGNAL_FULL: read=" << read << " preselection=" << preselected
            << " selected=" << selected << std::endl;
  cutter->CutSummary();
  return 0;
}
