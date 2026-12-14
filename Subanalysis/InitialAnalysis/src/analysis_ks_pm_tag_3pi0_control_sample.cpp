#include <iostream>
#include <fstream>
#include <cmath>

#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include <TChain.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TTreeReaderArray.h>
#include <TH1F.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <boost/progress.hpp>
#include <chrono>
#include <utility>

#include <event_data.h>
#include <GeneratedVariables.h>
#include <boost/optional.hpp>
#include <SplitFileWriter.h>
#include <charged_mom.h>
#include <StatisticalCutter.h>
#include <ConfigManager.h>
#include <NeutralReconstruction.h>
#include <FileManager.h>
#include <SelectionCodes.h>

#include <DataAccessWrapper.h>
#include "../inc/AnalysisSegments.h"

#include <trilaterationKinFit.h>
#include <signalKinFit.h>
#include <omegaKinFit.h>
#include <pmKinFit.h>
#include <neutralKinFit.h>
#include <threePi0KinFit.h>

#include "../inc/auxiliary_methods.h"

#include <AnalysisManager.h>

#include "../../Neutrec/inc/trilateration.hpp"

#include "../inc/initialanalysis.hpp"

int InitialAnalysis_ks_pm_tag_3pi0(TChain &chain, Controls::FileType &fileTypeOpt, ErrorHandling::ErrorLogs &logger, KLOE::pm00 &Obj, bool singleFile, Int_t jobNumber)
{
  ConfigManager &config = ConfigManager::getInstance();
  config.loadConfig();

  KLOE::AnalysisConfig &analysisConfig = KLOE::AnalysisConfig::getInstance();
  analysisConfig.Print();

  // --------------- DataAccessWrapper initialization ----------------
  const bool isMC = fileTypeOpt != Controls::FileType::DATA;
  const bool MonteCarloInitAnalysis = isMC &&
      analysisConfig.GetActiveHypothesisConfig().modules.classifyMCVariables;
  KLOE::DataAccessWrapper dataAccess(chain, logger, false, true, MonteCarloInitAnalysis);

  // Inicjalizacja wrapper'a
  if (!dataAccess.Initialize())
  {
    std::cerr << "ERROR: Failed to initialize DataAccessWrapper" << std::endl;
    return 1;
  }

  //////////////////////////////////////////////////////////////////////

  Int_t totEvents = 0;

  KLOE::BaseKinematics baseKin;

  // Set flag if MC variables should be classified - false for Data
  Int_t mctruthSignal = analysisConfig.GetActiveHypothesisConfig().signal;
  Bool_t SignalOnly = analysisConfig.GetActiveHypothesisConfig().modules.signalOnly;
  Bool_t smearing = analysisConfig.GetActiveHypothesisConfig().modules.momentumSmearing;
  Bool_t trilaterationKinFit = analysisConfig.GetActiveHypothesisConfig().modules.trilaterationKinFit;
  Bool_t signalKinFit = analysisConfig.GetActiveHypothesisConfig().modules.signalKinFit;
  Bool_t omegaKinFit = analysisConfig.GetActiveHypothesisConfig().modules.omegaKinFit;
  Bool_t pmKinFit = analysisConfig.GetActiveHypothesisConfig().modules.pmKinFit;
  Bool_t neuKinFit = analysisConfig.GetActiveHypothesisConfig().modules.neuKinFit;
  Bool_t threePi0KinFit = analysisConfig.GetActiveHypothesisConfig().modules.threePi0KinFit;
  Bool_t triangleReconstruction = analysisConfig.GetActiveHypothesisConfig().modules.triangleReconstruction;
  Bool_t photonPairing = analysisConfig.GetActiveHypothesisConfig().modules.photonPairing;
  Bool_t kaonProperTimes = analysisConfig.GetActiveHypothesisConfig().modules.kaonProperTimes;

  KLOE::SelectionCode selectionCode = analysisConfig.GetActiveHypothesisConfig().cuts.cutSet;
  if (smearing)
  {
    std::cerr << "ERROR: Momentum smearing is not implemented for the KS candidate in TAG_3PI0." << std::endl;
    return 1;
  }
  std::vector<Double_t> threePi0NeutralVertexErrors;
  if (threePi0KinFit)
  {
    const auto &fitConfig = Utils::properties["variables"]["KinFit"]["ThreePi0"];
    if (!fitConfig.contains("neutralVertexErrors") || !fitConfig["neutralVertexErrors"].is_array() ||
        fitConfig["neutralVertexErrors"].size() != 3)
    {
      std::cerr << "ERROR: ThreePi0 fit requires three explicitly configured neutralVertexErrors." << std::endl;
      return 1;
    }
    for (const auto &value : fitConfig["neutralVertexErrors"])
    {
      if (!value.is_number() || !std::isfinite(value.get<Double_t>()) || value.get<Double_t>() <= 0.)
      {
        std::cerr << "ERROR: ThreePi0 neutralVertexErrors must be finite and positive." << std::endl;
        return 1;
      }
      threePi0NeutralVertexErrors.push_back(value.get<Double_t>());
    }
  }

  // Set flag for covariance matrix type
  std::string covMatrixType = config.getProperty<std::string>("flags.covMatrixType");
  // --------------------------------------------------------------------------------

  // Which analysis to follow
  KLOE::HypothesisCode hypoCode = analysisConfig.activeHypothesis;
  std::string hypoCodeStr = Obj.HypothesisCodeToString(hypoCode);

  if (hypoCode == KLOE::HypothesisCode::INVALID_VALUE)
    return 1;

  Int_t nPhotons = 0, nPions = 0;
  Double_t minClusterEnergy = 0;

  if (hypoCode == KLOE::HypothesisCode::TAG_3PI0)
  {
    minClusterEnergy = 20.0;
    nPhotons = 6;
    nPions = 2;
  }
  else
  {
    std::cerr << "ERROR: Unsupported hypothesis code for this analysis." << std::endl;
    return 1;
  }

  std::ifstream file(Paths::cutlimitsName);
  json j = json::parse(file);

  // Initialize the statistical cutter with the cut limits, MC truth signal, selection code, and logger
  StatisticalCutter cutter(Paths::cutlimitsName, mctruthSignal, selectionCode, logger);

  std::ifstream rootFiles(Paths::rootfilesName);
  json filePaths = json::parse(rootFiles);

  std::vector<std::string> baseFilenames = {filePaths["Data"]["filenameBase"],
                                            filePaths["MC"]["filenameBase"][0],
                                            filePaths["MC"]["filenameBase"][1],
                                            filePaths["MC"]["filenameBase"][2]},
                           baseFilenamesTot = {"",
                                               "",
                                               "",
                                               ""};

  std::string smearingName = "NoSmearing";
  std::string selectionCodeStr = Obj.SelectionCodeToString(selectionCode);

  if (analysisConfig.GetActiveHypothesisConfig().modules.momentumSmearing)
  {
    smearingName = covMatrixType;
  }

  // Append hypothesis, smearing, and channel information to base filenames
  for (Int_t i = 0; i < baseFilenames.size(); i++)
  {
    baseFilenamesTot[i] = baseFilenames[i] + "_" + hypoCodeStr + "_" + smearingName + "_" + KLOE::channName.at(int(mctruthSignal)) + "_" + selectionCodeStr;
  }

  // Helper function to convert FileType to string
  auto fileTypeToString = [](Controls::FileType fileType) -> std::string
  {
    switch (fileType)
    {
    case Controls::FileType::DATA:
      return "DATA";
    case Controls::FileType::ALL_PHYS:
      return "ALL_PHYS";
    case Controls::FileType::ALL_PHYS2:
      return "ALL_PHYS2";
    case Controls::FileType::ALL_PHYS3:
      return "ALL_PHYS3";
    default:
      return "UNKNOWN";
    }
  };

  std::string fileTypeStr = fileTypeToString(fileTypeOpt);

  std::string
      dirname = Paths::customRootResultsPath,
      resultDirName = "",
      log_file_writer_lumi = "";

  if (!singleFile)
  {
    resultDirName = Obj.CreateDatedFolder(dirname) + "/" + fileTypeStr + "_" + hypoCodeStr + "_" + smearingName;
  }
  else
  {
    resultDirName = dirname + "/" + fileTypeStr + "_" + hypoCodeStr + "_" + smearingName;
  }

  log_file_writer_lumi = "file_lumi_" + fileTypeStr + "_" + hypoCodeStr + "_" + smearingName + "_" + KLOE::channName.at(int(mctruthSignal)) + "_" + selectionCodeStr + ".log";

  Int_t mctruth = 0;
  UInt_t mctruth_num[10] = {};

  // Progress bar
  boost::progress_display show_progress(dataAccess.GetEntries());
  // ---------------------------------------------------

  ErrorHandling::ErrorCodes errorCode = ErrorHandling::ErrorCodes::NO_ERROR;

  // Initialization of Neutral part of decay reconstruction class
  KLOE::NeutralReconstruction neutRec(logger);
  neutRec.SetNumberOfPhotons(6);
  // -----------------------------------------------------

  Double_t TrcSum = 0.;
  std::vector<KLOE::neutralParticle> pionsOmega(nPions);
  KLOE::neutralParticle omega;

  // Cuts application
  if (selectionCode == KLOE::SelectionCode::THREE_PI0_CONTROL_SAMPLE_TAG)
  {
    std::cout << "Registering neuClusterSize variable getter." << std::endl;
    cutter.RegisterVariableGetter("neuClusterSize", [&]()
                                  { return baseKin.neutralCluList.size(); });
    std::cout << "Registered neuClusterSize variable getter." << std::endl;
    ///////////////////////////////////////////////////////////////////
    cutter.RegisterVariableGetter("bestErrorSixGamma", [&]()
                                  { return baseKin.bestError; });
    ///////////////////////////////////////////////////////////////////
    cutter.RegisterVariableGetter("InvMassKne", [&]()
                                  { return baseKin.KnerecSix[5]; });
    cutter.RegisterCentralValueGetter("InvMassKne", [&]()
                                      { return PhysicsConstants::mK0 - 17.2374; });
  }
  else if (selectionCode == KLOE::SelectionCode::THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION)
  {
    // Tag selection for 3pi0
    cutter.RegisterVariableGetter("bestErrorSixGamma", [&]()
                                  { return baseKin.bestError; });
    ///////////////////////////////////////////////////////////////////
    cutter.RegisterVariableGetter("InvMassKne", [&]()
                                  { return baseKin.KnerecSix[5]; });
    cutter.RegisterCentralValueGetter("InvMassKne", [&]()
                                      { return PhysicsConstants::mK0 - 17.2374; });

    // Signal selection for charged part
    cutter.RegisterVariableGetter("InvMassKch", [&]()
                                  { return baseKin.Kchrecnew[5]; });
    cutter.RegisterCentralValueGetter("InvMassKch", [&]()
                                      { return PhysicsConstants::mK0;});
  }
  else
  {
    std::cerr << "ERROR: Unknown selection code. Aborting analysis." << std::endl;
    return 1;
  }

  if (!cutter.ValidateConfiguration())
  {
    std::cerr << "ERROR: StatisticalCutter configuration validation failed. Aborting analysis." << std::endl;
    return 1;
  }

  std::vector<size_t> tagCutIndices;
  const bool controlTagSelection = selectionCode == KLOE::SelectionCode::THREE_PI0_CONTROL_SAMPLE_TAG;
  bool hasChargedMassCut = false;
  for (size_t i = 0; i < cutter.GetCuts().size(); ++i)
  {
    const auto &cut = cutter.GetCuts()[i];
    if (cut.cutId == "bestErrorSixGamma" || cut.cutId == "InvMassKne" ||
        (controlTagSelection && cut.cutId == "neuClusterSize"))
      tagCutIndices.push_back(i);
    if (cut.cutId == "InvMassKch")
      hasChargedMassCut = true;
  }
  const size_t expectedTagCutCount = controlTagSelection ? 3 : 2;
  if (tagCutIndices.size() != expectedTagCutCount ||
      (selectionCode == KLOE::SelectionCode::THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION && !hasChargedMassCut))
  {
    std::cerr << "ERROR: Required 3pi0 tag cuts are missing in " << Paths::cutlimitsName << std::endl;
    return 1;
  }

  std::map<std::string, Short_t>
      N_free,
      N_const,
      M,
      loopcount;

  std::map<std::string, Double_t>
      chiSqrStep;

  std::vector<std::string> kinFitMethods = {"Trilateration", "Signal", "Omega", "PM", "NEU", "ThreePi0"};

  for (const auto &method : kinFitMethods)
  {
    loopcount[method] = (Short_t)Utils::properties["variables"]["KinFit"][method]["loopCount"];
    N_free[method] = (Short_t)Utils::properties["variables"]["KinFit"][method]["freeVars"];
    N_const[method] = (Short_t)Utils::properties["variables"]["KinFit"][method]["fixedVars"];
    M[method] = (Short_t)Utils::properties["variables"]["KinFit"][method]["numOfConstraints"];
    chiSqrStep[method] = (Double_t)Utils::properties["variables"]["KinFit"][method]["chiSqrStep"];
  }

  const Short_t
      jmin = (Short_t)Utils::properties["variables"]["KinFit"]["Trilateration"]["bunchMin"],
      jmax = (Short_t)Utils::properties["variables"]["KinFit"]["Trilateration"]["bunchMax"];

  KLOE::TrilaterationReconstructionKinFit trilatKinFitObj(N_free["Trilateration"], N_const["Trilateration"], M["Trilateration"], loopcount["Trilateration"], chiSqrStep["Trilateration"], jmin, jmax, logger);
  KLOE::SignalKinFit signalKinFitObj(N_free["Signal"], N_const["Signal"], M["Signal"], loopcount["Signal"], chiSqrStep["Signal"], logger);
  KLOE::OmegaKinFit omegaKinFitObj(N_free["Omega"], N_const["Omega"], M["Omega"], loopcount["Omega"], chiSqrStep["Omega"], logger);
  KLOE::PMKinFit pmKinFitObj(N_free["PM"], N_const["PM"], M["PM"], loopcount["PM"], chiSqrStep["PM"], logger);
  KLOE::NeutralKinFit neutralKinFitObj(N_free["NEU"], N_const["NEU"], M["NEU"], loopcount["NEU"], chiSqrStep["NEU"], logger);
  KLOE::ThreePi0KinFit threePi0KinFitObj(N_free["ThreePi0"], N_const["ThreePi0"], M["ThreePi0"], loopcount["ThreePi0"], chiSqrStep["ThreePi0"], logger);

  SplitFileWriter writer(baseFilenamesTot[int(fileTypeOpt)], 1.5 * 1024 * 1024 * 1024 * 0.01, false, resultDirName, log_file_writer_lumi, fileTypeOpt, singleFile, jobNumber);
  KLOE::FileManager fileManager(logger);
  const std::string inputLumiLog = resultDirName + "/input_luminosity_" + fileTypeStr + "_" + hypoCodeStr + "_" + smearingName + "_" + KLOE::channName.at(int(mctruthSignal)).Data() + "_" + selectionCodeStr + ".log";
  fileManager.LogChainLuminosity(chain, logger, inputLumiLog);
  const double luminosityPerEvent = 0.000908;
  std::string currentInputFile;
  Long64_t currentFileEvents = 0;

  // Kaon times to calculate

  KLOE::KaonProperTimes
      kaonTimesMC,
      kaonTimesKSKLMC,
      kaonTimesRecTriKinFit,
      kaonTimesBoostTriKinFit,
      kaonTimesTriangleRecRec,
      kaonTimesTriangleBoostRec,
      kaonTimesTriangleRecLor,
      kaonTimesTriangleBoostLor,
      kaonTimesTriangleSixRecRec,
      kaonTimesTriangleSixBoostRec,
      kaonTimesSignalKinFit,
      kaonTimesThreePi0KinFit,
      kaonTimesFourPiRecRec,
      kaonTimesFourPiBoostRec,
      kaonTimesFourPiRecBoost,
      kaonTimesFourPiBoostBoost,
      kaonTimesFourPiFitBoost,
      kaonTimesFourPiBoostFit,
      kaonTimesFourPiFitFit;

  TMatrixD noSmearingCovariance(6, 6);
  noSmearingCovariance.UnitMatrix();

  // Auxiliary reconstruction of Kneutral with 6 gammas (for studies)
  KLOE::kaonNeutral KnerecSix, KnerecSixFourTaken;
  std::vector<KLOE::neutralParticle> photonFourMomSix(6), photonFourMomSixFourTaken(6);

  // AnalysisSegments initialization
  AnalysisSegments analysisSegments(dataAccess, baseKin, Obj, logger);
  Long64_t readEvents = 0, neutralPreselected = 0, neutralReconstructed = 0, neutralTagPassed = 0;

  int checkedTreeNumber = -1;
  while (dataAccess.Next())
  {
    if (chain.GetTreeNumber() != checkedTreeNumber)
    {
      checkedTreeNumber = chain.GetTreeNumber();
      if (!chain.GetTree() || !chain.GetTree()->GetBranch("QuaLv"))
      {
        std::cerr << "ERROR: Missing required QuaLv branch in "
                  << (chain.GetFile() ? chain.GetFile()->GetName() : "<unknown file>") << std::endl;
        return 1;
      }
    }
    // Here you would process each entry in the tree.
    // For example, you can read values from the tree and perform calculations.
    // This is a placeholder for your actual analysis logic.
    NeutralStageResults neutralStages;
    StageResult chargedInputsStage, chargedBoostStage, chargedIPStage, chargedQmissStage;
    ChargedInputs chargedInputs;
    ChargedCandidate chargedCandidate;
    ChargedCandidate chargedClosest;
    TriangleResult triangle, triangleAll;
    TriangleSixResult triangleSix;
    TriangleResult pmTriangle;
    StageResult omegaFitStage, pmFitStage, neutralFitStage;
    SignalFitResult signalFitResult;
    ThreePi0FitResult threePi0FitResult;
    struct Pairings { PhotonPairingResult pi0, omega; };
    Pairings sixPairing, sixFourTakenPairing, triFitPairing, trianglePairing,
             triangleAllPairing, triangleSixPairing, omegaFitPairing, pmFitPairing, neutralFitPairing,
         signalFitPairing, threePi0FitPairing;
    ErrorHandling::ErrorCodes generatedError = ErrorHandling::ErrorCodes::NO_ERROR;
    RegenerationTruth regeneration;
    Int_t mctruthForCutStats = 0;
    ++readEvents;
    errorCode = ErrorHandling::ErrorCodes::NO_ERROR;
    Bool_t noError = true;
    Bool_t passed = false, badMcTruth = false;
    KnerecSix.total = std::vector<Double_t>(10, 0.);
    KnerecSixFourTaken.total = std::vector<Double_t>(10, 0.);
    photonFourMomSix = std::vector<KLOE::neutralParticle>(6, KLOE::neutralParticle());
    photonFourMomSixFourTaken = std::vector<KLOE::neutralParticle>(6, KLOE::neutralParticle());
    for (auto *times : {&kaonTimesMC, &kaonTimesKSKLMC, &kaonTimesRecTriKinFit,
                        &kaonTimesBoostTriKinFit, &kaonTimesTriangleRecRec,
                        &kaonTimesTriangleBoostRec, &kaonTimesTriangleRecLor,
                        &kaonTimesTriangleBoostLor, &kaonTimesTriangleSixRecRec,
                        &kaonTimesTriangleSixBoostRec, &kaonTimesSignalKinFit,
                        &kaonTimesThreePi0KinFit, &kaonTimesFourPiRecRec,
                        &kaonTimesFourPiBoostRec, &kaonTimesFourPiRecBoost,
                        &kaonTimesFourPiBoostBoost, &kaonTimesFourPiFitBoost,
                        &kaonTimesFourPiBoostFit, &kaonTimesFourPiFitFit})
      *times = KLOE::KaonProperTimes();
    baseKin.resize();
    baseKin.trk1MC.assign(4, 0.);
    baseKin.trk2MC.assign(4, 0.);
    baseKin.vtakenKS.assign(3, -1);
    baseKin.Kchboostnew.assign(10, 0.);
    baseKin.ipnew.assign(3, 0.);
    kaonTimesMC = KLOE::KaonProperTimes();

    baseKin.ParamSignalFit.resize(N_free["Signal"] + N_const["Signal"]);
    baseKin.ErrorsSignalFit.resize(N_free["Signal"] + N_const["Signal"]);

    baseKin.ParamOmegaFit.resize(N_free["Omega"] + N_const["Omega"]);
    baseKin.ErrorsOmegaFit.resize(N_free["Omega"] + N_const["Omega"]);

    for (Int_t i = 0; i < 4; i++)
      baseKin.photonFit[i].resize(8);

    baseKin.ipFit.resize(3);
    baseKin.KchrecFit.resize(10);
    baseKin.KchboostFit.resize(10);
    baseKin.KnerecFit.resize(10);
    baseKin.KnereclorFit.resize(10);
    for (Int_t i = 0; i < 2; i++)
      baseKin.trkFit[i].resize(4);

    baseKin.CurvMC.clear();
    baseKin.PhivMC.clear();
    baseKin.CotvMC.clear();

    TFile *currentFile = chain.GetFile();
    if (currentFile)
    {
      std::string newInputFile = currentFile->GetName();
      if (newInputFile != currentInputFile)
      {
        currentInputFile = newInputFile;
        currentFileEvents = chain.GetTree() ? chain.GetTree()->GetEntries() : -1;
        writer.SetCurrentInputFile(currentInputFile, currentFileEvents, luminosityPerEvent);
      }
    }
    writer.PrepareEvent();

    const auto copyArray = [](const auto &source, auto &destination)
    {
      destination.assign(source.begin(), source.end());
    };

    copyArray(dataAccess.GetPxtv(), baseKin.pxtv);
    copyArray(dataAccess.GetPytv(), baseKin.pytv);
    copyArray(dataAccess.GetPztv(), baseKin.pztv);
    copyArray(dataAccess.GetVtxCov1(), baseKin.vtxcov[0]);
    copyArray(dataAccess.GetVtxCov2(), baseKin.vtxcov[1]);
    copyArray(dataAccess.GetVtxCov3(), baseKin.vtxcov[2]);
    copyArray(dataAccess.GetVtxCov4(), baseKin.vtxcov[3]);
    copyArray(dataAccess.GetVtxCov5(), baseKin.vtxcov[4]);
    copyArray(dataAccess.GetVtxCov6(), baseKin.vtxcov[5]);

    baseKin.nclu = dataAccess.GetNClu();
    baseKin.ntcl = dataAccess.GetNTCl();

    if (MonteCarloInitAnalysis)
    {
      baseKin.ntmc = dataAccess.GetNTMC();
      baseKin.nvtxmc = dataAccess.GetNVtxMC();
      copyArray(dataAccess.GetPidMC(), baseKin.pidmc);
      copyArray(dataAccess.GetVtxMC(), baseKin.vtxmc);
      copyArray(dataAccess.GetMother(), baseKin.mother);
      copyArray(dataAccess.GetXvMC(), baseKin.xvmc);
      copyArray(dataAccess.GetYvMC(), baseKin.yvmc);
      copyArray(dataAccess.GetZvMC(), baseKin.zvmc);
      copyArray(dataAccess.GetPxMC(), baseKin.pxmc);
      copyArray(dataAccess.GetPyMC(), baseKin.pymc);
      copyArray(dataAccess.GetPzMC(), baseKin.pzmc);
    }
    else
    {
      baseKin.ntmc = 0;
      baseKin.nvtxmc = 0;
    }

    copyArray(dataAccess.GetAssTr(), baseKin.Asstr);
    copyArray(dataAccess.GetAssCl(), baseKin.Asscl);
    copyArray(dataAccess.GetAssLenG(), baseKin.Assleng);

    baseKin.bhabha_vtx = {dataAccess.GetBx(), dataAccess.GetBy(), dataAccess.GetBz()};
    baseKin.bhabha_mom = {dataAccess.GetBpx(), dataAccess.GetBpy(),
                          dataAccess.GetBpz(), dataAccess.GetBRoots()};
    baseKin.bhabha_mom_err = {dataAccess.GetBpxErr(), dataAccess.GetBpyErr(),
                              dataAccess.GetBpzErr(), dataAccess.GetBRootsErr()};

    copyArray(dataAccess.GetXCl(), baseKin.cluster[0]);
    copyArray(dataAccess.GetYCl(), baseKin.cluster[1]);
    copyArray(dataAccess.GetZCl(), baseKin.cluster[2]);
    copyArray(dataAccess.GetTCl(), baseKin.cluster[3]);
    copyArray(dataAccess.GetEneCl(), baseKin.cluster[4]);

    if (MonteCarloInitAnalysis)
    {
      // Set the MC flag to indicate this is a Monte Carlo event
      baseKin.mcflag = 1;
      analysisSegments.MCTruthClassification();
      MctruthCounter(baseKin.mctruth, mctruth_num);
      generatedError = analysisSegments.GeneratedVariablesFetch(kaonTimesMC, nPhotons, regeneration);
      if (!kaonProperTimes)
        kaonTimesMC = KLOE::KaonProperTimes();
      KLOE::channEventCount[baseKin.mctruth]++;
    }
    else
    {
      baseKin.mcflag = 0;
      baseKin.mctruth = 0;
      kaonTimesMC = KLOE::KaonProperTimes();
    }

    mctruth = baseKin.mctruth;
    mctruthForCutStats = mctruth;
    const std::map<std::string, Int_t> truthFlags = {
      {"semileptonicFlag", baseKin.semileptonic_flag}, {"otherFlag", baseKin.other_flag},
      {"isrFlag", baseKin.isr_flag}, {"hasPM", baseKin.has_pm},
      {"has_ks_00", baseKin.has_ks_00}, {"has_kl_00", baseKin.has_kl_00},
      {"has000", baseKin.has_000}, {"hasSemileptonic", baseKin.has_semileptonic},
      {"hasPM0", baseKin.has_pm0},
      {"hasKsPM", baseKin.has_ks_pm}, {"hasKlPM", baseKin.has_kl_pm}};
    const auto countStage = [&](const std::string &stage)
    {
      writer.CountStage(stage, isMC, mctruthForCutStats, truthFlags, isMC);
    };
    std::map<std::string, Int_t> snapshotInts = truthFlags;
    snapshotInts.insert({{"nrun", dataAccess.GetNRun()}, {"nev", dataAccess.GetNEv()},
               {"mcflag", isMC ? 1 : 0}, {"mctruth", mctruth},
               {"generatedErrorCode", static_cast<Int_t>(generatedError)},
               {"nclu", baseKin.nclu}, {"ntcl", baseKin.ntcl},
               {"ntmc", baseKin.ntmc}, {"nvtxmc", baseKin.nvtxmc}});
    std::map<std::string, Double_t> snapshotFloats = {
      {"KaonChTimeLABMC", kaonTimesMC.kaon1TimeLAB}, {"KaonChTimeCMMC", kaonTimesMC.kaon1TimeCM},
      {"KaonNeTimeLABMC", kaonTimesMC.kaon2TimeLAB}, {"KaonNeTimeCMMC", kaonTimesMC.kaon2TimeCM}};
    const std::map<std::string, std::vector<Int_t>> snapshotIntArrays = {
      {"pidmc", baseKin.pidmc}, {"vtxmc", baseKin.vtxmc}, {"mother", baseKin.mother},
      {"kine", isMC ? dataAccess.GetKine() : std::vector<Int_t>{}},
      {"kinmom", isMC ? dataAccess.GetKinMom() : std::vector<Int_t>{}},
      {"Asscl", baseKin.Asscl}, {"Asstr", baseKin.Asstr}};
    std::map<std::string, std::vector<Double_t>> snapshotFloatArrays = {
      {"ipmc", baseKin.ipmc}, {"Kchmc", baseKin.Kchmc}, {"Knemc", baseKin.Knemc},
      {"trk1MC", baseKin.trk1MC}, {"trk2MC", baseKin.trk2MC},
      {"trk1KSmc", baseKin.trkKSmc[0]}, {"trk2KSmc", baseKin.trkKSmc[1]},
      {"trk1KLmc", baseKin.trkKLmc[0]}, {"trk2KLmc", baseKin.trkKLmc[1]},
      {"CurvMC", baseKin.CurvMC}, {"PhivMC", baseKin.PhivMC}, {"CotvMC", baseKin.CotvMC},
      {"xvmc", baseKin.xvmc}, {"yvmc", baseKin.yvmc}, {"zvmc", baseKin.zvmc},
      {"pxmc", baseKin.pxmc}, {"pymc", baseKin.pymc}, {"pzmc", baseKin.pzmc},
      {"Xcl", baseKin.cluster[0]}, {"Ycl", baseKin.cluster[1]}, {"Zcl", baseKin.cluster[2]},
      {"Tcl", baseKin.cluster[3]}, {"Enecl", baseKin.cluster[4]}};
    regeneration.AddTo(snapshotInts, snapshotFloats, snapshotFloatArrays, kaonProperTimes);
    if (analysisConfig.output.saveBeforePreselection)
      writer.FillSnapshot("BeforePreselection", snapshotInts, snapshotFloats, snapshotIntArrays, snapshotFloatArrays);
    countStage("input");
    if (generatedError != ErrorHandling::ErrorCodes::NO_ERROR)
    {
      LOG_PHYSICS_ERROR(logger, generatedError, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
    }

    // If only signal MC is to be analyzed, skip bad mctruth events
    badMcTruth = (mctruth != mctruthSignal);
    if (SignalOnly && badMcTruth)
    {
      noError = false;
      passed = false;
      ++show_progress;
      continue;
    }
    countStage("afterSignalOnly");
    // --------------------------------------------------------------------------------

    // Preselection: check for neutral clusters with required properties
    neutralStages.preselection = analysisSegments.NeutralPartPreselectionChecks(nPhotons, minClusterEnergy);
    if (neutralStages.preselection.status != StageStatus::PASSED)
    {
      errorCode = neutralStages.preselection.error;
      LOG_PHYSICS_ERROR(logger, errorCode, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
      ++show_progress;
      continue;
    }
    ++neutralPreselected;
    countStage("neutralPreselection");

    neutralStages.sixGamma = analysisSegments.ReconstructSixGamma(neutRec, KnerecSix, photonFourMomSix);
    if (neutralStages.sixGamma.status != StageStatus::PASSED)
    {
      errorCode = neutralStages.sixGamma.error;
      LOG_PHYSICS_ERROR(logger, errorCode, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
      ++show_progress;
      continue;
    }
    ++neutralReconstructed;
    countStage("sixGammaReconstruction");
    baseKin.KnerecSix = KnerecSix.total;

    const bool tagCutsPassed = cutter.PassCuts(tagCutIndices);
    if (tagCutsPassed)
    {
      ++neutralTagPassed;
      countStage("neutralTagCuts");
    }

    // The charged side is independent of the neutral-tag decision.
    chargedInputsStage = analysisSegments.PrepareChargedInputs(chargedInputs);
    if (chargedInputsStage.status == StageStatus::PASSED)
    {
      // Check if there is at least one vertex with two attached oppositely charged tracks
      baseKin.chargedVtxList = AuxiliaryMethods::CheckVtxWithTwoTracks(
          chargedInputs.iv, chargedInputs.curvature, dataAccess.GetQualv());

        chargedCandidate = analysisSegments.ReconstructCharged(
          chargedInputs, ChargedHypothesis::PION_PION, isMC, false, noSmearingCovariance);
      if (omegaKinFit)
      {
        chargedClosest = analysisSegments.ReconstructKClosest(chargedInputs);
        if (chargedClosest.stage.status == StageStatus::PASSED)
        {
          baseKin.KchrecClosest = chargedClosest.kaon;
          baseKin.trkClosest[0] = chargedClosest.tracks[0];
          baseKin.trkClosest[1] = chargedClosest.tracks[1];
          baseKin.vtakenClosest = chargedClosest.indices;
        }
      }
      if (chargedCandidate.stage.status == StageStatus::PASSED)
      {
        baseKin.Kchrecnew = chargedCandidate.kaon;
        baseKin.trknew[0] = chargedCandidate.tracks[0];
        baseKin.trknew[1] = chargedCandidate.tracks[1];
        baseKin.vtaken = chargedCandidate.indices;
        std::vector<Double_t> boosted, ip;
        Double_t qmiss = 0.;
        chargedBoostStage = analysisSegments.ChargedBoost(chargedCandidate, boosted);
        if (chargedBoostStage.status == StageStatus::PASSED)
          baseKin.Kchboostnew = boosted;
        chargedIPStage = analysisSegments.ChargedIP(chargedBoostStage, boosted, ip);
        if (chargedIPStage.status == StageStatus::PASSED)
          baseKin.ipnew = ip;
        chargedQmissStage = analysisSegments.ChargedQmiss(chargedCandidate, chargedBoostStage, boosted, qmiss);
        if (chargedQmissStage.status == StageStatus::PASSED)
          baseKin.Qmiss = qmiss;
      }
    }

    const bool needsChargedCandidate = selectionCode == KLOE::SelectionCode::THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION;
    if (chargedCandidate.stage.status == StageStatus::PASSED)
      countStage("chargedCandidateReconstruction");
    if (needsChargedCandidate && chargedCandidate.stage.status != StageStatus::PASSED)
    {
      ++show_progress;
      continue;
    }
    countStage("beforeCuts");
    auto cutFloats = snapshotFloats;
    cutFloats["bestErrorSixGamma"] = baseKin.bestError;
    cutFloats["InvMassKne"] = baseKin.KnerecSix[5];
    cutFloats["InvMassKch"] = chargedCandidate.stage.status == StageStatus::PASSED ? baseKin.Kchrecnew[5] : std::numeric_limits<Double_t>::quiet_NaN();
    auto cutInts = snapshotInts;
    cutInts["neuClusterSize"] = static_cast<Int_t>(baseKin.neutralCluList.size());
    cutInts["chargedCandidateStatus"] = static_cast<Int_t>(chargedCandidate.stage.status);
    cutInts["tagCutsPassed"] = tagCutsPassed ? 1 : 0;
    if (analysisConfig.output.saveBeforeCuts)
      writer.FillSnapshot("BeforeCuts", cutInts, cutFloats, snapshotIntArrays, snapshotFloatArrays);
    cutter.UpdateStats(mctruthForCutStats);
    std::vector<size_t> cutPrefix;
    for (const auto index : cutter.GetVisibleCuts())
    {
      cutPrefix.push_back(index);
      if (!cutter.PassCuts(cutPrefix))
        break;
      countStage("cut/" + cutter.GetCuts()[index].cutId);
    }
    if (!tagCutsPassed || !cutter.PassAllCuts())
    {
      ++show_progress;
      continue;
    }
    countStage("selected");
    countStage(selectionCode == KLOE::SelectionCode::THREE_PI0_CONTROL_SAMPLE_TAG
             ? "selected/tag" : "selected/signal");

    if (trilaterationKinFit || threePi0KinFit || omegaKinFit || pmKinFit || neuKinFit)
    {
      neutralStages.fourGammaFit = analysisSegments.ReconstructFourGamma(trilatKinFitObj);
      if (neutralStages.fourGammaFit.status != StageStatus::PASSED)
        LOG_PHYSICS_ERROR(logger, neutralStages.fourGammaFit.error, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
      neutralStages.sixGammaWithFourTaken = analysisSegments.ReconstructSixGammaWithFourTaken(
          neutRec, neutralStages.fourGammaFit, KnerecSixFourTaken, photonFourMomSixFourTaken);
      if (neutralStages.sixGammaWithFourTaken.status == StageStatus::ERROR)
        LOG_PHYSICS_ERROR(logger, neutralStages.sixGammaWithFourTaken.error, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
    }
    // -----------------------------------------------------------------------------------

    const auto pairPhotons = [&](Pairings &result, const StageResult &stage,
                                 const std::vector<std::vector<Double_t>> &momenta, bool withOmega)
    {
      if (!photonPairing)
        return;
      result.pi0 = analysisSegments.PairPhotonsToPi0(stage, momenta);
      if (withOmega)
        result.omega = analysisSegments.PairPhotonsToOmega(
            stage, momenta, chargedCandidate.stage, {chargedCandidate.tracks[0], chargedCandidate.tracks[1]});
    };

    std::vector<std::vector<Double_t>> sixMomenta;
    for (const auto &photon : photonFourMomSix)
      sixMomenta.push_back(photon.fourMom);
    pairPhotons(sixPairing, neutralStages.sixGamma, sixMomenta, false);

    std::vector<std::vector<Double_t>> sixFourTakenMomenta;
    for (const auto &photon : photonFourMomSixFourTaken)
      sixFourTakenMomenta.push_back(photon.fourMom);
    pairPhotons(sixFourTakenPairing, neutralStages.sixGammaWithFourTaken, sixFourTakenMomenta, false);

    const std::vector<std::vector<Double_t>> triFitMomenta = {
        baseKin.gammaMomTriKinFit1, baseKin.gammaMomTriKinFit2,
        baseKin.gammaMomTriKinFit3, baseKin.gammaMomTriKinFit4};
    pairPhotons(triFitPairing, neutralStages.fourGammaFit, triFitMomenta, true);

    if (triangleReconstruction || signalKinFit || omegaKinFit || pmKinFit || neuKinFit)
      triangle = analysisSegments.ReconstructTriangle(neutralStages.fourGammaFit, chargedBoostStage,
                                                       baseKin.Kchboostnew, chargedIPStage, baseKin.ipnew);
    if (triangleReconstruction)
      triangleAll = analysisSegments.ReconstructTriangleAllClusters(neutralStages.preselection, chargedBoostStage,
                                                                    baseKin.Kchboostnew, chargedIPStage, baseKin.ipnew);
    if (triangleReconstruction || threePi0KinFit || kaonProperTimes)
      triangleSix = analysisSegments.ReconstructTriangleSix(neutralStages.sixGamma, chargedBoostStage,
                                                             baseKin.Kchboostnew, chargedIPStage, baseKin.ipnew);
    pairPhotons(trianglePairing, triangle.stage,
                {triangle.photons[0], triangle.photons[1], triangle.photons[2], triangle.photons[3]}, true);
    pairPhotons(triangleAllPairing, triangleAll.stage,
                {triangleAll.photons[0], triangleAll.photons[1], triangleAll.photons[2], triangleAll.photons[3]}, true);
    pairPhotons(triangleSixPairing, triangleSix.stage,
          {triangleSix.photons[0], triangleSix.photons[1], triangleSix.photons[2],
           triangleSix.photons[3], triangleSix.photons[4], triangleSix.photons[5]}, false);

    CombinedFitUncertainties uncertainties;
    uncertainties.tracks[0] = uncertainties.tracks[1] = {1.5 * 1.5 / 2., 1.5 * 1.5 / 2., 1.8 * 1.8 / 2.};
    uncertainties.neutralVertex = {0.523, 0.520, 1.334};
    uncertainties.bhabhaVertex = {std::hypot(dataAccess.GetBxErr(), dataAccess.GetBlumx()),
                                  dataAccess.GetByErr(),
                                  std::hypot(dataAccess.GetBzErr(), dataAccess.GetBlumz())};
    if (chargedCandidate.stage.status == StageStatus::PASSED)
    {
      const auto vertex = static_cast<std::size_t>(chargedCandidate.indices[0]);
      for (const auto component : {0, 3, 5})
      {
        if (vertex >= baseKin.vtxcov[component].size() ||
            !std::isfinite(baseKin.vtxcov[component][vertex]) || baseKin.vtxcov[component][vertex] <= 0.)
        {
          uncertainties.chargedVertex.clear();
          break;
        }
        uncertainties.chargedVertex.push_back(std::sqrt(baseKin.vtxcov[component][vertex]));
      }
    }

    if (omegaKinFit)
    {
      if (chargedCandidate.stage.status != StageStatus::PASSED || triangle.stage.status != StageStatus::PASSED ||
          chargedClosest.stage.status != StageStatus::PASSED ||
          chargedClosest.tracks[0].size() < 3 || chargedClosest.tracks[1].size() < 3 ||
          chargedClosest.indices.empty() || chargedClosest.indices[0] < 0 ||
          chargedCandidate.kaon.size() < 9 || uncertainties.chargedVertex.size() != 3 ||
          triangle.indices.size() != 4)
      {
        omegaFitStage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
      }
      else
      {
        std::vector<Double_t> trackParameters[2] = {
          {chargedClosest.tracks[0][0], chargedClosest.tracks[0][1], chargedClosest.tracks[0][2]},
          {chargedClosest.tracks[1][0], chargedClosest.tracks[1][1], chargedClosest.tracks[1][2]}};
        std::vector<Double_t> trackParametersErr[2] = {
            {1.5 * 1.5 / 2., 1.5 * 1.5 / 2., 1.8 * 1.8 / 2.},
            {1.5 * 1.5 / 2., 1.5 * 1.5 / 2., 1.8 * 1.8 / 2.}};
        std::vector<Double_t> clusters[4];
        bool validClusters = true;
        for (size_t i = 0; i < 4 && validClusters; ++i)
        {
          const auto position = triangle.indices[i];
          if (position < 0 || static_cast<size_t>(position) >= baseKin.neutralCluList.size())
          {
            validClusters = false;
            break;
          }
          const auto cluster = baseKin.neutralCluList[position];
          if (cluster <= 0)
          {
            validClusters = false;
            break;
          }
          for (size_t component = 0; component < 5; ++component)
          {
            if (static_cast<size_t>(cluster) > baseKin.cluster[component].size())
            {
              validClusters = false;
              break;
            }
            clusters[i].push_back(baseKin.cluster[component][cluster - 1]);
          }
        }
        if (!validClusters)
        {
          omegaFitStage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
        }
        else
        {
          std::vector<Double_t> omegaVertexErrors;
          const auto omegaVertexIndex = static_cast<std::size_t>(chargedClosest.indices[0]);
          for (const auto component : {0, 3, 5})
          {
            if (omegaVertexIndex >= baseKin.vtxcov[component].size() ||
                !std::isfinite(baseKin.vtxcov[component][omegaVertexIndex]) ||
                baseKin.vtxcov[component][omegaVertexIndex] <= 0.)
            {
              omegaVertexErrors.clear();
              break;
            }
            omegaVertexErrors.push_back(std::sqrt(baseKin.vtxcov[component][omegaVertexIndex]));
          }
          if (omegaVertexErrors.size() != 3)
          {
            omegaFitStage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
          }
          else
          {
            const std::vector<Double_t> omegaVertex = {
                chargedClosest.kaon[6], chargedClosest.kaon[7], chargedClosest.kaon[8]};
            const std::vector<Double_t> chargedVertex = {
              chargedCandidate.kaon[6], chargedCandidate.kaon[7], chargedCandidate.kaon[8]};
          omegaKinFitObj.SetParameters(trackParameters, trackParametersErr, clusters,
                                       baseKin.bhabha_mom, baseKin.bhabha_mom_err,
                                       chargedVertex, uncertainties.chargedVertex,
                                       omegaVertex, omegaVertexErrors);
          auto fitError = omegaKinFitObj.Reconstruct();
          if (fitError == ErrorHandling::ErrorCodes::NO_ERROR && omegaKinFitObj.LastFitConverged())
          {
            omegaKinFitObj.GetResults(baseKin.ParamOmega, baseKin.ErrorsOmega,
                                      baseKin.ParamOmegaFit, baseKin.ErrorsOmegaFit,
                                      baseKin.trkOmegaFit, baseKin.ipOmegaFit,
                                      baseKin.photonOmegaFit, baseKin.omegaFit,
                                      baseKin.pi0OmegaFit, baseKin.phiOmegaFit,
                                      baseKin.Chi2OmegaKinFit, baseKin.pullsOmegaFit);
            omegaFitStage = {StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
          }
          else
          {
            if (fitError == ErrorHandling::ErrorCodes::NO_ERROR)
              fitError = omegaKinFitObj.LastFitError() == ErrorHandling::ErrorCodes::NO_ERROR
                             ? ErrorHandling::ErrorCodes::OMEGA_KIN_FIT : omegaKinFitObj.LastFitError();
            omegaFitStage = {StageStatus::ERROR, fitError};
            LOG_PHYSICS_ERROR(logger, fitError, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
          }
          }
        }
      }
      if (omegaFitStage.status == StageStatus::ERROR && omegaFitStage.error == ErrorHandling::ErrorCodes::RANGE)
        LOG_PHYSICS_ERROR(logger, omegaFitStage.error, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
    }
    if (omegaFitStage.status == StageStatus::PASSED)
    {
      const std::vector<std::vector<Double_t>> omegaFitMomenta = {
          baseKin.photonOmegaFit[0], baseKin.photonOmegaFit[1],
          baseKin.photonOmegaFit[2], baseKin.photonOmegaFit[3]};
      omegaFitPairing.pi0 = analysisSegments.PairPhotonsToPi0(omegaFitStage, omegaFitMomenta);
      if (photonPairing)
        omegaFitPairing.omega = analysisSegments.PairPhotonsToOmega(
            omegaFitStage, omegaFitMomenta, chargedClosest.stage,
            {chargedClosest.tracks[0], chargedClosest.tracks[1]});
    }

    if (pmKinFit)
    {
        if (chargedCandidate.stage.status != StageStatus::PASSED || chargedCandidate.tracks[0].size() < 3 ||
          chargedCandidate.tracks[1].size() < 3 || chargedCandidate.kaon.size() < 9 ||
          uncertainties.chargedVertex.size() != 3)
      {
        pmFitStage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
      }
      else
      {
        std::vector<Double_t> trackParameters[2] = {
          {chargedCandidate.tracks[0][0], chargedCandidate.tracks[0][1], chargedCandidate.tracks[0][2]},
          {chargedCandidate.tracks[1][0], chargedCandidate.tracks[1][1], chargedCandidate.tracks[1][2]}};
        std::vector<Double_t> trackParametersErr[2] = {
            {1.5 * 1.5 / 2., 1.5 * 1.5 / 2., 1.8 * 1.8 / 2.},
            {1.5 * 1.5 / 2., 1.5 * 1.5 / 2., 1.8 * 1.8 / 2.}};
        const std::vector<Double_t> chargedVertex = {
          chargedCandidate.kaon[6], chargedCandidate.kaon[7], chargedCandidate.kaon[8]};
        pmKinFitObj.SetParameters(trackParameters, trackParametersErr, chargedVertex,
                                  uncertainties.chargedVertex, baseKin.bhabha_mom,
                                  baseKin.bhabha_mom_err, baseKin.bhabha_vtx,
                                  uncertainties.bhabhaVertex);
        auto fitError = pmKinFitObj.Reconstruct();
        pmFitStage = {fitError == ErrorHandling::ErrorCodes::NO_ERROR ? StageStatus::PASSED : StageStatus::ERROR,
                      fitError};
        if (pmFitStage.status == StageStatus::PASSED)
          pmKinFitObj.GetResults(baseKin.ParamPM, baseKin.ErrorsPM, baseKin.ParamPMFit,
                                 baseKin.ErrorsPMFit, baseKin.trkPMFit, baseKin.KchrecPMFit,
                                 baseKin.KchboostPMFit, baseKin.ipPMFit, baseKin.phiPMMomFit,
                                 baseKin.Chi2PMKinFit, baseKin.pullsPMFit);
        else
          LOG_PHYSICS_ERROR(logger, fitError, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
      }
      if (pmFitStage.status == StageStatus::ERROR && pmFitStage.error == ErrorHandling::ErrorCodes::RANGE)
        LOG_PHYSICS_ERROR(logger, pmFitStage.error, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
    }

    if (pmFitStage.status == StageStatus::PASSED)
    {
      pmTriangle = analysisSegments.ReconstructTriangle(neutralStages.fourGammaFit, pmFitStage,
                                                         baseKin.KchboostPMFit, pmFitStage, baseKin.ipPMFit);
      pairPhotons(pmFitPairing, pmTriangle.stage,
                  {pmTriangle.photons[0], pmTriangle.photons[1], pmTriangle.photons[2],
                   pmTriangle.photons[3]}, true);
    }

    const TriangleResult &neutralFitSeed = pmTriangle.stage.status == StageStatus::PASSED ? pmTriangle : triangle;
    if (neuKinFit)
    {
      if (neutralFitSeed.stage.status != StageStatus::PASSED)
      {
        neutralFitStage = {};
      }
      else
      {
        std::vector<Double_t> clusters[4];
        bool validClusters = neutralFitSeed.indices.size() == 4;
        for (size_t i = 0; validClusters && i < 4; ++i)
        {
          const auto position = neutralFitSeed.indices[i];
          if (position < 0 || static_cast<size_t>(position) >= baseKin.neutralCluList.size())
          {
            validClusters = false;
            break;
          }
          const auto cluster = baseKin.neutralCluList[position];
          if (cluster <= 0)
          {
            validClusters = false;
            break;
          }
          for (size_t component = 0; component < 5; ++component)
          {
            if (static_cast<size_t>(cluster) > baseKin.cluster[component].size())
            {
              validClusters = false;
              break;
            }
            clusters[i].push_back(baseKin.cluster[component][cluster - 1]);
          }
        }
        if (!validClusters)
        {
          neutralFitStage = {StageStatus::ERROR, ErrorHandling::ErrorCodes::RANGE};
        }
        else
        {
          std::vector<Double_t> neutralVertex = {
              neutralFitSeed.kaon[6], neutralFitSeed.kaon[7], neutralFitSeed.kaon[8]};
          neutralKinFitObj.SetParameters(clusters, baseKin.bhabha_mom, baseKin.bhabha_mom_err,
                                         neutralVertex, uncertainties.neutralVertex,
                                         baseKin.bhabha_vtx, uncertainties.bhabhaVertex);
          auto fitError = neutralKinFitObj.Reconstruct();
          neutralFitStage = {fitError == ErrorHandling::ErrorCodes::NO_ERROR ? StageStatus::PASSED : StageStatus::ERROR,
                             fitError};
          if (neutralFitStage.status == StageStatus::PASSED)
          {
            neutralKinFitObj.GetResults(baseKin.ParamNeutral, baseKin.ErrorsNeutral,
                                        baseKin.ParamNeutralFit, baseKin.ErrorsNeutralFit,
                                        baseKin.ipNeuFit, baseKin.photonNeutralFit,
                                        baseKin.KnerecNeuFit, baseKin.KnereclorNeutralFit,
                                        baseKin.phiNeuMomFit, baseKin.Chi2NeuKinFit,
                                        baseKin.pullsNeutralFit);
            pairPhotons(neutralFitPairing, neutralFitStage,
                        {baseKin.photonNeutralFit[0], baseKin.photonNeutralFit[1],
                         baseKin.photonNeutralFit[2], baseKin.photonNeutralFit[3]}, true);
          }
          else
          {
            LOG_PHYSICS_ERROR(logger, fitError, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
          }
        }
      }
    }

    if (signalKinFit)
      signalFitResult = analysisSegments.FitSignal(signalKinFitObj, chargedCandidate, triangle, uncertainties);
    if (threePi0KinFit)
    {
      uncertainties.neutralVertex = threePi0NeutralVertexErrors;
      threePi0FitResult = analysisSegments.FitThreePi0(threePi0KinFitObj, chargedCandidate, triangleSix, uncertainties);
    }
    pairPhotons(signalFitPairing, signalFitResult.stage,
                {signalFitResult.photons[0], signalFitResult.photons[1], signalFitResult.photons[2],
                 signalFitResult.photons[3]}, false);
    if (photonPairing)
      signalFitPairing.omega = analysisSegments.PairPhotonsToOmega(
          signalFitResult.stage,
          {signalFitResult.photons[0], signalFitResult.photons[1], signalFitResult.photons[2],
           signalFitResult.photons[3]},
          signalFitResult.stage, {signalFitResult.tracks[0], signalFitResult.tracks[1]});
    pairPhotons(threePi0FitPairing, threePi0FitResult.stage,
                {threePi0FitResult.photons[0], threePi0FitResult.photons[1], threePi0FitResult.photons[2],
                 threePi0FitResult.photons[3], threePi0FitResult.photons[4], threePi0FitResult.photons[5]}, false);

    if (kaonProperTimes)
    {
      const auto calculateProperTimes = [&](const std::vector<Double_t> &chargedKaon,
                                            const std::vector<Double_t> &neutralKaon,
                                            const std::vector<Double_t> &interactionPoint)
      {
        if (chargedKaon.size() < 9 || neutralKaon.size() < 9 || interactionPoint.size() < 3)
          return KLOE::KaonProperTimes();
        return Obj.CalculateKaonProperTimes(
            {chargedKaon[0], chargedKaon[1], chargedKaon[2], chargedKaon[3]},
            {chargedKaon[6], chargedKaon[7], chargedKaon[8]},
            {neutralKaon[0], neutralKaon[1], neutralKaon[2], neutralKaon[3]},
            {neutralKaon[6], neutralKaon[7], neutralKaon[8]}, interactionPoint);
      };

      if (chargedCandidate.stage.status == StageStatus::PASSED &&
          chargedBoostStage.status == StageStatus::PASSED &&
          chargedIPStage.status == StageStatus::PASSED &&
          neutralStages.sixGamma.status == StageStatus::PASSED)
      {
        kaonTimesTriangleRecRec = calculateProperTimes(chargedCandidate.kaon, KnerecSix.total, baseKin.ipnew);
        kaonTimesTriangleBoostRec = calculateProperTimes(baseKin.Kchboostnew, KnerecSix.total, baseKin.ipnew);

        std::vector<Double_t> neutralLorentz = KnerecSix.total;
        for (size_t component = 0; component < 4; ++component)
          neutralLorentz[component] = baseKin.bhabha_mom[component] - baseKin.Kchboostnew[component];
        kaonTimesTriangleRecLor = calculateProperTimes(chargedCandidate.kaon, neutralLorentz, baseKin.ipnew);
        kaonTimesTriangleBoostLor = calculateProperTimes(baseKin.Kchboostnew, neutralLorentz, baseKin.ipnew);
      }

      if (chargedCandidate.stage.status == StageStatus::PASSED &&
          chargedBoostStage.status == StageStatus::PASSED &&
          chargedIPStage.status == StageStatus::PASSED &&
          triangleSix.stage.status == StageStatus::PASSED)
      {
        kaonTimesTriangleSixRecRec = calculateProperTimes(chargedCandidate.kaon, triangleSix.kaon, baseKin.ipnew);
        kaonTimesTriangleSixBoostRec = calculateProperTimes(baseKin.Kchboostnew, triangleSix.kaon, baseKin.ipnew);
      }

      if (chargedCandidate.stage.status == StageStatus::PASSED &&
          chargedBoostStage.status == StageStatus::PASSED &&
          neutralStages.fourGammaFit.status == StageStatus::PASSED)
      {
        kaonTimesRecTriKinFit = calculateProperTimes(chargedCandidate.kaon, baseKin.KnetriKinFit, baseKin.ipTriKinFit);
        kaonTimesBoostTriKinFit = calculateProperTimes(baseKin.Kchboostnew, baseKin.KnetriKinFit, baseKin.ipTriKinFit);
      }

      if (signalFitResult.stage.status == StageStatus::PASSED)
        kaonTimesSignalKinFit = calculateProperTimes(signalFitResult.chargedKaonBoost,
                                                     signalFitResult.neutralKaon,
                                                     signalFitResult.ip);

      if (threePi0FitResult.stage.status == StageStatus::PASSED)
        kaonTimesThreePi0KinFit = calculateProperTimes(threePi0FitResult.chargedKaonBoost,
                                                       threePi0FitResult.neutralKaon,
                                                       threePi0FitResult.ip);
    }

    if ((cutter.PassAllCuts() && noError) || passed)
    {

      // Assign Int_t value for errorCode
      baseKin.errorCode = static_cast<Int_t>(errorCode);

      // Clone of the branches of the old tree
      // General Utils::properties of the event
      baseKin.nrun = dataAccess.GetNRun();
      baseKin.nev = dataAccess.GetNEv();

      baseKin.necls = dataAccess.GetNECls();
      baseKin.eclfilfo = dataAccess.GetEclFilfo();
      baseKin.eclfilfoword = dataAccess.GetEclFilfoWord();

      copyArray(dataAccess.GetEclStream(), baseKin.eclstream);
      // -------------------------------------------------------------------------------------
      // Bhabha interaction point and momentum
      baseKin.Bx = dataAccess.GetBx();
      baseKin.By = dataAccess.GetBy();
      baseKin.Bz = dataAccess.GetBz();
      baseKin.Bsx = dataAccess.GetBxErr();
      baseKin.Bsy = dataAccess.GetByErr();
      baseKin.Bsz = dataAccess.GetBzErr();
      baseKin.Bpx = dataAccess.GetBpx();
      baseKin.Bpy = dataAccess.GetBpy();
      baseKin.Bpz = dataAccess.GetBpz();
      baseKin.Bpxerr = dataAccess.GetBpxErr();
      baseKin.Bpyerr = dataAccess.GetBpyErr();
      baseKin.Bpzerr = dataAccess.GetBpzErr();
      baseKin.Broots = dataAccess.GetBRoots();
      baseKin.BrootsErr = dataAccess.GetBRootsErr();
      // -------------------------------------------------------------------------------------
      // Cluster data
      baseKin.nclu = dataAccess.GetNClu();
      baseKin.ntcl = dataAccess.GetNTCl();
      baseKin.T0step1 = dataAccess.GetT0Step1();
      copyArray(dataAccess.GetAssCl(), baseKin.Asscl);
      copyArray(dataAccess.GetAssTr(), baseKin.Asstr);
      copyArray(dataAccess.GetXCl(), baseKin.Xcl);
      copyArray(dataAccess.GetYCl(), baseKin.Ycl);
      copyArray(dataAccess.GetZCl(), baseKin.Zcl);
      copyArray(dataAccess.GetTCl(), baseKin.Tcl);
      copyArray(dataAccess.GetEneCl(), baseKin.Enecl);
      copyArray(dataAccess.GetAssLenG(), baseKin.Assleng);
      // -------------------------------------------------------------------------------------
      // Charged decay data
      baseKin.nv = dataAccess.GetNV();
      baseKin.ntv = dataAccess.GetNTV();
      copyArray(dataAccess.GetIv(), baseKin.iv);
      copyArray(dataAccess.GetCurv(), baseKin.Curv);
      copyArray(dataAccess.GetPhiv(), baseKin.Phiv);
      copyArray(dataAccess.GetCotv(), baseKin.Cotv);
      copyArray(dataAccess.GetXv(), baseKin.xv);
      copyArray(dataAccess.GetYv(), baseKin.yv);
      copyArray(dataAccess.GetZv(), baseKin.zv);
      // -------------------------------------------------------------------------------------
      // Monte carlo data
      if (MonteCarloInitAnalysis)
      {
        baseKin.ntmc = dataAccess.GetNTMC();
        baseKin.nvtxmc = dataAccess.GetNVtxMC();
        copyArray(dataAccess.GetVtxMC(), baseKin.vtxmc);
        copyArray(dataAccess.GetPidMC(), baseKin.pidmc);
        copyArray(dataAccess.GetMother(), baseKin.mother);
        copyArray(dataAccess.GetXvMC(), baseKin.xvmc);
        copyArray(dataAccess.GetYvMC(), baseKin.yvmc);
        copyArray(dataAccess.GetZvMC(), baseKin.zvmc);
        copyArray(dataAccess.GetPxMC(), baseKin.pxmc);
        copyArray(dataAccess.GetPyMC(), baseKin.pymc);
        copyArray(dataAccess.GetPzMC(), baseKin.pzmc);
      }
      else
      {
        baseKin.ntmc = 0;
        baseKin.nvtxmc = 0;
        baseKin.vtxmc.assign(20, 0.0f);
        baseKin.pidmc.assign(20, 0);
        baseKin.mother.assign(20, 0);
        baseKin.xvmc.assign(20, 0.0f);
        baseKin.yvmc.assign(20, 0.0f);
        baseKin.zvmc.assign(20, 0.0f);
        baseKin.pxmc.assign(20, 0.0f);
        baseKin.pymc.assign(20, 0.0f);
        baseKin.pzmc.assign(20, 0.0f);
        baseKin.ipmc.assign(3, 0.0f);
        baseKin.Kchmc.assign(9, 0.0f);
        baseKin.Knemc.assign(9, 0.0f);
        baseKin.trkKSmc[0].assign(4, 0.0f);
        baseKin.trkKSmc[1].assign(4, 0.0f);
        baseKin.trkKLmc[0].assign(4, 0.0f);
        baseKin.trkKLmc[1].assign(4, 0.0f);
      }
      // -------------------------------------------------------------------------------------

      // Int_t zmienne
      std::map<std::string, Int_t> intVars = {
          {"nrun", baseKin.nrun},                 // Number of run
          {"nev", baseKin.nev},                   // Number of event
          {"necls", baseKin.necls},               // Number of ECL words
          {"Eclfilfo", baseKin.eclfilfo},         // Which filfo was used
          {"Eclfilfoword", baseKin.eclfilfoword}, // Filfo word
          {"mcflag", baseKin.mcflag},                     // If event from MC of Data
          {"mctruth", baseKin.mctruth},                   // What event type
          {"nclu", baseKin.nclu},
          {"ntcl", baseKin.ntcl},
          {"nv", baseKin.nv},
          {"ntv", baseKin.ntv},
          {"ntmc", baseKin.ntmc},
          {"nvtxmc", baseKin.nvtxmc},
          {"bunchnum", baseKin.bunchnum},
          {"errorcode", baseKin.errorCode},
          {"generatedErrorCode", static_cast<Int_t>(generatedError)},
          {"neutralPreselectionStatus", static_cast<Int_t>(neutralStages.preselection.status)},
          {"neutralSixGammaStatus", static_cast<Int_t>(neutralStages.sixGamma.status)},
          {"neutralFourGammaFitStatus", static_cast<Int_t>(neutralStages.fourGammaFit.status)},
          {"neutralSixGammaWithFourTakenStatus", static_cast<Int_t>(neutralStages.sixGammaWithFourTaken.status)},
          {"chargedInputsStatus", static_cast<Int_t>(chargedInputsStage.status)},
          {"chargedInputsError", static_cast<Int_t>(chargedInputsStage.error)},
          {"chargedCandidateStatus", static_cast<Int_t>(chargedCandidate.stage.status)},
          {"chargedCandidateError", static_cast<Int_t>(chargedCandidate.stage.error)},
          {"chargedClosestStatus", static_cast<Int_t>(chargedClosest.stage.status)},
          {"chargedClosestError", static_cast<Int_t>(chargedClosest.stage.error)},
          {"chargedBoostStatus", static_cast<Int_t>(chargedBoostStage.status)},
          {"chargedBoostError", static_cast<Int_t>(chargedBoostStage.error)},
          {"chargedIPStatus", static_cast<Int_t>(chargedIPStage.status)},
          {"chargedIPError", static_cast<Int_t>(chargedIPStage.error)},
          {"chargedQmissStatus", static_cast<Int_t>(chargedQmissStage.status)},
          {"chargedQmissError", static_cast<Int_t>(chargedQmissStage.error)},
          {"goodClustersTriKinFitSize", baseKin.goodClustersTriKinFit.size()},
          {"goodClustersSixSize", baseKin.goodClustersSix.size()},
          {"goodClustersTriangleSize", baseKin.goodClustersTriangle.size()},
          {"cutApplied", baseKin.cut},
          {"muonAlertPlus", baseKin.muonAlertPlus},
          {"muonAlertMinus", baseKin.muonAlertMinus},
          {"semileptonicFlag", baseKin.semileptonic_flag},
          {"otherFlag", baseKin.other_flag},
          {"isrFlag", baseKin.isr_flag},
          {"hasPM", baseKin.has_pm},
          {"has_ks_00", baseKin.has_ks_00},
          {"has_kl_00", baseKin.has_kl_00},
          {"has000", baseKin.has_000},
          {"hasPM0", baseKin.has_pm0},
          {"hasSemileptonic", baseKin.has_semileptonic},
          {"hasKsPM", baseKin.has_ks_pm},
          {"hasKlPM", baseKin.has_kl_pm}};

      // Double_t zmienne
      std::map<std::string, Double_t> floatVars = {
          {"T0step1", baseKin.T0step1},
          {"Bx", baseKin.Bx},
          {"By", baseKin.By},
          {"Bz", baseKin.Bz},
          {"Bpx", baseKin.Bpx},
          {"Bpy", baseKin.Bpy},
          {"Bpz", baseKin.Bpz},
          {"Broots", baseKin.Broots},
          {"KaonChTimeLABBoostLor", kaonTimesTriangleBoostLor.kaon1TimeLAB},
          {"KaonChTimeCMBoostLor", kaonTimesTriangleBoostLor.kaon1TimeCM},
          {"KaonNeTimeLABBoostLor", kaonTimesTriangleBoostLor.kaon2TimeLAB},
          {"KaonNeTimeCMBoostLor", kaonTimesTriangleBoostLor.kaon2TimeCM},
          {"KaonChTimeLABRecLor", kaonTimesTriangleRecLor.kaon1TimeLAB},
          {"KaonChTimeCMRecLor", kaonTimesTriangleRecLor.kaon1TimeCM},
          {"KaonNeTimeLABRecLor", kaonTimesTriangleRecLor.kaon2TimeLAB},
          {"KaonNeTimeCMRecLor", kaonTimesTriangleRecLor.kaon2TimeCM},
          {"KaonChTimeLABBoostRec", kaonTimesTriangleBoostRec.kaon1TimeLAB},
          {"KaonChTimeCMBoostRec", kaonTimesTriangleBoostRec.kaon1TimeCM},
          {"KaonNeTimeLABBoostRec", kaonTimesTriangleBoostRec.kaon2TimeLAB},
          {"KaonNeTimeCMBoostRec", kaonTimesTriangleBoostRec.kaon2TimeCM},
          {"KaonChTimeLABRecTriangleSix", kaonTimesTriangleSixRecRec.kaon1TimeLAB},
          {"KaonChTimeCMRecTriangleSix", kaonTimesTriangleSixRecRec.kaon1TimeCM},
          {"KaonNeTimeLABRecTriangleSix", kaonTimesTriangleSixRecRec.kaon2TimeLAB},
          {"KaonNeTimeCMRecTriangleSix", kaonTimesTriangleSixRecRec.kaon2TimeCM},
          {"KaonChTimeLABBoostTriangleSix", kaonTimesTriangleSixBoostRec.kaon1TimeLAB},
          {"KaonChTimeCMBoostTriangleSix", kaonTimesTriangleSixBoostRec.kaon1TimeCM},
          {"KaonNeTimeLABBoostTriangleSix", kaonTimesTriangleSixBoostRec.kaon2TimeLAB},
          {"KaonNeTimeCMBoostTriangleSix", kaonTimesTriangleSixBoostRec.kaon2TimeCM},
          {"KaonChTimeLABRecRec", kaonTimesTriangleRecRec.kaon1TimeLAB},
          {"KaonChTimeCMRecRec", kaonTimesTriangleRecRec.kaon1TimeCM},
          {"KaonNeTimeLABRecRec", kaonTimesTriangleRecRec.kaon2TimeLAB},
          {"KaonNeTimeCMRecRec", kaonTimesTriangleRecRec.kaon2TimeCM},
          {"KaonChTimeLABBoostTriFit", kaonTimesBoostTriKinFit.kaon1TimeLAB},
          {"KaonChTimeCMBoostTriFit", kaonTimesBoostTriKinFit.kaon1TimeCM},
          {"KaonNeTimeLABBoostTriFit", kaonTimesBoostTriKinFit.kaon2TimeLAB},
          {"KaonNeTimeCMBoostTriFit", kaonTimesBoostTriKinFit.kaon2TimeCM},
          {"KaonChTimeLABRecTriFit", kaonTimesRecTriKinFit.kaon1TimeLAB},
          {"KaonChTimeCMRecTriFit", kaonTimesRecTriKinFit.kaon1TimeCM},
          {"KaonNeTimeLABRecTriFit", kaonTimesRecTriKinFit.kaon2TimeLAB},
          {"KaonNeTimeCMRecTriFit", kaonTimesRecTriKinFit.kaon2TimeCM},
          {"KaonNeTimeLABMC", kaonTimesMC.kaon2TimeLAB},
          {"KaonNeTimeCMMC", kaonTimesMC.kaon2TimeCM},
          {"KaonKSTimeLABMC", kaonTimesKSKLMC.kaon2TimeLAB},
          {"KaonKSTimeCMMC", kaonTimesKSKLMC.kaon2TimeCM},
          {"KaonKLTimeLABMC", kaonTimesKSKLMC.kaon1TimeLAB},
          {"KaonKLTimeCMMC", kaonTimesKSKLMC.kaon1TimeCM},
          {"KaonChTimeLABMC", kaonTimesMC.kaon1TimeLAB},
          {"KaonChTimeCMMC", kaonTimesMC.kaon1TimeCM},
          {"KaonNeTimeLABSignalFit", kaonTimesSignalKinFit.kaon2TimeLAB},
          {"KaonNeTimeCMSignalFit", kaonTimesSignalKinFit.kaon2TimeCM},
          {"KaonChTimeLABSignalFit", kaonTimesSignalKinFit.kaon1TimeLAB},
          {"KaonChTimeCMSignalFit", kaonTimesSignalKinFit.kaon1TimeCM},
          {"KaonNeTimeLABThreePi0KinFit", kaonTimesThreePi0KinFit.kaon2TimeLAB},
          {"KaonNeTimeCMThreePi0KinFit", kaonTimesThreePi0KinFit.kaon2TimeCM},
          {"KaonChTimeLABThreePi0KinFit", kaonTimesThreePi0KinFit.kaon1TimeLAB},
          {"KaonChTimeCMThreePi0KinFit", kaonTimesThreePi0KinFit.kaon1TimeCM},
          {"KaonKSTimeLABRecRec", kaonTimesFourPiRecRec.kaon2TimeLAB},
          {"KaonKSTimeCMRecRec", kaonTimesFourPiRecRec.kaon2TimeCM},
          {"KaonKLTimeLABRecRec", kaonTimesFourPiRecRec.kaon1TimeLAB},
          {"KaonKLTimeCMRecRec", kaonTimesFourPiRecRec.kaon1TimeCM},
          {"KaonKSTimeLABBoostRec", kaonTimesFourPiBoostRec.kaon2TimeLAB},
          {"KaonKSTimeCMBoostRec", kaonTimesFourPiBoostRec.kaon2TimeCM},
          {"KaonKLTimeLABBoostRec", kaonTimesFourPiBoostRec.kaon1TimeLAB},
          {"KaonKLTimeCMBoostRec", kaonTimesFourPiBoostRec.kaon1TimeCM},
          {"KaonKSTimeLABRecBoost", kaonTimesFourPiRecBoost.kaon2TimeLAB},
          {"KaonKSTimeCMRecBoost", kaonTimesFourPiRecBoost.kaon2TimeCM},
          {"KaonKLTimeLABRecBoost", kaonTimesFourPiRecBoost.kaon1TimeLAB},
          {"KaonKLTimeCMRecBoost", kaonTimesFourPiRecBoost.kaon1TimeCM},
          {"KaonKSTimeLABBoostBoost", kaonTimesFourPiBoostBoost.kaon2TimeLAB},
          {"KaonKSTimeCMBoostBoost", kaonTimesFourPiBoostBoost.kaon2TimeCM},
          {"KaonKLTimeLABBoostBoost", kaonTimesFourPiBoostBoost.kaon1TimeLAB},
          {"KaonKLTimeCMBoostBoost", kaonTimesFourPiBoostBoost.kaon1TimeCM},
          {"KaonKSTimeLABFitBoost", kaonTimesFourPiFitBoost.kaon2TimeLAB},
          {"KaonKSTimeCMFitBoost", kaonTimesFourPiFitBoost.kaon2TimeCM},
          {"KaonKLTimeLABFitBoost", kaonTimesFourPiFitBoost.kaon1TimeLAB},
          {"KaonKLTimeCMFitBoost", kaonTimesFourPiFitBoost.kaon1TimeCM},
          {"KaonKSTimeLABBoostFit", kaonTimesFourPiBoostFit.kaon2TimeLAB},
          {"KaonKSTimeCMBoostFit", kaonTimesFourPiBoostFit.kaon2TimeCM},
          {"KaonKLTimeLABBoostFit", kaonTimesFourPiBoostFit.kaon1TimeLAB},
          {"KaonKLTimeCMBoostFit", kaonTimesFourPiBoostFit.kaon1TimeCM},
          {"KaonKSTimeLABFitFit", kaonTimesFourPiFitFit.kaon2TimeLAB},
          {"KaonKSTimeCMFitFit", kaonTimesFourPiFitFit.kaon2TimeCM},
          {"KaonKLTimeLABFitFit", kaonTimesFourPiFitFit.kaon1TimeLAB},
          {"KaonKLTimeCMFitFit", kaonTimesFourPiFitFit.kaon1TimeCM},
          {"Qmiss", baseKin.Qmiss},
          {"minv4gam", baseKin.minv4gam},
          {"Chi2TriKinFit", baseKin.Chi2TriKinFit},
          {"CurvSmeared1", baseKin.CurvSmeared1},
          {"PhivSmeared1", baseKin.PhivSmeared1},
          {"CotvSmeared1", baseKin.CotvSmeared1},
          {"CurvSmeared2", baseKin.CurvSmeared2},
          {"PhivSmeared2", baseKin.PhivSmeared2},
          {"CotvSmeared2", baseKin.CotvSmeared2},
          {"Chi2SignalKinFit", baseKin.Chi2SignalKinFit},
          {"TrcSum", TrcSum},
          {"TrcSumTriangle", baseKin.TrcSumTriangle},
          {"Curv1", baseKin.Curv1},
          {"Phiv1", baseKin.Phiv1},
          {"Cotv1", baseKin.Cotv1},
          {"Curv2", baseKin.Curv2},
          {"Phiv2", baseKin.Phiv2},
          {"Cotv2", baseKin.Cotv2},
          {"Chi2OmegaKinFit", baseKin.Chi2OmegaKinFit},
          {"bestErrorSixGamma", baseKin.bestError},
          {"Chi2PMKinFit", baseKin.Chi2PMKinFit},
          {"Chi2PMKSKinFit", baseKin.Chi2PMKinFitKS},
          {"Chi2PMKLKinFit", baseKin.Chi2PMKinFitKL},
          {"Chi2NeutralKinFit", baseKin.Chi2NeuKinFit}};

      // Tablice
      std::map<std::string, std::vector<Int_t>> intArrays = {
          {"eclstream", baseKin.eclstream},
          {"Asscl", baseKin.Asscl},
          {"iv", baseKin.iv},
          {"vtxmc", baseKin.vtxmc},
          {"pidmc", baseKin.pidmc},
          {"mother", baseKin.mother},
          {"kine", isMC ? dataAccess.GetKine() : std::vector<Int_t>{}},
          {"kinmom", isMC ? dataAccess.GetKinMom() : std::vector<Int_t>{}},
          {"vtakenClosest", baseKin.vtakenClosest},
          {"vtaken", baseKin.vtaken},
          {"vtakenKS", baseKin.vtakenKS},
          {"g4takenTriKinFit", baseKin.g4takenTriKinFit},
          {"goodClustersTriKinFit", baseKin.goodClustersTriKinFit},
          {"g4takenTriangle", baseKin.g4takenTriangle},
          {"g6takenSix", baseKin.g6takenSix},
          {"goodClustersSix", baseKin.goodClustersSix},
          {"goodClustersTriangle", baseKin.goodClustersTriangle},
          {"Asstr", baseKin.Asstr},
          {"vtakenElectron", baseKin.vtakenElectron},
          {"vtakenMuon", baseKin.vtakenMuon},
          {"neutralClustersList", baseKin.neutralCluList},
          {"chargedVtxList", baseKin.chargedVtxList}};

      std::map<std::string, std::vector<Double_t>> floatArrays = {
          {"Xcl", baseKin.Xcl},
          {"Ycl", baseKin.Ycl},
          {"Zcl", baseKin.Zcl},
          {"Tcl", baseKin.Tcl},
          {"Enecl", baseKin.Enecl},
          {"Curv", baseKin.Curv},
          {"Phiv", baseKin.Phiv},
          {"Cotv", baseKin.Cotv},
          {"xv", baseKin.xv},
          {"yv", baseKin.yv},
          {"zv", baseKin.zv},
          {"xvmc", baseKin.xvmc},
          {"yvmc", baseKin.yvmc},
          {"zvmc", baseKin.zvmc},
          {"pxmc", baseKin.pxmc},
          {"pymc", baseKin.pymc},
          {"pzmc", baseKin.pzmc},
          {"KchrecClosest", baseKin.KchrecClosest},
          {"trk1Closest", baseKin.trkClosest[0]},
          {"trk2Closest", baseKin.trkClosest[1]},
          {"Kchrec", baseKin.Kchrecnew},
          {"Kchboost", baseKin.Kchboostnew},
          {"ip", baseKin.ipnew},
          {"trk1", baseKin.trknew[0]},
          {"trk2", baseKin.trknew[1]},
          {"KchrecKL", baseKin.KchrecKL},
          {"trk1KL", baseKin.trkKL[0]},
          {"trk2KL", baseKin.trkKL[1]},
          {"KchboostKL", baseKin.KchboostKL},
          {"ipKL", baseKin.ipKL},
          {"ipmc", baseKin.ipmc},
          {"Kchmc", baseKin.Kchmc},
          {"Knemc", baseKin.Knemc},
          {"trk1KSmc", baseKin.trkKSmc[0]},
          {"trk2KSmc", baseKin.trkKSmc[1]},
          {"trk1KLmc", baseKin.trkKLmc[0]},
          {"trk2KLmc", baseKin.trkKLmc[1]},
          {"KnetriKinFit", baseKin.KnetriKinFit},
          {"ipTriKinFit", baseKin.ipTriKinFit},
          {"neuVtxTriKinFit", baseKin.neuVtxTriKinFit},
          {"gammaMomTriKinFit1", baseKin.gammaMomTriKinFit1},
          {"gammaMomTriKinFit2", baseKin.gammaMomTriKinFit2},
          {"gammaMomTriKinFit3", baseKin.gammaMomTriKinFit3},
          {"gammaMomTriKinFit4", baseKin.gammaMomTriKinFit4},
          {"Knerec", baseKin.Knerec},
          {"KnerecTriangle", baseKin.KnerecTriangle},
          {"Knereclor", baseKin.Knereclor},
          {"gammaMomTriangle1", baseKin.gammaMomTriangle1},
          {"gammaMomTriangle2", baseKin.gammaMomTriangle2},
          {"gammaMomTriangle3", baseKin.gammaMomTriangle3},
          {"gammaMomTriangle4", baseKin.gammaMomTriangle4},
          {"gammaMomTriangleTotal1", baseKin.gammaMomTriangleTotal1},
          {"gammaMomTriangleTotal2", baseKin.gammaMomTriangleTotal2},
          {"gammaMomTriangleTotal3", baseKin.gammaMomTriangleTotal3},
          {"gammaMomTriangleTotal4", baseKin.gammaMomTriangleTotal4},
          {"trcfinal", baseKin.trcfinal},
          {"PhivMC", baseKin.PhivMC},
          {"CurvMC", baseKin.CurvMC},
          {"CotvMC", baseKin.CotvMC},
          {"pullsTriKinFit", baseKin.pullsTriKinFit},
          {"trk1Fit", baseKin.trkFit[0]},
          {"trk2Fit", baseKin.trkFit[1]},
          {"KchrecFit", baseKin.KchrecFit},
          {"KchboostFit", baseKin.KchboostFit},
          {"ipFit", baseKin.ipFit},
          {"photonFit1", baseKin.photonFit[0]},
          {"photonFit2", baseKin.photonFit[1]},
          {"photonFit3", baseKin.photonFit[2]},
          {"photonFit4", baseKin.photonFit[3]},
          {"KnerecFit", baseKin.KnerecFit},
          {"KnereclorFit", baseKin.KnereclorFit},
          {"pullsSignalFit", baseKin.pullsSignalFit},
          {"ParamSignal", baseKin.ParamSignal},
          {"ErrorsSignal", baseKin.ErrorsSignal},
          {"ParamSignalFit", baseKin.ParamSignalFit},
          {"ErrorsSignalFit", baseKin.ErrorsSignalFit},
          {"pi01", baseKin.pi01},
          {"pi02", baseKin.pi02},
          {"pi01Fit", baseKin.pi01Fit},
          {"pi02Fit", baseKin.pi02Fit},
          {"ParamOmega", baseKin.ParamOmega},
          {"ErrorsOmega", baseKin.ErrorsOmega},
          {"ParamOmegaFit", baseKin.ParamOmegaFit},
          {"ErrorsOmegaFit", baseKin.ErrorsOmegaFit},
          {"trkOmegaFit1", baseKin.trkOmegaFit[0]},
          {"trkOmegaFit2", baseKin.trkOmegaFit[1]},
          {"omegaFit", baseKin.omegaFit},
          {"pi0OmegaFit1", baseKin.pi0OmegaFit[0]},
          {"pi0OmegaFit2", baseKin.pi0OmegaFit[1]},
          {"phiOmegaFit", baseKin.phiOmegaFit},
          {"omega", omega.total},
          {"pi0Omega1", pionsOmega[0].total},
          {"pi0Omega2", pionsOmega[1].total},
          {"photonOmegaFit1", baseKin.photonOmegaFit[0]},
          {"photonOmegaFit2", baseKin.photonOmegaFit[1]},
          {"photonOmegaFit3", baseKin.photonOmegaFit[2]},
          {"photonOmegaFit4", baseKin.photonOmegaFit[3]},
          {"ipOmegaFit", baseKin.ipOmegaFit},
          {"trk1MC", baseKin.trk1MC},
          {"trk2MC", baseKin.trk2MC},
          {"KnerecSix", KnerecSix.total},
          {"photonSix1", photonFourMomSix[0].total},
          {"photonSix2", photonFourMomSix[1].total},
          {"photonSix3", photonFourMomSix[2].total},
          {"photonSix4", photonFourMomSix[3].total},
          {"photonSix5", photonFourMomSix[4].total},
          {"photonSix6", photonFourMomSix[5].total},
          {"Assleng", baseKin.Assleng},
          {"KchrecElectron", baseKin.KchrecElectron},
          {"KchrecMuon", baseKin.KchrecMuon},
          {"KchboostElectron", baseKin.KchboostElectron},
          {"KchboostMuon", baseKin.KchboostMuon},
          {"trk1Electron", baseKin.trkElectron[0]},
          {"trk2Electron", baseKin.trkElectron[1]},
          {"trk1Muon", baseKin.trkMuon[0]},
          {"trk2Muon", baseKin.trkMuon[1]},
          {"trk1Cluster", baseKin.trknewCluster[0]},
          {"trk2Cluster", baseKin.trknewCluster[1]},
          {"trk1ElectronCluster", baseKin.trkElectronCluster[0]},
          {"trk2ElectronCluster", baseKin.trkElectronCluster[1]},
          {"trk1MuonCluster", baseKin.trkMuonCluster[0]},
          {"trk2MuonCluster", baseKin.trkMuonCluster[1]},
          {"trk1DT", baseKin.trknewDT[0]},
          {"trk2DT", baseKin.trknewDT[1]},
          {"trk1ElectronDT", baseKin.trkElectronDT[0]},
          {"trk2ElectronDT", baseKin.trkElectronDT[1]},
          {"trk1MuonDT", baseKin.trkMuonDT[0]},
          {"trk2MuonDT", baseKin.trkMuonDT[1]},
          {"ParamPM", baseKin.ParamPM},
          {"ErrorsPM", baseKin.ErrorsPM},
          {"ParamPMFit", baseKin.ParamPMFit},
          {"ErrorsPMFit", baseKin.ErrorsPMFit},
          {"pullsPMKinFit", baseKin.pullsPMFit},
          {"trk1PMFit", baseKin.trkPMFit[0]},
          {"trk2PMFit", baseKin.trkPMFit[1]},
          {"KchrecPMFit", baseKin.KchrecPMFit},
          {"KchboostPMFit", baseKin.KchboostPMFit},
          {"phiMomPMFit", baseKin.phiPMMomFit},
          {"ipPMFit", baseKin.ipPMFit},
          {"pi0PMFit1", baseKin.pi01PMFit},
          {"pi0PMFit2", baseKin.pi02PMFit},
          {"ParamNeutral", baseKin.ParamNeutral},
          {"ErrorsNeutral", baseKin.ErrorsNeutral},
          {"ParamNeutralFit", baseKin.ParamNeutralFit},
          {"ErrorsNeutralFit", baseKin.ErrorsNeutralFit},
          {"pullsNeutralFit", baseKin.pullsNeutralFit},
          {"photonNeutralFit1", baseKin.photonNeutralFit[0]},
          {"photonNeutralFit2", baseKin.photonNeutralFit[1]},
          {"photonNeutralFit3", baseKin.photonNeutralFit[2]},
          {"photonNeutralFit4", baseKin.photonNeutralFit[3]},
          {"KnerecNeutralFit", baseKin.KnerecNeuFit},
          {"phiMomNeutralFit", baseKin.phiNeuMomFit},
          {"ipNeutralFit", baseKin.ipNeuFit},
          {"pi0NeutralFit1", baseKin.pi01NeuFit},
          {"pi0NeutralFit2", baseKin.pi02NeuFit},
          {"ParamPMKS", baseKin.ParamPMKS},
          {"ErrorsPMKS", baseKin.ErrorsPMKS},
          {"ParamPMKSFit", baseKin.ParamPMFitKS},
          {"ErrorsPMKSFit", baseKin.ErrorsPMFitKS},
          {"pullsPMKSKinFit", baseKin.pullsPMFitKS},
          {"trk1PMKSKinFit", baseKin.trkPMFitKS[0]},
          {"trk2PMKSKinFit", baseKin.trkPMFitKS[1]},
          {"KchrecPMKSKinFit", baseKin.KchrecPMFitKS},
          {"KchboostPMKSKinFit", baseKin.KchboostPMFitKS},
          {"phiMomPMKSKinFit", baseKin.phiPMMomFitKS},
          {"ipPMKSKinFit", baseKin.ipPMFitKS},
          {"ParamPMKL", baseKin.ParamPMKL},
          {"ErrorsPMKL", baseKin.ErrorsPMKL},
          {"ParamPMKLFit", baseKin.ParamPMFitKL},
          {"ErrorsPMKLFit", baseKin.ErrorsPMFitKL},
          {"pullsPMKLKinFit", baseKin.pullsPMFitKL},
          {"trk1PMKLFit", baseKin.trkPMFitKL[0]},
          {"trk2PMKLFit", baseKin.trkPMFitKL[1]},
          {"KchrecPMKLFit", baseKin.KchrecPMFitKL},
          {"KchboostPMKLFit", baseKin.KchboostPMFitKL},
          {"phiMomPMKLFit", baseKin.phiPMMomFitKL},
          {"ipPMKLFit", baseKin.ipPMFitKL}};

      const auto addStage = [&](const std::string &name, const StageResult &stage)
      {
        intVars[name + "Status"] = static_cast<Int_t>(stage.status);
        intVars[name + "Error"] = static_cast<Int_t>(stage.error);
      };
      const auto addPairing = [&](const std::string &name, const PhotonPairingResult &pairing, std::size_t pionCount)
      {
        addStage(name, pairing.stage);
        intVars[name + "OmegaPionIndex"] = pairing.omegaPionIndex;
        floatVars[name + "Score"] = pairing.score;
        intArrays[name + "Indices"] = pairing.indices;
        for (std::size_t i = 0; i < pionCount; ++i)
          floatArrays[name + "Pion" + std::to_string(i + 1)] =
              i < pairing.pions.size() ? pairing.pions[i].total : std::vector<Double_t>{};
        floatArrays[name + "Omega"] = pairing.stage.status == StageStatus::PASSED && pairing.omegaPionIndex >= 0
                                          ? pairing.omega.total : std::vector<Double_t>{};
      };
      const auto addTriangle = [&](const std::string &name, const TriangleResult &result)
      {
        addStage(name, result.stage);
        intArrays[name + "Indices"] = result.indices;
        floatVars[name + "Mass"] = result.mass;
        floatVars[name + "ResidualSum"] = result.residualSum;
        floatArrays[name + "Kaon"] = result.kaon;
        floatArrays[name + "Residuals"] = result.residuals;
        for (std::size_t i = 0; i < 4; ++i)
          floatArrays[name + "Photon" + std::to_string(i + 1)] = result.photons[i];
      };
      const auto addFit = [&](const std::string &name, const auto &fit)
      {
        const bool isSignalFit = name == "signalFit";
        const std::string fitStem = isSignalFit ? "Signal" : "3pi0";
        addStage(name, fit.stage);
        addStage(name + "Pulls", fit.pullsStage);
        floatVars[isSignalFit ? "Chi2SignalKinFit" : "Chi23pi0KinFit"] = fit.chi2;
        floatArrays["Param" + fitStem] = fit.parameters;
        floatArrays["Errors" + fitStem] = fit.errors;
        floatArrays["Param" + fitStem + "Fit"] = fit.fittedParameters;
        floatArrays["Errors" + fitStem + "Fit"] = fit.fittedErrors;
        floatArrays["pulls" + fitStem + "Fit"] = fit.pullsStage.status == StageStatus::PASSED
                                                        ? fit.pulls : std::vector<Double_t>{};
        floatArrays[isSignalFit ? "trk1Fit" : "trk1ThreePi0KinFit"] = fit.tracks[0];
        floatArrays[isSignalFit ? "trk2Fit" : "trk2ThreePi0KinFit"] = fit.tracks[1];
        floatArrays[isSignalFit ? "KchrecFit" : "KchrecThreePi0KinFit"] = fit.chargedKaon;
        floatArrays[isSignalFit ? "KchboostFit" : "KchboostThreePi0KinFit"] = fit.chargedKaonBoost;
        floatArrays[isSignalFit ? "ipFit" : "ipThreePi0KinFit"] = fit.ip;
        floatArrays[isSignalFit ? "KnerecFit" : "KnerecThreePi0KinFit"] = fit.neutralKaon;
        floatArrays[isSignalFit ? "KnereclorFit" : "KnereclorThreePi0KinFit"] = fit.neutralKaonLorentz;
        std::size_t i = 0;
        for (const auto &photon : fit.photons)
          floatArrays[isSignalFit ? "photonFit" + std::to_string(++i)
                                  : "photonThreePi0KinFit" + std::to_string(++i)] = photon;
      };
      addStage("neutralPreselection", neutralStages.preselection);
      addStage("neutralSixGamma", neutralStages.sixGamma);
      addStage("neutralFourGammaFit", neutralStages.fourGammaFit);
      addStage("neutralSixGammaWithFourTaken", neutralStages.sixGammaWithFourTaken);
      addStage("omegaKinFit", omegaFitStage);
      addStage("pmKinFit", pmFitStage);
      addStage("neutralKinFit", neutralFitStage);
      addTriangle("triangleSelected", triangle);
      addTriangle("triangleAll", triangleAll);
      addStage("triangleSix", triangleSix.stage);
      intArrays["g6takenTriangle"] = triangleSix.indices;
      std::vector<Int_t> triangleSixClusterNumbers;
      for (const auto index : triangleSix.indices)
        if (index >= 0 && static_cast<size_t>(index) < baseKin.neutralCluList.size())
          triangleSixClusterNumbers.push_back(baseKin.neutralCluList[index]);
      intArrays["g6takenTriangleCluster"] = triangleSixClusterNumbers;
      floatVars["TrcSumTriangleSix"] = triangleSix.residualSum;
      floatVars["VtxSpreadTriangleSix"] = triangleSix.vertexSpread;
      floatArrays["KnerecTriangleSix"] = triangleSix.kaon;
      floatArrays["trcTriangleSix"] = triangleSix.residuals;
      for (std::size_t index = 0; index < 6; ++index)
        floatArrays["gammaMomTriangleSix" + std::to_string(index + 1)] = triangleSix.photons[index];
      addFit("signalFit", signalFitResult);
      addFit("threePi0Fit", threePi0FitResult);
      addPairing("pairSixPi0", sixPairing.pi0, 3);
      addPairing("pairSixFourTakenPi0", sixFourTakenPairing.pi0, 3);
      addPairing("pairTriFitPi0", triFitPairing.pi0, 2);
      addPairing("pairTriFitOmega", triFitPairing.omega, 2);
      addPairing("pairTrianglePi0", trianglePairing.pi0, 2);
      addPairing("pairTriangleOmega", trianglePairing.omega, 2);
      addPairing("pairTriangleAllPi0", triangleAllPairing.pi0, 2);
      addPairing("pairTriangleAllOmega", triangleAllPairing.omega, 2);
      addPairing("pairTriangleSixPi0", triangleSixPairing.pi0, 3);
      addPairing("pairOmegaFitPi0", omegaFitPairing.pi0, 2);
      addPairing("pairOmegaFitOmega", omegaFitPairing.omega, 2);
      addPairing("pairPMFitPi0", pmFitPairing.pi0, 2);
      addPairing("pairPMFitOmega", pmFitPairing.omega, 2);
      addPairing("pairNeutralFitPi0", neutralFitPairing.pi0, 2);
      addPairing("pairNeutralFitOmega", neutralFitPairing.omega, 2);
      addPairing("pairSignalFitPi0", signalFitPairing.pi0, 2);
      addPairing("pairSignalFitOmega", signalFitPairing.omega, 2);
      addPairing("pairThreePi0FitPi0", threePi0FitPairing.pi0, 3);
      regeneration.AddTo(intVars, floatVars, floatArrays, kaonProperTimes);
      intArrays["g6takenSixFourTaken"] = baseKin.g6takenSixFourTaken;
      floatVars["bestErrorSixFourTaken"] = baseKin.bestErrorFourTaken;
      floatArrays["KnerecSixFourTaken"] = KnerecSixFourTaken.total;
      for (std::size_t i = 0; i < photonFourMomSixFourTaken.size(); ++i)
        floatArrays["photonSixFourTaken" + std::to_string(i + 1)] = photonFourMomSixFourTaken[i].total;

      writer.Fill(intVars, floatVars, intArrays, floatArrays);
    }
    else
    {
      errorCode = ErrorHandling::ErrorCodes::CHARGED_KAON_MASS_PRE;
    }
    // ------------------------------------------------------------------

    ++show_progress; // Progress of the loading bar
  }

  // End of event loop
  totEvents = KLOE::TotalCountMC();

  for (Int_t i = 1; i <= 7; i++)
    std::cout << "Mctruth " << i << " count: " << KLOE::channEventCount[i] << std::endl;
  std::cout << "Mctruth 9 count: " << KLOE::channEventCount[9] << std::endl;

  // Wyniki
  std::cout << "3pi0 flow (unweighted): read=" << readEvents
            << " neutral preselection=" << neutralPreselected
            << " 6gamma reconstruction=" << neutralReconstructed
            << " neutral tag cuts=" << neutralTagPassed << std::endl;
  cutter.CutSummary();

  std::map<ErrorHandling::ErrorCodes, int> physicsErrorCountsPerMctruth[10];

  for (int i = 0; i < 10; ++i)
  {
    physicsErrorCountsPerMctruth[i] = logger.getPhysicsErrorCountsForMctruth(i);
  };

  writer.Close();

  config.setProperty<std::string>("lastUpdate", Obj.getCurrentDate());
  config.setProperty<std::string>("lastScript", "Initial analysis");

  config.saveProperties();

  return 0;
}
