#include <iostream>
#include <fstream>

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
  KLOE::DataAccessWrapper dataAccess(chain, logger);

  // Inicjalizacja wrapper'a
  if (!dataAccess.Initialize())
  {
    std::cerr << "ERROR: Failed to initialize DataAccessWrapper" << std::endl;
    return 1;
  }

  //////////////////////////////////////////////////////////////////////

  Int_t totEvents = 0;

  KLOE::BaseKinematics baseKin;

  GeneratedVariables genVarClassifier;
  // Set flag if MC variables should be classified - false for Data
  Bool_t MonteCarloInitAnalysis = analysisConfig.GetActiveHypothesisConfig().modules.classifyMCVariables;

  Int_t mctruthSignal = analysisConfig.GetActiveHypothesisConfig().signal;
  Bool_t SignalOnly = analysisConfig.GetActiveHypothesisConfig().modules.signalOnly;
  Bool_t smearing = analysisConfig.GetActiveHypothesisConfig().modules.momentumSmearing;
  Bool_t trilaterationKinFit = analysisConfig.GetActiveHypothesisConfig().modules.trilaterationKinFit;
  Bool_t signalKinFit = analysisConfig.GetActiveHypothesisConfig().modules.signalKinFit;
  Bool_t pmKinFit = analysisConfig.GetActiveHypothesisConfig().modules.pmKinFit;
  Bool_t neuKinFit = analysisConfig.GetActiveHypothesisConfig().modules.neuKinFit;
  Bool_t threePi0KinFit = analysisConfig.GetActiveHypothesisConfig().modules.threePi0KinFit;

  KLOE::SelectionCode selectionCode = analysisConfig.GetActiveHypothesisConfig().cuts.cutSet;

  // Set flag for covariance matrix type
  std::string covMatrixType = config.getProperty<std::string>("flags.covMatrixType");
  std::string covMatrixName = "momSmearing.covarianceMatrix" + covMatrixType;
  std::string covMatrixNameMC = "momSmearing.covarianceMatrixMC" + covMatrixType;

  std::vector<double> elems = config.getProperty<std::vector<double>>(covMatrixName + ".fElements");
  std::vector<double> elemsMC = config.getProperty<std::vector<double>>(covMatrixNameMC + ".fElements");

  Int_t nRows = config.getProperty<Int_t>(covMatrixName + ".fNrows"),
        nCols = config.getProperty<Int_t>(covMatrixName + ".fNcols");

  Int_t nRowsMC = config.getProperty<Int_t>(covMatrixNameMC + ".fNrows"),
        nColsMC = config.getProperty<Int_t>(covMatrixNameMC + ".fNcols");

  TMatrixT<Double_t>
      covMatrix(nRows, nCols, elems.data()),
      covMatrixMC(nRowsMC, nColsMC, elemsMC.data()),
      covMatrixTot(nRows, nCols);

  // Only difference between data and MC covariance matrices is used

  covMatrixTot = covMatrix - covMatrixMC;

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

  // Initialize the SplitFileWriter with the base filenames, maximum file size, result directory, and log file for luminosity
  SplitFileWriter writer(baseFilenamesTot[int(fileTypeOpt)], 1.5 * 1024 * 1024 * 1024 * 0.01, false, resultDirName, log_file_writer_lumi, fileTypeOpt, singleFile, jobNumber);

  KLOE::FileManager fileManager(logger);
  std::string inputLumiLog = "";

  inputLumiLog = resultDirName + "/input_luminosity_" + fileTypeStr + "_" + hypoCodeStr + "_" + smearingName + "_" + KLOE::channName.at(int(mctruthSignal)) + "_" + selectionCodeStr + ".log";

  fileManager.LogChainLuminosity(chain, logger, inputLumiLog);

  // Calculate total luminosity
  double totalInputLuminosity = 0.0;
  TObjArray *fileElements = (TObjArray *)chain.GetListOfFiles();
  TIter next(fileElements);
  TChainElement *chEl = nullptr;

  while ((chEl = (TChainElement *)next()))
  {
    Long64_t entries = chEl->GetEntries();
    totalInputLuminosity += KLOE::FileManager::EventsToLuminosity(entries);
  }

  // Współczynnik konwersji [nb^-1 / event]
  const double luminosityPerEvent = 0.000908;

  // W pętli - śledź zmiany plików
  std::string currentInputFile = "";
  Long64_t currentFileEvents = 0;

  Int_t mcflag = 0, mctruth = 0, NCLMIN = 4; // Assuming NCLMIN is 4, adjust as needed;
  UInt_t mctruth_num[8] = {0, 0, 0, 0, 0, 0, 0, 0}; // Array to hold mctruth values

  // Progress bar
  boost::progress_display show_progress(dataAccess.GetEntries());
  // ---------------------------------------------------

  ErrorHandling::ErrorCodes errorCode = ErrorHandling::ErrorCodes::NO_ERROR;

  // Initialization of Charged part of decay reconstruction class
  // Constructor is below, in the loop
  // boost::optional<KLOE::ChargedVtxRec<>> eventAnalysis;
  KLOE::ChargedVtxRec<> *eventAnalysis = nullptr;
  // -------------------------------------------------------------

  // Initialization of Neutral part of decay reconstruction class
  KLOE::NeutralReconstruction neutRec(logger);
  neutRec.SetNumberOfPhotons(6);
  // -----------------------------------------------------

  Int_t mode = 1; // Model for pi+pi-

  Double_t
      KchrecKSMom = 0,
      KchrecKLMom = 0,
      PmissKS = 0,
      PmissKL = 0,
      EmissKS = 0,
      EmissKL = 0,
      pKTwoBody = 0,
      TrcSum = 0;

  Double_t Emiss = 0., Pmiss = 0., MissMom[3] = {};

  std::vector<KLOE::neutralParticle> photons(nPhotons), pions(nPions), pionsOmega(nPions);
  KLOE::kaonNeutral Knerec, Knereclor;
  KLOE::neutralParticle omega, omegaFit, omegaFitSignal;
  std::vector<KLOE::chargedParticle> chargedPions(2);

  // Lambdas for cuts
  // SIGNAL hypothesis
  Double_t pi0Mass1_mean = 134.83240924168848,
           pi0Mass1_sigma = 3.402793221980809,
           pi0Mass2_mean = 134.87134080668446,
           pi0Mass2_sigma = 3.22758797811996,
           rho = -0.3399659203793453;

  auto u = [&]()
  {
    return ((baseKin.pi01Fit[5] - pi0Mass1_mean) + (baseKin.pi02Fit[5] - pi0Mass2_mean)) / std::sqrt(2);
  };

  auto v = [&]()
  {
    return ((baseKin.pi01Fit[5] - pi0Mass1_mean) - (baseKin.pi02Fit[5] - pi0Mass2_mean)) / std::sqrt(2);
  };
  //

  auto angleBetweenChargedPionsCM = [&]()
  {
    TVector3 KchrecGeometrical(baseKin.Kchboostnew[6] - baseKin.ip[0],
                               baseKin.Kchboostnew[7] - baseKin.ip[1],
                               baseKin.Kchboostnew[8] - baseKin.ip[2]);

    Double_t KchrecMom = sqrt(std::pow(baseKin.Kchboostnew[3], 2) - std::pow(PhysicsConstants::mK0, 2));
    Double_t Norm = KchrecGeometrical.Mag();
    KchrecGeometrical = KchrecGeometrical * (KchrecMom / Norm);

    TVector3 boost(-KchrecGeometrical.X() / baseKin.Kchboostnew[3],
                   -KchrecGeometrical.Y() / baseKin.Kchboostnew[3],
                   -KchrecGeometrical.Z() / baseKin.Kchboostnew[3]);

    TLorentzVector pi1Vec(baseKin.trknew[0][0], baseKin.trknew[0][1], baseKin.trknew[0][2], baseKin.trknew[0][3]);
    TLorentzVector pi2Vec(baseKin.trknew[1][0], baseKin.trknew[1][1], baseKin.trknew[1][2], baseKin.trknew[1][3]);

    // Boost to CM frame
    pi1Vec.Boost(boost);
    pi2Vec.Boost(boost);

    return pi1Vec.Angle(pi2Vec.Vect()) / M_PI * 180.0; // Return angle in degrees
  };

  // Cuts application
  if (selectionCode == KLOE::SelectionCode::THREE_PI0_CONTROL_SAMPLE_TAG)
  {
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
                                  { return baseKin.Kchrec[3]; });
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

  // Initialization of momentum smearing
  // -------------------------------------------------------------
  KLOE::ChargedVtxRec<Double_t, UChar_t> BoostMethodObj(logger);
  // -------------------------------------------------------------

  Bool_t
      good_clus = (Bool_t)Utils::properties["variables"]["KinFit"]["Trilateration"]["goodClus"];

  std::map<std::string, Short_t>
      N_free,
      N_const,
      M,
      loopcount;

  std::map<std::string, Double_t>
      chiSqrStep;

  std::vector<std::string> kinFitMethods = {"Trilateration", "Signal", "PM", "NEU"};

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
      jmax = (Short_t)Utils::properties["variables"]["KinFit"]["Trilateration"]["bunchMax"],
      range = Int_t(jmax - jmin) + 1;

  KLOE::TrilaterationReconstructionKinFit trilatKinFitObj(N_free["Trilateration"], N_const["Trilateration"], M["Trilateration"], loopcount["Trilateration"], chiSqrStep["Trilateration"], jmin, jmax, logger);
  KLOE::SignalKinFit signalKinFitObj(N_free["Signal"], N_const["Signal"], M["Signal"], loopcount["Signal"], chiSqrStep["Signal"], logger);
  KLOE::OmegaKinFit omegaKinFitObj(N_free["Omega"], N_const["Omega"], M["Omega"], loopcount["Omega"], chiSqrStep["Omega"], logger);
  KLOE::PMKinFit pmKinFitObj(N_free["PM"], N_const["PM"], M["PM"], loopcount["PM"], chiSqrStep["PM"], logger);
  KLOE::NeutralKinFit neutralKinFitObj(N_free["NEU"], N_const["NEU"], M["NEU"], loopcount["NEU"], chiSqrStep["NEU"], logger);
  KLOE::ThreePi0KinFit threePi0KinFitObj(N_free["ThreePi0"], N_const["ThreePi0"], M["ThreePi0"], loopcount["ThreePi0"], chiSqrStep["ThreePi0"], logger);

  // Skopiuj dane iv do lokalnej tablicy (jeśli potrzeba)
  std::vector<Int_t> iv_data;

  // Skopiuj dane do lokalnych tablic dla wskaźników
  std::vector<Double_t> curv_data;
  std::vector<Double_t> phiv_data;
  std::vector<Double_t> cotv_data;
  std::vector<Double_t> xv_data;
  std::vector<Double_t> yv_data;
  std::vector<Double_t> zv_data;

  std::vector<std::vector<Double_t>>
      trkMC,
      pgammaMC,
      clusterMC;

  std::vector<Int_t> ivTmp;
  std::unordered_map<Int_t, Int_t> mapTmp;

  // Error codes for different hypotheses
  std::map<KLOE::HypothesisCode, ErrorHandling::ErrorCodes> hypoMap;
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
      kaonTimesSignalKinFit,
      kaonTimesFourPiRecRec,
      kaonTimesFourPiBoostRec,
      kaonTimesFourPiRecBoost,
      kaonTimesFourPiBoostBoost,
      kaonTimesFourPiFitBoost,
      kaonTimesFourPiBoostFit,
      kaonTimesFourPiFitFit,
      kaonTimesThreePi0,
      kaonTimesThreePi0Fit;

  // Auxiliary reconstruction of Kneutral with 6 gammas (for studies)
  KLOE::kaonNeutral KnerecSix, KnerecSixFourTaken;
  std::vector<KLOE::neutralParticle> photonFourMomSix(6), photonFourMomSixFourTaken(6);
  std::vector<Int_t> bestIndicesSix;

  // AnalysisSegments initialization
  AnalysisSegments analysisSegments(dataAccess, baseKin, Obj, logger);

  while (dataAccess.Next())
  {
    // Here you would process each entry in the tree.
    // For example, you can read values from the tree and perform calculations.
    // This is a placeholder for your actual analysis logic.
    NeutralStageResults neutralStages;
    errorCode = ErrorHandling::ErrorCodes::NO_ERROR;
    Bool_t noError = true;
    Bool_t cutCombined = false, passed = false, hasOne = false, hasTwo = false, badMcTruth = false;
    KnerecSix.total = std::vector<Double_t>(10, 0.);
    KnerecSixFourTaken.total = std::vector<Double_t>(10, 0.);
    photonFourMomSix = std::vector<KLOE::neutralParticle>(6, KLOE::neutralParticle());
    photonFourMomSixFourTaken = std::vector<KLOE::neutralParticle>(6, KLOE::neutralParticle());
    baseKin.resize();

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

        // Znajdź liczbę zdarzeń w tym pliku
        TObjArray *files = chain.GetListOfFiles();
        TIter it(files);
        TChainElement *el = nullptr;
        while ((el = (TChainElement *)it()))
        {
          if (std::string(el->GetTitle()) == currentInputFile)
          {
            currentFileEvents = el->GetEntries();
            writer.SetCurrentInputFile(currentInputFile, currentFileEvents, luminosityPerEvent);
            break;
          }
        }
      }
    }

    // Local variables for reference
    Int_t nv_local = dataAccess.GetNV();
    Int_t ntv_local = dataAccess.GetNTV();
    Int_t mode_local = mode;

    // Copy data to local arrays for indices
    iv_data = dataAccess.GetIv();
    curv_data.assign(dataAccess.GetCurv().begin(), dataAccess.GetCurv().end());
    phiv_data.assign(dataAccess.GetPhiv().begin(), dataAccess.GetPhiv().end());
    cotv_data.assign(dataAccess.GetCotv().begin(), dataAccess.GetCotv().end());
    xv_data.assign(dataAccess.GetXv().begin(), dataAccess.GetXv().end());
    yv_data.assign(dataAccess.GetYv().begin(), dataAccess.GetYv().end());
    zv_data.assign(dataAccess.GetZv().begin(), dataAccess.GetZv().end());

    baseKin.pxtv.assign(dataAccess.GetPxtv().begin(), dataAccess.GetPxtv().end());
    baseKin.pytv.assign(dataAccess.GetPytv().begin(), dataAccess.GetPytv().end());
    baseKin.pztv.assign(dataAccess.GetPztv().begin(), dataAccess.GetPztv().end());
    baseKin.vtxcov[0].assign(dataAccess.GetVtxCov1().begin(), dataAccess.GetVtxCov1().end());
    baseKin.vtxcov[1].assign(dataAccess.GetVtxCov2().begin(), dataAccess.GetVtxCov2().end());
    baseKin.vtxcov[2].assign(dataAccess.GetVtxCov3().begin(), dataAccess.GetVtxCov3().end());
    baseKin.vtxcov[3].assign(dataAccess.GetVtxCov4().begin(), dataAccess.GetVtxCov4().end());
    baseKin.vtxcov[4].assign(dataAccess.GetVtxCov5().begin(), dataAccess.GetVtxCov5().end());
    baseKin.vtxcov[5].assign(dataAccess.GetVtxCov6().begin(), dataAccess.GetVtxCov6().end());

    baseKin.ntmc = dataAccess.GetNTMC();
    baseKin.nvtxmc = dataAccess.GetNVtxMC();
    baseKin.nclu = dataAccess.GetNClu();
    baseKin.ntcl = dataAccess.GetNTCl();

    baseKin.pidmc.assign(dataAccess.GetPidMC().begin(), dataAccess.GetPidMC().end());
    baseKin.vtxmc.assign(dataAccess.GetVtxMC().begin(), dataAccess.GetVtxMC().end());
    baseKin.mother.assign(dataAccess.GetMother().begin(), dataAccess.GetMother().end());
    baseKin.xvmc.assign(dataAccess.GetXvMC().begin(), dataAccess.GetXvMC().end());
    baseKin.yvmc.assign(dataAccess.GetYvMC().begin(), dataAccess.GetYvMC().end());
    baseKin.zvmc.assign(dataAccess.GetZvMC().begin(), dataAccess.GetZvMC().end());
    baseKin.pxmc.assign(dataAccess.GetPxMC().begin(), dataAccess.GetPxMC().end());
    baseKin.pymc.assign(dataAccess.GetPyMC().begin(), dataAccess.GetPyMC().end());
    baseKin.pzmc.assign(dataAccess.GetPzMC().begin(), dataAccess.GetPzMC().end());

    baseKin.Asstr.assign(dataAccess.GetAssTr().begin(), dataAccess.GetAssTr().end());
    baseKin.Asscl.assign(dataAccess.GetAssCl().begin(), dataAccess.GetAssCl().end());
    baseKin.Assleng.assign(dataAccess.GetAssLenG().begin(), dataAccess.GetAssLenG().end());

    baseKin.bhabha_vtx = {dataAccess.GetBx(), dataAccess.GetBy(), dataAccess.GetBz()};
    baseKin.bhabha_mom = {dataAccess.GetBpx(), dataAccess.GetBpy(),
                          dataAccess.GetBpz(), dataAccess.GetBRoots()};
    baseKin.bhabha_mom_err = {dataAccess.GetBpxErr(), dataAccess.GetBpyErr(),
                              dataAccess.GetBpzErr(), dataAccess.GetBRootsErr()};

    baseKin.cluster[0].assign(dataAccess.GetXCl().begin(), dataAccess.GetXCl().end());
    baseKin.cluster[1].assign(dataAccess.GetYCl().begin(), dataAccess.GetYCl().end());
    baseKin.cluster[2].assign(dataAccess.GetZCl().begin(), dataAccess.GetZCl().end());
    baseKin.cluster[3].assign(dataAccess.GetTCl().begin(), dataAccess.GetTCl().end());
    baseKin.cluster[4].assign(dataAccess.GetEneCl().begin(), dataAccess.GetEneCl().end());

    // Transverse momenta of the two charged pions
    Double_t pT1 = 0, pT2 = 0;

    if (MonteCarloInitAnalysis)
    {
      // Set the MC flag to indicate this is a Monte Carlo event
      baseKin.mcflag = 1;
      analysisSegments.MCTruthClassification();
      MctruthCounter(baseKin.mctruth, mctruth_num);
      
      // Collect generated variables for the current event
      errorCode = analysisSegments.GeneratedVariablesFetch(kaonTimesMC, nPhotons);
      KLOE::channEventCount[baseKin.mctruth]++;

    }
    else
    {
      kaonTimesMC = KLOE::KaonProperTimes();
    }

    mctruth = baseKin.mctruth;
    if (errorCode != ErrorHandling::ErrorCodes::NO_ERROR)
    {
      LOG_PHYSICS_ERROR(logger, errorCode, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
      noError = false;
      passed = MonteCarloInitAnalysis && mctruth == mctruthSignal;
      if (passed)
        goto skipEvent;
      ++show_progress;
      continue;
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
    // --------------------------------------------------------------------------------

    // Preselection: check for neutral clusters with required properties
    neutralStages.preselection = analysisSegments.NeutralPartPreselectionChecks(nPhotons, minClusterEnergy);
    if (neutralStages.preselection.status != StageStatus::PASSED)
    {
      errorCode = neutralStages.preselection.error;
      LOG_PHYSICS_ERROR(logger, errorCode, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
      noError = false;
      passed = MonteCarloInitAnalysis && mctruth == mctruthSignal;
      if (passed)
        goto skipEvent;
      ++show_progress;
      continue;
    }

    neutralStages.sixGamma = analysisSegments.ReconstructSixGamma(neutRec, KnerecSix, photonFourMomSix);
    if (trilaterationKinFit)
    {
      neutralStages.fourGammaFit = analysisSegments.ReconstructFourGamma(trilatKinFitObj);
      if (neutralStages.fourGammaFit.status != StageStatus::PASSED)
        LOG_PHYSICS_ERROR(logger, neutralStages.fourGammaFit.error, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
      neutralStages.sixGammaWithFourTaken = analysisSegments.ReconstructSixGammaWithFourTaken(
          neutRec, neutralStages.fourGammaFit, KnerecSixFourTaken, photonFourMomSixFourTaken);
      if (neutralStages.sixGammaWithFourTaken.status == StageStatus::ERROR)
        LOG_PHYSICS_ERROR(logger, neutralStages.sixGammaWithFourTaken.error, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
    }

    if (neutralStages.sixGamma.status != StageStatus::PASSED)
    {
      errorCode = neutralStages.sixGamma.error;
      LOG_PHYSICS_ERROR(logger, errorCode, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
      noError = false;
      passed = MonteCarloInitAnalysis && mctruth == mctruthSignal;
      if (passed)
        goto skipEvent;
      ++show_progress;
      continue;
    }
    // -----------------------------------------------------------------------------------

    // Check if there is at least one vertex with two attached oppositely charged tracks
    baseKin.chargedVtxList = AuxiliaryMethods::CheckVtxWithTwoTracks(dataAccess.GetIv());

    if (hypoCode == KLOE::HypothesisCode::SIGNAL || hypoCode == KLOE::HypothesisCode::THREE_PI0 || hypoCode == KLOE::HypothesisCode::SEMILEPTONIC)
    {
      if (errorCode != ErrorHandling::ErrorCodes::NO_ERROR)
      {
        LOG_PHYSICS_ERROR(logger, errorCode, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
        noError = false;

        if (mctruth == mctruthSignal)
        {
          passed = true;
          mctruth = -1;

          goto skipEvent;
        }
        else
        {
          ++show_progress;
          continue;
        }
      }
      else
      {
        if (errorCode != ErrorHandling::ErrorCodes::NO_ERROR)
        {
          LOG_PHYSICS_ERROR(logger, errorCode, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
          noError = false;

          baseKin.TrcSumTriangle = -999.;

          if (mctruth == mctruthSignal)
          {
            passed = true;
            mctruth = -1;

            goto skipEvent;
          }
          else
          {
            ++show_progress;
            continue;
          }
        }
        else
        {
          if (baseKin.neutralCluList.size() >= 6)
          {
            // 4 clusters chosen with the trilateration + 2 remaining clusters
            // To keep the statistical independence of the samples

            if (errorCode != ErrorHandling::ErrorCodes::NO_ERROR)
            {
              if (false)//hypoCode == KLOE::HypothesisCode::THREE_PI0)
              {
                noError = false;
                if (mctruth == mctruthSignal)
                {
                  passed = true;
                  mctruth = -1;
                  goto skipEvent;
                }
                else
                {
                  ++show_progress;
                  continue;
                }
              }

            }
            else
            {
              genVarClassifier.MCvsReconstructedClustersComparator(baseKin.neutralCluList, baseKin.g6takenSix, dataAccess.GetPNum1(), baseKin.ntmc, dataAccess.GetMother(), dataAccess.GetVtxMC(), dataAccess.GetPidMC(), dataAccess.GetKine(), dataAccess.GetKinMom(), baseKin.goodClustersSix);
            }
            
          }
          else
          {
            // This branch should not be reached for THREE_PI0 because FindNeutralCluster
            // already requires >= 6 clusters with E > 20 MeV. Guard it defensively.
            if (false)//hypoCode == KLOE::HypothesisCode::THREE_PI0)
            {
              noError = false;
              if (mctruth == mctruthSignal)
              {
                passed = true;
                mctruth = -1;
                goto skipEvent;
              }
              else
              {
                ++show_progress;
                continue;
              }
            }

            baseKin.bestError = 999999.;
            KnerecSix.total = std::vector<Double_t>(10, 0.);
            photonFourMomSix = std::vector<KLOE::neutralParticle>(6, KLOE::neutralParticle());
          }
          ///////////////////////////////////////////////////////////////////

          // Signal Global Kinematic Fit
          std::vector<Double_t>
              trackParameters[2],
              trackParametersErr[2],
              clusterChosen[4],
              chargedVtx,
              chargedVtxErr,
              neuVtx,
              neuVtxErr,
              bhabhaVtxErr;

          trackParameters[0].push_back(baseKin.trknew[0][0]);
          trackParameters[0].push_back(baseKin.trknew[0][1]);
          trackParameters[0].push_back(baseKin.trknew[0][2]);
          trackParameters[1].push_back(baseKin.trknew[1][0]);
          trackParameters[1].push_back(baseKin.trknew[1][1]);
          trackParameters[1].push_back(baseKin.trknew[1][2]);

          trackParametersErr[0].push_back(std::pow(1.5, 2) / 2.0);
          trackParametersErr[0].push_back(std::pow(1.5, 2) / 2.0);
          trackParametersErr[0].push_back(std::pow(1.8, 2) / 2.0);
          trackParametersErr[1].push_back(std::pow(1.5, 2) / 2.0);
          trackParametersErr[1].push_back(std::pow(1.5, 2) / 2.0);
          trackParametersErr[1].push_back(std::pow(1.8, 2) / 2.0);

          for (Int_t k = 0; k < 4; k++)
          {
            clusterChosen[k].push_back(dataAccess.GetXCl()[baseKin.neutralCluList[baseKin.g4takenTriKinFit[k]] - 1]);
            clusterChosen[k].push_back(dataAccess.GetYCl()[baseKin.neutralCluList[baseKin.g4takenTriKinFit[k]] - 1]);
            clusterChosen[k].push_back(dataAccess.GetZCl()[baseKin.neutralCluList[baseKin.g4takenTriKinFit[k]] - 1]);
            clusterChosen[k].push_back(dataAccess.GetTCl()[baseKin.neutralCluList[baseKin.g4takenTriKinFit[k]] - 1]);
            clusterChosen[k].push_back(dataAccess.GetEneCl()[baseKin.neutralCluList[baseKin.g4takenTriKinFit[k]] - 1]);
          }

          for (Int_t k = 6; k < 9; k++)
          {
            chargedVtx.push_back(baseKin.Kchboostnew[k]);
          }

          chargedVtxErr.push_back(std::sqrt(baseKin.vtxcov[0][baseKin.vtaken[0]]));
          chargedVtxErr.push_back(std::sqrt(baseKin.vtxcov[3][baseKin.vtaken[0]]));
          chargedVtxErr.push_back(std::sqrt(baseKin.vtxcov[5][baseKin.vtaken[0]]));

          for (Int_t k = 6; k < 9; k++)
          {
            neuVtx.push_back(baseKin.Knerec[k]);
          }

          neuVtxErr.push_back(0.523);
          neuVtxErr.push_back(0.520);
          neuVtxErr.push_back(1.334);

          // bhabha_vtx errors from the data access
          bhabhaVtxErr.push_back(std::sqrt(std::pow(dataAccess.GetBxErr(), 2) + std::pow(dataAccess.GetBlumx(), 2)));
          bhabhaVtxErr.push_back(dataAccess.GetByErr());
          bhabhaVtxErr.push_back(std::sqrt(std::pow(dataAccess.GetBzErr(), 2) + std::pow(dataAccess.GetBlumz(), 2)));

          if (signalKinFit)
          {
            signalKinFitObj.SetParameters(trackParameters, trackParametersErr, clusterChosen, chargedVtx, chargedVtxErr, baseKin.bhabha_mom, baseKin.bhabha_mom_err, neuVtx, neuVtxErr, baseKin.bhabha_vtx, bhabhaVtxErr);
            errorCode = signalKinFitObj.Reconstruct();
            signalKinFitObj.GetResults(baseKin.ParamSignal,
                                       baseKin.ErrorsSignal,
                                       baseKin.ParamSignalFit,
                                       baseKin.ErrorsSignalFit,
                                       baseKin.trkFit,
                                       baseKin.KchrecFit,
                                       baseKin.KchboostFit,
                                       baseKin.ipFit,
                                       baseKin.photonFit,
                                       baseKin.KnerecFit,
                                       baseKin.KnereclorFit,
                                       baseKin.Chi2SignalKinFit,
                                       baseKin.pullsSignalFit);

            for (Int_t i = 0; i < nPhotons; i++)
            {
              photons[i].FillFourMom(baseKin.photonFit[i][0],
                                     baseKin.photonFit[i][1],
                                     baseKin.photonFit[i][2],
                                     baseKin.photonFit[i][3]);

              photons[i].fourPos[0] = baseKin.photonFit[i][4];
              photons[i].fourPos[1] = baseKin.photonFit[i][5];
              photons[i].fourPos[2] = baseKin.photonFit[i][6];
              photons[i].fourPos[3] = baseKin.photonFit[i][7];
            }

            std::vector<Int_t> bestPairingIndex, bestPairingIndexNeutral, bestPairingIndexCharged;

            neutRec.PhotonPairingToPi0(photons, bestPairingIndex);
            neutRec.Pi0Reconstruction(pions);

            for (Int_t i = 0; i < 4; i++)
            {
              baseKin.pi01Fit[i] = pions[0].fourMom[i];
              baseKin.pi02Fit[i] = pions[1].fourMom[i];
            }

            baseKin.pi01Fit[4] = pions[0].totalMomentum;
            baseKin.pi01Fit[5] = pions[0].mass;

            baseKin.pi02Fit[4] = pions[1].totalMomentum;
            baseKin.pi02Fit[5] = pions[1].mass;
            ///////////////////////////////////////////////////////////////////
          }

          // Go to Kaon CM frame to get the proper time
          baseKin.Knereclor[0] = baseKin.bhabha_mom[0] - baseKin.Kchboostnew[0];
          baseKin.Knereclor[1] = baseKin.bhabha_mom[1] - baseKin.Kchboostnew[1];
          baseKin.Knereclor[2] = baseKin.bhabha_mom[2] - baseKin.Kchboostnew[2];
          baseKin.Knereclor[3] = baseKin.bhabha_mom[3] - baseKin.Kchboostnew[3];
          baseKin.Knereclor[4] = std::sqrt(std::pow(baseKin.Knereclor[0], 2) + std::pow(baseKin.Knereclor[1], 2) + std::pow(baseKin.Knereclor[2], 2));
          baseKin.Knereclor[5] = PhysicsConstants::mK0;
          baseKin.Knereclor[6] = baseKin.Knerec[6];
          baseKin.Knereclor[7] = baseKin.Knerec[7];
          baseKin.Knereclor[8] = baseKin.Knerec[8];

          std::vector<Double_t>
              kaonChMomRec = {baseKin.Kchrecnew[0], baseKin.Kchrecnew[1], baseKin.Kchrecnew[2], baseKin.Kchrecnew[3]},
              kaonChMomBoost = {baseKin.Kchboostnew[0], baseKin.Kchboostnew[1], baseKin.Kchboostnew[2], baseKin.Kchboostnew[3]},
              kaonChMomSignalKinFit = {baseKin.KchboostFit[0], baseKin.KchboostFit[1], baseKin.KchboostFit[2], baseKin.KchboostFit[3]},
              kaonChPos = {baseKin.Kchboostnew[6], baseKin.Kchboostnew[7], baseKin.Kchboostnew[8]},
              kaonChPosSignalKinFit = {baseKin.KchboostFit[6], baseKin.KchboostFit[7], baseKin.KchboostFit[8]},
              kaonNeMomRec = {baseKin.Knerec[0], baseKin.Knerec[1], baseKin.Knerec[2], baseKin.Knerec[3]},
              kaonNeMomLor = {baseKin.Knereclor[0], baseKin.Knereclor[1], baseKin.Knereclor[2], baseKin.Knereclor[3]},
              kaonNeMomSignalKinFit = {baseKin.KnerecFit[0], baseKin.KnerecFit[1], baseKin.KnerecFit[2], baseKin.KnerecFit[3]},
              kaonNeMomTriKinFit = {baseKin.KnetriKinFit[0], baseKin.KnetriKinFit[1], baseKin.KnetriKinFit[2], baseKin.KnetriKinFit[3]},
              kaonNePos = {baseKin.Knerec[6], baseKin.Knerec[7], baseKin.Knerec[8]},
              kaonNePosSignalKinFit = {baseKin.KnerecFit[6], baseKin.KnerecFit[7], baseKin.KnerecFit[8]},
              kaonNePosTriKinFit = {baseKin.KnetriKinFit[6], baseKin.KnetriKinFit[7], baseKin.KnetriKinFit[8]},
              ipPos = {baseKin.ipnew[0], baseKin.ipnew[1], baseKin.ipnew[2]},
              ipPosSignalKinFit = {baseKin.ipFit[0], baseKin.ipFit[1], baseKin.ipFit[2]},
              ipPosTriKinFit = {baseKin.ipTriKinFit[0], baseKin.ipTriKinFit[1], baseKin.ipTriKinFit[2]};

          kaonTimesTriangleRecRec = Obj.CalculateKaonProperTimes(kaonChMomRec, kaonChPos, kaonNeMomRec, kaonNePos, ipPos);

          kaonTimesTriangleBoostRec = Obj.CalculateKaonProperTimes(kaonChMomBoost, kaonChPos, kaonNeMomRec, kaonNePos, ipPos);

          kaonTimesTriangleRecLor = Obj.CalculateKaonProperTimes(kaonChMomRec, kaonChPos, kaonNeMomLor, kaonNePos, ipPos);

          kaonTimesTriangleBoostLor = Obj.CalculateKaonProperTimes(kaonChMomBoost, kaonChPos, kaonNeMomLor, kaonNePos, ipPos);

          kaonTimesRecTriKinFit = Obj.CalculateKaonProperTimes(kaonChMomRec, kaonChPos, kaonNeMomTriKinFit, kaonNePosTriKinFit, ipPosTriKinFit);

          kaonTimesBoostTriKinFit = Obj.CalculateKaonProperTimes(kaonChMomBoost, kaonChPos, kaonNeMomTriKinFit, kaonNePosTriKinFit, ipPosTriKinFit);

          kaonTimesSignalKinFit = Obj.CalculateKaonProperTimes(kaonChMomSignalKinFit, kaonChPosSignalKinFit, kaonNeMomSignalKinFit, kaonNePosSignalKinFit, ipPosSignalKinFit);

          // Additional Omega-Pi0 fit for better bkg rejection
          if (omegaKinFit)
          {
            trackParameters[0].clear();
            trackParameters[1].clear();
            trackParametersErr[0].clear();
            trackParametersErr[1].clear();

            trackParameters[0].resize(0);
            trackParameters[1].resize(0);
            trackParametersErr[0].resize(0);
            trackParametersErr[1].resize(0);

            trackParameters[0].push_back(baseKin.trkClosest[0][0]);
            trackParameters[0].push_back(baseKin.trkClosest[0][1]);
            trackParameters[0].push_back(baseKin.trkClosest[0][2]);
            trackParameters[1].push_back(baseKin.trkClosest[1][0]);
            trackParameters[1].push_back(baseKin.trkClosest[1][1]);
            trackParameters[1].push_back(baseKin.trkClosest[1][2]);

            trackParametersErr[0].push_back(std::pow(1.5, 2) / 2.0);
            trackParametersErr[0].push_back(std::pow(1.5, 2) / 2.0);
            trackParametersErr[0].push_back(std::pow(1.8, 2) / 2.0);
            trackParametersErr[1].push_back(std::pow(1.5, 2) / 2.0);
            trackParametersErr[1].push_back(std::pow(1.5, 2) / 2.0);
            trackParametersErr[1].push_back(std::pow(1.8, 2) / 2.0);

            std::vector<Double_t> omegaVtx = {baseKin.KchrecClosest[6],
                                              baseKin.KchrecClosest[7],
                                              baseKin.KchrecClosest[8]},
                                  omegaVtxErr = {std::sqrt(baseKin.vtxcov[0][baseKin.vtakenClosest[0]]),
                                                 std::sqrt(baseKin.vtxcov[3][baseKin.vtakenClosest[0]]),
                                                 std::sqrt(baseKin.vtxcov[5][baseKin.vtakenClosest[0]])};

            omegaKinFitObj.SetParameters(trackParameters, trackParametersErr, clusterChosen, baseKin.bhabha_mom, baseKin.bhabha_mom_err, chargedVtx, chargedVtxErr, omegaVtx, omegaVtxErr);
            errorCode = omegaKinFitObj.Reconstruct();
            omegaKinFitObj.GetResults(baseKin.ParamOmega,
                                      baseKin.ErrorsOmega,
                                      baseKin.ParamOmegaFit,
                                      baseKin.ErrorsOmegaFit,
                                      baseKin.trkOmegaFit,
                                      baseKin.ipOmegaFit,
                                      baseKin.photonOmegaFit,
                                      baseKin.omegaFit,
                                      baseKin.pi0OmegaFit,
                                      baseKin.phiOmegaFit,
                                      baseKin.Chi2OmegaKinFit,
                                      baseKin.pullsOmegaFit);
          }

          if (pmKinFit)
          {
            trackParameters[0].clear();
            trackParameters[1].clear();
            trackParametersErr[0].clear();
            trackParametersErr[1].clear();

            trackParameters[0].resize(0);
            trackParameters[1].resize(0);
            trackParametersErr[0].resize(0);
            trackParametersErr[1].resize(0);

            trackParameters[0].push_back(baseKin.trknew[0][0]);
            trackParameters[0].push_back(baseKin.trknew[0][1]);
            trackParameters[0].push_back(baseKin.trknew[0][2]);
            trackParameters[1].push_back(baseKin.trknew[1][0]);
            trackParameters[1].push_back(baseKin.trknew[1][1]);
            trackParameters[1].push_back(baseKin.trknew[1][2]);

            trackParametersErr[0].push_back(std::pow(1.5, 2) / 2.0);
            trackParametersErr[0].push_back(std::pow(1.5, 2) / 2.0);
            trackParametersErr[0].push_back(std::pow(1.8, 2) / 2.0);
            trackParametersErr[1].push_back(std::pow(1.5, 2) / 2.0);
            trackParametersErr[1].push_back(std::pow(1.5, 2) / 2.0);
            trackParametersErr[1].push_back(std::pow(1.8, 2) / 2.0);

            chargedVtx = {baseKin.Kchrecnew[6],
                          baseKin.Kchrecnew[7],
                          baseKin.Kchrecnew[8]};

            chargedVtxErr = {std::sqrt(baseKin.vtxcov[0][baseKin.vtaken[0]]),
                             std::sqrt(baseKin.vtxcov[3][baseKin.vtaken[0]]),
                             std::sqrt(baseKin.vtxcov[5][baseKin.vtaken[0]])};

            pmKinFitObj.SetParameters(trackParameters, trackParametersErr, chargedVtx, chargedVtxErr, baseKin.bhabha_mom, baseKin.bhabha_mom_err, baseKin.bhabha_vtx, bhabhaVtxErr);
            errorCode = pmKinFitObj.Reconstruct();
            pmKinFitObj.GetResults(baseKin.ParamPM,
                                   baseKin.ErrorsPM,
                                   baseKin.ParamPMFit,
                                   baseKin.ErrorsPMFit,
                                   baseKin.trkPMFit,
                                   baseKin.KchrecPMFit,
                                   baseKin.KchboostPMFit,
                                   baseKin.ipPMFit,
                                   baseKin.phiPMMomFit,
                                   baseKin.Chi2PMKinFit,
                                   baseKin.pullsPMFit);

            std::vector<double> gammaMomPMFit[4];
            gammaMomPMFit[0].resize(8);
            gammaMomPMFit[1].resize(8);
            gammaMomPMFit[2].resize(8);
            gammaMomPMFit[3].resize(8);

            errorCode = TriangleRec(baseKin.g4takenTriKinFit, baseKin.cluster, baseKin.neutralCluList, baseKin.phiPMMomFit, baseKin.KchboostPMFit, baseKin.ipPMFit, baseKin.KnerecPMFit, gammaMomPMFit, baseKin.minv4gamPMFit, baseKin.trcfinalPMFit, logger);

            baseKin.gammaMomPMFit1.assign(gammaMomPMFit[0].begin(), gammaMomPMFit[0].end());
            baseKin.gammaMomPMFit2.assign(gammaMomPMFit[1].begin(), gammaMomPMFit[1].end());
            baseKin.gammaMomPMFit3.assign(gammaMomPMFit[2].begin(), gammaMomPMFit[2].end());
            baseKin.gammaMomPMFit4.assign(gammaMomPMFit[3].begin(), gammaMomPMFit[3].end());

            // Pairing of photons to pions and pion reconstruction
            for (Int_t i = 0; i < nPhotons; i++)
            {
              photons[i].FillFourMom(gammaMomPMFit[i][0],
                                     gammaMomPMFit[i][1],
                                     gammaMomPMFit[i][2],
                                     gammaMomPMFit[i][3]);
            }

            std::vector<Int_t> bestPairingIndex1;

            neutRec.PhotonPairingToPi0(photons, bestPairingIndex1);
            neutRec.Pi0Reconstruction(pions);

            for (Int_t i = 0; i < 4; i++)
            {
              baseKin.pi01PMFit[i] = pions[0].fourMom[i];
              baseKin.pi02PMFit[i] = pions[1].fourMom[i];
            }

            baseKin.pi01PMFit[4] = pions[0].totalMomentum;
            baseKin.pi01PMFit[5] = pions[0].mass;

            baseKin.pi02PMFit[4] = pions[1].totalMomentum;
            baseKin.pi02PMFit[5] = pions[1].mass;
            ///////////////////////////////////////////////////////////////////

            if (neuKinFit)
            {
              for (Int_t k = 0; k < 4; k++)
              {
                clusterChosen[k].clear();

                clusterChosen[k].push_back(dataAccess.GetXCl()[baseKin.neutralCluList[baseKin.g4takenTriKinFit[k]] - 1]);
                clusterChosen[k].push_back(dataAccess.GetYCl()[baseKin.neutralCluList[baseKin.g4takenTriKinFit[k]] - 1]);
                clusterChosen[k].push_back(dataAccess.GetZCl()[baseKin.neutralCluList[baseKin.g4takenTriKinFit[k]] - 1]);
                clusterChosen[k].push_back(dataAccess.GetTCl()[baseKin.neutralCluList[baseKin.g4takenTriKinFit[k]] - 1]);
                clusterChosen[k].push_back(dataAccess.GetEneCl()[baseKin.neutralCluList[baseKin.g4takenTriKinFit[k]] - 1]);
              }

              for (Int_t k = 6; k < 9; k++)
              {
                neuVtx.clear();
                neuVtx.push_back(baseKin.KnerecPMFit[k]);
              }

              neuVtxErr.clear();
              neuVtxErr.push_back(0.523);
              neuVtxErr.push_back(0.520);
              neuVtxErr.push_back(1.334);

              // bhabha_vtx errors from the data access
              bhabhaVtxErr.clear();
              bhabhaVtxErr.push_back(std::sqrt(std::pow(dataAccess.GetBxErr(), 2) + std::pow(dataAccess.GetBlumx(), 2)));
              bhabhaVtxErr.push_back(dataAccess.GetByErr());
              bhabhaVtxErr.push_back(std::sqrt(std::pow(dataAccess.GetBzErr(), 2) + std::pow(dataAccess.GetBlumz(), 2)));

              neutralKinFitObj.SetParameters(clusterChosen, baseKin.bhabha_mom, baseKin.bhabha_mom_err, neuVtx, neuVtxErr, baseKin.bhabha_vtx, bhabhaVtxErr);
              errorCode = neutralKinFitObj.Reconstruct();
              neutralKinFitObj.GetResults(baseKin.ParamNeutral,
                                          baseKin.ErrorsNeutral,
                                          baseKin.ParamNeutralFit,
                                          baseKin.ErrorsNeutralFit,
                                          baseKin.ipNeuFit,
                                          baseKin.photonNeutralFit,
                                          baseKin.KnerecNeuFit,
                                          baseKin.KnereclorNeutralFit,
                                          baseKin.phiNeuMomFit,
                                          baseKin.Chi2NeuKinFit,
                                          baseKin.pullsNeutralFit);

              // Pairing of photons to pions and pion reconstruction
              for (Int_t i = 0; i < nPhotons; i++)
              {
                photons[i].FillFourMom(baseKin.photonNeutralFit[i][0],
                                       baseKin.photonNeutralFit[i][1],
                                       baseKin.photonNeutralFit[i][2],
                                       baseKin.photonNeutralFit[i][3]);
              }

              std::vector<Int_t> bestPairingIndex1;

              neutRec.PhotonPairingToPi0(photons, bestPairingIndex1);
              neutRec.Pi0Reconstruction(pions);

              for (Int_t i = 0; i < 4; i++)
              {
                baseKin.pi01NeuFit[i] = pions[0].fourMom[i];
                baseKin.pi02NeuFit[i] = pions[1].fourMom[i];
              }

              baseKin.pi01NeuFit[4] = pions[0].totalMomentum;
              baseKin.pi01NeuFit[5] = pions[0].mass;

              baseKin.pi02NeuFit[4] = pions[1].totalMomentum;
              baseKin.pi02NeuFit[5] = pions[1].mass;
              ///////////////////////////////////////////////////////////////////
            }
          }

          if (errorCode != ErrorHandling::ErrorCodes::NO_ERROR)
          {
            LOG_PHYSICS_ERROR(logger, errorCode, mctruth, ErrorHandling::LogFiles::LogType::ERROR);
            noError = false;

            TrcSum = -999.;

            if (mctruth == mctruthSignal)
            {
              passed = true;
              mctruth = -1;
            }
            {
              ++show_progress;
              continue;
            }
          }
          else
          {
            for (Int_t iter = 0; iter < cutter.GetCuts().size(); iter++)
              if (!cutter.PassCut(iter))
              {
                switch (iter)
                {
                case 0:
                {
                  baseKin.cut = Int_t(ErrorHandling::ErrorCodes::CUT_CHI2_SIGNAL);
                  break;
                }
                case 1:
                {
                  baseKin.cut = Int_t(ErrorHandling::ErrorCodes::CUT_INV_MASS_KCH);
                  break;
                }
                case 2:
                {
                  baseKin.cut = Int_t(ErrorHandling::ErrorCodes::CUT_COMB_MPI0);
                  break;
                }
                case 3:
                {
                  baseKin.cut = Int_t(ErrorHandling::ErrorCodes::CUT_COMB_MPI0);
                  break;
                }
                }

                if (mctruth == mctruthSignal)
                {
                  passed = true;
                  mctruth = 0;
                }

                break;
              }
          }
        }
      }

      cutter.UpdateStats(mctruthForCutStats);
    }

  // All mctruth = 1 with errors appear here
  skipEvent:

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

      baseKin.eclstream.assign(dataAccess.GetEclStream().begin(), dataAccess.GetEclStream().end());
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
      baseKin.Asscl.assign(dataAccess.GetAssCl().begin(), dataAccess.GetAssCl().end());
      baseKin.Asstr.assign(dataAccess.GetAssTr().begin(), dataAccess.GetAssTr().end());
      baseKin.Xcl.assign(dataAccess.GetXCl().begin(), dataAccess.GetXCl().end());
      baseKin.Ycl.assign(dataAccess.GetYCl().begin(), dataAccess.GetYCl().end());
      baseKin.Zcl.assign(dataAccess.GetZCl().begin(), dataAccess.GetZCl().end());
      baseKin.Tcl.assign(dataAccess.GetTCl().begin(), dataAccess.GetTCl().end());
      baseKin.Enecl.assign(dataAccess.GetEneCl().begin(), dataAccess.GetEneCl().end());
      baseKin.Assleng.assign(dataAccess.GetAssLenG().begin(), dataAccess.GetAssLenG().end());
      // -------------------------------------------------------------------------------------
      // Charged decay data
      baseKin.nv = dataAccess.GetNV();
      baseKin.ntv = dataAccess.GetNTV();
      baseKin.iv.assign(dataAccess.GetIv().begin(), dataAccess.GetIv().end());
      baseKin.Curv.assign(dataAccess.GetCurv().begin(), dataAccess.GetCurv().end());
      baseKin.Phiv.assign(dataAccess.GetPhiv().begin(), dataAccess.GetPhiv().end());
      baseKin.Cotv.assign(dataAccess.GetCotv().begin(), dataAccess.GetCotv().end());
      baseKin.xv.assign(dataAccess.GetXv().begin(), dataAccess.GetXv().end());
      baseKin.yv.assign(dataAccess.GetYv().begin(), dataAccess.GetYv().end());
      baseKin.zv.assign(dataAccess.GetZv().begin(), dataAccess.GetZv().end());
      // -------------------------------------------------------------------------------------
      // Monte carlo data
      if (MonteCarloInitAnalysis)
      {
        baseKin.ntmc = dataAccess.GetNTMC();
        baseKin.nvtxmc = dataAccess.GetNVtxMC();
        baseKin.vtxmc.assign(dataAccess.GetVtxMC().begin(), dataAccess.GetVtxMC().end());
        baseKin.pidmc.assign(dataAccess.GetPidMC().begin(), dataAccess.GetPidMC().end());
        baseKin.mother.assign(dataAccess.GetMother().begin(), dataAccess.GetMother().end());
        baseKin.xvmc.assign(dataAccess.GetXvMC().begin(), dataAccess.GetXvMC().end());
        baseKin.yvmc.assign(dataAccess.GetYvMC().begin(), dataAccess.GetYvMC().end());
        baseKin.zvmc.assign(dataAccess.GetZvMC().begin(), dataAccess.GetZvMC().end());
        baseKin.pxmc.assign(dataAccess.GetPxMC().begin(), dataAccess.GetPxMC().end());
        baseKin.pymc.assign(dataAccess.GetPyMC().begin(), dataAccess.GetPyMC().end());
        baseKin.pzmc.assign(dataAccess.GetPzMC().begin(), dataAccess.GetPzMC().end());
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
          {"has00", baseKin.has_00},
          {"has000", baseKin.has_000},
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
          {"vtakenClosest", baseKin.vtakenClosest},
          {"vtaken", baseKin.vtaken},
          {"g4takenTriKinFit", baseKin.g4takenTriKinFit},
          {"goodClustersTriKinFit", baseKin.goodClustersTriKinFit},
          {"g4takenTriangle", baseKin.g4takenTriangle},
          {"g6takenSix", baseKin.g6takenSix},
          {"goodClustersSix", baseKin.goodClustersSix},
          {"goodClustersTriangle", baseKin.goodClustersTriangle},
          {"Asstr", baseKin.Asstr},
          {"vtakenElectron", baseKin.vtakenElectron},
          {"vtakenMuon", baseKin.vtakenMuon},
          {"neutralClustersList", baseKin.neutralCluList}};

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
          {"KchrecKS", baseKin.KchrecKS},
          {"trk1KS", baseKin.trkKS[0]},
          {"trk2KS", baseKin.trkKS[1]},
          {"KchrecKL", baseKin.KchrecKL},
          {"trk1KL", baseKin.trkKL[0]},
          {"trk2KL", baseKin.trkKL[1]},
          {"KchboostKS", baseKin.KchboostKS},
          {"KchboostKL", baseKin.KchboostKL},
          {"ipKS", baseKin.ipKS},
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

  // Wyniki
  cutter.CutSummary();

  std::map<ErrorHandling::ErrorCodes, int> physicsErrorCountsPerMctruth[8];

  for (int i = 0; i < 8; ++i)
  {
    physicsErrorCountsPerMctruth[i] = logger.getPhysicsErrorCountsForMctruth(i);
  };

  writer.Close();

  config.setProperty<std::string>("lastUpdate", Obj.getCurrentDate());
  config.setProperty<std::string>("lastScript", "Initial analysis");

  config.saveProperties();

  return 0;
}

void MctruthCounter(Int_t mctruth, UInt_t mctruth_num[8])
{
  switch (mctruth)
  {
  case 0:
    mctruth_num[0]++;
    break;
  case 1:
    mctruth_num[1]++;
    break;
  case 2:
    mctruth_num[2]++;
    break;
  case 3:
    mctruth_num[3]++;
    break;
  case 4:
    mctruth_num[4]++;
    break;
  case 5:
    mctruth_num[5]++;
    break;
  case 6:
    mctruth_num[6]++;
    break;
  case 7:
    mctruth_num[7]++;
    break;
  default:
    std::cerr << "Unknown mctruth value: " << mctruth << std::endl;
  }
}
