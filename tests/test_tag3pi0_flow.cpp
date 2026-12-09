#define BOOST_TEST_MODULE Tag3Pi0FlowTests
#include <boost/test/unit_test.hpp>

#include "../Subanalysis/InitialAnalysis/inc/initialanalysis.hpp"
#include "../Subanalysis/InitialAnalysis/inc/AnalysisSegments.h"
#include "../Subanalysis/CPFit/inc/ClusterBranchReader.h"
#include "../Include/klspm00.hpp"
#include <AnalysisManager.h>
#include <ConfigManager.h>
#include <VariableConfig.h>

#include <TFile.h>
#include <TTree.h>
#include <boost/filesystem.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>

namespace fs = boost::filesystem;

namespace
{
void createInput(const fs::path &path)
{
  TFile file(path.string().c_str(), "RECREATE");
  TTree tree("h1", "synthetic events");
  KLOE::VariableConfig config;
  std::map<TString, std::array<Int_t, 16>> ints;
  std::map<TString, std::array<Float_t, 16>> floats;
  tree.Branch("QuaLv", ints["qualv"].data(), "QuaLv[16]/I");
  for (const auto &key : config.GetAllKeys())
  {
    const auto *info = config.GetVariableInfo(key);
    const std::string name = info->nameV1.Data();
    const std::string dimensions = info->isArray ? "[16]" : "";
    if (info->type == "Int_t")
      tree.Branch(name.c_str(), ints[key].data(), (name + dimensions + "/I").c_str());
    else if (info->type == "Float_t")
      tree.Branch(name.c_str(), floats[key].data(), (name + dimensions + "/F").c_str());
  }

  const double positions[6][3] = {
      {120, 10, 40}, {-130, 30, 50}, {20, 150, 60},
      {40, -110, 80}, {30, 40, 180}, {-40, -50, -140}};
  const double vertex[3] = {10, 20, 30};
  double sum[3] = {};
  for (int i = 0; i < 6; ++i)
  {
    double distance2 = 0.;
    for (int j = 0; j < 3; ++j)
      distance2 += std::pow(positions[i][j] - vertex[j], 2);
    const double distance = std::sqrt(distance2);
    floats["xcl"][i] = positions[i][0];
    floats["ycl"][i] = positions[i][1];
    floats["zcl"][i] = positions[i][2];
    floats["tcl"][i] = 1. + distance / PhysicsConstants::cVel;
    for (int j = 0; j < 3; ++j)
      sum[j] += (positions[i][j] - vertex[j]) / distance;
  }
  const double unitMass = std::sqrt(36. - sum[0]*sum[0] - sum[1]*sum[1] - sum[2]*sum[2]);
  const float energy = (PhysicsConstants::mK0 - 17.2374) / unitMass;
  floats["bpx"][0] = 10.;
  floats["bpy"][0] = 5.;
  floats["bpz"][0] = 5.;
  floats["broots"][0] = 1020.;
  for (const auto &name : {"bxerr", "byerr", "bzerr", "bpxerr", "bpyerr", "bpzerr", "brootserr"})
    floats[name][0] = 1.;
  for (const auto &name : {"vtxcov1", "vtxcov4", "vtxcov6"})
    floats[name][0] = 0.1;
  ints["nrun"][0] = 1;
  for (auto &value : floats["enecl"])
    value = energy;

  ints["nev"][0] = 1;
  ints["nclu"][0] = 4;
  tree.Fill();

  ints["nev"][0] = 2;
  ints["nclu"][0] = 6;
  const auto savedX = floats["xcl"];
  const auto savedY = floats["ycl"];
  const auto savedZ = floats["zcl"];
  const auto savedT = floats["tcl"];
  for (int i = 0; i < 6; ++i)
  {
    floats["xcl"][i] = floats["ycl"][i] = floats["zcl"][i] = 10.;
    floats["tcl"][i] = 5.;
  }
  tree.Fill();
  floats["xcl"] = savedX;
  floats["ycl"] = savedY;
  floats["zcl"] = savedZ;
  floats["tcl"] = savedT;

  ints["nev"][0] = 3;
  tree.Fill();

  ints["nev"][0] = 4;
  ints["nv"][0] = 1;
  ints["ntv"][0] = 2;
  ints["qualv"][0] = 1;
  ints["iv"][0] = ints["iv"][1] = 1;
  floats["curv"][0] = 1.;
  floats["curv"][1] = -1.;
  floats["xv"][0] = 1.;
  const double pionMomentum = std::sqrt(PhysicsConstants::mK0 * PhysicsConstants::mK0 / 4. -
                                         PhysicsConstants::mPiCh * PhysicsConstants::mPiCh);
  floats["pxtv"][0] = pionMomentum;
  floats["pxtv"][1] = -pionMomentum;
  floats["pytv"][0] = floats["pytv"][1] = 10.;
  tree.Fill();

  ints["nev"][0] = 5;
  ints["nv"][0] = 0;
  ints["ntv"][0] = 0;
  for (auto &value : floats["enecl"])
    value = 70.;
  tree.Fill();

  ints["nev"][0] = 6;
  ints["nv"][0] = 1;
  ints["ntv"][0] = 2;
  for (auto &value : floats["enecl"])
    value = energy;
  floats["pxtv"][0] = 150.;
  floats["pxtv"][1] = -150.;
  tree.Fill();
  tree.Write();
}

void checkOutput(const fs::path &path, const std::vector<int> &events,
                 bool fitEnabled = false, bool fourGammaEnabled = false)
{
  TFile file(path.string().c_str(), "READ");
  BOOST_REQUIRE(!file.IsZombie());
  auto *tree = dynamic_cast<TTree *>(file.Get("h1"));
  BOOST_REQUIRE(tree);
  BOOST_REQUIRE_EQUAL(tree->GetEntries(), events.size());

  Int_t nev = 0, neutral = 0, chargedInputs = 0, ks = 0, fourGamma = 0;
  Int_t pairingStatus = 0, fitStatus = 0, fitPairingStatus = 0, allTriangleStatus = 0;
  Int_t triangleStatus = 0, signalStatus = 0;
  Int_t sixFourStatus = 0, sixFourPairStatus = 0;
  std::vector<Double_t> *kaon = nullptr;
  std::vector<Double_t> *fittedParameters = nullptr;
  std::vector<Double_t> *fitErrors = nullptr;
  std::vector<Int_t> *fitPairIndices = nullptr;
  std::vector<Int_t> *pairIndices = nullptr;
  std::vector<Int_t> *sixFourIndices = nullptr;
  std::array<std::vector<Double_t> *, 6> photons = {};
  std::array<std::vector<Double_t> *, 3> pions = {};
  std::array<std::vector<Double_t> *, 6> fittedPhotons = {};
  std::array<std::vector<Double_t> *, 3> fittedPions = {};
  tree->SetBranchAddress("nev", &nev);
  tree->SetBranchAddress("neutralSixGammaStatus", &neutral);
  tree->SetBranchAddress("chargedInputsStatus", &chargedInputs);
  tree->SetBranchAddress("chargedKSStatus", &ks);
  tree->SetBranchAddress("neutralFourGammaFitStatus", &fourGamma);
  tree->SetBranchAddress("KnerecSix", &kaon);
  tree->SetBranchAddress("pairSixPi0Status", &pairingStatus);
  tree->SetBranchAddress("pairSixPi0Indices", &pairIndices);
  tree->SetBranchAddress("threePi0FitStatus", &fitStatus);
  tree->SetBranchAddress("pairThreePi0FitPi0Status", &fitPairingStatus);
  tree->SetBranchAddress("triangleAllStatus", &allTriangleStatus);
  tree->SetBranchAddress("triangleSelectedStatus", &triangleStatus);
  tree->SetBranchAddress("signalFitStatus", &signalStatus);
  tree->SetBranchAddress("neutralSixGammaWithFourTakenStatus", &sixFourStatus);
  tree->SetBranchAddress("pairSixFourTakenPi0Status", &sixFourPairStatus);
  tree->SetBranchAddress("g6takenSixFourTaken", &sixFourIndices);
  tree->SetBranchAddress("threePi0FitFittedParameters", &fittedParameters);
  tree->SetBranchAddress("threePi0FitErrors", &fitErrors);
  tree->SetBranchAddress("pairThreePi0FitPi0Indices", &fitPairIndices);
  for (std::size_t i = 0; i < photons.size(); ++i)
  {
    tree->SetBranchAddress(("photonSix" + std::to_string(i + 1)).c_str(), &photons[i]);
    tree->SetBranchAddress(("threePi0FitPhoton" + std::to_string(i + 1)).c_str(), &fittedPhotons[i]);
  }
  for (std::size_t i = 0; i < pions.size(); ++i)
  {
    tree->SetBranchAddress(("pairSixPi0Pion" + std::to_string(i + 1)).c_str(), &pions[i]);
    tree->SetBranchAddress(("pairThreePi0FitPi0Pion" + std::to_string(i + 1)).c_str(), &fittedPions[i]);
  }
  bool fitPassed = false;
  for (size_t i = 0; i < events.size(); ++i)
  {
    tree->GetEntry(i);
    BOOST_CHECK_EQUAL(nev, events[i]);
    BOOST_CHECK_EQUAL(neutral, 1);
    if (fourGammaEnabled)
      BOOST_CHECK(fourGamma == 1 || fourGamma == 2 || fourGamma == 3);
    else
      BOOST_CHECK_EQUAL(fourGamma, 0);
    BOOST_REQUIRE(kaon);
    BOOST_REQUIRE_EQUAL(kaon->size(), 10);
    for (const auto value : *kaon)
      BOOST_CHECK(std::isfinite(value));
    BOOST_CHECK_CLOSE(kaon->at(5), PhysicsConstants::mK0 - 17.2374, 0.01);
    BOOST_CHECK_EQUAL(chargedInputs, nev == 3 ? 2 : 1);
    BOOST_CHECK_EQUAL(ks, nev == 3 ? 0 : 1);
    BOOST_REQUIRE_EQUAL(pairingStatus, 1);
    BOOST_REQUIRE(pairIndices);
    BOOST_REQUIRE_EQUAL(pairIndices->size(), 6);
    auto sorted = *pairIndices;
    std::sort(sorted.begin(), sorted.end());
    BOOST_REQUIRE(sorted == std::vector<Int_t>({0, 1, 2, 3, 4, 5}));
    for (std::size_t pion = 0; pion < pions.size(); ++pion)
    {
      BOOST_REQUIRE(pions[pion]);
      BOOST_REQUIRE_EQUAL(pions[pion]->size(), 9);
      BOOST_REQUIRE(photons[pairIndices->at(2 * pion)]);
      BOOST_REQUIRE(photons[pairIndices->at(2 * pion + 1)]);
      for (std::size_t component = 0; component < 4; ++component)
        BOOST_CHECK_SMALL(pions[pion]->at(component) -
                              photons[pairIndices->at(2 * pion)]->at(component) -
                              photons[pairIndices->at(2 * pion + 1)]->at(component), 1e-8);
    }
    if (!fitEnabled || nev == 3)
      BOOST_CHECK_EQUAL(fitStatus, 0);
    else
      BOOST_CHECK(fitStatus == 1 || fitStatus == 3);
    fitPassed = fitPassed || fitStatus == 1;
    BOOST_CHECK_EQUAL(fitPairingStatus, fitStatus == 1 ? 1 : 0);
    BOOST_REQUIRE(fittedParameters);
    BOOST_REQUIRE(fitPairIndices);
    if (fitStatus == 1)
    {
      BOOST_CHECK_EQUAL(fittedParameters->size(), 49);
      BOOST_REQUIRE(fitErrors);
      BOOST_REQUIRE_EQUAL(fitErrors->size(), 49);
      BOOST_CHECK_CLOSE(fitErrors->at(43), 0.523, 1e-8);
      BOOST_CHECK_CLOSE(fitErrors->at(44), 0.520, 1e-8);
      BOOST_CHECK_CLOSE(fitErrors->at(45), 1.334, 1e-8);
      BOOST_REQUIRE_EQUAL(fitPairIndices->size(), 6);
      auto sortedFit = *fitPairIndices;
      std::sort(sortedFit.begin(), sortedFit.end());
      BOOST_REQUIRE(sortedFit == std::vector<Int_t>({0, 1, 2, 3, 4, 5}));
      for (std::size_t pion = 0; pion < fittedPions.size(); ++pion)
      {
        BOOST_REQUIRE(fittedPions[pion]);
        BOOST_REQUIRE_EQUAL(fittedPions[pion]->size(), 9);
        BOOST_REQUIRE(fittedPhotons[fitPairIndices->at(2 * pion)]);
        BOOST_REQUIRE(fittedPhotons[fitPairIndices->at(2 * pion + 1)]);
        for (std::size_t component = 0; component < 4; ++component)
          BOOST_CHECK_SMALL(fittedPions[pion]->at(component) -
                                fittedPhotons[fitPairIndices->at(2 * pion)]->at(component) -
                                fittedPhotons[fitPairIndices->at(2 * pion + 1)]->at(component), 1e-8);
      }
    }
    else
      BOOST_CHECK(fitPairIndices->empty());
    if (!fourGammaEnabled || fourGamma != 1 || ks != 1)
      BOOST_CHECK_EQUAL(triangleStatus, 0);
    if (triangleStatus != 1)
      BOOST_CHECK_EQUAL(signalStatus, 0);
    if (fourGamma != 1)
      BOOST_CHECK_EQUAL(sixFourStatus, 0);
    if (sixFourStatus == 1)
    {
      BOOST_REQUIRE(sixFourIndices);
      BOOST_CHECK_EQUAL(sixFourIndices->size(), 6);
      BOOST_CHECK_EQUAL(sixFourPairStatus, 1);
    }
    else
      BOOST_CHECK_EQUAL(sixFourPairStatus, 0);
    if (!fitEnabled || nev == 3)
      BOOST_CHECK_EQUAL(allTriangleStatus, 0);
  }
  if (fitEnabled)
    BOOST_CHECK_MESSAGE(fitPassed, "At least one synthetic event must produce a converged 3pi0 fit");
}
}

BOOST_AUTO_TEST_CASE(neutral_tag_and_charged_selection_are_independent)
{
  const char *properties = std::getenv("KLOE_PROPERTIES_PATH");
  BOOST_REQUIRE(properties);
  const fs::path source(properties);
  const fs::path tmp = fs::temp_directory_path() / fs::unique_path("kloe-tag3pi0-%%%%-%%%%-%%%%");
  fs::create_directories(tmp);
  struct Cleanup
  {
    fs::path path;
    ~Cleanup() { fs::remove_all(path); }
  } cleanup{tmp};
  fs::copy_file(source / "properties.json", tmp / "properties.json");
  fs::copy_file(source / "root-files.json", tmp / "root-files.json");
  std::ofstream((tmp / "cuts.json").string()) << R"({
    "listOfCuts": {
      "THREE_PI0_CONTROL_SAMPLE_TAG": [
        {"order": 0, "cutId": "bestErrorSixGamma", "cutType": "O", "cutValue": 2000, "cutCondition": "<="},
        {"order": 1, "cutId": "InvMassKne", "cutType": "T", "cutValue": 2.637, "cutCondition": "<="}
      ],
      "THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION": [
        {"order": 0, "cutId": "bestErrorSixGamma", "cutType": "O", "cutValue": 2000, "cutCondition": "<="},
        {"order": 1, "cutId": "InvMassKne", "cutType": "T", "cutValue": 120, "cutCondition": "<="},
        {"order": 2, "cutId": "InvMassKch", "cutType": "T", "cutValue": 2.427, "cutCondition": "<="}
      ]
    }
  })";

  std::ifstream configFile((source / "analysis_config_MC_3pi0.json").string());
  nlohmann::json configJson;
  configFile >> configJson;
  auto &modules = configJson["hypothesisConfigs"]["TAG_3PI0"]["modules"];
  BOOST_REQUIRE(modules.at("threePi0KinFit").get<bool>());
  modules["classifyMCVariables"] = false;
  modules["momentumSmearing"] = false;
  modules["trilaterationKinFit"] = false;
  modules["signalKinFit"] = false;
  modules["omegaKinFit"] = false;
  modules["chargedKinFit"] = false;
  modules["neutralKinFit"] = false;
  modules["threePi0KinFit"] = false;
  modules["triangleReconstruction"] = false;
  modules["photonPairing"] = true;
  const fs::path configPath = tmp / "analysis.json";
  std::ofstream(configPath.string()) << configJson;

  setenv("KLOE_PROPERTIES_PATH", tmp.string().c_str(), 1);
  setenv("KLOE_PDGAPI_PATH", (source / "pdg_api").string().c_str(), 1);
  Paths::rootfilesName = (tmp / "root-files.json").string();
  Paths::cutlimitsName = (tmp / "cuts.json").string();
  Paths::customRootResultsPath = (tmp / "output").string();
  std::ifstream propertiesFile((tmp / "properties.json").string());
  propertiesFile >> Utils::properties;
  PhysicsConstants::mK0 = 497.611;
  PhysicsConstants::mPiCh = 139.57039;

  auto *logger = new ErrorHandling::ErrorLogs();
  ConfigManager::getInstance().setupLogger(logger);
  auto &analysisConfig = KLOE::AnalysisConfig::getInstance();
  analysisConfig.SetupLogger(logger);
  BOOST_REQUIRE(analysisConfig.LoadFromFile(configPath.string()));
  BOOST_REQUIRE(analysisConfig.activeHypothesis == KLOE::HypothesisCode::TAG_3PI0);

  const fs::path input = tmp / "input_v1.root";
  createInput(input);
  {
    TChain preselectionChain("h1");
    BOOST_REQUIRE(preselectionChain.Add(input.string().c_str()));
    KLOE::DataAccessWrapper data(preselectionChain, *logger);
    BOOST_REQUIRE(data.Initialize());
    BOOST_REQUIRE(data.Next());
    KLOE::BaseKinematics kinematics;
    kinematics.resize();
    KLOE::pm00 preselectionObj;
    AnalysisSegments segments(data, kinematics, preselectionObj, *logger);
    BOOST_CHECK(segments.NeutralPartPreselectionChecks(4, 20.).status == StageStatus::PASSED);
    const auto six = segments.NeutralPartPreselectionChecks(6, 20.);
    BOOST_CHECK(six.status == StageStatus::FAILED);
    BOOST_CHECK(six.error == ErrorHandling::ErrorCodes::LESS_THAN_SIX_NEUTRAL_CLUSTERS);
  }

  Controls::FileType fileType = Controls::FileType::DATA;
  KLOE::pm00 obj;
  TChain chain("h1");
  BOOST_REQUIRE(chain.Add(input.string().c_str()));
  BOOST_REQUIRE_EQUAL(InitialAnalysis_ks_pm_tag_3pi0(chain, fileType, *logger, obj, true, 1), 0);
  const fs::path outputDir = tmp / "output" / "DATA_TAG_3PI0_NoSmearing";
  checkOutput(outputDir / "dk0_initial_analysis_TAG_3PI0_NoSmearing_3pi0_THREE_PI0_CONTROL_SAMPLE_TAG_1.root", {3, 4, 6});

  {
    std::istringstream menuInput("2\n3\n");
    struct RestoreInput
    {
      std::streambuf *previous;
      ~RestoreInput()
      {
        std::cin.rdbuf(previous);
        std::cin.clear();
      }
    } restore{std::cin.rdbuf(menuInput.rdbuf())};
    std::cin.clear();
    TChain menuChain("h1");
    BOOST_REQUIRE(menuChain.Add(input.string().c_str()));
    BOOST_REQUIRE_EQUAL(InitAnalysis_main(menuChain, fileType, obj, true, *logger, 7), 0);
    checkOutput(outputDir / "dk0_initial_analysis_TAG_3PI0_NoSmearing_3pi0_THREE_PI0_CONTROL_SAMPLE_TAG_7.root",
                {3, 4, 6});
  }

  analysisConfig.hypothesisConfigs[KLOE::HypothesisCode::TAG_3PI0].cuts.cutSet =
      KLOE::SelectionCode::THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION;
  TChain secondChain("h1");
  BOOST_REQUIRE(secondChain.Add(input.string().c_str()));
  BOOST_REQUIRE_EQUAL(InitialAnalysis_ks_pm_tag_3pi0(secondChain, fileType, *logger, obj, true, 2), 0);
  checkOutput(outputDir / "dk0_initial_analysis_TAG_3PI0_NoSmearing_3pi0_THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION_2.root", {4});

  modules["threePi0KinFit"] = true;
  modules["triangleReconstruction"] = true;
  std::ofstream(configPath.string()) << configJson;
  BOOST_REQUIRE(analysisConfig.LoadFromFile(configPath.string()));
  BOOST_CHECK(analysisConfig.ShouldRunModule("threePi0KinFit"));
  BOOST_CHECK(analysisConfig.ShouldRunKinFit());

  Utils::properties["variables"]["KinFit"]["ThreePi0"].erase("neutralVertexErrors");
  TChain missingConfigChain("h1");
  BOOST_REQUIRE(missingConfigChain.Add(input.string().c_str()));
  BOOST_CHECK_EQUAL(InitialAnalysis_ks_pm_tag_3pi0(missingConfigChain, fileType, *logger, obj, true, 3), 1);

  nlohmann::json propertiesJson;
  std::ifstream((tmp / "properties.json").string()) >> propertiesJson;
  nlohmann::json templateProperties;
  std::ifstream((source / "templates" / "properties.json.dist").string()) >> templateProperties;
  propertiesJson["variables"]["KinFit"]["ThreePi0"]["neutralVertexErrors"] =
      templateProperties["variables"]["KinFit"]["ThreePi0"]["neutralVertexErrors"];
  std::ofstream((tmp / "properties.json").string()) << propertiesJson;
  Utils::properties = propertiesJson;
  TChain fitChain("h1");
  BOOST_REQUIRE(fitChain.Add(input.string().c_str()));
  BOOST_REQUIRE_EQUAL(InitialAnalysis_ks_pm_tag_3pi0(fitChain, fileType, *logger, obj, true, 4), 0);
  checkOutput(outputDir / "dk0_initial_analysis_TAG_3PI0_NoSmearing_3pi0_THREE_PI0_CONTROL_SAMPLE_TAG_4.root",
              {3, 4, 6}, true);

  auto &activeModules = analysisConfig.hypothesisConfigs[KLOE::HypothesisCode::TAG_3PI0].modules;
  activeModules.trilaterationKinFit = true;
  activeModules.signalKinFit = true;
  TChain fourGammaChain("h1");
  BOOST_REQUIRE(fourGammaChain.Add(input.string().c_str()));
  BOOST_REQUIRE_EQUAL(InitialAnalysis_ks_pm_tag_3pi0(fourGammaChain, fileType, *logger, obj, true, 5), 0);
  checkOutput(outputDir / "dk0_initial_analysis_TAG_3PI0_NoSmearing_3pi0_THREE_PI0_CONTROL_SAMPLE_TAG_5.root",
              {3, 4, 6}, true, true);

  activeModules.photonPairing = false;
  activeModules.trilaterationKinFit = false;
  activeModules.signalKinFit = false;
  TChain noPairingChain("h1");
  BOOST_REQUIRE(noPairingChain.Add(input.string().c_str()));
  BOOST_REQUIRE_EQUAL(InitialAnalysis_ks_pm_tag_3pi0(noPairingChain, fileType, *logger, obj, true, 6), 0);
  TFile noPairingFile((outputDir / "dk0_initial_analysis_TAG_3PI0_NoSmearing_3pi0_THREE_PI0_CONTROL_SAMPLE_TAG_6.root").string().c_str(), "READ");
  auto *noPairingTree = dynamic_cast<TTree *>(noPairingFile.Get("h1"));
  BOOST_REQUIRE(noPairingTree);
  BOOST_REQUIRE_EQUAL(noPairingTree->GetEntries(), 3);
  Int_t noPairingStatus = -1, noFitPairingStatus = -1;
  noPairingTree->SetBranchAddress("pairSixPi0Status", &noPairingStatus);
  noPairingTree->SetBranchAddress("pairThreePi0FitPi0Status", &noFitPairingStatus);
  for (Long64_t i = 0; i < noPairingTree->GetEntries(); ++i)
  {
    noPairingTree->GetEntry(i);
    BOOST_CHECK_EQUAL(noPairingStatus, 0);
    BOOST_CHECK_EQUAL(noFitPairingStatus, 0);
  }
}

BOOST_AUTO_TEST_CASE(cluster_reader_handles_root_vectors_and_legacy_arrays)
{
  const fs::path tmp = fs::temp_directory_path() / fs::unique_path("kloe-cluster-reader-%%%%-%%%%");
  fs::create_directories(tmp);
  struct Cleanup
  {
    fs::path path;
    ~Cleanup() { fs::remove_all(path); }
  } cleanup{tmp};

  for (const bool vectorBranches : {false, true})
  {
    const fs::path input = tmp / (vectorBranches ? "vector.root" : "array.root");
    const char *names[] = {"Xcl", "Ycl", "Zcl", vectorBranches ? "Tcl" : "TclOld", "Enecl"};
    {
      TFile file(input.string().c_str(), "RECREATE");
      TTree tree("h1", "cluster input");
      Int_t event = 0, count = 0;
      Double_t values[5][3] = {};
      std::vector<Double_t> vectors[5];
      tree.Branch("event", &event, "event/I");
      tree.Branch("count", &count, "count/I");
      for (std::size_t component = 0; component < 5; ++component)
      {
        if (vectorBranches)
          tree.Branch(names[component], &vectors[component]);
        else
          tree.Branch(names[component], values[component], (std::string(names[component]) + "[count]/D").c_str());
      }
      for (event = 0; event < 2; ++event)
      {
        count = event + 2;
        for (std::size_t component = 0; component < 5; ++component)
        {
          vectors[component].clear();
          for (int i = 0; i < count; ++i)
          {
            values[component][i] = 100. * event + 10. * component + i;
            vectors[component].push_back(values[component][i]);
          }
        }
        tree.Fill();
      }
      tree.Write();
    }

    TChain chain("h1");
    BOOST_REQUIRE(chain.Add(input.string().c_str()));
    BOOST_REQUIRE(chain.Add(input.string().c_str()));
    Int_t observedEvent = -1;
    BOOST_REQUIRE_GE(chain.SetBranchAddress("event", &observedEvent), 0);
    ClusterBranchReader reader(chain, names[3]);
    std::vector<Double_t> clusters[5];
    for (Long64_t entry = 0; entry < 4; ++entry)
    {
      BOOST_REQUIRE_GT(chain.GetEntry(entry), 0);
      BOOST_REQUIRE(reader.Read(entry, clusters) == ErrorHandling::ErrorCodes::NO_ERROR);
      const auto event = entry % 2;
      BOOST_CHECK_EQUAL(observedEvent, event);
      for (std::size_t component = 0; component < 5; ++component)
      {
        BOOST_REQUIRE_EQUAL(clusters[component].size(), event + 2);
        for (std::size_t i = 0; i < clusters[component].size(); ++i)
          BOOST_CHECK_EQUAL(clusters[component][i], 100. * event + 10. * component + i);
      }
    }
    TChain missingChain("h1");
    BOOST_REQUIRE(missingChain.Add(input.string().c_str()));
    ClusterBranchReader missingReader(missingChain, "missing");
    BOOST_CHECK(missingReader.Read(0, clusters) != ErrorHandling::ErrorCodes::NO_ERROR);
  }
}
