#define BOOST_TEST_MODULE Tag3Pi0FlowTests
#include <boost/test/unit_test.hpp>

#include "../Subanalysis/InitialAnalysis/inc/initialanalysis.hpp"
#include "../Subanalysis/InitialAnalysis/inc/AnalysisSegments.h"
#include <AnalysisManager.h>
#include <ConfigManager.h>
#include <VariableConfig.h>

#include <TFile.h>
#include <TTree.h>
#include <boost/filesystem.hpp>

#include <array>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>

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

void checkOutput(const fs::path &path, const std::vector<int> &events)
{
  TFile file(path.string().c_str(), "READ");
  BOOST_REQUIRE(!file.IsZombie());
  auto *tree = dynamic_cast<TTree *>(file.Get("h1"));
  BOOST_REQUIRE(tree);
  BOOST_REQUIRE_EQUAL(tree->GetEntries(), events.size());

  Int_t nev = 0, neutral = 0, chargedInputs = 0, ks = 0, fourGamma = 0;
  std::vector<Double_t> *kaon = nullptr;
  tree->SetBranchAddress("nev", &nev);
  tree->SetBranchAddress("neutralSixGammaStatus", &neutral);
  tree->SetBranchAddress("chargedInputsStatus", &chargedInputs);
  tree->SetBranchAddress("chargedKSStatus", &ks);
  tree->SetBranchAddress("neutralFourGammaFitStatus", &fourGamma);
  tree->SetBranchAddress("KnerecSix", &kaon);
  for (size_t i = 0; i < events.size(); ++i)
  {
    tree->GetEntry(i);
    BOOST_CHECK_EQUAL(nev, events[i]);
    BOOST_CHECK_EQUAL(neutral, 1);
    BOOST_CHECK_EQUAL(fourGamma, 0);
    BOOST_REQUIRE(kaon);
    BOOST_REQUIRE_EQUAL(kaon->size(), 10);
    for (const auto value : *kaon)
      BOOST_CHECK(std::isfinite(value));
    BOOST_CHECK_CLOSE(kaon->at(5), PhysicsConstants::mK0 - 17.2374, 0.01);
    BOOST_CHECK_EQUAL(chargedInputs, nev == 3 ? 2 : 1);
    BOOST_CHECK_EQUAL(ks, nev == 3 ? 0 : 1);
  }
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
  fs::copy_file(source / "cut-limits-ks-pm-kl-3pi0-tag.json", tmp / "cuts.json");

  std::ifstream configFile((source / "analysis_config_MC_3pi0.json").string());
  nlohmann::json configJson;
  configFile >> configJson;
  auto &modules = configJson["hypothesisConfigs"]["TAG_3PI0"]["modules"];
  modules["classifyMCVariables"] = false;
  modules["momentumSmearing"] = false;
  modules["trilaterationKinFit"] = false;
  modules["signalKinFit"] = false;
  modules["omegaKinFit"] = false;
  modules["chargedKinFit"] = false;
  modules["neutralKinFit"] = false;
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

  analysisConfig.hypothesisConfigs[KLOE::HypothesisCode::TAG_3PI0].cuts.cutSet =
      KLOE::SelectionCode::THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION;
  TChain secondChain("h1");
  BOOST_REQUIRE(secondChain.Add(input.string().c_str()));
  BOOST_REQUIRE_EQUAL(InitialAnalysis_ks_pm_tag_3pi0(secondChain, fileType, *logger, obj, true, 2), 0);
  checkOutput(outputDir / "dk0_initial_analysis_TAG_3PI0_NoSmearing_3pi0_THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION_2.root", {4});
}
