#define BOOST_TEST_MODULE KsPmTagFlowTests
#include <boost/test/unit_test.hpp>

#include "../Subanalysis/InitialAnalysis/inc/initialanalysis.hpp"
#include <AnalysisManager.h>
#include <ConfigManager.h>
#include <DataAccessWrapper.h>
#include <VariableConfig.h>

#include <TFile.h>
#include <TTree.h>
#include <boost/filesystem.hpp>
#include <nlohmann/json.hpp>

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
  TTree tree("h1", "charged tag events");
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
  ints["nrun"][0] = 1;
  floats["bpx"][0] = 10.; floats["bpy"][0] = 5.; floats["bpz"][0] = 5.; floats["broots"][0] = 1020.;
  for (const auto &name : {"bxerr", "byerr", "bzerr", "bpxerr", "bpyerr", "bpzerr", "brootserr"})
    floats[name][0] = 1.;
  for (const auto &name : {"vtxcov1", "vtxcov4", "vtxcov6"})
    floats[name].fill(0.1);
  ints["ntmc"][0] = 6; ints["nvtxmc"][0] = 3;
  const std::array<int, 6> pid{16, 10, 8, 9, 8, 9};
  const std::array<int, 6> vtx{1, 1, 2, 2, 3, 3};
  const std::array<int, 3> mother{50, 16, 10};
  for (size_t i = 0; i < pid.size(); ++i)
  {
    ints["pidmc"][i] = pid[i]; ints["vtxmc"][i] = vtx[i]; ints["kine"][i] = 101 + i;
    floats["pxmc"][i] = i % 2 == 0 ? 100. : -100.;
  }
  for (size_t i = 0; i < mother.size(); ++i)
    ints["mother"][i] = mother[i];
  ints["kinmom"][1] = 101; ints["kinmom"][2] = 102;
  floats["xvmc"][1] = 2.; floats["xvmc"][2] = 30.;
  const double goodMomentum = std::sqrt(PhysicsConstants::mK0 * PhysicsConstants::mK0 / 4. -
                                         PhysicsConstants::mPiCh * PhysicsConstants::mPiCh - 100.);
  const auto reset = [&]()
  {
    for (const auto &key : {"iv", "qualv"})
      ints[key].fill(0);
    for (const auto &key : {"curv", "pxtv", "pytv", "pztv", "xv", "yv", "zv"})
      floats[key].fill(0.);
    ints["nv"][0] = ints["ntv"][0] = ints["nclu"][0] = ints["ntcl"][0] = 0;
  };
  const auto vertex = [&](int index, int quality, float x, double momentum, bool opposite = true)
  {
    ints["qualv"][index] = quality;
    floats["xv"][index] = x;
    for (int track = 0; track < 2; ++track)
    {
      const int i = 2 * index + track;
      ints["iv"][i] = index + 1;
      floats["curv"][i] = track && opposite ? -1. : 1.;
      floats["pxtv"][i] = track ? -momentum : momentum;
      floats["pytv"][i] = 10.;
    }
    ints["nv"][0] = index + 1;
    ints["ntv"][0] = 2 * (index + 1);
  };
  reset(); ints["nev"][0] = 1;
  vertex(0, 1, 50., goodMomentum);
  tree.Fill();
  reset(); ints["nev"][0] = 2;
  vertex(0, 0, 0.1, goodMomentum);
  vertex(1, 1, 2., goodMomentum);
  vertex(2, 1, 20., 100.);
  vertex(3, -1, 30., goodMomentum);
  ints["nclu"][0] = 3; ints["ntcl"][0] = 1; ints["asscl"][0] = 1;
  floats["enecl"][0] = 40.; floats["enecl"][1] = 20.; floats["enecl"][2] = 19.;
  tree.Fill();
  reset(); ints["nev"][0] = 3;
  vertex(0, 1, 2., goodMomentum); vertex(1, 1, 20., 100.);
  tree.Fill();
  reset(); ints["nev"][0] = 4;
  vertex(0, 1, 2., goodMomentum); vertex(1, 1, 20., goodMomentum, false);
  tree.Fill();
  reset(); ints["nev"][0] = 5;
  vertex(0, 1, 2., 100.); vertex(1, 1, 20., goodMomentum);
  tree.Fill();
  reset(); ints["nev"][0] = 6;
  tree.Fill();
  tree.Write();
}

void createThreePi0Input(const fs::path &path)
{
  TFile file(path.string().c_str(), "RECREATE");
  TTree tree("h1", "KS tag with neutral signal");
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
  const double positions[7][3] = {
      {120, 10, 40}, {-130, 30, 50}, {20, 150, 60},
      {40, -110, 80}, {30, 40, 180}, {-40, -50, -140}, {150, 120, -40}};
  const double vertex[3] = {10, 20, 30};
  double sum[3] = {};
  for (int i = 0; i < 7; ++i)
  {
    double distance2 = 0.;
    for (int j = 0; j < 3; ++j) distance2 += std::pow(positions[i][j] - vertex[j], 2);
    const double distance = std::sqrt(distance2);
    floats["xcl"][i] = positions[i][0]; floats["ycl"][i] = positions[i][1]; floats["zcl"][i] = positions[i][2];
    floats["tcl"][i] = 1. + distance / PhysicsConstants::cVel;
    if (i < 6)
      for (int j = 0; j < 3; ++j) sum[j] += (positions[i][j] - vertex[j]) / distance;
  }
  const double unitMass = std::sqrt(36. - sum[0]*sum[0] - sum[1]*sum[1] - sum[2]*sum[2]);
  const float energy = (PhysicsConstants::mK0 - 17.2374) / unitMass;
  for (int i = 0; i < 7; ++i) floats["enecl"][i] = i == 6 ? 20. : energy;
  floats["bpx"][0] = 10.; floats["bpy"][0] = 5.; floats["bpz"][0] = 5.; floats["broots"][0] = 1020.;
  for (const auto &name : {"bxerr", "byerr", "bzerr", "bpxerr", "bpyerr", "bpzerr", "brootserr"})
    floats[name][0] = 1.;
  for (const auto &name : {"vtxcov1", "vtxcov4", "vtxcov6"}) floats[name][0] = 0.1;
  const std::array<int, 13> pid{16, 10, 8, 9, 7, 7, 7, 1, 1, 1, 1, 1, 1};
  const std::array<int, 13> vtx{1, 1, 2, 2, 3, 3, 3, 4, 4, 5, 5, 6, 6};
  const std::array<int, 6> mother{50, 16, 10, 7, 7, 7};
  ints["ntmc"][0] = 13; ints["nvtxmc"][0] = 6;
  for (size_t i = 0; i < pid.size(); ++i)
  {
    ints["pidmc"][i] = pid[i]; ints["vtxmc"][i] = vtx[i]; ints["kine"][i] = 101 + i;
    floats["pxmc"][i] = i % 2 == 0 ? 100. : -100.;
    floats["pymc"][i] = 10.;
  }
  for (size_t i = 0; i < mother.size(); ++i) ints["mother"][i] = mother[i];
  ints["kinmom"][1] = 101; ints["kinmom"][2] = 102;
  ints["kinmom"][3] = 105; ints["kinmom"][4] = 106; ints["kinmom"][5] = 107;
  floats["xvmc"][1] = 1.; floats["xvmc"][2] = 10.;
  ints["nrun"][0] = 1; ints["nv"][0] = 2; ints["ntv"][0] = 4;
  ints["qualv"][0] = ints["qualv"][1] = 1;
  ints["iv"][0] = ints["iv"][1] = 1; ints["iv"][2] = ints["iv"][3] = 2;
  floats["curv"][0] = 1.; floats["curv"][1] = -1.;
  floats["curv"][2] = 1.; floats["curv"][3] = -1.;
  floats["xv"][0] = 1.; floats["xv"][1] = 30.;
  const double p = std::sqrt(PhysicsConstants::mK0 * PhysicsConstants::mK0 / 4. -
                             PhysicsConstants::mPiCh * PhysicsConstants::mPiCh);
  for (int i = 0; i < 4; ++i)
  {
    floats["pxtv"][i] = i % 2 == 0 ? p : -p;
    floats["pytv"][i] = 10.;
  }
  ints["nev"][0] = 1; ints["nclu"][0] = 0; tree.Fill();
  ints["nev"][0] = 2; ints["nclu"][0] = 4; tree.Fill();
  const auto x = floats["xcl"], y = floats["ycl"], z = floats["zcl"], t = floats["tcl"];
  for (int i = 0; i < 6; ++i)
  {
    floats["xcl"][i] = floats["ycl"][i] = floats["zcl"][i] = 10.; floats["tcl"][i] = 5.;
  }
  ints["nev"][0] = 3; ints["nclu"][0] = 6; tree.Fill();
  floats["xcl"] = x; floats["ycl"] = y; floats["zcl"] = z; floats["tcl"] = t;
  ints["nev"][0] = 4; tree.Fill();
  ints["nclumc"][0] = 7;
  for (int i = 0; i < 6; ++i) ints["pnum1"][i] = 108 + i;
  ints["nev"][0] = 5; ints["nclu"][0] = 7; tree.Fill();
  ints["nev"][0] = 6; ints["qualv"][0] = 0; tree.Fill();
  tree.Write();
}

void checkOutput(const fs::path &path, const std::vector<int> &expected)
{
  TFile file(path.string().c_str(), "READ");
  BOOST_REQUIRE(!file.IsZombie());
  auto *tree = dynamic_cast<TTree *>(file.Get("h1"));
  BOOST_REQUIRE(tree);
  BOOST_REQUIRE_EQUAL(tree->GetEntries(), expected.size());
  Int_t nev = 0, ksStatus = 0, klStatus = 0, pmPre = 0, threePi0Pre = 0;
  Int_t neutralStatus = 0, sixGammaStatus = 0, ksFit = 0, klFit = 0, tagCutStatus = 0;
  Int_t mcflag = -1, mctruth = -1, hasKsPM = -1, generatedPhotonStatus = -1;
  bool ksFitConverged = false, klFitConverged = false;
  std::vector<Int_t> *ksIndices = nullptr, *klIndices = nullptr, *neutral = nullptr;
  std::vector<Double_t> *ksMc = nullptr;
  tree->SetBranchAddress("nev", &nev);
  tree->SetBranchAddress("KSCandidateStatus", &ksStatus);
  tree->SetBranchAddress("KLCandidateStatus", &klStatus);
  tree->SetBranchAddress("KLPMPreselectionStatus", &pmPre);
  tree->SetBranchAddress("KL3Pi0PreselectionStatus", &threePi0Pre);
  tree->SetBranchAddress("tagCutsStatus", &tagCutStatus);
  tree->SetBranchAddress("neutralClustersStatus", &neutralStatus);
  tree->SetBranchAddress("neutralSixGammaStatus", &sixGammaStatus);
  tree->SetBranchAddress("KSPMFitStatus", &ksFit);
  tree->SetBranchAddress("KLPMFitStatus", &klFit);
  tree->SetBranchAddress("vtakenKS", &ksIndices);
  tree->SetBranchAddress("vtakenKL", &klIndices);
  tree->SetBranchAddress("neutralCluList", &neutral);
  tree->SetBranchAddress("mcflag", &mcflag);
  tree->SetBranchAddress("mctruth", &mctruth);
  tree->SetBranchAddress("hasKsPM", &hasKsPM);
  tree->SetBranchAddress("generatedPhotonsStatus", &generatedPhotonStatus);
  tree->SetBranchAddress("Kchmc", &ksMc);
  for (size_t i = 0; i < expected.size(); ++i)
  {
    tree->GetEntry(i);
    BOOST_CHECK_EQUAL(nev, expected[i]);
    BOOST_CHECK_EQUAL(mcflag, 0);
    BOOST_CHECK_EQUAL(mctruth, 0);
    BOOST_CHECK_EQUAL(hasKsPM, 0);
    BOOST_CHECK_EQUAL(generatedPhotonStatus, 0);
    BOOST_REQUIRE(ksMc);
    BOOST_CHECK(std::all_of(ksMc->begin(), ksMc->end(), [](Double_t value) { return value == 0.; }));
    BOOST_CHECK_EQUAL(ksStatus, 1);
    BOOST_CHECK_EQUAL(tagCutStatus, 1);
    BOOST_CHECK(ksFit == 1 || ksFit == 3);
    ksFitConverged = ksFitConverged || ksFit == 1;
    klFitConverged = klFitConverged || klFit == 1;
    BOOST_CHECK_EQUAL(neutralStatus, 1);
    BOOST_CHECK(pmPre == 1 || pmPre == 2);
    BOOST_CHECK(threePi0Pre == 1 || threePi0Pre == 2);
    BOOST_CHECK(sixGammaStatus == 0 || sixGammaStatus == 1 || sixGammaStatus == 2 || sixGammaStatus == 3);
    BOOST_REQUIRE(ksIndices); BOOST_REQUIRE(klIndices); BOOST_REQUIRE(neutral);
    if (nev == 2)
    {
      BOOST_CHECK_EQUAL(ksIndices->at(0), 1);
      BOOST_CHECK_EQUAL(klIndices->at(0), 3);
      BOOST_CHECK_EQUAL(klStatus, 1);
      BOOST_CHECK(*neutral == std::vector<Int_t>{2});
    }
  }
  BOOST_CHECK_MESSAGE(ksFitConverged, "At least one KS PM fit should converge");
  BOOST_CHECK_MESSAGE(klFitConverged, "At least one KL PM fit should converge");
  auto *before = dynamic_cast<TTree *>(file.Get("BeforePreselection"));
  auto *tag = dynamic_cast<TTree *>(file.Get("BeforeTagCuts"));
  BOOST_REQUIRE(before); BOOST_CHECK_EQUAL(before->GetEntries(), 6);
  BOOST_REQUIRE(tag); BOOST_CHECK_EQUAL(tag->GetEntries(), 5);
  auto *counts = dynamic_cast<TTree *>(file.Get("EventCounts"));
  BOOST_REQUIRE(counts);
  std::string *stage = nullptr, *category = nullptr;
  Long64_t count = 0;
  counts->SetBranchAddress("stage", &stage);
  counts->SetBranchAddress("category", &category);
  counts->SetBranchAddress("count", &count);
  std::map<std::string, Long64_t> dataCounts;
  for (Long64_t i = 0; i < counts->GetEntries(); ++i)
  {
    counts->GetEntry(i);
    if (*category == "Data") dataCounts[*stage] = count;
  }
  BOOST_CHECK_EQUAL(dataCounts.at("input"), 6);
  BOOST_CHECK_EQUAL(dataCounts.at("tagPreselection"), 5);
  BOOST_CHECK_EQUAL(dataCounts.at("tagCut/InvMassKch"), 4);
  BOOST_CHECK_EQUAL(dataCounts.at("selected"), static_cast<Long64_t>(expected.size()));
}
}

BOOST_AUTO_TEST_CASE(ks_tag_is_independent_of_kl_selection)
{
  const char *properties = std::getenv("KLOE_PROPERTIES_PATH");
  BOOST_REQUIRE(properties);
  const fs::path source(properties);
  const fs::path tmp = fs::temp_directory_path() / fs::unique_path("kloe-ks-tag-%%%%-%%%%");
  fs::create_directories(tmp);
  struct Cleanup { fs::path path; ~Cleanup() { fs::remove_all(path); } } cleanup{tmp};
  fs::copy_file(source / "properties.json", tmp / "properties.json");
  fs::copy_file(source / "root-files.json", tmp / "root-files.json");
  fs::copy_file(source / "cut-limits.json", tmp / "cuts.json");
  nlohmann::json configJson;
  std::ifstream((source / "analysis_config_MC_ks_pm_tag.json").string()) >> configJson;
  configJson["output"]["saveBeforePreselection"] = true;
  configJson["output"]["saveBeforeCuts"] = true;
  std::ofstream((tmp / "analysis.json").string()) << configJson;
  setenv("KLOE_PROPERTIES_PATH", tmp.string().c_str(), 1);
  setenv("KLOE_PDGAPI_PATH", (source / "pdg_api").string().c_str(), 1);
  Paths::rootfilesName = (tmp / "root-files.json").string();
  Paths::cutlimitsName = (tmp / "cuts.json").string();
  Paths::customRootResultsPath = (tmp / "output").string();
  std::ifstream((tmp / "properties.json").string()) >> Utils::properties;
  PhysicsConstants::mK0 = 497.611;
  PhysicsConstants::mPiCh = 139.57039;
  auto *logger = new ErrorHandling::ErrorLogs();
  ConfigManager::getInstance().setupLogger(logger);
  auto &config = KLOE::AnalysisConfig::getInstance();
  config.SetupLogger(logger);
  BOOST_REQUIRE(config.LoadFromFile((tmp / "analysis.json").string()));
  BOOST_REQUIRE(config.activeHypothesis == KLOE::HypothesisCode::TAG_KS_PM);
  const fs::path input = tmp / "input_v1.root";
  createInput(input);
  TChain dataChain("h1");
  BOOST_REQUIRE(dataChain.Add(input.string().c_str()));
  KLOE::DataAccessWrapper dataAccess(dataChain, *logger, false, true, false);
  BOOST_REQUIRE(dataAccess.Initialize());
  BOOST_REQUIRE(dataAccess.Next());
  BOOST_CHECK(!dataChain.GetTree()->GetBranchStatus("mother"));
  Controls::FileType type = Controls::FileType::DATA;
  KLOE::pm00 object;
  const auto run = [&](int job)
  {
    TChain chain("h1");
    BOOST_REQUIRE(chain.Add(input.string().c_str()));
    BOOST_REQUIRE_EQUAL(InitialAnalysis_ks_pm_tag_kl_pm(chain, type, *logger, object, true, job), 0);
  };
  const fs::path dir = tmp / "output" / "DATA_TAG_KS_PM_NoSmearing";
  const std::string prefix = "dk0_initial_analysis_TAG_KS_PM_NoSmearing_";
  run(1);
  checkOutput(dir / (prefix + "DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_1.root"), {1, 2, 3, 4});

  auto &active = config.hypothesisConfigs[KLOE::HypothesisCode::TAG_KS_PM];
  active.cuts.cutSet = KLOE::SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG;
  TChain signalSelectionChain("h1");
  BOOST_REQUIRE(signalSelectionChain.Add(input.string().c_str()));
  BOOST_CHECK_NE(InitialAnalysis_ks_pm_tag(signalSelectionChain, type, *logger, object, true, 2), 0);
  BOOST_CHECK(!fs::exists(dir / (prefix + "DOUBLE_PICH_KL_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG_2.root")));

  active.cuts.cutSet = KLOE::SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG;
  active.modules.signalOnly = false;
  type = Controls::FileType::ALL_PHYS;
  run(3);
  const fs::path mc = tmp / "output" / "ALL_PHYS_TAG_KS_PM_NoSmearing" /
      "mk0_initial_analysis_all_phys_TAG_KS_PM_NoSmearing_DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_3.root";
  TFile mcFile(mc.string().c_str(), "READ");
  BOOST_REQUIRE(!mcFile.IsZombie());
  auto *mcTree = dynamic_cast<TTree *>(mcFile.Get("h1"));
  BOOST_REQUIRE(mcTree);
  BOOST_REQUIRE_EQUAL(mcTree->GetEntries(), 4);
  Int_t truth = 0, ksFlag = 0, klFlag = 0, generatedError = -1;
  std::vector<Double_t> *ksMc = nullptr, *klMc = nullptr, *ksTrack = nullptr, *klTrack = nullptr;
  mcTree->SetBranchAddress("mctruth", &truth);
  mcTree->SetBranchAddress("hasKsPM", &ksFlag);
  mcTree->SetBranchAddress("hasKlPM", &klFlag);
  mcTree->SetBranchAddress("generatedErrorCode", &generatedError);
  mcTree->SetBranchAddress("Kchmc", &ksMc); mcTree->SetBranchAddress("Knemc", &klMc);
  mcTree->SetBranchAddress("trk1KSmc", &ksTrack); mcTree->SetBranchAddress("trk1KLmc", &klTrack);
  mcTree->GetEntry(0);
  BOOST_CHECK_EQUAL(truth, 7);
  BOOST_CHECK_EQUAL(ksFlag, 1); BOOST_CHECK_EQUAL(klFlag, 1);
  BOOST_CHECK_EQUAL(generatedError, 0);
  BOOST_REQUIRE(ksMc); BOOST_REQUIRE(klMc); BOOST_REQUIRE(ksTrack); BOOST_REQUIRE(klTrack);
  BOOST_CHECK_EQUAL(ksMc->at(6), 2.);
  BOOST_CHECK_EQUAL(klMc->at(6), 30.);
  BOOST_CHECK_EQUAL(ksTrack->size(), 4);
  BOOST_CHECK_EQUAL(klTrack->size(), 4);

  type = Controls::FileType::DATA;
  active.modules.signalOnly = false;
  const auto originalLoopCount = Utils::properties["variables"]["KinFit"]["PM"]["loopCount"];
  Utils::properties["variables"]["KinFit"]["PM"]["loopCount"] = 1;
  run(4);
  TFile failedFit((dir / (prefix + "DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_4.root")).string().c_str(), "READ");
  auto *failedTree = dynamic_cast<TTree *>(failedFit.Get("h1"));
  BOOST_REQUIRE(failedTree);
  BOOST_REQUIRE_EQUAL(failedTree->GetEntries(), 4);
  Int_t fitStatus = 0;
  failedTree->SetBranchAddress("KSPMFitStatus", &fitStatus);
  bool sawFailedFit = false;
  for (Long64_t i = 0; i < failedTree->GetEntries(); ++i)
  {
    failedTree->GetEntry(i);
    sawFailedFit = sawFailedFit || fitStatus == 3;
  }
  BOOST_CHECK(sawFailedFit);

  Utils::properties["variables"]["KinFit"]["PM"]["loopCount"] = originalLoopCount;
  nlohmann::json cutsJson;
  std::ifstream((tmp / "cuts.json").string()) >> cutsJson;
  auto &signalCut = cutsJson["listOfCuts"]["DOUBLE_PICH_KL_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG"][0];
  signalCut["cutType"] = "O"; signalCut["cutValue"] = 0.; signalCut["cutCondition"] = "<";
  std::ofstream((tmp / "cuts.json").string()) << cutsJson;
  run(5);
  checkOutput(dir / (prefix + "DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_5.root"), {1, 2, 3, 4});

  active.cuts.cutSet = KLOE::SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG;
  const auto originalPM = Utils::properties["variables"]["KinFit"]["PM"];
  Utils::properties["variables"]["KinFit"]["PM"] = nullptr;
  TChain invalidFitChain("h1");
  BOOST_REQUIRE(invalidFitChain.Add(input.string().c_str()));
  BOOST_CHECK_NE(InitialAnalysis_ks_pm_tag_kl_pm(invalidFitChain, type, *logger, object, true, 7), 0);
  Utils::properties["variables"]["KinFit"]["PM"] = originalPM;

  cutsJson["listOfCuts"]["DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG"][0]["cutId"] = "InvMassKch2";
  std::ofstream((tmp / "cuts.json").string()) << cutsJson;
  TChain invalidTagChain("h1");
  BOOST_REQUIRE(invalidTagChain.Add(input.string().c_str()));
  BOOST_CHECK_NE(InitialAnalysis_ks_pm_tag_kl_pm(invalidTagChain, type, *logger, object, true, 8), 0);

  Paths::cutlimitsName = (tmp / "missing-cuts.json").string();
  TChain invalidChain("h1");
  BOOST_REQUIRE(invalidChain.Add(input.string().c_str()));
  BOOST_CHECK_NE(InitialAnalysis_ks_pm_tag_kl_pm(invalidChain, type, *logger, object, true, 9), 0);
  setenv("KLOE_PROPERTIES_PATH", source.string().c_str(), 1);
}

BOOST_AUTO_TEST_CASE(ks_tag_is_independent_of_three_pi0_signal)
{
  const char *properties = std::getenv("KLOE_PROPERTIES_PATH");
  BOOST_REQUIRE(properties);
  const fs::path source(properties);
  const fs::path tmp = fs::temp_directory_path() / fs::unique_path("kloe-ks-3pi0-%%%%-%%%%");
  fs::create_directories(tmp);
  struct Cleanup { fs::path path; ~Cleanup() { fs::remove_all(path); } } cleanup{tmp};
  fs::copy_file(source / "properties.json", tmp / "properties.json");
  fs::copy_file(source / "root-files.json", tmp / "root-files.json");
  fs::copy_file(source / "cut-limits.json", tmp / "cuts.json");
  nlohmann::json configJson;
  std::ifstream((source / "analysis_config_MC_ks_pm_tag_kl_3pi0.json").string()) >> configJson;
  configJson["output"]["saveBeforePreselection"] = true;
  configJson["output"]["saveBeforeCuts"] = true;
  std::ofstream((tmp / "analysis.json").string()) << configJson;
  setenv("KLOE_PROPERTIES_PATH", tmp.string().c_str(), 1);
  setenv("KLOE_PDGAPI_PATH", (source / "pdg_api").string().c_str(), 1);
  Paths::rootfilesName = (tmp / "root-files.json").string();
  Paths::cutlimitsName = (tmp / "cuts.json").string();
  Paths::customRootResultsPath = (tmp / "output").string();
  std::ifstream((tmp / "properties.json").string()) >> Utils::properties;
  PhysicsConstants::mK0 = 497.611; PhysicsConstants::mPiCh = 139.57039;
  auto *logger = new ErrorHandling::ErrorLogs();
  ConfigManager::getInstance().setupLogger(logger);
  auto &config = KLOE::AnalysisConfig::getInstance();
  config.SetupLogger(logger);
  BOOST_REQUIRE(config.LoadFromFile((tmp / "analysis.json").string()));
  const fs::path input = tmp / "input_v1.root";
  createThreePi0Input(input);
  Controls::FileType type = Controls::FileType::DATA;
  KLOE::pm00 object;
  auto &active = config.hypothesisConfigs[KLOE::HypothesisCode::TAG_KS_PM];
  const auto run = [&](int job)
  {
    TChain chain("h1");
    BOOST_REQUIRE(chain.Add(input.string().c_str()));
    BOOST_REQUIRE_EQUAL(InitialAnalysis_ks_pm_tag_kl_3pi0(chain, type, *logger, object, true, job), 0);
  };
  const auto dir = tmp / "output" / "DATA_TAG_KS_PM_NoSmearing";
  const std::string prefix = "dk0_initial_analysis_TAG_KS_PM_NoSmearing_";
  run(1);
  TFile tagFile((dir / (prefix + "DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_1.root")).string().c_str(), "READ");
  BOOST_REQUIRE(!tagFile.IsZombie());
  auto *tagTree = dynamic_cast<TTree *>(tagFile.Get("h1"));
  BOOST_REQUIRE(tagTree);
  BOOST_REQUIRE_EQUAL(tagTree->GetEntries(), 6);
  Int_t nev = 0, pre = 0, six = 0, tag = 0, pairing = 0;
  Int_t triangleSixStatus = 0, fitThreePi0Status = 0, fourGammaStatus = 0, triangleStatus = 0;
  Int_t signalFitStatus = 0, omegaFitStatus = 0, neutralFitStatus = 0;
  Int_t ksTimeStatus = 0, klTimeStatus = 0;
  Int_t klThreePi0TimeStatus = 0;
  Double_t ksTime = -999., klTime = -999., deltaTime = -999., fitChi2 = -999.;
  Double_t klThreePi0Time = -999., deltaThreePi0Time = -999.;
  bool sawTriangleSix = false;
  std::vector<Int_t> *clusters = nullptr, *selected = nullptr, *triangleIndices = nullptr;
  std::vector<Double_t> *fitTrack = nullptr;
  tagTree->SetBranchAddress("nev", &nev);
  tagTree->SetBranchAddress("KL3Pi0PreselectionStatus", &pre);
  tagTree->SetBranchAddress("neutralSixGammaStatus", &six);
  tagTree->SetBranchAddress("tagCutsStatus", &tag);
  tagTree->SetBranchAddress("pairSixPi0Status", &pairing);
  tagTree->SetBranchAddress("triangleSixStatus", &triangleSixStatus);
  tagTree->SetBranchAddress("threePi0FitStatus", &fitThreePi0Status);
  tagTree->SetBranchAddress("neutralFourGammaFitStatus", &fourGammaStatus);
  tagTree->SetBranchAddress("triangleSelectedStatus", &triangleStatus);
  tagTree->SetBranchAddress("signalFitStatus", &signalFitStatus);
  tagTree->SetBranchAddress("omegaFitStatus", &omegaFitStatus);
  tagTree->SetBranchAddress("neutralFitStatus", &neutralFitStatus);
  tagTree->SetBranchAddress("KSRecTimeStatus", &ksTimeStatus);
  tagTree->SetBranchAddress("KLPMRecTimeStatus", &klTimeStatus);
  tagTree->SetBranchAddress("KL3Pi0RecTimeStatus", &klThreePi0TimeStatus);
  tagTree->SetBranchAddress("KSRecTimeCM", &ksTime);
  tagTree->SetBranchAddress("KLPMRecTimeCM", &klTime);
  tagTree->SetBranchAddress("KL3Pi0RecTimeCM", &klThreePi0Time);
  tagTree->SetBranchAddress("deltaTimeRecCM", &deltaTime);
  tagTree->SetBranchAddress("deltaTime3Pi0RecCM", &deltaThreePi0Time);
  tagTree->SetBranchAddress("omegaFitChi2", &fitChi2);
  tagTree->SetBranchAddress("omegaFitTrack1", &fitTrack);
  tagTree->SetBranchAddress("neutralCluList", &clusters);
  tagTree->SetBranchAddress("g6takenSix", &selected);
  tagTree->SetBranchAddress("triangleSixIndices", &triangleIndices);
  for (int i = 0; i < 6; ++i)
  {
    tagTree->GetEntry(i);
    BOOST_CHECK_EQUAL(nev, i + 1);
    BOOST_CHECK_EQUAL(tag, 1);
    BOOST_CHECK_EQUAL(pre, i < 2 ? 2 : 1);
    if (ksTimeStatus == 1 && klTimeStatus == 1)
      BOOST_CHECK_SMALL(deltaTime - (klTime - ksTime), 1e-10);
    else
      BOOST_CHECK_EQUAL(deltaTime, -999.);
    if (ksTimeStatus == 1 && klThreePi0TimeStatus == 1)
      BOOST_CHECK_SMALL(deltaThreePi0Time - (klThreePi0Time - ksTime), 1e-10);
    else
      BOOST_CHECK_EQUAL(deltaThreePi0Time, -999.);
    if (omegaFitStatus != 1)
    {
      BOOST_CHECK_EQUAL(fitChi2, -999.);
      BOOST_REQUIRE(fitTrack);
      BOOST_CHECK(fitTrack->empty());
    }
    if (i < 2) BOOST_CHECK_EQUAL(six, 0);
    if (i == 2) BOOST_CHECK_EQUAL(six, 3);
    if (i >= 3)
    {
      BOOST_CHECK_EQUAL(six, 1);
      BOOST_CHECK_EQUAL(klThreePi0TimeStatus, 1);
      BOOST_CHECK(std::isfinite(klThreePi0Time));
      if (klTimeStatus == 1)
        BOOST_CHECK(std::isfinite(klTime));
      else
        BOOST_CHECK_EQUAL(klTime, -999.);
      BOOST_CHECK_EQUAL(pairing, 1);
      BOOST_REQUIRE(clusters); BOOST_REQUIRE(selected);
      BOOST_CHECK_EQUAL(clusters->size(), i == 3 ? 6 : 7);
      BOOST_CHECK_EQUAL(selected->size(), 6);
      if (triangleSixStatus == 1)
      {
        sawTriangleSix = true;
        BOOST_CHECK(fitThreePi0Status == 1 || fitThreePi0Status == 3);
        BOOST_REQUIRE(triangleIndices);
        BOOST_REQUIRE_EQUAL(triangleIndices->size(), selected->size());
        for (size_t j = 0; j < selected->size(); ++j)
          BOOST_CHECK_EQUAL(clusters->at(triangleIndices->at(j)), selected->at(j));
      }
      if (fourGammaStatus == 1 && triangleStatus == 1)
      {
        BOOST_CHECK(signalFitStatus == 1 || signalFitStatus == 3);
        BOOST_CHECK(omegaFitStatus == 1 || omegaFitStatus == 3);
        BOOST_CHECK(neutralFitStatus == 1 || neutralFitStatus == 3);
      }
    }
  }
  BOOST_CHECK_MESSAGE(sawTriangleSix, "Synthetic event should reach the six-photon combined fit");
  auto *tagCounts = dynamic_cast<TTree *>(tagFile.Get("BeforeTagCuts"));
  BOOST_REQUIRE(tagCounts);
  BOOST_CHECK_EQUAL(tagCounts->GetEntries(), 6);
  active.cuts.cutSet = KLOE::SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG;
  active.modules.signalOnly = false;
  type = Controls::FileType::ALL_PHYS;
  run(3);
  TFile mcFile((tmp / "output" / "ALL_PHYS_TAG_KS_PM_NoSmearing" /
      "mk0_initial_analysis_all_phys_TAG_KS_PM_NoSmearing_DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_3.root").string().c_str(), "READ");
  BOOST_REQUIRE(!mcFile.IsZombie());
  auto *mcTree = dynamic_cast<TTree *>(mcFile.Get("h1"));
  BOOST_REQUIRE(mcTree); BOOST_REQUIRE_EQUAL(mcTree->GetEntries(), 6);
  Int_t truth = 0, ksFlag = 0, neutralFlag = 0, generatedError = -1;
  std::vector<Double_t> *ksMc = nullptr, *klMc = nullptr;
  mcTree->SetBranchAddress("mctruth", &truth); mcTree->SetBranchAddress("hasKsPM", &ksFlag);
  mcTree->SetBranchAddress("has000", &neutralFlag); mcTree->SetBranchAddress("generatedErrorCode", &generatedError);
  mcTree->SetBranchAddress("Kchmc", &ksMc); mcTree->SetBranchAddress("Knemc", &klMc);
  Int_t matchStatus = 0;
  Int_t generatedPhotonStatus = 0, generatedPhotonCount = 0;
  std::vector<Double_t> *photonMc = nullptr, *trackMc = nullptr;
  mcTree->SetBranchAddress("neutralSixGammaTruthMatchStatus", &matchStatus);
  mcTree->SetBranchAddress("neutralSixGammaStatus", &six);
  mcTree->SetBranchAddress("generatedPhotonsStatus", &generatedPhotonStatus);
  mcTree->SetBranchAddress("generatedPhotonCount", &generatedPhotonCount);
  mcTree->SetBranchAddress("photonMC1", &photonMc); mcTree->SetBranchAddress("trk1MC", &trackMc);
  mcTree->GetEntry(0);
  BOOST_CHECK_EQUAL(truth, 4); BOOST_CHECK_EQUAL(ksFlag, 1); BOOST_CHECK_EQUAL(neutralFlag, 1);
  BOOST_CHECK_EQUAL(generatedError, 0);
  BOOST_REQUIRE(ksMc); BOOST_REQUIRE(klMc);
  BOOST_CHECK_EQUAL(ksMc->at(6), 1.); BOOST_CHECK_EQUAL(klMc->at(6), 10.);
  BOOST_CHECK_EQUAL(generatedPhotonStatus, 1); BOOST_CHECK_EQUAL(generatedPhotonCount, 6);
  BOOST_REQUIRE(photonMc); BOOST_REQUIRE(trackMc);
  BOOST_CHECK_EQUAL(photonMc->size(), 4); BOOST_CHECK_EQUAL(trackMc->size(), 4);
  mcTree->GetEntry(3); BOOST_CHECK_EQUAL(matchStatus, 3); BOOST_CHECK_EQUAL(six, 1);
  mcTree->GetEntry(4); BOOST_CHECK_EQUAL(matchStatus, 1); BOOST_CHECK_EQUAL(six, 1);
  type = Controls::FileType::DATA;
  active.modules.signalOnly = false;
  nlohmann::json cutsJson;
  std::ifstream((tmp / "cuts.json").string()) >> cutsJson;
  auto &impossible = cutsJson["listOfCuts"]["KS_PM_TAG_KL_3PI0_SIGNAL_FINAL_AFTER_TAG"][0];
  impossible["cutValue"] = -1.;
  std::ofstream((tmp / "cuts.json").string()) << cutsJson;
  run(4);
  TFile tagWithChangedSignal((dir / (prefix + "DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_4.root")).string().c_str(), "READ");
  auto *unchanged = dynamic_cast<TTree *>(tagWithChangedSignal.Get("h1"));
  BOOST_REQUIRE(unchanged);
  BOOST_CHECK_EQUAL(unchanged->GetEntries(), 6);
  active.cuts.cutSet = KLOE::SelectionCode::KS_PM_TAG_KL_3PI0_SIGNAL_FINAL_AFTER_TAG;
  TChain invalidSelection("h1");
  BOOST_REQUIRE(invalidSelection.Add(input.string().c_str()));
  BOOST_CHECK_NE(InitialAnalysis_ks_pm_tag(invalidSelection, type, *logger, object, true, 5), 0);
  setenv("KLOE_PROPERTIES_PATH", source.string().c_str(), 1);
}
