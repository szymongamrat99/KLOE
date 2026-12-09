#define BOOST_TEST_MODULE KsPmTagFlowTests
#include <boost/test/unit_test.hpp>

#include "../Subanalysis/InitialAnalysis/inc/initialanalysis.hpp"
#include <AnalysisManager.h>
#include <ConfigManager.h>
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

void checkOutput(const fs::path &path, const std::vector<int> &expected, bool signal)
{
  TFile file(path.string().c_str(), "READ");
  BOOST_REQUIRE(!file.IsZombie());
  auto *tree = dynamic_cast<TTree *>(file.Get("h1"));
  BOOST_REQUIRE(tree);
  BOOST_REQUIRE_EQUAL(tree->GetEntries(), expected.size());
  Int_t nev = 0, ksStatus = 0, klStatus = 0, signalPre = 0, neutralStatus = 0, ksFit = 0, klFit = 0;
  Int_t tagCutStatus = 0, signalCutStatus = 0;
  bool ksFitConverged = false, klFitConverged = false;
  std::vector<Int_t> *ksIndices = nullptr, *klIndices = nullptr, *neutral = nullptr;
  tree->SetBranchAddress("nev", &nev);
  tree->SetBranchAddress("KSCandidateStatus", &ksStatus);
  tree->SetBranchAddress("KLCandidateStatus", &klStatus);
  tree->SetBranchAddress("signalPreselectionStatus", &signalPre);
  tree->SetBranchAddress("tagCutsStatus", &tagCutStatus);
  tree->SetBranchAddress("signalCutsStatus", &signalCutStatus);
  tree->SetBranchAddress("neutralClustersStatus", &neutralStatus);
  tree->SetBranchAddress("KSPMFitStatus", &ksFit);
  tree->SetBranchAddress("KLPMFitStatus", &klFit);
  tree->SetBranchAddress("vtakenKS", &ksIndices);
  tree->SetBranchAddress("vtakenKL", &klIndices);
  tree->SetBranchAddress("neutralCluList", &neutral);
  for (size_t i = 0; i < expected.size(); ++i)
  {
    tree->GetEntry(i);
    BOOST_CHECK_EQUAL(nev, expected[i]);
    BOOST_CHECK_EQUAL(ksStatus, 1);
    BOOST_CHECK_EQUAL(tagCutStatus, 1);
    BOOST_CHECK_EQUAL(signalCutStatus, signal ? 1 : 0);
    BOOST_CHECK(ksFit == 1 || ksFit == 3);
    ksFitConverged = ksFitConverged || ksFit == 1;
    klFitConverged = klFitConverged || klFit == 1;
    BOOST_CHECK_EQUAL(neutralStatus, 1);
    BOOST_REQUIRE(ksIndices); BOOST_REQUIRE(klIndices); BOOST_REQUIRE(neutral);
    if (nev == 2)
    {
      BOOST_CHECK_EQUAL(ksIndices->at(0), 1);
      BOOST_CHECK_EQUAL(klIndices->at(0), 3);
      BOOST_CHECK_EQUAL(klStatus, 1);
      BOOST_CHECK(*neutral == std::vector<Int_t>{2});
    }
    if (nev == 1 || nev == 4)
    {
      BOOST_CHECK_EQUAL(signalPre, 2);
      BOOST_CHECK_EQUAL(klStatus, 0);
      BOOST_CHECK(neutral->empty());
    }
  }
  BOOST_CHECK_MESSAGE(ksFitConverged, "At least one KS PM fit should converge");
  BOOST_CHECK_MESSAGE(klFitConverged, "At least one KL PM fit should converge");
  auto *before = dynamic_cast<TTree *>(file.Get("BeforePreselection"));
  auto *tag = dynamic_cast<TTree *>(file.Get("BeforeTagCuts"));
  auto *signalTree = dynamic_cast<TTree *>(file.Get("BeforeSignalCuts"));
  BOOST_REQUIRE(before); BOOST_CHECK_EQUAL(before->GetEntries(), 6);
  BOOST_REQUIRE(tag); BOOST_CHECK_EQUAL(tag->GetEntries(), 5);
  if (signal)
  {
    BOOST_REQUIRE(signalTree);
    BOOST_CHECK_EQUAL(signalTree->GetEntries(), 4);
  }
  else
    BOOST_CHECK(!signalTree);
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
  if (signal)
    BOOST_CHECK_EQUAL(dataCounts.at("signalCut/InvMassKch2"), 1);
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
  Controls::FileType type = Controls::FileType::DATA;
  KLOE::pm00 object;
  const auto run = [&](int job)
  {
    TChain chain("h1");
    BOOST_REQUIRE(chain.Add(input.string().c_str()));
    BOOST_REQUIRE_EQUAL(InitialAnalysis_ks_pm_tag_kl_pm(chain, type, *logger, object, true, job), 0);
  };
  const fs::path dir = tmp / "output" / "DATA_TAG_KS_PM_NoSmearing";
  const std::string prefix = "dk0_initial_analysis_TAG_KS_PM_NoSmearing_pi+pi-pi+pi-_";
  run(1);
  checkOutput(dir / (prefix + "DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_1.root"), {1, 2, 3, 4}, false);

  auto &active = config.hypothesisConfigs[KLOE::HypothesisCode::TAG_KS_PM];
  active.cuts.cutSet = KLOE::SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG;
  run(2);
  checkOutput(dir / (prefix + "DOUBLE_PICH_KL_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG_2.root"), {2}, true);

  active.cuts.cutSet = KLOE::SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG;
  active.modules.signalOnly = true;
  type = Controls::FileType::ALL_PHYS;
  run(3);
  const fs::path mc = tmp / "output" / "ALL_PHYS_TAG_KS_PM_NoSmearing" /
      "mk0_initial_analysis_all_phys_TAG_KS_PM_NoSmearing_pi+pi-pi+pi-_DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_3.root";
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
  checkOutput(dir / (prefix + "DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_5.root"), {1, 2, 3, 4}, false);
  active.cuts.cutSet = KLOE::SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG;
  run(6);
  TFile rejected((dir / (prefix + "DOUBLE_PICH_KL_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG_6.root")).string().c_str(), "READ");
  auto *rejectedTree = dynamic_cast<TTree *>(rejected.Get("h1"));
  BOOST_REQUIRE(rejectedTree);
  BOOST_CHECK_EQUAL(rejectedTree->GetEntries(), 0);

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
}
