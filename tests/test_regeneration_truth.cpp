#define BOOST_TEST_MODULE RegenerationTruthTests
#include <boost/test/unit_test.hpp>

#include <GeneratedVariables.h>
#include <AnalysisManager.h>
#include <ConfigManager.h>
#include <DataAccessWrapper.h>
#include <VariableConfig.h>
#include <const.h>
#include "../Subanalysis/InitialAnalysis/inc/initialanalysis.hpp"
#include "../Subanalysis/InitialAnalysis/inc/auxiliary_methods.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <boost/filesystem.hpp>
#include <TFile.h>
#include <TTree.h>

namespace
{
struct RegenerationFixture
{
  GeneratedVariables generated;
  ErrorHandling::ErrorLogs logger;
  std::vector<Int_t> pid{16, 10, 16, 8, 9, 7, 7, 1, 1, 1, 1};
  std::vector<Int_t> vertices{1, 1, 2, 3, 3, 4, 4, 5, 5, 6, 6};
  std::vector<Int_t> mother{50, 10, 16, 16, 7, 7};
  std::vector<Int_t> kine{101, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111};
  std::vector<Int_t> parents{0, 102, 101, 103, 106, 107};
  std::vector<Double_t> x{0., 10., -3., 20., 20., 20.};
  std::vector<Double_t> y{0., 0., 0., 0., 0., 0.};
  std::vector<Double_t> z{0., 0., 0., 0., 0., 0.};
  std::vector<Double_t> px{-110., 100., 80., 30., -30., 5., 6., 1., -1., 2., -2.};
  std::vector<Double_t> py{0., 0., 0., 1., -1., 0., 0., 2., -2., 3., -3.};
  std::vector<Double_t> pz{0., 0., 0., 3., -3., 0., 0., 4., -4., 5., -5.};
  std::vector<Double_t> ip, neutral, charged, curv, phi, cot;
  std::vector<std::vector<Double_t>> tracks, photons, clusters;
  std::vector<Int_t> good;
  Int_t muPlus = 0, muMinus = 0;
  Int_t hasKs00 = -1, hasKl00 = -1, hasPm0 = -1;
  Int_t otherFlag = -1;
  RegenerationTruth result;

  void reverseParticles()
  {
    std::reverse(pid.begin(), pid.end());
    std::reverse(vertices.begin(), vertices.end());
    std::reverse(kine.begin(), kine.end());
    std::reverse(px.begin(), px.end());
    std::reverse(py.begin(), py.end());
    std::reverse(pz.begin(), pz.end());
  }
  void chargedIsRegenerated()
  {
    vertices[3] = vertices[4] = 4;
    vertices[5] = vertices[6] = 3;
    x[4] = x[5] = -3.;
  }
  ErrorHandling::ErrorCodes run(Int_t truth = 2)
  {
    return generated.genVars(pid.size(), mother.size(), 0, pid.data(), vertices.data(), mother.data(),
                             x.data(), y.data(), z.data(), px.data(), py.data(), pz.data(), 1, truth,
                             ip, neutral, charged, tracks, 4, photons, curv, phi, cot, good, clusters,
                             muPlus, muMinus, kine.data(), parents.data(), result);
  }
  Int_t classify(UInt_t mcflag = 1)
  {
    Int_t truth = 0, semi = 0, isr = 0, hasPm = 0, has000 = 0,
          hasSemi = 0, hasKs = 0, hasKl = 0;
    generated.classifyChannel(logger, pid.size(), mother.size(), pid.data(), vertices.data(),
                              mother.data(), kine.data(), parents.data(), mcflag, truth, semi, otherFlag,
                              isr, hasPm, hasKs00, hasKl00, has000, hasSemi, hasKs, hasKl, hasPm0);
    return truth;
  }
};
}

BOOST_AUTO_TEST_CASE(charged_vertex_list_requires_quality_and_opposite_tracks)
{
  const std::vector<int> iv{0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 5, 6, 6, 7, 7, 9, 9};
  const std::vector<double> curvature{1, -1, 1, -1, -1, 1, 1, -1, 1, 1,
                                      1, -1, 1, 0, -1, 1,
                                      std::numeric_limits<double>::quiet_NaN(), 1, -1};
  const std::vector<int> quality{1, -1, 0, 1, 1, 1, 1};
  const auto vertices = AuxiliaryMethods::CheckVtxWithTwoTracks(iv, curvature, quality);
  BOOST_CHECK(vertices == std::vector<int>({1, 2}));
  BOOST_CHECK_THROW(AuxiliaryMethods::CheckVtxWithTwoTracks({1}, {}, {1}), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(regeneration_keeps_both_final_kaons_and_sums_segment_times)
{
  for (const bool chargedRegenerated : {false, true})
  {
    RegenerationFixture f;
    if (chargedRegenerated) f.chargedIsRegenerated();
    f.reverseParticles();
    BOOST_REQUIRE_EQUAL(f.classify(), 2);
    BOOST_REQUIRE(f.run() == ErrorHandling::ErrorCodes::NO_ERROR);
    BOOST_REQUIRE_EQUAL(f.result.status, 1);
    BOOST_CHECK_EQUAL(f.result.chargedOrigin, chargedRegenerated ? 2 : 1);
    BOOST_CHECK_EQUAL(f.result.neutralOrigin, chargedRegenerated ? 1 : 2);
    BOOST_CHECK_EQUAL(f.charged[0], chargedRegenerated ? 80. : -110.);
    BOOST_CHECK_EQUAL(f.neutral[0], chargedRegenerated ? -110. : 80.);
    BOOST_CHECK_EQUAL(f.charged[6], chargedRegenerated ? 20. : -3.);
    BOOST_CHECK_EQUAL(f.neutral[6], chargedRegenerated ? -3. : 20.);
    BOOST_REQUIRE_EQUAL(f.result.parentKL.size(), 9);
    BOOST_CHECK_EQUAL(f.result.parentKL[0], 100.);
    BOOST_CHECK_EQUAL(f.result.parentKL[6], 10.);
    BOOST_REQUIRE_EQUAL(f.tracks.size(), 2);
    BOOST_CHECK_EQUAL(f.tracks[0][0], 30.);
    BOOST_CHECK_EQUAL(f.tracks[1][0], -30.);
    const std::vector<Double_t> expectedPhotons{1., 2., 4., std::sqrt(21.),
                                                -1., -2., -4., std::sqrt(21.),
                                                2., 3., 5., std::sqrt(38.),
                                                -2., -3., -5., std::sqrt(38.)};
    BOOST_REQUIRE_EQUAL(f.result.photons.size(), expectedPhotons.size());
    for (size_t i = 0; i < expectedPhotons.size(); ++i)
      BOOST_CHECK_CLOSE(f.result.photons[i], expectedPhotons[i], 1e-8);
    const Double_t scale = PhysicsConstants::mK0 / (PhysicsConstants::cVel * PhysicsConstants::tau_S_nonCPT);
    const Double_t labScale = 1. / (PhysicsConstants::cVel * PhysicsConstants::tau_S_nonCPT);
    BOOST_CHECK_CLOSE(f.result.parentLab, 10. * std::hypot(100., PhysicsConstants::mK0) / 100. * labScale, 1e-8);
    BOOST_CHECK_CLOSE(f.result.regeneratedLab, 10. * std::hypot(80., PhysicsConstants::mK0) / 80. * labScale, 1e-8);
    BOOST_CHECK_CLOSE(chargedRegenerated ? f.result.chargedLab : f.result.neutralLab,
                      f.result.parentLab + f.result.regeneratedLab, 1e-8);
    BOOST_CHECK_CLOSE(f.result.parentProper, 10. * scale / 100., 1e-8);
    BOOST_CHECK_CLOSE(f.result.regeneratedProper, 10. * scale / 80., 1e-8);
    BOOST_CHECK_CLOSE(chargedRegenerated ? f.result.chargedProper : f.result.neutralProper,
                      10. * scale / 100. + 10. * scale / 80., 1e-8);
    BOOST_CHECK_CLOSE(chargedRegenerated ? f.result.neutralProper : f.result.chargedProper,
                      3. * scale / 110., 1e-8);
  }
}

BOOST_AUTO_TEST_CASE(regeneration_invalid_ancestry_is_not_reported_as_success)
{
  RegenerationFixture f;
  BOOST_REQUIRE(f.run() == ErrorHandling::ErrorCodes::NO_ERROR);
  f.parents[4] = 9999;
  BOOST_CHECK(f.run() == ErrorHandling::ErrorCodes::IMPROPER_MCTRUTH);
  BOOST_CHECK_EQUAL(f.result.status, 3);
  BOOST_CHECK(f.result.parentKL.empty());
  BOOST_CHECK(f.result.photons.empty());
  BOOST_CHECK_EQUAL(f.charged[0], 0.);
  BOOST_CHECK_EQUAL(f.neutral[0], 0.);
  f.parents[4] = 106;
  f.vertices[0] = 0;
  BOOST_CHECK(f.run() == ErrorHandling::ErrorCodes::IMPROPER_MCTRUTH);
  BOOST_CHECK_EQUAL(f.result.status, 3);
}

BOOST_AUTO_TEST_CASE(signal_generation_still_uses_existing_ks_kl_convention)
{
  RegenerationFixture f;
  f.pid.erase(f.pid.begin() + 2);
  f.vertices.erase(f.vertices.begin() + 2);
  f.kine.erase(f.kine.begin() + 2);
  f.px.erase(f.px.begin() + 2);
  f.py.erase(f.py.begin() + 2);
  f.pz.erase(f.pz.begin() + 2);
  f.mother[3] = 10;
  f.parents[3] = 102;
  BOOST_REQUIRE_EQUAL(f.classify(), 1);
  BOOST_REQUIRE(f.run(1) == ErrorHandling::ErrorCodes::NO_ERROR);
  BOOST_CHECK_EQUAL(f.result.status, 0);
  BOOST_CHECK_EQUAL(f.charged[0], -110.);
  BOOST_CHECK_EQUAL(f.charged[6], -3.);
  BOOST_CHECK_EQUAL(f.neutral[0], 100.);
  BOOST_CHECK_EQUAL(f.neutral[6], 20.);
  BOOST_REQUIRE_EQUAL(f.tracks.size(), 2);
  BOOST_CHECK_EQUAL(f.tracks[0][0], 30.);
  BOOST_CHECK_EQUAL(f.tracks[1][0], -30.);
  BOOST_CHECK_EQUAL(f.photons.size(), 4);
}

BOOST_AUTO_TEST_CASE(primary_kaon_two_pi0_flags_are_separate)
{
  RegenerationFixture f;
  f.pid.erase(f.pid.begin() + 2);
  f.vertices.erase(f.vertices.begin() + 2);
  f.kine.erase(f.kine.begin() + 2);
  f.mother[3] = 10;
  f.parents[3] = 102;

  BOOST_CHECK_EQUAL(f.classify(), 1);
  BOOST_CHECK_EQUAL(f.hasKs00, 0);
  BOOST_CHECK_EQUAL(f.hasKl00, 1);

  f.mother[2] = 10; f.parents[2] = 102;
  f.mother[3] = 16; f.parents[3] = 101;
  BOOST_CHECK_EQUAL(f.classify(), 1);
  BOOST_CHECK_EQUAL(f.hasKs00, 1);
  BOOST_CHECK_EQUAL(f.hasKl00, 0);

  f.pid[2] = f.pid[3] = 7;
  f.classify();
  BOOST_CHECK_EQUAL(f.hasKs00, 1);
  BOOST_CHECK_EQUAL(f.hasKl00, 1);

  f.pid.push_back(1);
  f.vertices.push_back(4);
  f.kine.push_back(112);
  f.classify();
  BOOST_CHECK_EQUAL(f.hasKs00, 0);
  BOOST_CHECK_EQUAL(f.hasKl00, 1);

  f.classify(0);
  BOOST_CHECK_EQUAL(f.hasKs00, 0);
  BOOST_CHECK_EQUAL(f.hasKl00, 0);

  RegenerationFixture regenerated;
  BOOST_CHECK_EQUAL(regenerated.classify(), 2);
  BOOST_CHECK_EQUAL(regenerated.hasKs00, 0);
  BOOST_CHECK_EQUAL(regenerated.hasKl00, 0);
  regenerated.chargedIsRegenerated();
  BOOST_CHECK_EQUAL(regenerated.classify(), 2);
  BOOST_CHECK_EQUAL(regenerated.hasKs00, 1);
  BOOST_CHECK_EQUAL(regenerated.hasKl00, 0);
}

BOOST_AUTO_TEST_CASE(four_charged_pions_and_pi0_have_a_distinct_truth_code)
{
  RegenerationFixture f;
  f.pid = {16, 10, 8, 9, 8, 9, 7, 1, 1};
  f.vertices = {1, 1, 2, 2, 3, 3, 3, 4, 4};
  f.mother = {50, 16, 10, 7};
  f.kine = {101, 102, 103, 104, 105, 106, 107, 108, 109};
  f.parents = {0, 101, 102, 107};

  BOOST_CHECK_EQUAL(f.classify(), 9);
  BOOST_CHECK_EQUAL(f.otherFlag, 6);
  f.vertices[6] = 2;
  BOOST_CHECK_EQUAL(f.classify(), 9);
  BOOST_CHECK_EQUAL(f.otherFlag, 6);

  f.pid.push_back(1);
  f.vertices.push_back(2);
  f.kine.push_back(110);
  BOOST_CHECK_EQUAL(f.classify(), 6);
  f.pid.pop_back(); f.vertices.pop_back(); f.kine.pop_back();
  f.pid.push_back(4);
  f.vertices.push_back(2);
  f.kine.push_back(110);
  BOOST_CHECK_EQUAL(f.classify(), 6);
  f.pid.pop_back(); f.vertices.pop_back(); f.kine.pop_back();

  f.vertices[4] = 2;
  BOOST_CHECK_EQUAL(f.classify(), 6);
  f.vertices[4] = 3;
  f.pid.resize(6); f.vertices.resize(6); f.kine.resize(6);
  BOOST_CHECK_EQUAL(f.classify(), 7);
  BOOST_CHECK_EQUAL(f.classify(0), 0);

  BOOST_CHECK_EQUAL(KLOE::channName.at(8), "MC sum");
  const auto savedCounts = KLOE::channEventCount;
  for (auto &entry : KLOE::channEventCount)
    entry.second = 0;
  KLOE::channEventCount[8] = 5;
  KLOE::channEventCount[9] = 1;
  BOOST_CHECK_EQUAL(KLOE::TotalCountMC(), 1);
  KLOE::channEventCount = savedCounts;
}

BOOST_AUTO_TEST_CASE(pm0_flag_follows_primary_decay_not_other_kaon_or_regeneration)
{
  RegenerationFixture f;
  f.pid = {16, 10, 8, 9, 8, 9, 7};
  f.vertices = {1, 1, 2, 2, 3, 3, 3};
  f.mother = {50, 16, 10};
  f.kine = {101, 102, 103, 104, 105, 106, 107};
  f.parents = {0, 101, 102};
  BOOST_CHECK_EQUAL(f.classify(), 9);
  BOOST_CHECK_EQUAL(f.hasPm0, 1);
  f.vertices[6] = 2;
  BOOST_CHECK_EQUAL(f.classify(), 9);
  BOOST_CHECK_EQUAL(f.hasPm0, 1);

  f.pid.push_back(1); f.vertices.push_back(3); f.kine.push_back(108);
  f.classify();
  BOOST_CHECK_EQUAL(f.hasPm0, 1);
  f.vertices.back() = 2;
  f.classify();
  BOOST_CHECK_EQUAL(f.hasPm0, 0);
  f.pid.pop_back(); f.vertices.pop_back(); f.kine.pop_back();
  f.vertices[6] = 3;
  f.classify();
  BOOST_CHECK_EQUAL(f.hasPm0, 1);
  f.classify(0);
  BOOST_CHECK_EQUAL(f.hasPm0, 0);

  RegenerationFixture regenerated;
  regenerated.pid = {16, 10, 16, 8, 9, 7};
  regenerated.vertices = {1, 1, 2, 3, 3, 3};
  regenerated.mother = {50, 10, 16};
  regenerated.kine = {101, 102, 103, 104, 105, 106};
  regenerated.parents = {0, 102, 103};
  regenerated.classify();
  BOOST_CHECK_EQUAL(regenerated.hasPm0, 0);
}

BOOST_AUTO_TEST_CASE(regeneration_is_written_before_preselection_and_after_tag)
{
  namespace fs = boost::filesystem;
  const char *path = std::getenv("KLOE_PROPERTIES_PATH");
  BOOST_REQUIRE(path);
  const fs::path source(path);
  const fs::path tmp = fs::temp_directory_path() / fs::unique_path("kloe-regen-%%%%-%%%%");
  fs::create_directories(tmp);
  struct Cleanup
  {
    fs::path path;
    ~Cleanup() { fs::remove_all(path); }
  } cleanup{tmp};
  fs::copy_file(source / "properties.json", tmp / "properties.json");
  fs::copy_file(source / "root-files.json", tmp / "root-files.json");
  std::ofstream((tmp / "cuts.json").string()) << R"({
    "listOfCuts":{"THREE_PI0_CONTROL_SAMPLE_TAG":[
      {"order":0,"cutId":"neuClusterSize","cutType":"O","cutValue":6,"cutCondition":">="},
      {"order":1,"cutId":"bestErrorSixGamma","cutType":"O","cutValue":2000,"cutCondition":"<="},
      {"order":2,"cutId":"InvMassKne","cutType":"T","cutValue":2.637,"cutCondition":"<="}
    ]}
  })";
  nlohmann::json configJson;
  std::ifstream((source / "analysis_config_MC_3pi0.json").string()) >> configJson;
  auto &modules = configJson["hypothesisConfigs"]["TAG_3PI0"]["modules"];
  for (const auto &name : {"momentumSmearing", "trilaterationKinFit", "signalKinFit",
                           "omegaKinFit", "chargedKinFit", "neutralKinFit", "threePi0KinFit",
                           "triangleReconstruction", "photonPairing"})
    modules[name] = false;
  modules["signalOnly"] = false;
  modules["kaonProperTimes"] = true;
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
  auto &analysisConfig = KLOE::AnalysisConfig::getInstance();
  analysisConfig.SetupLogger(logger);
  BOOST_REQUIRE(analysisConfig.LoadFromFile((tmp / "analysis.json").string()));

  const fs::path input = tmp / "input_v1.root";
  RegenerationFixture f;
  {
    TFile file(input.string().c_str(), "RECREATE");
    TTree tree("h1", "regeneration input");
    KLOE::VariableConfig variables;
    std::map<TString, std::array<Int_t, 16>> ints;
    std::map<TString, std::array<Float_t, 16>> floats;
    tree.Branch("QuaLv", ints["qualv"].data(), "QuaLv[16]/I");
    tree.Branch("UnmappedMC", ints["unmappedmc"].data(), "UnmappedMC/I");
    for (const auto &key : variables.GetAllKeys())
    {
      const auto *info = variables.GetVariableInfo(key);
      const std::string name = info->nameV1.Data();
      const std::string dimensions = info->isArray ? "[16]" : "";
      if (info->type == "Int_t")
        tree.Branch(name.c_str(), ints[key].data(), (name + dimensions + "/I").c_str());
      else if (info->type == "Float_t")
        tree.Branch(name.c_str(), floats[key].data(), (name + dimensions + "/F").c_str());
    }
    const auto copy = [](const auto &from, auto &to)
    {
      std::copy(from.begin(), from.end(), to.begin());
    };
    copy(f.pid, ints["pidmc"]); copy(f.vertices, ints["vtxmc"]);
    copy(f.kine, ints["kine"]); copy(f.mother, ints["mother"]); copy(f.parents, ints["kinmom"]);
    copy(f.x, floats["xvmc"]); copy(f.y, floats["yvmc"]); copy(f.z, floats["zvmc"]);
    copy(f.px, floats["pxmc"]); copy(f.py, floats["pymc"]); copy(f.pz, floats["pzmc"]);
    ints["ntmc"][0] = f.pid.size();
    ints["nvtxmc"][0] = f.mother.size();
    ints["nclumc"][0] = 6;
    ints["nrun"][0] = 1;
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
    const double mass = std::sqrt(36. - sum[0]*sum[0] - sum[1]*sum[1] - sum[2]*sum[2]);
    for (auto &energy : floats["enecl"])
      energy = (PhysicsConstants::mK0 - 17.2374) / mass;
    floats["bpx"][0] = 10.; floats["bpy"][0] = 5.; floats["bpz"][0] = 5.;
    floats["broots"][0] = 1020.;
    ints["vtxmc"][3] = ints["vtxmc"][4] = 4;
    ints["vtxmc"][5] = ints["vtxmc"][6] = 3;
    ints["nev"][0] = 1; ints["nclu"][0] = 4;
    tree.Fill();
    copy(f.vertices, ints["vtxmc"]);
    ints["nev"][0] = 2; ints["nclu"][0] = 6;
    ints["nv"][0] = 1; ints["ntv"][0] = 2;
    ints["iv"][0] = ints["iv"][1] = 1;
    ints["qualv"][0] = -1;
    floats["curv"][0] = 1.; floats["curv"][1] = -1.;
    floats["pxtv"][0] = 200.; floats["pxtv"][1] = -200.;
    tree.Fill();
    const std::vector<Int_t> pipiPi0Pid{16, 10, 8, 9, 8, 9, 7};
    const std::vector<Int_t> pipiPi0Vertices{1, 1, 3, 3, 4, 4, 4};
    const std::vector<Int_t> pipiPi0Kine{101, 102, 104, 105, 106, 107, 108};
    copy(pipiPi0Pid, ints["pidmc"]); copy(pipiPi0Vertices, ints["vtxmc"]);
    copy(pipiPi0Kine, ints["kine"]);
    ints["mother"][3] = 10; ints["kinmom"][3] = 102;
    ints["ntmc"][0] = pipiPi0Pid.size();
    ints["nev"][0] = 3;
    floats["curv"][1] = 1.;
    tree.Fill();
    ints["nev"][0] = 4;
    ints["ntv"][0] = 1;
    tree.Fill();
    ints["nev"][0] = 5;
    ints["ntv"][0] = 2;
    ints["qualv"][0] = 0;
    floats["curv"][1] = -1.;
    tree.Fill();
    tree.Write();
  }
  Controls::FileType fileType = Controls::FileType::ALL_PHYS;
  KLOE::pm00 obj;
  TChain chain("h1");
  BOOST_REQUIRE(chain.Add(input.string().c_str()));
  BOOST_REQUIRE_EQUAL(InitialAnalysis_ks_pm_tag_3pi0(chain, fileType, *logger, obj, true, 1), 0);
  const fs::path output = tmp / "output" / "ALL_PHYS_TAG_3PI0_NoSmearing" /
      "mk0_initial_analysis_all_phys_TAG_3PI0_NoSmearing_3pi0_THREE_PI0_CONTROL_SAMPLE_TAG_1.root";
  TFile file(output.string().c_str(), "READ");
  BOOST_REQUIRE(!file.IsZombie());
  for (const auto &name : {"BeforePreselection", "BeforeCuts", "h1"})
  {
    auto *tree = dynamic_cast<TTree *>(file.Get(name));
    BOOST_REQUIRE_MESSAGE(tree, name);
    BOOST_REQUIRE_EQUAL(tree->GetEntries(), std::string(name) == "BeforePreselection" ? 5 : 4);
    Int_t truth = 0, status = 0, chargedOrigin = 0, neutralOrigin = 0, times = 0, error = -1,
          hasKs00 = -1, hasKl00 = -1;
    Double_t physical = 0., parent = 0., regenerated = 0., proxy = 0.;
    std::vector<Double_t> *charged = nullptr, *neutral = nullptr, *kl = nullptr, *photons = nullptr, *track = nullptr;
    std::vector<Int_t> *vertexList = nullptr;
    if (std::string(name) == "h1")
      tree->SetBranchAddress("chargedVtxList", &vertexList);
    tree->SetBranchAddress("mctruth", &truth);
    tree->SetBranchAddress("generatedErrorCode", &error);
    BOOST_REQUIRE(tree->GetBranch("has_ks_00"));
    BOOST_REQUIRE(tree->GetBranch("has_kl_00"));
    BOOST_CHECK(!tree->GetBranch("has00"));
    tree->SetBranchAddress("has_ks_00", &hasKs00);
    tree->SetBranchAddress("has_kl_00", &hasKl00);
    tree->SetBranchAddress("regenerationTruthStatus", &status);
    tree->SetBranchAddress("regenerationChargedOrigin", &chargedOrigin);
    tree->SetBranchAddress("regenerationNeutralOrigin", &neutralOrigin);
    tree->SetBranchAddress("regenerationTimeStatus", &times);
    tree->SetBranchAddress("Kchmc", &charged); tree->SetBranchAddress("Knemc", &neutral);
    tree->SetBranchAddress("KLBeforeRegenerationMC", &kl);
    tree->SetBranchAddress("regenerationPhotonsMC", &photons); tree->SetBranchAddress("trk1MC", &track);
    tree->SetBranchAddress("KaonNeTimeCMMCPhysical", &physical);
    tree->SetBranchAddress("KaonNeTimeCMMC", &proxy);
    tree->SetBranchAddress("RegenerationKLTimeCMMC", &parent);
    tree->SetBranchAddress("RegenerationKSTimeCMMC", &regenerated);
    for (Long64_t i = 0; i < tree->GetEntries(); ++i)
    {
      tree->GetEntry(i);
      if (std::string(name) == "h1")
      {
        BOOST_REQUIRE(vertexList);
        BOOST_CHECK(*vertexList == (i == 0 ? std::vector<Int_t>{1} : std::vector<Int_t>{}));
      }
      if (truth == 9)
      {
        BOOST_CHECK_EQUAL(error, 0);
        BOOST_CHECK_EQUAL(status, 0);
        BOOST_CHECK_EQUAL(hasKs00, 0);
        BOOST_CHECK_EQUAL(hasKl00, 0);
        continue;
      }
      const bool primaryNeutral = std::string(name) == "BeforePreselection" && i == 0;
      BOOST_CHECK_EQUAL(truth, 2); BOOST_CHECK_EQUAL(error, 0); BOOST_CHECK_EQUAL(status, 1);
      BOOST_CHECK_EQUAL(hasKs00, primaryNeutral ? 1 : 0); BOOST_CHECK_EQUAL(hasKl00, 0);
      BOOST_CHECK_EQUAL(chargedOrigin, primaryNeutral ? 2 : 1);
      BOOST_CHECK_EQUAL(neutralOrigin, primaryNeutral ? 1 : 2); BOOST_CHECK_EQUAL(times, 1);
      BOOST_REQUIRE(charged); BOOST_REQUIRE(neutral); BOOST_REQUIRE(kl); BOOST_REQUIRE(photons); BOOST_REQUIRE(track);
      BOOST_CHECK_EQUAL(charged->at(0), primaryNeutral ? 80. : -110.);
      BOOST_CHECK_EQUAL(neutral->at(0), primaryNeutral ? -110. : 80.);
      BOOST_CHECK_EQUAL(kl->at(0), 100.); BOOST_CHECK_EQUAL(track->at(0), 30.);
      BOOST_CHECK_EQUAL(photons->size(), 16);
      if (primaryNeutral)
        BOOST_CHECK_CLOSE(proxy, physical, 1e-8);
      else
      {
        BOOST_CHECK_CLOSE(physical, parent + regenerated, 1e-8);
        BOOST_CHECK_GT(proxy, physical);
      }
    }
    tree->ResetBranchAddresses();
  }
  const fs::path dataWithoutMC = tmp / "data_without_mc_v1.root";
  {
    TFile original(input.string().c_str(), "READ");
    auto *sourceTree = dynamic_cast<TTree *>(original.Get("h1"));
    BOOST_REQUIRE(sourceTree);
    for (const auto *name : {"nCluMC", "nTMC", "nVtxMC", "VtxMC", "PidMC", "Mother", "Kine", "KinMom",
                             "PNum1", "PNum2", "PNum3", "xVMC", "yVMC", "zVMC", "PxMC", "PyMC", "PzMC"})
      sourceTree->SetBranchStatus(name, false);
    TFile dataFile(dataWithoutMC.string().c_str(), "RECREATE");
    auto *copy = sourceTree->CloneTree();
    BOOST_REQUIRE(copy);
    copy->Write();
  }
  {
    TChain dataChain("h1");
    BOOST_REQUIRE(dataChain.Add(dataWithoutMC.string().c_str()));
    BOOST_REQUIRE(dataChain.Add(input.string().c_str()));
    Controls::FileType dataType = Controls::FileType::DATA;
    BOOST_REQUIRE_EQUAL(InitialAnalysis_ks_pm_tag_3pi0(dataChain, dataType, *logger, obj, true, 3), 0);
    BOOST_CHECK_EQUAL(dataChain.GetTreeNumber(), 1);
    for (const auto *name : {"nCluMC", "nTMC", "nVtxMC", "PidMC", "VtxMC", "Mother", "Kine", "KinMom",
                             "PNum1", "PxMC", "UnmappedMC"})
    {
      auto *branch = dataChain.GetTree()->GetBranch(name);
      BOOST_REQUIRE(branch);
      BOOST_CHECK(!dataChain.GetTree()->GetBranchStatus(name));
    }
    BOOST_CHECK(dataChain.GetTree()->GetBranchStatus("nEv"));
    const fs::path dataOutput = tmp / "output" / "DATA_TAG_3PI0_NoSmearing" /
        "dk0_initial_analysis_TAG_3PI0_NoSmearing_3pi0_THREE_PI0_CONTROL_SAMPLE_TAG_3.root";
    TFile result(dataOutput.string().c_str(), "READ");
    BOOST_REQUIRE(!result.IsZombie());
    auto *tree = dynamic_cast<TTree *>(result.Get("h1"));
    BOOST_REQUIRE(tree);
    BOOST_CHECK_EQUAL(tree->GetEntries(), 8);
    auto *mcTree = dynamic_cast<TTree *>(file.Get("h1"));
    BOOST_REQUIRE(mcTree);
    const auto *mcBranches = mcTree->GetListOfBranches();
    BOOST_CHECK_EQUAL(tree->GetListOfBranches()->GetEntries(), mcBranches->GetEntries());
    for (Int_t i = 0; i < mcBranches->GetEntries(); ++i)
      BOOST_CHECK_MESSAGE(tree->GetBranch(mcBranches->At(i)->GetName()),
                          "DATA h1 missing branch " << mcBranches->At(i)->GetName());
    for (const auto *name : {"ntmc", "nvtxmc", "pidmc", "vtxmc", "mother", "kine", "kinmom",
                             "xvmc", "pxmc", "Kchmc", "Knemc", "trk1MC"})
      BOOST_CHECK_MESSAGE(tree->GetBranch(name), "DATA h1 missing MC output branch " << name);
    Int_t ntmc = -1;
    std::vector<Int_t> *kine = nullptr, *mother = nullptr;
    tree->SetBranchAddress("ntmc", &ntmc);
    tree->SetBranchAddress("kine", &kine);
    tree->SetBranchAddress("mother", &mother);
    for (Long64_t i = 0; i < tree->GetEntries(); ++i)
    {
      tree->GetEntry(i);
      BOOST_CHECK_EQUAL(ntmc, 0);
      BOOST_REQUIRE(kine); BOOST_REQUIRE(mother);
      BOOST_CHECK(kine->empty());
      BOOST_CHECK(std::all_of(mother->begin(), mother->end(), [](Int_t value) { return value == 0; }));
    }
  }
  {
    const fs::path dataV2 = tmp / "data_v2.root";
    fs::copy_file(input, dataV2);
    TChain dataChain("h1");
    BOOST_REQUIRE(dataChain.Add(dataV2.string().c_str()));
    KLOE::DataAccessWrapper data(dataChain, *logger, true, true, false);
    BOOST_REQUIRE(data.Initialize());
    BOOST_REQUIRE(data.Next());
    BOOST_CHECK_EQUAL(data.GetNRun(), 1);
    BOOST_CHECK(data.GetCurrentFileVersion() == KLOE::DataAccessWrapper::FileVersion::V2);
    BOOST_CHECK(!dataChain.GetTree()->GetBranchStatus("Mother"));
    BOOST_CHECK(!dataChain.GetTree()->GetBranchStatus("UnmappedMC"));
  }
  const fs::path missingQuality = tmp / "missing_quality_v1.root";
  {
    TFile original(input.string().c_str(), "READ");
    auto *sourceTree = dynamic_cast<TTree *>(original.Get("h1"));
    BOOST_REQUIRE(sourceTree);
    sourceTree->SetBranchStatus("QuaLv", false);
    TFile missing(missingQuality.string().c_str(), "RECREATE");
    auto *copy = sourceTree->CloneTree();
    BOOST_REQUIRE(copy);
    copy->Write();
  }
  TChain incomplete("h1");
  BOOST_REQUIRE(incomplete.Add(input.string().c_str()));
  BOOST_REQUIRE(incomplete.Add(missingQuality.string().c_str()));
  BOOST_REQUIRE(incomplete.Add(input.string().c_str()));
  BOOST_CHECK_EQUAL(InitialAnalysis_ks_pm_tag_3pi0(incomplete, fileType, *logger, obj, true, 2), 1);
  BOOST_CHECK_EQUAL(incomplete.GetTreeNumber(), 1);
}
