#define BOOST_TEST_MODULE KsPmTagFlowTests
#include <boost/test/unit_test.hpp>

#include "../Subanalysis/InitialAnalysis/inc/initialanalysis.hpp"
#include "../Subanalysis/InitialAnalysis/inc/KsTagThreePi0.h"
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
  floats["pxtv"][6] = floats["pxtv"][7] = 4.;
  floats["pytv"][6] = floats["pytv"][7] = -10.;
  floats["pztv"][6] = goodMomentum; floats["pztv"][7] = -goodMomentum;
  floats["vtxcov1"][3] = 0.16; floats["vtxcov4"][3] = 0.25; floats["vtxcov6"][3] = 0.36;
  ints["nclu"][0] = 3; ints["ntcl"][0] = 1; ints["asscl"][0] = 1;
  floats["enecl"][0] = 40.; floats["enecl"][1] = 20.; floats["enecl"][2] = 19.;
  ints["ntmc"][0] = 7; ints["pidmc"][6] = 7; ints["vtxmc"][6] = 3; ints["kine"][6] = 107;
  tree.Fill();
  ints["ntmc"][0] = 6;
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

void createThreePi0Input(const fs::path &path, bool signalMC = false)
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
  if (signalMC)
  {
    const std::array<int, 10> signalPid{16, 10, 8, 9, 7, 7, 1, 1, 1, 1};
    const std::array<int, 10> signalVtx{1, 1, 2, 2, 3, 3, 4, 4, 5, 5};
    ints["ntmc"][0] = 10;
    ints["nvtxmc"][0] = 5;
    for (size_t i = 0; i < signalPid.size(); ++i)
    {
      ints["pidmc"][i] = signalPid[i];
      ints["vtxmc"][i] = signalVtx[i];
    }
  }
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
  for (int i = 0; i < 6; ++i) ints["pnum1"][i] = (signalMC ? 107 : 108) + i;
  ints["nev"][0] = 5; ints["nclu"][0] = 7; tree.Fill();
  ints["nev"][0] = 6; ints["qualv"][0] = 0;
  if (signalMC) ints["vtxmc"][0] = 0;
  tree.Fill();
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
  Int_t doubleFit = 0, doublePullsStatus = 0;
  Int_t pmpi0Candidate = 0, pmpi0Flight = 0, pmpi0MissingStatus = 0, pmpi0Triangle = 0;
  Double_t pmpi0Mass2 = 0., pmpi0Mass = 0.;
  std::vector<Double_t> *flight = nullptr, *missing = nullptr, *track1 = nullptr, *track2 = nullptr;
  Int_t mcflag = -1, mctruth = -1, hasKsPM = -1, hasPM0 = -1, generatedPhotonStatus = -1;
  bool ksFitConverged = false, klFitConverged = false;
  std::vector<Int_t> *ksIndices = nullptr, *klIndices = nullptr, *neutral = nullptr;
  std::vector<Double_t> *ksMc = nullptr;
  std::vector<Double_t> *doubleKS = nullptr, *doubleKL = nullptr, *doublePhi = nullptr, *doublePulls = nullptr;
  std::vector<Double_t> *doubleParams = nullptr, *doubleErrors = nullptr, *klPMParams = nullptr;
  Double_t doubleChi2 = -999.;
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
  tree->SetBranchAddress("PMDoubleFitStatus", &doubleFit);
  tree->SetBranchAddress("PMDoubleFitPullsStatus", &doublePullsStatus);
  tree->SetBranchAddress("KLPMpi0CandidateStatus", &pmpi0Candidate);
  tree->SetBranchAddress("KLPMpi0KaonFlightStatus", &pmpi0Flight);
  tree->SetBranchAddress("KLPMpi0MissingStatus", &pmpi0MissingStatus);
  tree->SetBranchAddress("KLPMpi0TriangleStatus", &pmpi0Triangle);
  tree->SetBranchAddress("KLPMpi0KaonFlight", &flight);
  tree->SetBranchAddress("KLPMpi0Missing", &missing);
  tree->SetBranchAddress("KLPMpi0Track1", &track1);
  tree->SetBranchAddress("KLPMpi0Track2", &track2);
  tree->SetBranchAddress("KLPMpi0MissingMass2", &pmpi0Mass2);
  tree->SetBranchAddress("KLPMpi0MissingMass", &pmpi0Mass);
  tree->SetBranchAddress("KchrecPMDoubleFitKS", &doubleKS);
  tree->SetBranchAddress("KchrecPMDoubleFitKL", &doubleKL);
  tree->SetBranchAddress("phiMomPMDoubleFit", &doublePhi);
  tree->SetBranchAddress("pullsPMDoubleFit", &doublePulls);
  tree->SetBranchAddress("ParamPMDouble", &doubleParams);
  tree->SetBranchAddress("ErrorsPMDouble", &doubleErrors);
  tree->SetBranchAddress("ParamPMKL", &klPMParams);
  tree->SetBranchAddress("Chi2PMDoubleKinFit", &doubleChi2);
  tree->SetBranchAddress("vtakenKS", &ksIndices);
  tree->SetBranchAddress("vtakenKL", &klIndices);
  tree->SetBranchAddress("neutralCluList", &neutral);
  tree->SetBranchAddress("mcflag", &mcflag);
  tree->SetBranchAddress("mctruth", &mctruth);
  tree->SetBranchAddress("hasKsPM", &hasKsPM);
  tree->SetBranchAddress("hasPM0", &hasPM0);
  tree->SetBranchAddress("generatedPhotonsStatus", &generatedPhotonStatus);
  tree->SetBranchAddress("Kchmc", &ksMc);
  for (size_t i = 0; i < expected.size(); ++i)
  {
    tree->GetEntry(i);
    BOOST_CHECK_EQUAL(nev, expected[i]);
    BOOST_CHECK_EQUAL(mcflag, 0);
    BOOST_CHECK_EQUAL(mctruth, 0);
    BOOST_CHECK_EQUAL(hasKsPM, 0);
    BOOST_CHECK_EQUAL(hasPM0, 0);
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
    if (klStatus != 1)
    {
      BOOST_CHECK_EQUAL(doubleFit, 0);
      BOOST_REQUIRE(doubleKS);
      BOOST_CHECK(doubleKS->empty());
    }
    else
      BOOST_CHECK(doubleFit == 1 || doubleFit == 3);
    BOOST_CHECK(threePi0Pre == 1 || threePi0Pre == 2);
    BOOST_CHECK(sixGammaStatus == 0 || sixGammaStatus == 1 || sixGammaStatus == 2 || sixGammaStatus == 3);
    BOOST_REQUIRE(ksIndices); BOOST_REQUIRE(klIndices); BOOST_REQUIRE(neutral);
    if (nev == 2)
    {
      BOOST_CHECK_EQUAL(ksIndices->at(0), 1);
      BOOST_CHECK_EQUAL(klIndices->at(0), 3);
      BOOST_CHECK_EQUAL(klStatus, 1);
      BOOST_CHECK_EQUAL(pmpi0Candidate, 1);
      BOOST_CHECK_EQUAL(pmpi0Flight, 1);
      BOOST_CHECK_EQUAL(pmpi0MissingStatus, 1);
      BOOST_CHECK_EQUAL(pmpi0Triangle, 2);
      BOOST_REQUIRE(flight); BOOST_REQUIRE(missing); BOOST_REQUIRE(track1); BOOST_REQUIRE(track2);
      BOOST_REQUIRE_EQUAL(flight->size(), 10);
      BOOST_REQUIRE_EQUAL(missing->size(), 4);
      for (size_t j = 0; j < 4; ++j)
        BOOST_CHECK_SMALL(missing->at(j) - flight->at(j) + track1->at(j) + track2->at(j), 1e-8);
      double expectedMass2 = missing->at(3) * missing->at(3);
      for (size_t j = 0; j < 3; ++j) expectedMass2 -= missing->at(j) * missing->at(j);
      BOOST_CHECK_SMALL(expectedMass2 - pmpi0Mass2, 1e-8);
      BOOST_CHECK_LT(pmpi0Mass2, 0.);
      BOOST_CHECK_LT(pmpi0Mass, 0.);
      BOOST_CHECK_SMALL(std::copysign(pmpi0Mass * pmpi0Mass, pmpi0Mass) - pmpi0Mass2, 1e-8);
      BOOST_CHECK(*neutral == std::vector<Int_t>{2});
      BOOST_REQUIRE_EQUAL(doubleFit, 1);
      BOOST_REQUIRE(doubleKS); BOOST_REQUIRE(doubleKL); BOOST_REQUIRE(doublePhi); BOOST_REQUIRE(doublePulls);
      BOOST_REQUIRE(doubleParams); BOOST_REQUIRE(doubleErrors); BOOST_REQUIRE(klPMParams);
      BOOST_REQUIRE_EQUAL(doubleKS->size(), 10);
      BOOST_REQUIRE_EQUAL(doubleKL->size(), 10);
      BOOST_REQUIRE_EQUAL(doublePhi->size(), 7);
      BOOST_CHECK(std::isfinite(doubleChi2));
      BOOST_REQUIRE_EQUAL(doublePulls->size(), 22);
      BOOST_REQUIRE_EQUAL(doubleParams->size(), 22);
      BOOST_REQUIRE_EQUAL(doubleErrors->size(), 22);
      BOOST_REQUIRE_EQUAL(klFit, 1);
      BOOST_REQUIRE_EQUAL(klPMParams->size(), 16);
      BOOST_CHECK_CLOSE(doubleParams->at(0), 30., 0.0001);
      BOOST_CHECK_CLOSE(klPMParams->at(0), 30., 0.0001);
      BOOST_CHECK_SMALL(doubleKS->at(6) - 2., 1e-8);
      BOOST_CHECK_SMALL(doubleKL->at(6) - 30., 1e-8);
      BOOST_CHECK_CLOSE(doubleErrors->at(0), 0.4, 0.001);
      BOOST_CHECK_CLOSE(doubleErrors->at(1), 0.5, 0.001);
      BOOST_CHECK_CLOSE(doubleErrors->at(2), 0.6, 0.001);
      for (size_t parameter : {0, 1, 2, 19, 20, 21})
        BOOST_CHECK_EQUAL(doublePulls->at(parameter), -999.);
      BOOST_CHECK(doublePullsStatus == 1 || doublePullsStatus == 3);
      BOOST_CHECK(std::all_of(doublePulls->begin(), doublePulls->end(),
                              [](Double_t value) { return std::isfinite(value); }));
      BOOST_CHECK_SMALL(doubleKS->at(5) - PhysicsConstants::mK0, 0.1);
      BOOST_CHECK_SMALL(doubleKL->at(5) - PhysicsConstants::mK0, 0.1);
      for (size_t component = 0; component < 4; ++component)
        BOOST_CHECK_SMALL(doublePhi->at(component) - doubleKS->at(component) - doubleKL->at(component), 0.1);
    }
    if (nev == 4)
    {
      BOOST_CHECK_NE(pmpi0Candidate, 1);
      BOOST_CHECK_EQUAL(pmpi0MissingStatus, 0);
      BOOST_REQUIRE(missing);
      BOOST_CHECK(missing->empty());
      BOOST_CHECK_EQUAL(pmpi0Mass2, -999.);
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

BOOST_AUTO_TEST_CASE(two_photon_triangle_and_independent_flight_momentum)
{
  ErrorHandling::ErrorLogs logger;
  TChain chain("h1");
  KLOE::DataAccessWrapper data(chain, logger);
  KLOE::BaseKinematics kinematics;
  kinematics.resize();
  KLOE::pm00 obj;
  AnalysisSegments segments(data, kinematics, obj, logger);
  const StageResult passed{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  const StageResult notRun;
  const std::vector<Double_t> boost{-85., 0., 0., 520.}, ip{0., 0., 0.};
  kinematics.bhabha_mom = {15., 0., 0., 1020.};
  const double positions[3][3] = {{100., 20., 10.}, {80., -30., 10.}, {120., 40., -20.}};
  for (int i = 0; i < 3; ++i)
  {
    for (int j = 0; j < 3; ++j)
      kinematics.cluster[j].push_back(positions[i][j]);
    const double distance = std::sqrt(std::pow(positions[i][0] - 20., 2) +
                                      std::pow(positions[i][1], 2) + std::pow(positions[i][2], 2));
    kinematics.cluster[3].push_back((100. + distance) / PhysicsConstants::cVel + (i == 1 ? 0.5 : 0.));
    kinematics.cluster[4].push_back(50.);
    kinematics.neutralCluList.push_back(i + 1);
  }
  const auto result = segments.ReconstructTriangleTwo(passed, passed, boost, passed, ip);
  BOOST_REQUIRE(result.stage.status == StageStatus::PASSED);
  BOOST_REQUIRE_EQUAL(result.indices.size(), 2);
  BOOST_CHECK_EQUAL(result.indices[0], 0);
  BOOST_CHECK_EQUAL(result.indices[1], 2);
  BOOST_REQUIRE_EQUAL(result.pion.size(), 10);
  BOOST_CHECK_SMALL(result.pion[6] - 20., 1e-8);
  BOOST_CHECK_SMALL(result.pion[7], 1e-8);
  BOOST_CHECK_SMALL(result.vertexSpread, 1e-8);
  BOOST_CHECK_SMALL(result.residualSum, 1e-8);
  for (size_t j = 0; j < 4; ++j)
    BOOST_CHECK_SMALL(result.pion[j] - result.photons[0][j] - result.photons[1][j], 1e-8);
  BOOST_CHECK(std::isfinite(result.pion[5]) && result.pion[5] > 0.);
  BOOST_CHECK(segments.ReconstructTriangleTwo(passed, notRun, boost, passed, ip).stage.status == StageStatus::NOT_RUN);
  kinematics.neutralCluList.resize(1);
  BOOST_CHECK(segments.ReconstructTriangleTwo(passed, passed, boost, passed, ip).stage.status == StageStatus::FAILED);
  kinematics.neutralCluList = {1, 4};
  BOOST_CHECK(segments.ReconstructTriangleTwo(passed, passed, boost, passed, ip).stage.status == StageStatus::ERROR);

  PhysicsConstants::mK0 = 497.611;
  kinematics.bhabha_mom = {15., 2., 1., 1020.};
  kinematics.bhabha_vtx = {1., 2., 3.};
  ChargedCandidate candidate;
  candidate.stage = passed;
  candidate.kaon = {1., 2., 3., 400., 0., 0., 21., 12., 8., 0.};
  std::vector<Double_t> first, second;
  BOOST_REQUIRE(segments.ChargedMomentumFromVertex(candidate, first).status == StageStatus::PASSED);
  candidate.kaon[0] = -300.; candidate.kaon[1] = 4.; candidate.kaon[2] = 50.;
  BOOST_REQUIRE(segments.ChargedMomentumFromVertex(candidate, second).status == StageStatus::PASSED);
  BOOST_REQUIRE_EQUAL(first.size(), 10);
  BOOST_CHECK_EQUAL_COLLECTIONS(first.begin(), first.end(), second.begin(), second.end());
  BOOST_CHECK_SMALL(first[0] * 10. - first[1] * 20., 1e-8);
  BOOST_CHECK_SMALL(first[0] * 5. - first[2] * 20., 1e-8);
  double oppositeMass2 = std::pow(kinematics.bhabha_mom[3] - first[3], 2);
  for (size_t i = 0; i < 3; ++i)
    oppositeMass2 -= std::pow(kinematics.bhabha_mom[i] - first[i], 2);
  BOOST_CHECK_SMALL(oppositeMass2 - std::pow(PhysicsConstants::mK0, 2), 1e-6);
  candidate.kaon[6] = 1.; candidate.kaon[7] = 2.; candidate.kaon[8] = 3.;
  BOOST_CHECK(segments.ChargedMomentumFromVertex(candidate, second).status == StageStatus::ERROR);
  BOOST_CHECK(second.empty());
}

BOOST_AUTO_TEST_CASE(pm_double_fit_enforces_both_masses_and_conservation)
{
  PhysicsConstants::mK0 = 497.611;
  PhysicsConstants::mPiCh = 139.57039;
  auto *logger = new ErrorHandling::ErrorLogs();
  KLOE::PMDoubleKinFit fit(22, 0, 6, 50, 0.000001, *logger);
  const std::vector<Double_t> ksTracks[2] = {{210., 50., 5.}, {-210., 50., 5.}};
  const std::vector<Double_t> klTracks[2] = {{5., -45., 210.}, {5., -45., -210.}};
  const std::vector<Double_t> trackErrors[2] = {{1.125, 1.125, 1.62}, {1.125, 1.125, 1.62}};
  const std::vector<Double_t> ksVertex = {1., 1., 1.}, klVertex = {20., 2., 1.};
  const std::vector<Double_t> vertexErrors = {0.3, 0.3, 0.3};
  const std::vector<Double_t> phi = {10., 10., 10., 1020.}, phiErrors = {1., 1., 1., 1.};
  const std::vector<Double_t> beam = {0., 0., 0.}, beamErrors = {1., 1., 1.};
  fit.SetParameters(ksTracks, trackErrors, klTracks, trackErrors, ksVertex,
                    klVertex, vertexErrors, phi, phiErrors, beam, beamErrors);
  BOOST_REQUIRE(fit.Reconstruct() == ErrorHandling::ErrorCodes::NO_ERROR);
  std::vector<Double_t> params, errors, fitted, fittedErrors, tracksKS[2], tracksKL[2];
  std::vector<Double_t> kaonKS, boostKS, kaonKL, boostKL, ip, phiFit, pulls;
  Double_t chi2 = 0.;
  fit.GetResults(params, errors, fitted, fittedErrors, tracksKS, tracksKL, kaonKS, boostKS,
                 kaonKL, boostKL, ip, phiFit, chi2, pulls);
  BOOST_REQUIRE_EQUAL(params.size(), 22);
  BOOST_REQUIRE_EQUAL(fitted.size(), 22);
  BOOST_REQUIRE_EQUAL(kaonKS.size(), 10);
  BOOST_REQUIRE_EQUAL(kaonKL.size(), 10);
  BOOST_REQUIRE_EQUAL(phiFit.size(), 7);
  BOOST_CHECK_SMALL(kaonKS[5] - PhysicsConstants::mK0, 0.01);
  BOOST_CHECK_SMALL(kaonKL[5] - PhysicsConstants::mK0, 0.01);
  for (size_t i = 0; i < 4; ++i)
    BOOST_CHECK_SMALL(phiFit[i] - kaonKS[i] - kaonKL[i], 0.01);
  for (size_t i = 0; i < 3; ++i)
  {
    BOOST_CHECK_CLOSE(params[i], klVertex[i], 1e-8);
    BOOST_CHECK_CLOSE(kaonKS[6 + i], ksVertex[i], 1e-8);
    BOOST_CHECK_CLOSE(kaonKL[6 + i], klVertex[i], 1e-8);
  }
  BOOST_CHECK(std::isfinite(chi2));

  const auto originalFitted = fitted;
  const auto originalIP = ip;
  const std::vector<Double_t> otherKSVertex = {4., 5., 6.};
  fit.SetParameters(ksTracks, trackErrors, klTracks, trackErrors, otherKSVertex,
                    klVertex, vertexErrors, phi, phiErrors, beam, beamErrors);
  BOOST_REQUIRE(fit.Reconstruct() == ErrorHandling::ErrorCodes::NO_ERROR);
  fit.GetResults(params, errors, fitted, fittedErrors, tracksKS, tracksKL, kaonKS, boostKS,
                 kaonKL, boostKL, ip, phiFit, chi2, pulls);
  for (size_t i = 0; i < fitted.size(); ++i)
    BOOST_CHECK_SMALL(fitted[i] - originalFitted[i], 1e-8);
  for (size_t i = 0; i < 3; ++i)
  {
    BOOST_CHECK_SMALL(ip[i] - originalIP[i], 1e-8);
    BOOST_CHECK_CLOSE(kaonKS[6 + i], otherKSVertex[i], 1e-8);
  }

  const std::vector<Double_t> otherKLVertex = {20., 2., 1.5};
  fit.SetParameters(ksTracks, trackErrors, klTracks, trackErrors, otherKSVertex,
                    otherKLVertex, vertexErrors, phi, phiErrors, beam, beamErrors);
  BOOST_REQUIRE(fit.Reconstruct() == ErrorHandling::ErrorCodes::NO_ERROR);
  fit.GetResults(params, errors, fitted, fittedErrors, tracksKS, tracksKL, kaonKS, boostKS,
                 kaonKL, boostKL, ip, phiFit, chi2, pulls);
  for (size_t i = 0; i < 3; ++i)
    BOOST_CHECK_CLOSE(params[i], otherKLVertex[i], 1e-8);
  BOOST_CHECK_CLOSE(ip[2] - originalIP[2], 0.5, 1e-6);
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
  Int_t truth = 0, ksFlag = 0, klFlag = 0, pm0Flag = -1, generatedError = -1;
  std::vector<Double_t> *ksMc = nullptr, *klMc = nullptr, *ksTrack = nullptr, *klTrack = nullptr;
  mcTree->SetBranchAddress("mctruth", &truth);
  mcTree->SetBranchAddress("hasKsPM", &ksFlag);
  mcTree->SetBranchAddress("hasKlPM", &klFlag);
  mcTree->SetBranchAddress("hasPM0", &pm0Flag);
  mcTree->SetBranchAddress("generatedErrorCode", &generatedError);
  mcTree->SetBranchAddress("Kchmc", &ksMc); mcTree->SetBranchAddress("Knemc", &klMc);
  mcTree->SetBranchAddress("trk1KSmc", &ksTrack); mcTree->SetBranchAddress("trk1KLmc", &klTrack);
  mcTree->GetEntry(0);
  BOOST_CHECK_EQUAL(truth, 7);
  BOOST_CHECK_EQUAL(ksFlag, 1); BOOST_CHECK_EQUAL(klFlag, 1);
  BOOST_CHECK_EQUAL(pm0Flag, 0);
  BOOST_CHECK_EQUAL(generatedError, 0);
  BOOST_REQUIRE(ksMc); BOOST_REQUIRE(klMc); BOOST_REQUIRE(ksTrack); BOOST_REQUIRE(klTrack);
  BOOST_CHECK_EQUAL(ksMc->at(6), 2.);
  BOOST_CHECK_EQUAL(klMc->at(6), 30.);
  BOOST_CHECK_EQUAL(ksTrack->size(), 4);
  BOOST_CHECK_EQUAL(klTrack->size(), 4);
  mcTree->GetEntry(1);
  BOOST_CHECK_EQUAL(truth, 9);
  BOOST_CHECK_EQUAL(ksFlag, 1);
  BOOST_CHECK_EQUAL(klFlag, 0);
  BOOST_CHECK_EQUAL(pm0Flag, 1);
  mcTree->GetEntry(2);
  BOOST_CHECK_EQUAL(pm0Flag, 0);
  auto *mcCounts = dynamic_cast<TTree *>(mcFile.Get("EventCounts"));
  BOOST_REQUIRE(mcCounts);
  std::string *countStage = nullptr, *countCategory = nullptr;
  Long64_t count = 0;
  mcCounts->SetBranchAddress("stage", &countStage);
  mcCounts->SetBranchAddress("category", &countCategory);
  mcCounts->SetBranchAddress("count", &count);
  bool sawPm0Count = false;
  for (Long64_t i = 0; i < mcCounts->GetEntries(); ++i)
  {
    mcCounts->GetEntry(i);
    if (*countStage == "selected" && *countCategory == "hasPM0")
    {
      BOOST_CHECK_EQUAL(count, 1);
      sawPm0Count = true;
    }
  }
  BOOST_CHECK(sawPm0Count);

  active.modules.classifyMCVariables = false;
  run(12);
  TFile unclassified((tmp / "output" / "ALL_PHYS_TAG_KS_PM_NoSmearing" /
      "mk0_initial_analysis_all_phys_TAG_KS_PM_NoSmearing_DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_12.root").string().c_str(), "READ");
  auto *unclassifiedTree = dynamic_cast<TTree *>(unclassified.Get("h1"));
  BOOST_REQUIRE(unclassifiedTree);
  BOOST_REQUIRE_EQUAL(unclassifiedTree->GetEntries(), 4);
  Int_t unclassifiedPM0 = -1;
  unclassifiedTree->SetBranchAddress("hasPM0", &unclassifiedPM0);
  unclassifiedTree->GetEntry(1);
  BOOST_CHECK_EQUAL(unclassifiedPM0, 0);
  active.modules.classifyMCVariables = true;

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

  active.modules.pmKinFit = false;
  run(6);
  TFile disabledFit((dir / (prefix + "DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_6.root")).string().c_str(), "READ");
  auto *disabledTree = dynamic_cast<TTree *>(disabledFit.Get("h1"));
  BOOST_REQUIRE(disabledTree);
  BOOST_REQUIRE_EQUAL(disabledTree->GetEntries(), 4);
  Int_t disabledPM = -1, disabledDouble = -1;
  disabledTree->SetBranchAddress("KLPMFitStatus", &disabledPM);
  disabledTree->SetBranchAddress("PMDoubleFitStatus", &disabledDouble);
  for (Long64_t i = 0; i < disabledTree->GetEntries(); ++i)
  {
    disabledTree->GetEntry(i);
    BOOST_CHECK_EQUAL(disabledPM, 0);
    BOOST_CHECK_EQUAL(disabledDouble, 0);
  }
  active.modules.pmKinFit = true;

  const auto originalDouble = Utils::properties["variables"]["KinFit"]["PMDouble"];
  Utils::properties["variables"]["KinFit"]["PMDouble"]["loopCount"] = 1;
  run(10);
  TFile failedDouble((dir / (prefix + "DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG_10.root")).string().c_str(), "READ");
  auto *failedDoubleTree = dynamic_cast<TTree *>(failedDouble.Get("h1"));
  BOOST_REQUIRE(failedDoubleTree);
  BOOST_REQUIRE_EQUAL(failedDoubleTree->GetEntries(), 4);
  Int_t failedDoubleStatus = 0, failedDoubleEvent = 0;
  std::vector<Double_t> *failedDoubleKaon = nullptr;
  failedDoubleTree->SetBranchAddress("PMDoubleFitStatus", &failedDoubleStatus);
  failedDoubleTree->SetBranchAddress("KchrecPMDoubleFitKS", &failedDoubleKaon);
  failedDoubleTree->SetBranchAddress("nev", &failedDoubleEvent);
  bool sawDoubleFailure = false;
  for (Long64_t i = 0; i < failedDoubleTree->GetEntries(); ++i)
  {
    failedDoubleTree->GetEntry(i);
    if (failedDoubleEvent == 2)
    {
      BOOST_CHECK_EQUAL(failedDoubleStatus, 3);
      BOOST_REQUIRE(failedDoubleKaon);
      BOOST_CHECK(failedDoubleKaon->empty());
      sawDoubleFailure = true;
    }
  }
  BOOST_CHECK(sawDoubleFailure);
  Utils::properties["variables"]["KinFit"]["PMDouble"] = nullptr;
  TChain invalidDoubleChain("h1");
  BOOST_REQUIRE(invalidDoubleChain.Add(input.string().c_str()));
  BOOST_CHECK_NE(InitialAnalysis_ks_pm_tag_kl_pm(invalidDoubleChain, type, *logger, object, true, 11), 0);
  Utils::properties["variables"]["KinFit"]["PMDouble"] = originalDouble;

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
  Int_t pmpi0Candidate = 0, pmpi0Triangle = 0, pmpi0Missing = 0;
  Int_t ksTimeStatus = 0, klTimeStatus = 0;
  Int_t klThreePi0TimeStatus = 0;
  Double_t ksTime = -999., klTime = -999., deltaTime = -999., fitChi2 = -999.;
  Double_t klThreePi0Time = -999., deltaThreePi0Time = -999.;
  bool sawTriangleSix = false;
  std::vector<Int_t> *clusters = nullptr, *selected = nullptr, *triangleIndices = nullptr;
  std::vector<Double_t> *fitTrack = nullptr;
  std::vector<Double_t> *pmpi0Pion = nullptr, *pmpi0Photon1 = nullptr, *pmpi0Photon2 = nullptr;
  std::vector<Int_t> *pmpi0Indices = nullptr, *pmpi0Numbers = nullptr;
  tagTree->SetBranchAddress("nev", &nev);
  tagTree->SetBranchAddress("KL3Pi0PreselectionStatus", &pre);
  tagTree->SetBranchAddress("neutralSixGammaStatus", &six);
  tagTree->SetBranchAddress("tagCutsStatus", &tag);
  tagTree->SetBranchAddress("KLPMpi0CandidateStatus", &pmpi0Candidate);
  tagTree->SetBranchAddress("KLPMpi0TriangleStatus", &pmpi0Triangle);
  tagTree->SetBranchAddress("KLPMpi0MissingStatus", &pmpi0Missing);
  tagTree->SetBranchAddress("KLPMpi0TrianglePion", &pmpi0Pion);
  tagTree->SetBranchAddress("KLPMpi0TrianglePhoton1", &pmpi0Photon1);
  tagTree->SetBranchAddress("KLPMpi0TrianglePhoton2", &pmpi0Photon2);
  tagTree->SetBranchAddress("KLPMpi0PhotonIndices", &pmpi0Indices);
  tagTree->SetBranchAddress("KLPMpi0PhotonClusterNumbers", &pmpi0Numbers);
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
    if (pmpi0Triangle == 1)
    {
      BOOST_REQUIRE(pmpi0Pion); BOOST_REQUIRE(pmpi0Photon1); BOOST_REQUIRE(pmpi0Photon2);
      BOOST_REQUIRE(pmpi0Indices); BOOST_REQUIRE(pmpi0Numbers); BOOST_REQUIRE(clusters);
      BOOST_REQUIRE_EQUAL(pmpi0Pion->size(), 10);
      BOOST_REQUIRE_EQUAL(pmpi0Photon1->size(), 4);
      BOOST_REQUIRE_EQUAL(pmpi0Photon2->size(), 4);
      BOOST_REQUIRE_EQUAL(pmpi0Indices->size(), 2);
      BOOST_REQUIRE_EQUAL(pmpi0Numbers->size(), 2);
      for (size_t j = 0; j < 2; ++j)
        BOOST_CHECK_EQUAL(pmpi0Numbers->at(j), clusters->at(pmpi0Indices->at(j)));
      BOOST_CHECK(std::all_of(pmpi0Pion->begin(), pmpi0Pion->end(),
                              [](Double_t x) { return std::isfinite(x); }));
    }
    if (i == 5)
    {
      BOOST_CHECK_NE(pmpi0Candidate, 1);
      BOOST_CHECK_EQUAL(pmpi0Missing, 0);
      BOOST_CHECK_EQUAL(pmpi0Triangle, 1);
    }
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

BOOST_AUTO_TEST_CASE(signal_full_preserves_preselection_and_individual_cut_results)
{
  const char *properties = std::getenv("KLOE_PROPERTIES_PATH");
  BOOST_REQUIRE(properties);
  const fs::path source(properties);
  const fs::path tmp = fs::temp_directory_path() / fs::unique_path("kloe-signal-full-%%%%-%%%%");
  fs::create_directories(tmp);
  struct Cleanup { fs::path path; ~Cleanup() { fs::remove_all(path); } } cleanup{tmp};
  fs::copy_file(source / "properties.json", tmp / "properties.json");
  fs::copy_file(source / "root-files.json", tmp / "root-files.json");
  nlohmann::json configJson, cutsJson;
  std::ifstream((source / "analysis_config_SIGNAL_FULL.json").string()) >> configJson;
  configJson["output"]["saveBeforePreselection"] = true;
  configJson["output"]["saveBeforeCuts"] = true;
  auto &modules = configJson["hypothesisConfigs"]["SIGNAL"]["modules"];
  for (const auto *name : {"trilaterationKinFit", "signalKinFit", "omegaKinFit", "chargedKinFit",
                           "neutralKinFit", "threePi0KinFit", "triangleReconstruction", "photonPairing",
                           "kaonProperTimes"})
    modules[name] = false;
  std::ofstream((tmp / "analysis.json").string()) << configJson;
  cutsJson["listOfCuts"]["SIGNAL_FULL"] = {
      {{"order", 0}, {"cutId", "Chi2SignalKinFit"}, {"cutType", "O"},
       {"cutCondition", "<"}, {"cutValue", 0.}},
      {{"order", 1}, {"cutId", "InvMassKch"}, {"cutType", "T"},
       {"cutCondition", "<="}, {"cutValue", 10000.}}};
  std::ofstream((tmp / "cuts.json").string()) << cutsJson;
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
  const fs::path input = tmp / "input_v1.root";
  createThreePi0Input(input);
  Controls::FileType type = Controls::FileType::DATA;
  KLOE::pm00 obj;
  const auto run = [&](int job) {
    TChain chain("h1");
    BOOST_REQUIRE(chain.Add(input.string().c_str()));
    BOOST_REQUIRE_EQUAL(InitialAnalysis_signal_full(chain, type, *logger, obj, true, job), 0);
    BOOST_CHECK(!chain.GetTree()->GetBranchStatus("mother"));
  };
  const auto dir = tmp / "output" / "DATA_SIGNAL_FULL_NoSmearing";
  const std::string prefix = "dk0_initial_analysis_SIGNAL_FULL_NoSmearing_SIGNAL_FULL_";
  run(1);
  {
    TFile file((dir / (prefix + "1.root")).string().c_str(), "READ");
    BOOST_REQUIRE(!file.IsZombie());
    auto *before = dynamic_cast<TTree *>(file.Get("BeforePreselection"));
    auto *cuts = dynamic_cast<TTree *>(file.Get("BeforeCuts"));
    BOOST_REQUIRE(before);
    BOOST_REQUIRE(cuts);
    BOOST_CHECK_EQUAL(before->GetEntries(), 6);
    BOOST_CHECK_EQUAL(cuts->GetEntries(), 5);
    BOOST_REQUIRE(before->GetBranch("signalCut_Chi2SignalKinFitPassed"));
    BOOST_REQUIRE(cuts->GetBranch("signalCut_InvMassKchPassed"));
    Int_t first = -2, second = -2, pre = -1, nev = 0, six = -1, mcflag = -1;
    cuts->SetBranchAddress("signalCut_Chi2SignalKinFitPassed", &first);
    cuts->SetBranchAddress("signalCut_InvMassKchPassed", &second);
    cuts->SetBranchAddress("signalPreselectionStatus", &pre);
    cuts->SetBranchAddress("neutralSixGammaStatus", &six);
    cuts->SetBranchAddress("nev", &nev);
    cuts->SetBranchAddress("mcflag", &mcflag);
    bool sawFourClusters = false, sawSecondPassed = false;
    for (Long64_t i = 0; i < cuts->GetEntries(); ++i)
    {
      cuts->GetEntry(i);
      BOOST_CHECK_EQUAL(first, 0);
      BOOST_CHECK(second == 0 || second == 1);
      BOOST_CHECK_EQUAL(pre, 1);
      BOOST_CHECK_EQUAL(mcflag, 0);
      sawSecondPassed = sawSecondPassed || second == 1;
      if (nev == 2)
      {
        sawFourClusters = true;
        BOOST_CHECK(six != 1);
      }
    }
    BOOST_CHECK(sawFourClusters);
    BOOST_CHECK(sawSecondPassed);
    BOOST_REQUIRE(cuts->GetBranch("Kchmc"));
    BOOST_REQUIRE(cuts->GetBranch("kaonTimesRecRecStatus"));
  }
  cutsJson["listOfCuts"]["SIGNAL_FULL"].erase(0);
  std::ofstream((tmp / "cuts.json").string()) << cutsJson;
  run(2);
  {
    TFile file((dir / (prefix + "2.root")).string().c_str(), "READ");
    auto *tree = dynamic_cast<TTree *>(file.Get("h1"));
    BOOST_REQUIRE(tree);
    Int_t nev = 0, six = 0;
    tree->SetBranchAddress("nev", &nev);
    tree->SetBranchAddress("neutralSixGammaStatus", &six);
    bool sawFourClusters = false;
    for (Long64_t i = 0; i < tree->GetEntries(); ++i)
    {
      tree->GetEntry(i);
      if (nev == 2)
      {
        sawFourClusters = true;
        BOOST_CHECK(six != 1);
      }
    }
    BOOST_CHECK(sawFourClusters);
  }

  TChain chain("h1");
  BOOST_REQUIRE(chain.Add(input.string().c_str()));
  KLOE::DataAccessWrapper data(chain, *logger, false, true, false);
  BOOST_REQUIRE(data.Initialize());
  BOOST_REQUIRE(data.Next());
  KLOE::BaseKinematics base;
  base.resize();
  base.bhabha_mom = {10., 5., 5., 1020.};
  base.bhabha_vtx = {0., 0., 0.};
  base.neutralCluList = {2, 4, 5, 7, 9, 10, 12};
  base.g6takenSixFourTaken = {0, 1, 2, 3, 5, 6};
  for (auto &component : base.cluster) component.assign(12, 50.);
  AnalysisSegments segments(data, base, obj, *logger, false);
  KLOE::AnalysisConfig::HypothesisModules neutralModules;
  neutralModules.trilaterationKinFit = neutralModules.signalKinFit = false;
  neutralModules.omegaKinFit = neutralModules.neuKinFit = neutralModules.threePi0KinFit = false;
  neutralModules.photonPairing = false;
  neutralModules.triangleReconstruction = true;
  KsTagThreePi0 neutral(segments, base, data, obj, *logger, neutralModules, 4, true);
  const StageResult passed{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  neutral.stages.preselection = passed;
  neutral.stages.sixGammaWithFourTaken = passed;
  ChargedCandidate charged;
  const std::vector<Double_t> boost = {30., 20., 10., 510., 0., 0., 1., 1., 1., 0.};
  neutral.reconstructCombined(charged, passed, boost, passed, {0., 0., 0.}, {});
  BOOST_CHECK(neutral.triangleSix.indices == base.g6takenSixFourTaken);

  const fs::path mcInput = tmp / "signal_mc_v1.root";
  createThreePi0Input(mcInput, true);
  modules["kaonProperTimes"] = true;
  std::ofstream((tmp / "analysis.json").string()) << configJson;
  BOOST_REQUIRE(config.LoadFromFile((tmp / "analysis.json").string()));
  TChain mcChain("h1");
  BOOST_REQUIRE(mcChain.Add(mcInput.string().c_str()));
  type = Controls::FileType::ALL_PHYS;
  BOOST_REQUIRE_EQUAL(InitialAnalysis_signal_full(mcChain, type, *logger, obj, true, 3), 0);
  {
    const auto mcDir = tmp / "output" / "ALL_PHYS_SIGNAL_FULL_NoSmearing";
    TFile file((mcDir / "mk0_initial_analysis_all_phys_SIGNAL_FULL_NoSmearing_SIGNAL_FULL_3.root").string().c_str(), "READ");
    auto *before = dynamic_cast<TTree *>(file.Get("BeforePreselection"));
    BOOST_REQUIRE(before);
    Int_t nev = 0, truth = 0, classification = 0, generated = 0, photons = 0, timeStatus = 0;
    Double_t chargedTime = 0., neutralTime = 0., delta = 0.;
    std::vector<Double_t> *photon = nullptr, *ch = nullptr, *ne = nullptr, *ip = nullptr;
    before->SetBranchAddress("nev", &nev);
    before->SetBranchAddress("mctruth", &truth);
    before->SetBranchAddress("classificationStatus", &classification);
    before->SetBranchAddress("generatedStatus", &generated);
    before->SetBranchAddress("generatedPhotonsStatus", &photons);
    before->SetBranchAddress("kaonTimesMCStatus", &timeStatus);
    before->SetBranchAddress("KaonChTimeCMMC", &chargedTime);
    before->SetBranchAddress("KaonNeTimeCMMC", &neutralTime);
    before->SetBranchAddress("deltaTimeCMMC", &delta);
    before->SetBranchAddress("photonMC1", &photon);
    before->SetBranchAddress("Kchmc", &ch);
    before->SetBranchAddress("Knemc", &ne);
    before->SetBranchAddress("ipmc", &ip);
    bool sawValid = false, sawInvalid = false;
    for (Long64_t i = 0; i < before->GetEntries(); ++i)
    {
      before->GetEntry(i);
      if (nev == 5)
      {
        sawValid = true;
        BOOST_CHECK_EQUAL(truth, 1);
        BOOST_CHECK_EQUAL(classification, 1);
        BOOST_CHECK_EQUAL(generated, 1);
        BOOST_CHECK_EQUAL(photons, 1);
        BOOST_CHECK_EQUAL(timeStatus, 1);
        BOOST_REQUIRE(photon);
        BOOST_REQUIRE_EQUAL(photon->size(), 4);
        BOOST_CHECK_CLOSE((*photon)[0], 100., 1e-5);
        BOOST_REQUIRE(ch && ne && ip);
        const auto expected = obj.CalculateKaonProperTimes(
            {(*ch)[0], (*ch)[1], (*ch)[2], (*ch)[3]}, {(*ch)[6], (*ch)[7], (*ch)[8]},
            {(*ne)[0], (*ne)[1], (*ne)[2], (*ne)[3]}, {(*ne)[6], (*ne)[7], (*ne)[8]}, *ip);
        BOOST_CHECK_CLOSE(chargedTime, expected.kaon1TimeCM, 1e-5);
        BOOST_CHECK_CLOSE(neutralTime, expected.kaon2TimeCM, 1e-5);
        BOOST_CHECK_SMALL(delta - (chargedTime - neutralTime), 1e-9);
      }
      if (nev == 6)
      {
        sawInvalid = true;
        BOOST_CHECK_EQUAL(classification, 3);
        BOOST_CHECK_EQUAL(generated, 0);
      }
    }
    BOOST_CHECK(sawValid);
    BOOST_CHECK(sawInvalid);
  }
  TChain matchingChain("h1");
  BOOST_REQUIRE(matchingChain.Add(mcInput.string().c_str()));
  KLOE::DataAccessWrapper mcData(matchingChain, *logger, false, true, true);
  BOOST_REQUIRE(mcData.Initialize());
  for (int i = 0; i < 5; ++i) BOOST_REQUIRE(mcData.Next());
  KLOE::BaseKinematics mcBase;
  mcBase.resize();
  mcBase.ntmc = mcData.GetNTMC();
  mcBase.mcflag = 1;
  mcBase.neutralCluList = {1, 2, 3, 4, 5, 6, 7};
  const auto copy = [](const auto &source, auto &destination) {
    destination.assign(source.begin(), source.end());
  };
  copy(mcData.GetXCl(), mcBase.cluster[0]);
  copy(mcData.GetYCl(), mcBase.cluster[1]);
  copy(mcData.GetZCl(), mcBase.cluster[2]);
  copy(mcData.GetTCl(), mcBase.cluster[3]);
  copy(mcData.GetEneCl(), mcBase.cluster[4]);
  AnalysisSegments mcSegments(mcData, mcBase, obj, *logger);
  KLOE::NeutralReconstruction mcNeutral(*logger);
  mcNeutral.SetNumberOfPhotons(6);
  KLOE::kaonNeutral mcKaon;
  std::vector<KLOE::neutralParticle> mcPhotons(6);
  const auto reconstructed = mcSegments.ReconstructSixGamma(mcNeutral, mcKaon, mcPhotons);
  BOOST_CHECK_EQUAL(static_cast<int>(reconstructed.status), 1);
  BOOST_CHECK_EQUAL(static_cast<int>(mcSegments.LastNeutralTruthMatch().status), 1);
  BOOST_CHECK_GE(mcBase.goodClustersSix.size(), 3);

  std::ifstream((source / "analysis_config_SIGNAL_FULL.json").string()) >> configJson;
  configJson["output"]["saveBeforeCuts"] = true;
  std::ofstream((tmp / "analysis.json").string()) << configJson;
  BOOST_REQUIRE(config.LoadFromFile((tmp / "analysis.json").string()));
  type = Controls::FileType::DATA;
  run(4);
  {
    TFile file((dir / (prefix + "4.root")).string().c_str(), "READ");
    auto *tree = dynamic_cast<TTree *>(file.Get("BeforeCuts"));
    BOOST_REQUIRE(tree);
    BOOST_CHECK_EQUAL(tree->GetEntries(), 5);
    for (const auto *name : {"neutralFourGammaFitStatus", "triangleSixStatus",
                             "signalFitStatus", "omegaFitStatus", "neutralFitStatus",
                             "threePi0FitStatus", "chargedPMFitStatus"})
      BOOST_CHECK_MESSAGE(tree->GetBranch(name), "Missing branch " << name);
    Int_t fourStatus = 0, pmStatus = 0, event = 0;
    tree->SetBranchAddress("nev", &event);
    tree->SetBranchAddress("neutralFourGammaFitStatus", &fourStatus);
    tree->SetBranchAddress("chargedPMFitStatus", &pmStatus);
    bool attemptedFour = false, attemptedPM = false;
    for (Long64_t i = 0; i < tree->GetEntries(); ++i)
    {
      tree->GetEntry(i);
      attemptedFour = attemptedFour || fourStatus != 0;
      attemptedPM = attemptedPM || pmStatus != 0;
    }
    BOOST_CHECK(attemptedFour);
    BOOST_CHECK(attemptedPM);
  }
  setenv("KLOE_PROPERTIES_PATH", source.string().c_str(), 1);
}
