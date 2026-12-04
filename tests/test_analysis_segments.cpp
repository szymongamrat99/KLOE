#define BOOST_TEST_MODULE AnalysisSegmentsTests
#include <boost/test/unit_test.hpp>

#include "../Subanalysis/InitialAnalysis/inc/AnalysisSegments.h"

#include <cmath>

namespace
{
struct Fixture
{
  ErrorHandling::ErrorLogs logger;
  TChain chain;
  KLOE::DataAccessWrapper dataAccess;
  KLOE::BaseKinematics kinematics;
  KLOE::pm00 obj;
  AnalysisSegments segments;
  KLOE::NeutralReconstruction neutral;
  KLOE::kaonNeutral kaon;
  std::vector<KLOE::neutralParticle> photons;

  Fixture()
      : chain("h1"), dataAccess(chain, logger), segments(dataAccess, kinematics, obj, logger),
        neutral(logger), photons(6)
  {
    kinematics.resize();
  }
};
}

BOOST_FIXTURE_TEST_CASE(six_gamma_does_not_require_four_gamma, Fixture)
{
  const double positions[6][3] = {
      {120, 10, 40}, {-130, 30, 50}, {20, 150, 60},
      {40, -110, 80}, {30, 40, 180}, {-40, -50, -140}};
  for (int i = 0; i < 6; ++i)
  {
    const double dx = positions[i][0] - 10;
    const double dy = positions[i][1] - 20;
    const double dz = positions[i][2] - 30;
    for (int j = 0; j < 3; ++j)
      kinematics.cluster[j].push_back(positions[i][j]);
    kinematics.cluster[3].push_back(1.0 + std::sqrt(dx * dx + dy * dy + dz * dz) / PhysicsConstants::cVel);
    kinematics.cluster[4].push_back(80);
    kinematics.neutralCluList.push_back(i + 1);
  }

  const StageResult result = segments.ReconstructSixGamma(neutral, kaon, photons);
  BOOST_CHECK(result.status == StageStatus::PASSED);
  BOOST_CHECK_EQUAL(kinematics.g6takenSix.size(), 6);
  BOOST_REQUIRE_EQUAL(kaon.total.size(), 10);
  BOOST_CHECK_CLOSE(kaon.total[3], 480.0, 1e-8);
  for (const auto value : kaon.total)
    BOOST_CHECK(std::isfinite(value));
}

BOOST_FIXTURE_TEST_CASE(four_taken_requires_successful_four_gamma, Fixture)
{
  const StageResult notRun;
  const StageResult failed{StageStatus::ERROR, ErrorHandling::ErrorCodes::TRILATERATION_KIN_FIT};
  BOOST_CHECK(segments.ReconstructSixGammaWithFourTaken(neutral, notRun, kaon, photons).status == StageStatus::NOT_RUN);
  BOOST_CHECK(segments.ReconstructSixGammaWithFourTaken(neutral, failed, kaon, photons).status == StageStatus::NOT_RUN);

  const StageResult passed{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  const auto invalid = segments.ReconstructSixGammaWithFourTaken(neutral, passed, kaon, photons);
  BOOST_CHECK(invalid.status == StageStatus::ERROR);
  BOOST_CHECK(invalid.error == ErrorHandling::ErrorCodes::RANGE);
}

BOOST_FIXTURE_TEST_CASE(six_gamma_requires_valid_solutions, Fixture)
{
  for (int i = 0; i < 6; ++i)
  {
    for (int j = 0; j < 3; ++j)
      kinematics.cluster[j].push_back(10);
    kinematics.cluster[3].push_back(5);
    kinematics.cluster[4].push_back(80);
    kinematics.neutralCluList.push_back(i + 1);
  }

  const auto result = segments.ReconstructSixGamma(neutral, kaon, photons);
  BOOST_CHECK(result.status == StageStatus::ERROR);
  BOOST_CHECK(result.error == ErrorHandling::ErrorCodes::NO_VALID_SIX_GAMMA_SOLUTION);
}

BOOST_FIXTURE_TEST_CASE(six_gamma_distinguishes_missing_clusters_and_invalid_output, Fixture)
{
  const auto missing = segments.ReconstructSixGamma(neutral, kaon, photons);
  BOOST_CHECK(missing.status == StageStatus::FAILED);
  BOOST_CHECK(missing.error == ErrorHandling::ErrorCodes::LESS_THAN_SIX_NEUTRAL_CLUSTERS);

  photons.resize(5);
  const auto invalid = segments.ReconstructSixGamma(neutral, kaon, photons);
  BOOST_CHECK(invalid.status == StageStatus::ERROR);
  BOOST_CHECK(invalid.error == ErrorHandling::ErrorCodes::INVALID_PHOTON_NUMBER);
}

BOOST_FIXTURE_TEST_CASE(six_gamma_rejects_incomplete_cluster_data, Fixture)
{
  kinematics.neutralCluList = {1, 2, 3, 4, 5, 6};
  for (auto &component : kinematics.cluster)
    component.assign(6, 1.);
  kinematics.cluster[0].pop_back();

  const auto result = segments.ReconstructSixGamma(neutral, kaon, photons);
  BOOST_CHECK(result.status == StageStatus::ERROR);
  BOOST_CHECK(result.error == ErrorHandling::ErrorCodes::RANGE);
}

namespace
{
ChargedInputs chargedInputs()
{
  ChargedInputs inputs;
  inputs.nv = 1;
  inputs.ntv = 2;
  inputs.iv = {1, 1};
  inputs.curvature = {1., -1.};
  inputs.px = {200., -100.};
  inputs.py = {20., 30.};
  inputs.pz = {40., -20.};
  inputs.xv = {1.};
  inputs.yv = {0.};
  inputs.zv = {0.};
  inputs.ip = {0., 0., 0.};
  return inputs;
}
}

BOOST_FIXTURE_TEST_CASE(ks_tag_does_not_require_a_second_vertex, Fixture)
{
  auto inputs = chargedInputs();
  const auto ks = segments.ReconstructKsPm(inputs);
  BOOST_REQUIRE(ks.stage.status == StageStatus::PASSED);
  BOOST_CHECK_EQUAL(ks.indices[0], 0);
  const auto kl = segments.ReconstructKlPm(inputs, ks);
  BOOST_CHECK(kl.stage.status == StageStatus::FAILED);
  BOOST_CHECK(kl.stage.error == ErrorHandling::ErrorCodes::NO_VTX_WITH_OPPOSITE_TRACKS);

  inputs.xv[0] = 10.;
  BOOST_CHECK(segments.ReconstructKsPm(inputs).stage.status == StageStatus::FAILED);
  inputs.xv[0] = 9.99;
  inputs.zv[0] = 20.;
  BOOST_CHECK(segments.ReconstructKsPm(inputs).stage.status == StageStatus::FAILED);
  inputs.zv[0] = 19.99;
  BOOST_CHECK(segments.ReconstructKsPm(inputs).stage.status == StageStatus::PASSED);
}

BOOST_FIXTURE_TEST_CASE(vertex_count_uses_vertex_not_track_index, Fixture)
{
  auto inputs = chargedInputs();
  inputs.nv = 2;
  inputs.ntv = 5;
  inputs.iv = {1, 1, 1, 2, 2};
  inputs.curvature = {1., -1., 1., 1., -1.};
  inputs.px = {20., 30., 40., 200., -100.};
  inputs.py = {1., 2., 3., 20., 30.};
  inputs.pz = {1., 2., 3., 40., -20.};
  inputs.xv = {50., 1.};
  inputs.yv = {0., 0.};
  inputs.zv = {0., 0.};

  const auto ks = segments.ReconstructKsPm(inputs);
  BOOST_REQUIRE(ks.stage.status == StageStatus::PASSED);
  BOOST_CHECK_EQUAL(ks.indices[0], 1);
  BOOST_CHECK_EQUAL(ks.indices[1], 3);
  BOOST_CHECK_EQUAL(ks.indices[2], 4);
}

BOOST_FIXTURE_TEST_CASE(more_vertices_than_tracks_is_safe, Fixture)
{
  auto inputs = chargedInputs();
  inputs.nv = 3;
  inputs.xv = {50., 50., 1.};
  inputs.yv = {0., 0., 0.};
  inputs.zv = {0., 0., 0.};
  inputs.iv = {3, 3};
  const auto ks = segments.ReconstructKsPm(inputs);
  BOOST_REQUIRE(ks.stage.status == StageStatus::PASSED);
  BOOST_CHECK_EQUAL(ks.indices[0], 2);
}

BOOST_FIXTURE_TEST_CASE(kl_excludes_ks_and_checks_prerequisites, Fixture)
{
  auto inputs = chargedInputs();
  BOOST_CHECK(segments.ReconstructKlPm(inputs, {}).stage.status == StageStatus::NOT_RUN);

  inputs.nv = 2;
  inputs.ntv = 4;
  inputs.iv = {1, 1, 2, 2};
  inputs.curvature = {1., -1., 1., -1.};
  inputs.px = {200., -100., 170., -110.};
  inputs.py = {20., 30., 10., 20.};
  inputs.pz = {40., -20., 30., -10.};
  inputs.xv = {1., 2.};
  inputs.yv = {0., 0.};
  inputs.zv = {0., 0.};
  auto ks = segments.ReconstructKsPm(inputs);
  BOOST_REQUIRE(ks.stage.status == StageStatus::PASSED);
  const auto kl = segments.ReconstructKlPm(inputs, ks);
  BOOST_REQUIRE(kl.stage.status == StageStatus::PASSED);
  BOOST_CHECK_NE(kl.indices[0], ks.indices[0]);
  // The KL candidate is not required by findKSLRec to be outside the IP region.
  BOOST_CHECK_SMALL(kl.kaon[6] - inputs.xv[kl.indices[0]], 1e-12);

  ks.indices[1] = inputs.ntv;
  BOOST_CHECK(segments.ReconstructKlPm(inputs, ks).stage.status == StageStatus::ERROR);
}

BOOST_FIXTURE_TEST_CASE(charged_hypotheses_have_independent_outputs, Fixture)
{
  auto inputs = chargedInputs();
  TMatrixD covariance(6, 6);
  covariance.UnitMatrix();
  const auto pion = segments.ReconstructCharged(inputs, ChargedHypothesis::PION_PION, false, false, covariance);
  const auto electron = segments.ReconstructCharged(inputs, ChargedHypothesis::PION_ELECTRON, false, false, covariance);
  const auto muon = segments.ReconstructCharged(inputs, ChargedHypothesis::PION_MUON, false, false, covariance);
  BOOST_REQUIRE(pion.stage.status == StageStatus::PASSED);
  BOOST_REQUIRE(electron.stage.status == StageStatus::PASSED);
  BOOST_REQUIRE(muon.stage.status == StageStatus::PASSED);
  BOOST_CHECK_NE(pion.kaon[3], electron.kaon[3]);
  BOOST_CHECK_NE(electron.kaon[3], muon.kaon[3]);
  BOOST_CHECK_EQUAL(pion.indices[0], 0);

  inputs.px.clear();
  BOOST_CHECK(segments.ReconstructKsPm(inputs).stage.status == StageStatus::ERROR);
}

BOOST_FIXTURE_TEST_CASE(smearing_requires_valid_covariance, Fixture)
{
  auto inputs = chargedInputs();
  TMatrixD invalid(5, 5);
  invalid.UnitMatrix();
  const auto result = segments.ReconstructCharged(inputs, ChargedHypothesis::PION_PION, true, true, invalid);
  BOOST_CHECK(result.stage.status == StageStatus::ERROR);
  BOOST_CHECK(result.stage.error == ErrorHandling::ErrorCodes::RANGE);

  TMatrixD singular(6, 6);
  singular.Zero();
  BOOST_CHECK(segments.ReconstructCharged(inputs, ChargedHypothesis::PION_PION, true, true, singular).stage.status == StageStatus::ERROR);

  TMatrixD covariance(6, 6);
  covariance.UnitMatrix();
  BOOST_CHECK(segments.ReconstructCharged(inputs, ChargedHypothesis::PION_PION, true, true, covariance).stage.status == StageStatus::PASSED);
}

BOOST_FIXTURE_TEST_CASE(charged_derived_stages_check_dependencies, Fixture)
{
  auto inputs = chargedInputs();
  const auto ks = segments.ReconstructKsPm(inputs);
  BOOST_REQUIRE(ks.stage.status == StageStatus::PASSED);
  std::vector<Double_t> boosted;
  std::vector<Double_t> ip;
  Double_t qmiss = -1.;
  BOOST_CHECK(segments.ChargedBoost({}, boosted).status == StageStatus::NOT_RUN);
  BOOST_CHECK(segments.ChargedIP({}, boosted, ip).status == StageStatus::NOT_RUN);
  BOOST_CHECK(segments.ChargedQmiss(ks, {}, boosted, qmiss).status == StageStatus::NOT_RUN);

  kinematics.bhabha_mom = {10., 0., 5., 1020.};
  kinematics.bhabha_vtx = {0., 0., 0.};
  const auto boost = segments.ChargedBoost(ks, boosted);
  BOOST_REQUIRE(boost.status == StageStatus::PASSED);
  BOOST_REQUIRE_EQUAL(boosted.size(), 10);
  BOOST_CHECK(segments.ChargedIP(boost, boosted, ip).status == StageStatus::PASSED);
  BOOST_CHECK(segments.ChargedQmiss(ks, boost, boosted, qmiss).status == StageStatus::PASSED);
  double expected = 0.;
  for (size_t i = 0; i < 4; ++i)
    expected += std::pow(boosted[i] - ks.kaon[i], 2);
  BOOST_CHECK_CLOSE(qmiss, std::sqrt(expected), 1e-10);
  kinematics.bhabha_mom = {0., 0., 0., 1020.};
  BOOST_CHECK(segments.ChargedBoost(ks, boosted).status == StageStatus::ERROR);
}

BOOST_FIXTURE_TEST_CASE(charged_ip_uses_line_plane_intersection, Fixture)
{
  kinematics.bhabha_mom = {10., 0., 0., 1020.};
  kinematics.bhabha_vtx = {0., 0., 0.};
  const StageResult boost{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  std::vector<Double_t> boosted = {1., 0., 1., 0., 0., 0., 1., 0., 0., 0.};
  std::vector<Double_t> ip;
  BOOST_REQUIRE(segments.ChargedIP(boost, boosted, ip).status == StageStatus::PASSED);
  BOOST_CHECK_CLOSE(ip[2], -1., 1e-10);
  boosted[2] = 10.;
  BOOST_REQUIRE(segments.ChargedIP(boost, boosted, ip).status == StageStatus::PASSED);
  BOOST_CHECK_SMALL(ip[2], 1e-10);
}
