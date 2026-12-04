#define BOOST_TEST_MODULE AnalysisSegmentsTests
#include <boost/test/unit_test.hpp>

#include "../Subanalysis/InitialAnalysis/inc/AnalysisSegments.h"
#include "../Subanalysis/Neutrec/inc/trilateration.hpp"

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

namespace
{
void mixedClusters(KLOE::BaseKinematics &kinematics)
{
  const double positions[4][3] = {
      {120., 10., 40.}, {-130., 30., 50.}, {20., 150., 60.}, {40., -110., 80.}};
  for (int i = 0; i < 4; ++i)
  {
    double distance2 = 0.;
    for (int j = 0; j < 3; ++j)
    {
      kinematics.cluster[j].push_back(positions[i][j]);
      distance2 += std::pow(positions[i][j] - (j == 0 ? 15. : 0.), 2);
    }
    kinematics.cluster[3].push_back(15. / (0.2 * PhysicsConstants::cVel) +
                                    std::sqrt(distance2) / PhysicsConstants::cVel);
    kinematics.cluster[4].push_back(80. + i);
    kinematics.neutralCluList.push_back(i + 1);
  }
  kinematics.g4takenTriKinFit = {3, 1, 0, 2};
  kinematics.bhabha_mom = {110., 10., 5., 1020.};
  kinematics.bhabha_mom_err = {1., 1., 1., 1.};
  kinematics.bhabha_vtx = {0., 0., 0.};
}

CombinedFitUncertainties signalUncertainties()
{
  CombinedFitUncertainties errors;
  errors.tracks[0] = errors.tracks[1] = {1.125, 1.125, 1.62};
  errors.chargedVertex = {0.1, 0.1, 0.2};
  errors.neutralVertex = {0.523, 0.520, 1.334};
  errors.bhabhaVertex = {0.1, 0.1, 0.2};
  return errors;
}

struct TestMasses
{
  Double_t kaon = PhysicsConstants::mK0, pion = PhysicsConstants::mPiCh;
  Double_t pi0 = PhysicsConstants::mPi0, omega = PhysicsConstants::mOmega;
  TestMasses()
  {
    PhysicsConstants::mK0 = 497.611;
    PhysicsConstants::mPiCh = 139.57039;
    PhysicsConstants::mPi0 = 134.9768;
    PhysicsConstants::mOmega = 782.65;
  }
  ~TestMasses()
  {
    PhysicsConstants::mK0 = kaon;
    PhysicsConstants::mPiCh = pion;
    PhysicsConstants::mPi0 = pi0;
    PhysicsConstants::mOmega = omega;
  }
};
}

BOOST_FIXTURE_TEST_CASE(triangle_selected_clusters_and_error_propagation, Fixture)
{
  mixedClusters(kinematics);
  const StageResult passed{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  const std::vector<Double_t> boosted = {10., 10., 5., 520.};
  const std::vector<Double_t> ip = {0., 0., 0.};
  BOOST_CHECK(segments.ReconstructTriangle({}, passed, boosted, passed, ip).stage.status == StageStatus::NOT_RUN);
  const auto triangle = segments.ReconstructTriangle(passed, passed, boosted, passed, ip);
  BOOST_REQUIRE(triangle.stage.status == StageStatus::PASSED);
  BOOST_CHECK_EQUAL_COLLECTIONS(triangle.indices.begin(), triangle.indices.end(),
                                kinematics.g4takenTriKinFit.begin(), kinematics.g4takenTriKinFit.end());
  for (size_t component = 0; component < 4; ++component)
  {
    double sum = 0.;
    for (const auto &photon : triangle.photons)
      sum += photon[component];
    BOOST_CHECK_SMALL(triangle.kaon[component] - sum, 1e-8);
  }
  BOOST_CHECK_CLOSE(triangle.photons[0][3], 83., 1e-10);

  kinematics.g4takenTriKinFit[0] = 4;
  BOOST_CHECK(segments.ReconstructTriangle(passed, passed, boosted, passed, ip).stage.status == StageStatus::ERROR);
  kinematics.g4takenTriKinFit[0] = 3;
  kinematics.cluster[0][3] = 0.;
  const auto invalid = segments.ReconstructTriangle(passed, passed, boosted, passed, ip);
  BOOST_CHECK(invalid.stage.status == StageStatus::ERROR);
  BOOST_CHECK(invalid.stage.error == ErrorHandling::ErrorCodes::TRIANGLE_REC);
}

BOOST_FIXTURE_TEST_CASE(triangle_propagates_solver_error, Fixture)
{
  mixedClusters(kinematics);
  const std::vector<Double_t> boosted = {10., 10., 5., 920.};
  const std::vector<Double_t> ip = {0., 0., 0.};
  std::vector<Double_t> kaon(10), photons[4], residuals(4);
  for (auto &photon : photons)
    photon.resize(8);
  Double_t mass = 0.;
  const auto error = TriangleRec(kinematics.g4takenTriKinFit, kinematics.cluster, kinematics.neutralCluList,
                                 kinematics.bhabha_mom, boosted, ip, kaon, photons, mass, residuals, logger);
  BOOST_CHECK(error == ErrorHandling::ErrorCodes::DENOM_EQ_ZERO);
}

BOOST_FIXTURE_TEST_CASE(triangle_search_is_independent_of_four_gamma_fit, Fixture)
{
  mixedClusters(kinematics);
  const StageResult passed{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  const std::vector<Double_t> boosted = {10., 10., 5., 520.};
  const std::vector<Double_t> ip = {0., 0., 0.};
  const auto triangle = segments.ReconstructTriangleAllClusters(passed, passed, boosted, passed, ip);
  BOOST_REQUIRE(triangle.stage.status == StageStatus::PASSED);
  BOOST_REQUIRE_EQUAL(triangle.indices.size(), 4);
  for (size_t component = 0; component < 4; ++component)
  {
    double sum = 0.;
    for (const auto &photon : triangle.photons)
      sum += photon[component];
    BOOST_CHECK_SMALL(triangle.kaon[component] - sum, 1e-8);
  }
  BOOST_CHECK(segments.ReconstructTriangleAllClusters(passed, {}, boosted, passed, ip).stage.status == StageStatus::NOT_RUN);
  kinematics.cluster[0].clear();
  BOOST_CHECK(segments.ReconstructTriangleAllClusters(passed, passed, boosted, passed, ip).stage.status == StageStatus::ERROR);
}

BOOST_FIXTURE_TEST_CASE(signal_fit_checks_mixed_prerequisites_and_uncertainties, Fixture)
{
  TestMasses masses;
  mixedClusters(kinematics);
  const StageResult passed{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  const std::vector<Double_t> boosted = {10., 10., 5., 520.};
  const std::vector<Double_t> ip = {0., 0., 0.};
  auto neutral = segments.ReconstructTriangle(passed, passed, boosted, passed, ip);
  BOOST_REQUIRE(neutral.stage.status == StageStatus::PASSED);
  auto inputs = chargedInputs();
  const auto charged = segments.ReconstructKsPm(inputs);
  BOOST_REQUIRE(charged.stage.status == StageStatus::PASSED);
  KLOE::SignalKinFit fit(39, 0, 10, 1, 1e-20, logger);
  auto errors = signalUncertainties();
  BOOST_CHECK(segments.FitSignal(fit, {}, neutral, errors).stage.status == StageStatus::NOT_RUN);
  errors.neutralVertex[0] = 0.;
  BOOST_CHECK(segments.FitSignal(fit, charged, neutral, errors).stage.status == StageStatus::ERROR);
  errors = signalUncertainties();
  neutral.indices[0] = 4;
  BOOST_CHECK(segments.FitSignal(fit, charged, neutral, errors).stage.status == StageStatus::ERROR);
  neutral.indices[0] = 3;
  const auto result = segments.FitSignal(fit, charged, neutral, errors);
  BOOST_CHECK(result.stage.status == StageStatus::ERROR);
  BOOST_CHECK(!fit.LastFitConverged());
  BOOST_CHECK(fit.LastFitError() == ErrorHandling::ErrorCodes::NO_ERROR);
}

BOOST_FIXTURE_TEST_CASE(signal_fit_returns_finite_outputs_for_converged_event, Fixture)
{
  TestMasses masses;
  mixedClusters(kinematics);
  const StageResult passed{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  const std::vector<Double_t> boosted = {10., 10., 5., 520.};
  const std::vector<Double_t> ip = {0., 0., 0.};
  const auto neutral = segments.ReconstructTriangle(passed, passed, boosted, passed, ip);
  BOOST_REQUIRE(neutral.stage.status == StageStatus::PASSED);
  const std::vector<std::vector<Double_t>> reconstructedPhotons(std::begin(neutral.photons), std::end(neutral.photons));
  BOOST_CHECK(segments.PairPhotonsToPi0(neutral.stage, reconstructedPhotons).stage.status == StageStatus::PASSED);
  auto inputs = chargedInputs();
  const auto charged = segments.ReconstructKsPm(inputs);
  BOOST_REQUIRE(charged.stage.status == StageStatus::PASSED);
  KLOE::SignalKinFit fit(39, 0, 10, 100, 0.01, logger);
  const auto result = segments.FitSignal(fit, charged, neutral, signalUncertainties());
  BOOST_REQUIRE(result.stage.status == StageStatus::PASSED);
  BOOST_CHECK_EQUAL(result.fittedParameters.size(), 39);
  BOOST_CHECK(std::isfinite(result.chi2));
  const bool finitePulls = std::all_of(result.pulls.begin(), result.pulls.end(),
                                       [](Double_t x) { return std::isfinite(x); });
  BOOST_CHECK(result.pullsStage.status == (finitePulls ? StageStatus::PASSED : StageStatus::ERROR));
  const std::vector<std::vector<Double_t>> photons(std::begin(result.photons), std::end(result.photons));
  const std::vector<std::vector<Double_t>> tracks(std::begin(result.tracks), std::end(result.tracks));
  BOOST_CHECK(segments.PairPhotonsToPi0(result.stage, photons).stage.status == StageStatus::PASSED);
  BOOST_CHECK(segments.PairPhotonsToOmega(result.stage, photons, result.stage, tracks).stage.status == StageStatus::PASSED);
}

BOOST_FIXTURE_TEST_CASE(three_pi0_fit_uses_independent_six_gamma_result, Fixture)
{
  TestMasses masses;
  const double positions[6][3] = {
      {120, 10, 40}, {-130, 30, 50}, {20, 150, 60},
      {40, -110, 80}, {30, 40, 180}, {-40, -50, -140}};
  for (int i = 0; i < 6; ++i)
  {
    double distance2 = 0.;
    for (int j = 0; j < 3; ++j)
    {
      kinematics.cluster[j].push_back(positions[i][j]);
      distance2 += std::pow(positions[i][j] - (j + 1) * 10., 2);
    }
    kinematics.cluster[3].push_back(1. + std::sqrt(distance2) / PhysicsConstants::cVel);
    kinematics.cluster[4].push_back(80.);
    kinematics.neutralCluList.push_back(i + 1);
  }
  kinematics.bhabha_mom = {110., 10., 5., 1020.};
  kinematics.bhabha_mom_err = {1., 1., 1., 1.};
  kinematics.bhabha_vtx = {0., 0., 0.};
  const auto six = segments.ReconstructSixGamma(neutral, kaon, photons);
  BOOST_REQUIRE(six.status == StageStatus::PASSED);
  auto inputs = chargedInputs();
  const auto charged = segments.ReconstructKsPm(inputs);
  BOOST_REQUIRE(charged.stage.status == StageStatus::PASSED);
  KLOE::ThreePi0KinFit fit(49, 0, 12, 150, 0.01, logger);
  BOOST_CHECK(segments.FitThreePi0(fit, charged, {}, kaon, signalUncertainties()).stage.status == StageStatus::NOT_RUN);
  auto saved = kinematics.g6takenSix;
  kinematics.g6takenSix[0] = 0;
  BOOST_CHECK(segments.FitThreePi0(fit, charged, six, kaon, signalUncertainties()).stage.status == StageStatus::ERROR);
  kinematics.g6takenSix = saved;
  KLOE::ThreePi0KinFit shortFit(49, 0, 12, 1, 1e-20, logger);
  const auto unfinished = segments.FitThreePi0(shortFit, charged, six, kaon, signalUncertainties());
  BOOST_CHECK(unfinished.stage.status == StageStatus::ERROR);
  BOOST_CHECK(!shortFit.LastFitConverged());

  std::vector<std::vector<Double_t>> before;
  for (const auto &photon : photons)
    before.push_back(photon.fourMom);
  BOOST_REQUIRE(segments.PairPhotonsToPi0(six, before).stage.status == StageStatus::PASSED);
  const auto result = segments.FitThreePi0(fit, charged, six, kaon, signalUncertainties());
  BOOST_REQUIRE(result.stage.status == StageStatus::PASSED);
  BOOST_CHECK_EQUAL(result.fittedParameters.size(), 49);
  const std::vector<std::vector<Double_t>> after(std::begin(result.photons), std::end(result.photons));
  const auto pairing = segments.PairPhotonsToPi0(result.stage, after);
  BOOST_REQUIRE(pairing.stage.status == StageStatus::PASSED);
  BOOST_CHECK_EQUAL(pairing.pions.size(), 3);
}

BOOST_FIXTURE_TEST_CASE(photon_pairing_supports_2pi0_3pi0_and_omega, Fixture)
{
  TestMasses masses;
  const StageResult passed{StageStatus::PASSED, ErrorHandling::ErrorCodes::NO_ERROR};
  const Double_t e = PhysicsConstants::mPi0 / 2.;
  const std::vector<std::vector<Double_t>> photons = {
      {e, 0., 0., e}, {-e, 0., 0., e}, {0., e, 0., e},
      {0., -e, 0., e}, {0., 0., e, e}, {0., 0., -e, e}};
  const auto pi0s = segments.PairPhotonsToPi0(passed, photons);
  BOOST_REQUIRE(pi0s.stage.status == StageStatus::PASSED);
  BOOST_CHECK_EQUAL(pi0s.pions.size(), 3);
  const std::vector<Int_t> expected = {0, 1, 2, 3, 4, 5};
  BOOST_CHECK_EQUAL_COLLECTIONS(pi0s.indices.begin(), pi0s.indices.end(), expected.begin(), expected.end());
  BOOST_CHECK_SMALL(pi0s.score, 1e-8);
  for (const auto &pion : pi0s.pions)
    BOOST_CHECK_CLOSE(pion.mass, PhysicsConstants::mPi0, 1e-9);

  std::vector<std::vector<Double_t>> four = {
      {80., 0., 0., 80.}, {-60., 0., 0., 60.},
      {0., 60., 0., 60.}, {0., -80., 0., 80.}};
  std::vector<std::vector<Double_t>> charged = {{80., 0., 0., 250.}, {20., 0., 0., 250.}};
  const auto omega = segments.PairPhotonsToOmega(passed, four, passed, charged);
  BOOST_REQUIRE(omega.stage.status == StageStatus::PASSED);
  BOOST_REQUIRE(omega.omegaPionIndex >= 0);
  for (size_t i = 0; i < 4; ++i)
    BOOST_CHECK_SMALL(omega.omega.fourMom[i] - omega.pions[omega.omegaPionIndex].fourMom[i] -
                      charged[0][i] - charged[1][i], 1e-9);

  KLOE::NeutralReconstruction legacy(4, logger);
  std::vector<KLOE::neutralParticle> legacyPhotons(4), legacyPions(2);
  for (size_t i = 0; i < 4; ++i)
    legacyPhotons[i].FillFourMom(four[i][0], four[i][1], four[i][2], four[i][3]);
  std::vector<KLOE::chargedParticle> legacyTracks(2);
  for (size_t i = 0; i < 2; ++i)
    legacyTracks[i].FillFourMom(charged[i][0], charged[i][1], charged[i][2], charged[i][3]);
  std::vector<Int_t> legacyIndices, legacyOmegaIndices;
  KLOE::neutralParticle legacyOmega;
  const auto pi0Pairing = segments.PairPhotonsToPi0(passed, four);
  BOOST_REQUIRE(pi0Pairing.stage.status == StageStatus::PASSED);
  legacy.PhotonPairingToPi0(legacyPhotons, legacyIndices);
  BOOST_CHECK_EQUAL_COLLECTIONS(pi0Pairing.indices.begin(), pi0Pairing.indices.end(), legacyIndices.begin(), legacyIndices.end());
  legacy.PhotonPairingToPi0WithOmega(legacyPhotons, legacyTracks, legacyIndices, legacyOmegaIndices, legacyOmega, legacyPions);
  BOOST_CHECK_EQUAL_COLLECTIONS(omega.indices.begin(), omega.indices.end(), legacyIndices.begin(), legacyIndices.end());
  BOOST_CHECK_EQUAL(omega.omegaPionIndex, legacyOmegaIndices[0]);
  BOOST_CHECK_CLOSE(omega.omega.mass, legacyOmega.mass, 1e-9);
  BOOST_CHECK(segments.PairPhotonsToPi0({}, photons).stage.status == StageStatus::NOT_RUN);
  BOOST_CHECK(segments.PairPhotonsToOmega(passed, four, {}, charged).stage.status == StageStatus::NOT_RUN);
  BOOST_CHECK(segments.PairPhotonsToOmega(passed, photons, passed, charged).stage.status == StageStatus::ERROR);
  auto bad = four;
  bad[0][3] = -1.;
  BOOST_CHECK(segments.PairPhotonsToPi0(passed, bad).stage.status == StageStatus::ERROR);
}
