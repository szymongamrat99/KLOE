#define BOOST_TEST_MODULE InitialAnalysisMenuTests
#include <boost/test/unit_test.hpp>

#include "../Include/klspm00.hpp"
#include <AnalysisManager.h>

#include <sstream>

namespace
{
int fullCalls = 0, tagCalls = 0, chargedTagCalls = 0, signalFullCalls = 0, fullResult = 0, tagResult = 0;

struct RedirectInput
{
  explicit RedirectInput(const std::string &text) : input(text), previous(std::cin.rdbuf(input.rdbuf()))
  {
    std::cin.clear();
  }
  ~RedirectInput()
  {
    std::cin.rdbuf(previous);
    std::cin.clear();
  }
  std::istringstream input;
  std::streambuf *previous;
};
}

int InitialAnalysis_full(TChain &, Controls::FileType &, ErrorHandling::ErrorLogs &, KLOE::pm00 &, bool, Int_t)
{
  ++fullCalls;
  return fullResult;
}

int InitialAnalysis_ks_pm_tag_3pi0(TChain &, Controls::FileType &, ErrorHandling::ErrorLogs &, KLOE::pm00 &, bool, Int_t)
{
  ++tagCalls;
  return tagResult;
}

int InitialAnalysis_ks_pm_tag_kl_pm(TChain &, Controls::FileType &, ErrorHandling::ErrorLogs &, KLOE::pm00 &, bool, Int_t)
{
  ++chargedTagCalls;
  return 0;
}

int InitialAnalysis_ks_pm_tag(TChain &, Controls::FileType &, ErrorHandling::ErrorLogs &, KLOE::pm00 &, bool, Int_t)
{
  ++chargedTagCalls;
  return 0;
}

int InitialAnalysis_ks_pm_tag_kl_3pi0(TChain &, Controls::FileType &, ErrorHandling::ErrorLogs &, KLOE::pm00 &, bool, Int_t)
{
  ++chargedTagCalls;
  return 0;
}

int InitialAnalysis_signal_full(TChain &, Controls::FileType &, ErrorHandling::ErrorLogs &, KLOE::pm00 &, bool, Int_t)
{
  ++signalFullCalls;
  return 0;
}

BOOST_AUTO_TEST_CASE(menu_keeps_full_and_3pi0_as_separate_options)
{
  auto &config = KLOE::AnalysisConfig::getInstance();
  config.activeHypothesis = KLOE::HypothesisCode::TAG_3PI0;
  TChain chain("h1");
  Controls::FileType fileType = Controls::FileType::DATA;
  KLOE::pm00 object;
  ErrorHandling::ErrorLogs logger;

  {
    RedirectInput input("1\n3\n");
    BOOST_CHECK_EQUAL(InitAnalysis_main(chain, fileType, object, true, logger, 1), 0);
    BOOST_CHECK_EQUAL(fullCalls, 1);
    BOOST_CHECK_EQUAL(tagCalls, 0);
  }
  {
    RedirectInput input("2\n3\n");
    BOOST_CHECK_EQUAL(InitAnalysis_main(chain, fileType, object, true, logger, 1), 0);
    BOOST_CHECK_EQUAL(fullCalls, 1);
    BOOST_CHECK_EQUAL(tagCalls, 1);
  }
  config.activeHypothesis = KLOE::HypothesisCode::SIGNAL;
  {
    RedirectInput input("2\n3\n");
    BOOST_CHECK_EQUAL(InitAnalysis_main(chain, fileType, object, true, logger, 1), 0);
    BOOST_CHECK_EQUAL(tagCalls, 1);
  }
  config.activeHypothesis = KLOE::HypothesisCode::TAG_3PI0;
  {
    tagResult = 1;
    RedirectInput input("2\n");
    BOOST_CHECK_EQUAL(InitAnalysis_main(chain, fileType, object, true, logger, 1), 1);
    BOOST_CHECK_EQUAL(tagCalls, 2);
  }
  config.activeHypothesis = KLOE::HypothesisCode::TAG_KS_PM;
  {
    RedirectInput input("4\n3\n");
    BOOST_CHECK_EQUAL(InitAnalysis_main(chain, fileType, object, true, logger, 1), 0);
    BOOST_CHECK_EQUAL(chargedTagCalls, 1);
    BOOST_CHECK_EQUAL(tagCalls, 2);
    BOOST_CHECK_EQUAL(fullCalls, 1);
  }
  config.activeHypothesis = KLOE::HypothesisCode::TAG_3PI0;
  {
    RedirectInput input("4\n3\n");
    BOOST_CHECK_EQUAL(InitAnalysis_main(chain, fileType, object, true, logger, 1), 0);
    BOOST_CHECK_EQUAL(chargedTagCalls, 1);
  }
  config.activeHypothesis = KLOE::HypothesisCode::TAG_KS_PM;
  {
    RedirectInput input("5\n3\n");
    BOOST_CHECK_EQUAL(InitAnalysis_main(chain, fileType, object, true, logger, 1), 0);
    BOOST_CHECK_EQUAL(chargedTagCalls, 1);
  }
  config.activeHypothesis = KLOE::HypothesisCode::SIGNAL;
  config.hypothesisConfigs[KLOE::HypothesisCode::SIGNAL].cuts.cutSet = KLOE::SelectionCode::SIGNAL_FULL;
  {
    RedirectInput input("5\n3\n");
    BOOST_CHECK_EQUAL(InitAnalysis_main(chain, fileType, object, true, logger, 1), 0);
    BOOST_CHECK_EQUAL(signalFullCalls, 1);
  }
}
