#include <chrono>
#include <TMath.h>

#include "../inc/initialanalysis.hpp"
#include <AnalysisManager.h>

using namespace std;

int InitAnalysis_main(TChain &chain, Controls::FileType &fileTypeOpt, KLOE::pm00 &Obj, bool singleFile, ErrorHandling::ErrorLogs &logger, Int_t jobNumber = -1)
{
  // Set logger for error logging
  ErrorHandling::InfoCodes infoCode;
  // -------------------------------------------------------------------
  // Set Menu instance
  std::unique_ptr<Controls::Menu> menu = std::make_unique<Controls::Menu>(13);
  Controls::InitialAnalysisMenu menuOpt;
  // -------------------------------------------------------------------

  bool
      dataTypeErr,
      menuRangeErr;

  do
  {
    menu->InitMenu();
    menu->ShowOpt();
    menu->EndMenu();

    try
    {
      int selection = 0;
      cin >> selection;
      menuOpt = static_cast<Controls::InitialAnalysisMenu>(selection);

      dataTypeErr = !cin;
      menuRangeErr = menuOpt < Controls::InitialAnalysisMenu::INIT_ANALYSIS_FULL ||
                     menuOpt >= Controls::InitialAnalysisMenu::OPT_TOT;

      if (dataTypeErr)
      {
        throw ErrorHandling::ErrorCodes::DATA_TYPE;
      }
      else if (menuRangeErr)
      {
        throw ErrorHandling::ErrorCodes::MENU_RANGE;
      }
    }
    catch (ErrorHandling::ErrorCodes err)
    {
      if (cin.eof())
      {
        logger.getErrLog(err);
        return 1;
      }
      cin.clear();
      cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n');

      logger.getErrLog(err);
      continue;
    }

    switch (menuOpt)
    {
    case Controls::InitialAnalysisMenu::INIT_ANALYSIS_FULL:
    case Controls::InitialAnalysisMenu::INIT_ANALYSIS_TAG_3PI0:
    case Controls::InitialAnalysisMenu::INIT_ANALYSIS_TAG_KS_PM:
    case Controls::InitialAnalysisMenu::INIT_ANALYSIS_SIGNAL_FULL:
    {
      const auto hypothesis = KLOE::AnalysisConfig::getInstance().activeHypothesis;
      if (menuOpt == Controls::InitialAnalysisMenu::INIT_ANALYSIS_TAG_3PI0 &&
          hypothesis != KLOE::HypothesisCode::TAG_3PI0)
      {
        std::cerr << "ERROR: Select TAG_3PI0 as the active hypothesis in the analysis configuration." << std::endl;
        break;
      }
      if (menuOpt == Controls::InitialAnalysisMenu::INIT_ANALYSIS_TAG_KS_PM &&
          hypothesis != KLOE::HypothesisCode::TAG_KS_PM)
      {
        std::cerr << "ERROR: Select TAG_KS_PM as the active hypothesis in the analysis configuration." << std::endl;
        break;
      }
      if (menuOpt == Controls::InitialAnalysisMenu::INIT_ANALYSIS_SIGNAL_FULL &&
          KLOE::AnalysisConfig::getInstance().GetActiveHypothesisConfig().cuts.cutSet != KLOE::SelectionCode::SIGNAL_FULL)
      {
        std::cerr << "ERROR: Select SIGNAL_FULL as the active cut set in the analysis configuration." << std::endl;
        break;
      }
      infoCode = ErrorHandling::InfoCodes::FUNC_EXECUTED;
      logger.getLog(infoCode, menuOpt == Controls::InitialAnalysisMenu::INIT_ANALYSIS_TAG_3PI0
                                  ? "Initial analysis with 3pi0 tag"
                                  : menuOpt == Controls::InitialAnalysisMenu::INIT_ANALYSIS_TAG_KS_PM
                                        ? "KS pi+pi- tag with all configured KL reconstructions"
                                        : menuOpt == Controls::InitialAnalysisMenu::INIT_ANALYSIS_SIGNAL_FULL
                                              ? "Standalone SIGNAL_FULL sample"
                                        : "Full initial analysis");

      Obj.startTimer();
      if (menuOpt == Controls::InitialAnalysisMenu::INIT_ANALYSIS_TAG_3PI0)
      {
        if (InitialAnalysis_ks_pm_tag_3pi0(chain, fileTypeOpt, logger, Obj, singleFile, jobNumber) != 0)
          return 1;
      }
      else if (menuOpt == Controls::InitialAnalysisMenu::INIT_ANALYSIS_TAG_KS_PM)
      {
        if (InitialAnalysis_ks_pm_tag(chain, fileTypeOpt, logger, Obj, singleFile, jobNumber) != 0)
          return 1;
      }
      else if (menuOpt == Controls::InitialAnalysisMenu::INIT_ANALYSIS_SIGNAL_FULL)
      {
        if (InitialAnalysis_signal_full(chain, fileTypeOpt, logger, Obj, singleFile, jobNumber) != 0)
          return 1;
      }
      else
      {
        if (InitialAnalysis_full(chain, fileTypeOpt, logger, Obj, singleFile, jobNumber) != 0)
          return 1;
      }
      
      infoCode = ErrorHandling::InfoCodes::FUNC_EXEC_TIME;
      logger.getLog(infoCode, Obj.endTimer());
      break;
    }
    case Controls::InitialAnalysisMenu::EXIT:
    {
      break;
    }
    default:
      break;
    }

  } while (menuOpt != Controls::InitialAnalysisMenu::EXIT);
  
  return 0;
}