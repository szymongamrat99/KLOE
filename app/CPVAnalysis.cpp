#include "../Include/klspm00.hpp"

#include "../Include/MainMenuHandler/MainMenuHandler.h"
#include "../Include/MainMenuHandler/InputParamsHandler.h"
#include <FileManager.h>
#include <ConfigManager.h>
#include <event_data.h>
#include <AnalysisManager.h>
#include <TROOT.h>

#include <const.h>
#include <boost/filesystem.hpp>

using namespace std;
using namespace std::chrono;

int main(int argc, char *argv[])
{
  bool
      firstFileRangeErr,
      lastFileRangeErr,
      dataTypeErr,
      menuRangeErr;

  UInt_t firstFile, lastFile, csFlag;

  // -------------------------------------------------------------------
  // Check if a job list file was provided as argument
  std::string jobListFile = "";
  bool useJobListFile = false;

  if (argc > 1)
  {
    jobListFile = argv[1];

    // Sprawdzenie czy plik istnieje i ma prawidłową nazwę
    boost::filesystem::path jobListPath(jobListFile);
    if (!boost::filesystem::exists(jobListPath))
    {
      std::cerr << "ERROR: Job list file does not exist: " << jobListFile << std::endl;
      return 1;
    }

    // Walidacja nazwy pliku
    if (!KLOE::FileManager::ValidateJobListFilename(jobListPath.filename().string()))
    {
      std::cerr << "ERROR: Job list file has invalid name format." << std::endl;
      std::cerr << "Expected format: job_v{version}_{type}_{luminosity}_inv_pb_{number}.txt" << std::endl;
      std::cerr << "Valid types: data, all_phys, all_phys2, all_phys3" << std::endl;
      return 1;
    }

    useJobListFile = true;
  }

  int jobNumber = -1;
  std::string analysisType = "";

  if (useJobListFile)
  {
    // Pobierz informacje o typie analizy z nazwy pliku
    boost::filesystem::path jobListPath(jobListFile);
    std::string filename = jobListPath.filename().string();

    // Wyznacz fileTypeOpt z nazwy pliku
    // Format: job_v{version}_{type}_{luminosity}_inv_pb_{number}.txt

    const std::regex re(R"(job_.*_(all_phys|all_phys2|all_phys3|data|kskl_pm00|omegapi_pm00)_.*_(\d+)\.txt)");
    std::smatch match;

    if (std::regex_match(filename, match, re) && match.size() > 2)
    {
      analysisType = match[1].str();
      jobNumber = std::stoi(match[2].str());
      std::cout << "Extracted analysis type: " << analysisType << std::endl;
      std::cout << "Job number: " << jobNumber << std::endl;
    }
    else
    {
      std::cerr << "ERROR: Cannot extract job number from filename: " << filename << std::endl;
      return 1;
    }
  }

  // Set KLOE class instance
  KLOE::pm00 eventAnalysis;
  // Set logger for error logging
  std::string logDir = Paths::generalLogsPath + "/";
  ErrorHandling::ErrorLogs logger(logDir, jobNumber, analysisType);
  ErrorHandling::InfoCodes infoCode;
  // -------------------------------------------------------------------
  // Initialize utility variables
  Utils::InitializeVariables(logger);
  // -------------------------------------------------------------------
  // Analysis flags and settings
  ConfigManager &config = ConfigManager::getInstance();
  config.setupLogger(&logger);

  KLOE::AnalysisConfig &analysisConfig = KLOE::AnalysisConfig::getInstance();
  analysisConfig.SetupLogger(&logger);
  analysisConfig.LoadFromFile(Paths::analysisConfigPath);
  // -------------------------------------------------------------------
  // Set tree name
  std::string generalTreeName = "";
  Utils::JsonFieldLookupString(Utils::properties, "variables/tree/treename/general", generalTreeName, logger);
  std::cout << generalTreeName << std::endl;
  // -------------------------------------------------------------------
  // Set Menu instance
  Controls::Menu mainMenu(10); // For analysis options
  Controls::MainMenu mainMenuOpt;

  Controls::Menu mainMenuControlSample(12); // For control sample options
  Controls::MainMenuControlSample mainMenuControlSampleOpt;

  Controls::Menu *dataType = new Controls::Menu(2); // For data type
  // -------------------------------------------------------------------
  // Set global style for histograms
  KLOE::setGlobalStyle();
  // -------------------------------------------------------------------
  // Set config file watcher
  // ConfigWatcher cfgWatcher(Paths::propName);
  // cfgWatcher.start();
  // -------------------------------------------------------------------
  Controls::DataType dataTypeOpt;
  Controls::FileType fileTypeOpt;

  // Set flag for initial analysis
  Bool_t initialAnalysisExecution = false;
  Utils::JsonFieldLookupBool(Utils::properties, "flags/initialAnalysisExec/flag", initialAnalysisExecution, logger);

  // Initialize and fill the TChain object
  TChain chain(generalTreeName.c_str());

  KLOE::FileManager initObj(logger);
  MainMenuHandler mainMenuHandler;

  // -------------------------------------------------------------------
  // PROCESS JOB LIST FILE IF PROVIDED
  // -------------------------------------------------------------------
  if (useJobListFile)
  {
    try
    {
      // Wczytaj listę plików z pliku
      std::vector<std::string> fileList = KLOE::FileManager::LoadFileListFromFile(jobListFile);

      std::cout << "Loaded " << fileList.size() << " files from job list: " << jobListFile << std::endl;

      // Inicjalizuj TChain z listy plików
      initObj.chainInit(chain, fileList);

      infoCode = ErrorHandling::InfoCodes::FILE_ADDED;
      std::string infoMsg = "Initialized TChain with " + std::to_string(chain.GetEntries()) + " entries from job list.";
      logger.getLog(infoCode, infoMsg);

      if (analysisType == "data")
      {
        fileTypeOpt = Controls::FileType::DATA;
        std::cout << "Analysis type: DATA" << std::endl;
      }
      else if (analysisType == "all_phys3")
      {
        fileTypeOpt = Controls::FileType::ALL_PHYS3;
        std::cout << "Analysis type: ALL_PHYS3" << std::endl;
      }
      else if (analysisType == "all_phys2")
      {
        fileTypeOpt = Controls::FileType::ALL_PHYS2;
        std::cout << "Analysis type: ALL_PHYS2" << std::endl;
      }
      else if (analysisType == "all_phys")
      {
        fileTypeOpt = Controls::FileType::ALL_PHYS;
        std::cout << "Analysis type: ALL_PHYS" << std::endl;
      }
      else if (analysisType == "kskl_pm00")
      {
        fileTypeOpt = Controls::FileType::KSKL_PM00;
        std::cout << "Analysis type: KSKL_PM00" << std::endl;
      }
      else if (analysisType == "omegapi_pm00")
      {
        fileTypeOpt = Controls::FileType::OMEGAPI_PM00;
        std::cout << "Analysis type: OMEGAPI_PM00" << std::endl;
      }
      else
      {
        std::cerr << "ERROR: Cannot determine analysis type from filename." << std::endl;
        return 1;
      }

      // Wykonaj początkową analizę
      infoCode = ErrorHandling::InfoCodes::FUNC_EXECUTED;
      logger.getLog(infoCode, "Initial analysis execution from job list file.");
      const int analysisResult = InitAnalysis_main(chain, fileTypeOpt, eventAnalysis, true, logger, jobNumber);

      logger.printErrStats();
      delete dataType;
      return analysisResult;
    }
    catch (const std::exception &e)
    {
      std::cerr << "ERROR: " << e.what() << std::endl;
      ErrorHandling::ErrorCodes errCode = ErrorHandling::ErrorCodes::TREE_NOT_EXIST;
      logger.getErrLog(errCode, std::string("Failed to load job list file: ") + e.what());
      logger.printErrStats();
      return 1;
    }
  }

  int analysisResult = 0;
  if (!initialAnalysisExecution)
  {
    // Set the data type options
    auto callParams = InputParamsHandler::getParams(
        Utils::properties, KLOE::lastFileMax, Paths::propName, logger, dataType);

    initObj.chainInit(chain, callParams.dataTypeOpt, callParams.firstFile, callParams.lastFile, callParams.firstFile, callParams.lastFile, callParams.csFlag, 0);

    mainMenuHandler.runMenuLoop(
        callParams.csFlag,
        mainMenu,
        mainMenuOpt,
        mainMenuControlSample,
        mainMenuControlSampleOpt,
        chain,
        eventAnalysis,
        callParams.dataTypeOpt,
        logger,
        infoCode);
  }
  else
  {
    std::ifstream rootFiles(Paths::rootfilesName);
    json filePaths = json::parse(rootFiles);

    std::cout << "Choose the file type to analyze: " << std::endl;
    std::cin >> fileTypeOpt;

    std::string
        DataPath = "",
        runRegexPattern = R"(.*_(\d{5})_v\d\.root$)";

    std::vector<std::string> DataPathList(std::begin(filePaths["MC"]["path"][2]), std::end(filePaths["MC"]["path"][2]));

    KLOE::RunStats runs;

    switch (fileTypeOpt)
    {
    case Controls::FileType::DATA:
    {
      DataPath = filePaths["Data"]["path"];
      runs = initObj.getRunStats(DataPath, runRegexPattern);
      initObj.chainInit(chain, DataPath, runRegexPattern,
                        runs.minRun, runs.maxRun);

      break;
    }
    case Controls::FileType::ALL_PHYS:
    {
      DataPath = filePaths["MC"]["path"][0];
      runs = initObj.getRunStats(DataPath, runRegexPattern);
      initObj.chainInit(chain, DataPath, runRegexPattern,
                        runs.minRun, runs.maxRun);
      break;
    }
    case Controls::FileType::ALL_PHYS2:
    {
      DataPath = filePaths["MC"]["path"][1];
      runs = initObj.getRunStats(DataPath, runRegexPattern);
      initObj.chainInit(chain, DataPath, runRegexPattern,
                        runs.minRun, runs.maxRun);
      break;
    }
    case Controls::FileType::ALL_PHYS3:
    {
      for (const auto &path : DataPathList)
      {
        runs = initObj.getRunStats(path, runRegexPattern);
        initObj.chainInit(chain, path, runRegexPattern,
                          runs.minRun, runs.minRun);
      }

      break;
    }
    case Controls::FileType::KSKL_PM00:
    {
      for (const auto &path : DataPathList)
      {
        runs = initObj.getRunStats(path, runRegexPattern);
        initObj.chainInit(chain, path, runRegexPattern,
                          runs.minRun, runs.minRun);
      }

      break;
    }
    case Controls::FileType::OMEGAPI_PM00:
    {
      for (const auto &path : DataPathList)
      {
        runs = initObj.getRunStats(path, runRegexPattern);
        initObj.chainInit(chain, path, runRegexPattern,
                          runs.minRun, runs.minRun);
      }

      break;
    }
    default:
    {
      std::cerr << "Invalid file type selected." << std::endl;
      return 1;
    }
    }

    // -------------------------------------------------------
    infoCode = ErrorHandling::InfoCodes::FILE_ADDED;

    std::string infoMsg = "Initialized TChain with " + std::to_string(chain.GetEntries()) + " entries.";
    logger.getLog(infoCode, infoMsg);

    // -------------------------------------------------------
    infoCode = ErrorHandling::InfoCodes::FUNC_EXECUTED;

    logger.getLog(infoCode, "Initial analysis execution.");
    analysisResult = InitAnalysis_main(chain, fileTypeOpt, eventAnalysis, false, logger);
  }
  // -------------------------------------------------------------------
  // cfgWatcher.stop();
  delete dataType;
  return analysisResult;
}
