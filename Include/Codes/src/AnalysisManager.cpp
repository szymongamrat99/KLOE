#include "AnalysisManager.h"
#include <nlohmann/json.hpp>
#include <fstream>
#include <iostream>
#include <iomanip>


namespace KLOE {

// ===== HELPER dla konwersji HypothesisCode <-> string =====
// (wykorzystuje Twoją istniejącą funkcję!)


HypothesisCode JsonToHypothesisCode(const std::string& str) {
    // Możesz użyć Twojej funkcji pm00::StringToHypothesisCode
    // lub zrobić prostą mapę:
    if (str == "SIGNAL")   return HypothesisCode::SIGNAL;
    if (str == "OMEGAPI")  return HypothesisCode::OMEGAPI;
    if (str == "FOUR_PI")  return HypothesisCode::FOUR_PI;
    if (str == "THREE_PI0") return HypothesisCode::THREE_PI0;
    if (str == "TAG_3PI0") return HypothesisCode::TAG_3PI0;
    if (str == "TAG_KS_PM") return HypothesisCode::TAG_KS_PM;
    if (str == "SEMILEPTONIC") return HypothesisCode::SEMILEPTONIC;
    
    std::cerr << "Unknown hypothesis." << std::endl;
    return HypothesisCode::INVALID_VALUE;
}

std::string HypothesisCodeToString(HypothesisCode code) {
    switch (code) {
        case HypothesisCode::SIGNAL:  return "SIGNAL";
        case HypothesisCode::OMEGAPI: return "OMEGAPI";
        case HypothesisCode::FOUR_PI: return "FOUR_PI";
        case HypothesisCode::THREE_PI0: return "THREE_PI0";
        case HypothesisCode::TAG_3PI0: return "TAG_3PI0";
        case HypothesisCode::TAG_KS_PM: return "TAG_KS_PM";
        case HypothesisCode::SEMILEPTONIC: return "SEMILEPTONIC";
        default: return "UNKNOWN";
    }
}

SelectionCode JsonToSelectionCode(const std::string& str) {
    // Możesz użyć Twojej funkcji pm00::StringToHypothesisCode
    // lub zrobić prostą mapę:
    if (str == "NONE") return SelectionCode::NONE;
    if (str == "FINAL_SIGNAL")   return SelectionCode::FINAL_SIGNAL;
    if (str == "THREE_PI0_CONTROL_SAMPLE_TAG") return SelectionCode::THREE_PI0_CONTROL_SAMPLE_TAG;
    if (str == "THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION") return SelectionCode::THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION;
    if (str == "SEMILEPTONIC_CONTROL_SAMPLE_TAG") return SelectionCode::SEMILEPTONIC_CONTROL_SAMPLE_TAG;
    if (str == "DOUBLE_PINE_CONTROL_SAMPLE_TAG") return SelectionCode::DOUBLE_PINE_CONTROL_SAMPLE_TAG;
    if (str == "DOUBLE_PINE_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG") return SelectionCode::DOUBLE_PINE_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG;
    if (str == "DOUBLE_PICH_KS_CONTROL_SAMPLE_TAG") return SelectionCode::DOUBLE_PICH_KS_CONTROL_SAMPLE_TAG;
    if (str == "DOUBLE_PICH_KS_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG") return SelectionCode::DOUBLE_PICH_KS_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG;
    if (str == "DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG") return SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG;
    if (str == "DOUBLE_PICH_KL_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG") return SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG;
    if (str == "KS_PM_TAG_KL_3PI0_SIGNAL_FINAL_AFTER_TAG") return SelectionCode::KS_PM_TAG_KL_3PI0_SIGNAL_FINAL_AFTER_TAG;
    if (str == "SIGNAL_FULL") return SelectionCode::SIGNAL_FULL;
    if (str == "CUSTOM_SELECTION") return SelectionCode::CUSTOM_SELECTION;
    
    std::cerr << "Unknown selection code." << std::endl;
    return SelectionCode::INVALID;
}

std::string SelectionCodeToString(SelectionCode code) {
    switch (code) {
        case SelectionCode::NONE: return "NONE";
        case SelectionCode::FINAL_SIGNAL: return "FINAL_SIGNAL";
        case SelectionCode::THREE_PI0_CONTROL_SAMPLE_TAG: return "THREE_PI0_CONTROL_SAMPLE_TAG";
        case SelectionCode::THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION: return "THREE_PI0_SIGNAL_SAMPLE_TAG_WITH_SIGNAL_SELECTION";
        case SelectionCode::SEMILEPTONIC_CONTROL_SAMPLE_TAG: return "SEMILEPTONIC_CONTROL_SAMPLE_TAG";
        case SelectionCode::DOUBLE_PINE_CONTROL_SAMPLE_TAG: return "DOUBLE_PINE_CONTROL_SAMPLE_TAG";
        case SelectionCode::DOUBLE_PINE_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG: return "DOUBLE_PINE_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG";
        case SelectionCode::DOUBLE_PICH_KS_CONTROL_SAMPLE_TAG: return "DOUBLE_PICH_KS_CONTROL_SAMPLE_TAG";
        case SelectionCode::DOUBLE_PICH_KS_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG: return "DOUBLE_PICH_KS_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG";
        case SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG: return "DOUBLE_PICH_KL_CONTROL_SAMPLE_TAG";
        case SelectionCode::DOUBLE_PICH_KL_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG: return "DOUBLE_PICH_KL_CONTROL_SAMPLE_SIGNAL_FINAL_AFTER_TAG";
        case SelectionCode::KS_PM_TAG_KL_3PI0_SIGNAL_FINAL_AFTER_TAG: return "KS_PM_TAG_KL_3PI0_SIGNAL_FINAL_AFTER_TAG";
        case SelectionCode::SIGNAL_FULL: return "SIGNAL_FULL";
        case SelectionCode::CUSTOM_SELECTION: return "CUSTOM_SELECTION";
        case SelectionCode::INVALID: return "INVALID";
        default: return "UNKNOWN";
    }
}

// ===== KONSTRUKTOR I DESTRUKTOR =====
void AnalysisConfig::SetupLogger(ErrorHandling::ErrorLogs* logger) {
    _logger = logger;
}

// ===== LOAD FROM JSON =====
bool AnalysisConfig::LoadFromFile(const std::string& filename) {
    try {
        std::ifstream file(filename);
        if (!file.is_open()) {
          _lastErrorCode = ErrorHandling::ErrorCodes::FILE_NOT_EXIST;
          _logger->getErrLog(_lastErrorCode, "Cannot open config file: " + filename);
          return false;
        }
        
        nlohmann::json j;
        file >> j;
        
        _lastInfoCode = ErrorHandling::InfoCodes::FILE_ADDED;
        _logger->getLog(_lastInfoCode, "Config file loaded: " + filename);
        
        // 1. Metadata
        if (j.contains("metadata")) {
            metadata.version = j["metadata"].value("version", "1.0");
            metadata.description = j["metadata"].value("description", "");
            metadata.lastModified = j["metadata"].value("lastModified", "");
            metadata.author = j["metadata"].value("author", "");
        }
        
        // 2. Run mode
        if (j.contains("runMode")) {
            runMode = StringToRunMode(j["runMode"]);
        }
        
        // 3. Active hypothesis
        if (j.contains("hypothesis")) {
            if (j["hypothesis"].contains("active")) {
                activeHypothesis = JsonToHypothesisCode(j["hypothesis"]["active"]);
            }
            
            if (j["hypothesis"].contains("enabled")) {
                enabledHypotheses.clear();
                for (const auto& hypStr : j["hypothesis"]["enabled"]) {
                    enabledHypotheses.push_back(JsonToHypothesisCode(hypStr));
                }
            }
        }
        
        // 4. Hypothesis configs
        if (j.contains("hypothesisConfigs")) {
            for (auto item : j["hypothesisConfigs"].items()) {
                HypothesisCode hyp = JsonToHypothesisCode(item.key());
                HypothesisConfig config;
                
                config.enabled = item.value().value("enabled", false);
                config.description = item.value().value("description", "");
                config.signal = item.value().value("signal", 1);
                
                // Modules
                if (item.value().contains("modules")) {
                    auto& mod = item.value()["modules"];
                    config.modules.classifyMCVariables = mod.value("classifyMCVariables", true);
                    config.modules.signalOnly = mod.value("signalOnly", false);
                    config.modules.momentumSmearing = mod.value("momentumSmearing", true);
                    config.modules.trilaterationKinFit = mod.value("trilaterationKinFit", true);
                    config.modules.signalKinFit = mod.value("signalKinFit", true);
                    config.modules.omegaKinFit = mod.value("omegaKinFit", false);
                    config.modules.pmKinFit = mod.value("chargedKinFit", false);
                    config.modules.neuKinFit = mod.value("neutralKinFit", false);
                    config.modules.threePi0KinFit = mod.value("threePi0KinFit", false);
                    config.modules.triangleReconstruction = mod.value("triangleReconstruction", true);
                    config.modules.photonPairing = mod.value("photonPairing", true);
                    config.modules.kaonProperTimes = mod.value("kaonProperTimes", true);
                }
                
                // Cuts
                if (item.value().contains("cuts")) {
                    auto& cuts = item.value()["cuts"];
                    config.cuts.cutSet = JsonToSelectionCode(cuts.value("cutSet", "NONE"));
                }
                
                hypothesisConfigs[hyp] = config;
            }
        }
        
        // 5. Output
        if (j.contains("output")) {
            auto& out = j["output"];
            output.savePulls = out.value("savePulls", true);
            output.saveIntermediateResults = out.value("saveIntermediateResults", false);
            output.saveDebugInfo = out.value("saveDebugInfo", false);
            output.saveMCTruthAlways = out.value("saveMCTruthAlways", true);
            output.saveBeforePreselection = out.value("saveBeforePreselection", true);
            output.saveBeforeCuts = out.value("saveBeforeCuts", true);
            output.requiredStatuses = out.value("requiredStatuses", std::vector<std::string>{});
            output.verboseLevel = out.value("verboseLevel", 1);
        }
        
        // 6. Performance
        if (j.contains("performance")) {
            auto& perf = j["performance"];
            performance.parallelProcessing = perf.value("parallelProcessing", false);
            performance.nThreads = perf.value("nThreads", 4);
        }
        
        // 7. Validation
        if (j.contains("validation")) {
            auto& val = j["validation"];
            validation.checkPhysicalBounds = val.value("checkPhysicalBounds", true);
            validation.checkEnergyMomentum = val.value("checkEnergyMomentum", true);
        }
        
        _lastInfoCode = ErrorHandling::InfoCodes::CONFIG_LOADED;
        _logger->getLog(_lastInfoCode, Form("Hypothesis %s loaded with run mode %s", 
                  HypothesisCodeToString(activeHypothesis).c_str(), 
                  RunModeToString(runMode).c_str()));
        return true;
        
    } catch (const std::exception& e) {
        _lastErrorCode = ErrorHandling::ErrorCodes::FILE_NOT_EXIST; // You might want a different code for JSON parsing errors
        _logger->getErrLog(_lastErrorCode, std::string("Exception while loading config: ") + e.what());
        return false;
    }
}

// ===== GETTERS =====

const AnalysisConfig::HypothesisConfig& 
AnalysisConfig::GetActiveHypothesisConfig() const {
    return GetHypothesisConfig(activeHypothesis);
}

const AnalysisConfig::HypothesisConfig& 
AnalysisConfig::GetHypothesisConfig(HypothesisCode hyp) const {
    auto it = hypothesisConfigs.find(hyp);
    if (it != hypothesisConfigs.end()) {
        return it->second;
    }
    
    static HypothesisConfig defaultConfig;
    return defaultConfig;
}

// ===== HELPERS =====

bool AnalysisConfig::ShouldRunModule(const std::string& moduleName) const {
    const auto& hypConfig = GetActiveHypothesisConfig();
    
    if (moduleName == "momentumSmearing")        return hypConfig.modules.momentumSmearing;
    if (moduleName == "trilaterationKinFit")     return hypConfig.modules.trilaterationKinFit;
    if (moduleName == "signalKinFit")           return hypConfig.modules.signalKinFit;
    if (moduleName == "omegaKinFit")            return hypConfig.modules.omegaKinFit;
    if (moduleName == "chargedKinFit")          return hypConfig.modules.pmKinFit;
    if (moduleName == "neutralKinFit")          return hypConfig.modules.neuKinFit;
    if (moduleName == "threePi0KinFit")          return hypConfig.modules.threePi0KinFit;
    if (moduleName == "triangleReconstruction")  return hypConfig.modules.triangleReconstruction;
    if (moduleName == "photonPairing")          return hypConfig.modules.photonPairing;
    if (moduleName == "kaonProperTimes")        return hypConfig.modules.kaonProperTimes;
    
    return false;
}

bool AnalysisConfig::ShouldRunKinFit() const {
    if (runMode == RunMode::QUICK) return false;
    
    const auto& hypConfig = GetActiveHypothesisConfig();
    return hypConfig.modules.trilaterationKinFit || 
           hypConfig.modules.signalKinFit || 
           hypConfig.modules.omegaKinFit ||
           hypConfig.modules.threePi0KinFit;
}

bool AnalysisConfig::ShouldSaveDetails() const {
    return runMode == RunMode::DEBUG || output.saveIntermediateResults;
}

bool AnalysisConfig::IsDebugMode() const {
    return runMode == RunMode::DEBUG || output.verboseLevel >= 2;
}

// ===== PRINT =====

void AnalysisConfig::PrintToScreen() const {
    std::cout << "\n╔═══════════════════════════════════════════╗" << std::endl;
    std::cout << "║     KLOE Analysis Configuration           ║" << std::endl;
    std::cout << "╚═══════════════════════════════════════════╝" << std::endl;
    
    if (!metadata.author.empty()) {
        std::cout << "Metadata:" << std::endl;
        std::cout << "   Author: " << metadata.author << std::endl;
        std::cout << "   Version: " << metadata.version << std::endl;
    }
    
    std::cout << "Analysis Setup:" << std::endl;
    std::cout << "   Run Mode: " << RunModeToString(runMode) << std::endl;
    std::cout << "   Hypothesis: " << HypothesisCodeToString(activeHypothesis) << std::endl;
    
    const auto& hypConfig = GetActiveHypothesisConfig();
    if (!hypConfig.description.empty()) {
        std::cout << "   (" << hypConfig.description << ")" << std::endl;
    }
    
    std::cout << "Modules:" << std::endl;
    std::cout << "   Classify MC variables:       " << (hypConfig.modules.classifyMCVariables ? "true" : "false") << std::endl;
    std::cout << "   Signal only:       " << (hypConfig.modules.signalOnly ? "true" : "false") << std::endl;
    std::cout << "   Momentum Smearing:       " << (hypConfig.modules.momentumSmearing ? "true" : "false") << std::endl;
    std::cout << "   Trilateration KinFit:    " << (hypConfig.modules.trilaterationKinFit ? "true" : "false") << std::endl;
    std::cout << "   Signal KinFit:           " << (hypConfig.modules.signalKinFit ? "true" : "false") << std::endl;
    std::cout << "   Omega KinFit:            " << (hypConfig.modules.omegaKinFit ? "true" : "false") << std::endl;
    std::cout << "   Charged KinFit:               " << (hypConfig.modules.pmKinFit ? "true" : "false") << std::endl;
    std::cout << "   Neutral KinFit:              " << (hypConfig.modules.neuKinFit ? "true" : "false") << std::endl;
    std::cout << "   ThreePi0 KinFit:         " << (hypConfig.modules.threePi0KinFit ? "true" : "false") << std::endl;
    std::cout << "   Triangle Reconstruction: " << (hypConfig.modules.triangleReconstruction ? "true" : "false") << std::endl;
    std::cout << "   Photon Pairing:          " << (hypConfig.modules.photonPairing ? "true" : "false") << std::endl;
    std::cout << "   Kaon Proper Times:       " << (hypConfig.modules.kaonProperTimes ? "true" : "false") << std::endl;
    
    std::cout << "Cuts:" << std::endl;
    std::cout << "   Cut Set: " << SelectionCodeToString(hypConfig.cuts.cutSet) << std::endl;
    
    std::cout << "Output:" << std::endl;
    std::cout << "   Save Pulls:          " << (output.savePulls ? "true" : "false") << std::endl;
    std::cout << "   Save MC Truth:       " << (output.saveMCTruthAlways ? "true" : "false") << std::endl;
    std::cout << "   Save Before Preselection: " << (output.saveBeforePreselection ? "true" : "false") << std::endl;
    std::cout << "   Save Before Cuts:         " << (output.saveBeforeCuts ? "true" : "false") << std::endl;
    std::cout << "   Verbose Level:       " << output.verboseLevel << std::endl;
    
    std::cout << "\n══════════════════════════════════════════════\n" << std::endl;
}

void AnalysisConfig::Print() const {

    std::string currentConfiguration = "";

    currentConfiguration += "\n╔═══════════════════════════════════════════╗\n";
    currentConfiguration += "║     KLOE Analysis Configuration           ║\n";
    currentConfiguration += "╚═══════════════════════════════════════════╝\n";

    if (!metadata.author.empty()) {
        currentConfiguration += "Metadata:\n";
        currentConfiguration += "   Author: " + metadata.author + "\n";
        currentConfiguration += "   Version: " + metadata.version + "\n";
    }

    currentConfiguration += "Analysis Setup:\n";
    currentConfiguration += "   Run Mode: " + RunModeToString(runMode) + "\n";
    currentConfiguration += "   Hypothesis: " + HypothesisCodeToString(activeHypothesis) + "\n";
    
    const auto& hypConfig = GetActiveHypothesisConfig();
    if (!hypConfig.description.empty()) {
        currentConfiguration += "   (" + hypConfig.description + ")\n";
    }
    
    currentConfiguration += "Modules:\n";
    currentConfiguration += "   Classify MC variables:       " + std::string(hypConfig.modules.classifyMCVariables ? "true" : "false") + "\n";
    currentConfiguration += "   Signal only:       " + std::string(hypConfig.modules.signalOnly ? "true" : "false") + "\n";
    currentConfiguration += "   Momentum Smearing:       " + std::string(hypConfig.modules.momentumSmearing ? "true" : "false") + "\n";
    currentConfiguration += "   Trilateration KinFit:    " + std::string(hypConfig.modules.trilaterationKinFit ? "true" : "false") + "\n";
    currentConfiguration += "   Signal KinFit:           " + std::string(hypConfig.modules.signalKinFit ? "true" : "false") + "\n";
    currentConfiguration += "   Omega KinFit:            " + std::string(hypConfig.modules.omegaKinFit ? "true" : "false") + "\n";
    currentConfiguration += "   Charged KinFit:               " + std::string(hypConfig.modules.pmKinFit ? "true" : "false") + "\n";
    currentConfiguration += "   Neutral KinFit:         " + std::string(hypConfig.modules.neuKinFit ? "true" : "false") + "\n";
    currentConfiguration += "   ThreePi0 KinFit:         " + std::string(hypConfig.modules.threePi0KinFit ? "true" : "false") + "\n";
    currentConfiguration += "   Triangle Reconstruction: " + std::string(hypConfig.modules.triangleReconstruction ? "true" : "false") + "\n";
    currentConfiguration += "   Photon Pairing:          " + std::string(hypConfig.modules.photonPairing ? "true" : "false") + "\n";
    currentConfiguration += "   Kaon Proper Times:       " + std::string(hypConfig.modules.kaonProperTimes ? "true" : "false") + "\n";

    currentConfiguration += "Cuts:\n";
    std::cout << "   Cut Set: " << SelectionCodeToString(hypConfig.cuts.cutSet) << std::endl;

    currentConfiguration += "Output:\n";
    currentConfiguration += "   Save Pulls:          " + std::string(output.savePulls ? "true" : "false") + "\n";
    currentConfiguration += "   Save MC Truth:       " + std::string(output.saveMCTruthAlways ? "true" : "false") + "\n";
    currentConfiguration += "   Save Before Preselection: " + std::string(output.saveBeforePreselection ? "true" : "false") + "\n";
    currentConfiguration += "   Save Before Cuts:         " + std::string(output.saveBeforeCuts ? "true" : "false") + "\n";
    currentConfiguration += "   Verbose Level:       " + std::to_string(output.verboseLevel) + "\n";

    currentConfiguration += "\n══════════════════════════════════════════════\n\n";

    std::string beginMsg = "Current analysis configuration.";
    std::string endMsg = "End of configuration details.";
    _logger->prettyPrint(currentConfiguration, beginMsg, endMsg, ErrorHandling::LogFiles::LogType::ANALYSIS_CONFIG);
}

}  // namespace KLOE