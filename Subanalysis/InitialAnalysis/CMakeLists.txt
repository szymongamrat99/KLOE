# CMakeLists.txt w katalogu MyProject/Analyses/AnalysisA/

# Deklarujemy bibliotekę dla Analizy A
add_library(InitialAnalysis SHARED 
            app/initialanalysis_main.cpp 
            src/initanalysis_full.cpp 
            src/analysis_ks_pm_tag_3pi0_control_sample.cpp
            src/analysis_ks_pm_tag_kl_pm.cpp
            src/analysis_ks_pm_tag_kl_3pi0.cpp
            src/analysis_signal_full.cpp
            src/KsTagChargedPM.cpp
            src/KsTagChargedPMPi0.cpp
            inc/auxiliary_methods.cpp
            inc/AnalysisSegments.cpp)

# Poinformuj, gdzie są nagłówki dla tej biblioteki.
# PUBLIC: oznacza, że katalog z nagłówkami (tu: bieżący katalog, '.') będzie
# również widoczny dla celów, które linkują do AnalysisALib.
target_include_directories(InitialAnalysis PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/inc
    # Jeśli AnalysisA.cpp używa nagłówków z src/ lub Subanalysis/,
    # trzeba je tu również dodać (np. parent_directory/src)
    # Przykład: target_include_directories(AnalysisALib PRIVATE ${CMAKE_SOURCE_DIR}/src)
)

# Jeśli AnalysisALib samo potrzebuje bibliotek ROOT, musisz je tu linkować.
# Zmienna ${ROOT_LIBRARIES} jest dziedziczona z głównego CMakeLists.txt.
target_link_libraries(InitialAnalysis PRIVATE
    ${ROOT_LIBRARIES}
    LibRec # Jeśli AnalysisALib zależy od SubanalysisLib
    NeutRec
)

# Możesz tu także zdefiniować lokalny program wykonawczy, np. do testów.
# add_executable(run_analysis_A AnalysisA.cpp)
# target_link_libraries(run_analysis_A PRIVATE AnalysisALib ${ROOT_LIBRARIES})