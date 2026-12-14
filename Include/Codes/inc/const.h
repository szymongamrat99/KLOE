#pragma once

#include <nlohmann/json.hpp>

#include <TString.h>
#include <TStyle.h>
#include <TH1.h>
#include <TH2.h>
#include <ErrorLogs.h>
#include <TChain.h>
#include <TChainElement.h>

#include <TMath.h>

// Get the env variable for properties

namespace Paths
{
  extern std::string kloedataPath;
  extern std::string kloeMCPath;
  extern std::string workdirPath;
  extern std::string chainDataFiles;
  extern std::string chainMCFiles;
  extern std::string generalLogsPath;
  extern std::string pdgConstFilePath;
  extern std::string pdgCachePath;
  extern std::string propertiesPath;
  extern std::string histogramConfigDir;
  extern std::string histogramConfig1DPath;
  extern std::string histogramConfig2DPath;
  extern std::string propName;
  extern std::string analysisConfigPath;
  extern std::string rootfilesName;
  extern std::string cutlimitsName;
  extern std::string reportConfigPath;
  extern std::string pathsExtensionsPath;
  extern std::string customRootResultsPath;

  extern TString path_tmp;
  extern TString path_cs;
  extern TString prod2root_path_v26;
  extern TString ext_root;
  extern TString ext_img;
  extern TString ext_csv;
  extern TString ext_log;

  extern TString gen_vars_dir;
  extern TString neutrec_dir;
  extern TString cpfit_dir;
  extern TString covmatrix_dir;
  extern TString initialanalysis_dir;
  extern TString omegarec_dir;
  extern TString efficiency_dir;
  extern TString charged_dir;
  extern TString plots_dir;
  extern TString regen_analysis_dir;
  extern TString root_files_dir;
  extern TString input_dir;
  extern TString logs_dir;
  extern TString result_dir;
  extern TString img_dir;
}

namespace Filenames
{
  extern const TString gen_vars_filename;
  extern const TString mctruth_filename;
  extern const TString neu_tri_filename;
  extern const TString neu_triangle_filename;
  extern const TString neu_trilateration_kin_fit_filename;
  extern const TString omega_rec_filename;
  extern const TString omega_rec_kin_fit_filename;
  extern const TString cut_vars_filename;

  extern TString gen_vars_tree;
  extern TString neutrec_triangle_tree;
  extern TString neutrec_tri_tree;
  extern TString neutrec_kin_fit_tree;
  extern TString omegarec_tree;
  extern TString omegarec_kin_fit_tree;
  extern TString cut_vars_tree;

  extern TString omegaRecPath;
  extern TString mctruthPath;
  extern TString genvarsPath;
  extern TString trianglePath;
}

namespace PhysicsConstants
{
  // Constants used in the analysis
  // Fundamental quantities
  extern Double_t cVel;  // cm/ns
  extern Double_t hBar;  // MeV*s
  extern Double_t eleCh; // C

  // Particles' masses
  extern Double_t mPhi;   // MeV/c^2
  extern Double_t mK0;    // MeV/c^2
  extern Double_t mPi0;   // MeV/c^2
  extern Double_t mPiCh;  // MeV/c^2
  extern Double_t mMuon;  // MeV/c^2
  extern Double_t mElec;  // MeV/c^2
  extern Double_t mOmega; // MeV/c^2

  // Branching ratios
  // Phi
  extern Double_t br_phi_kskl;
  extern Double_t br_phi_omegapi0;

  // Phi old values (for corrections; source mdfign.inc)
  extern Double_t br_phi_kskl_old;
  extern Double_t br_phi_omegapi0_old;

  // K-short
  extern Double_t br_ks_pi0pi0;
  extern Double_t br_ks_pippim;
  extern Double_t br_ks_pippimgamma;
  extern Double_t br_ks_piele;
  extern Double_t br_ks_pimu;

  // K-short old values (for corrections; source mdfign.inc)
  extern Double_t br_ks_pi0pi0_old;
  extern Double_t br_ks_pippim_old;
  extern Double_t br_ks_pippimgamma_old;
  extern Double_t br_ks_piele_old;
  extern Double_t br_ks_pimu_old;

  // K-long
  extern Double_t br_kl_pi0pi0;
  extern Double_t br_kl_pippim;
  extern Double_t br_kl_pippimpi0;
  extern Double_t br_kl_3pi0;
  extern Double_t br_kl_piele;
  extern Double_t br_kl_pimu;

  // K-long old values (for corrections; source mdfign.inc)
  extern Double_t br_kl_pi0pi0_old;
  extern Double_t br_kl_pippim_old;
  extern Double_t br_kl_pippimpi0_old;
  extern Double_t br_kl_3pi0_old;
  extern Double_t br_kl_piele_old;
  extern Double_t br_kl_pimu_old;

  // Omega decays
  extern Double_t br_omega_pippimpi0;

  // Omega decays old values (for corrections; source mdfign.inc)
  extern Double_t br_omega_pippimpi0_old;

  // Kaons' properties and CPV
  extern Double_t tau_S_nonCPT;      // ns
  extern Double_t tau_S_CPT;         // ns
  extern Double_t tau_L;             // ns
  extern Double_t delta_mass_nonCPT; // hbar s^-1
  extern Double_t delta_mass_CPT;    // hbar s^-1
  extern Double_t mod_epsilon;
  extern Double_t Re;
  extern Double_t Im_nonCPT;     // deg
  extern Double_t Im_CPT;        // deg
  extern Double_t phi_pm_nonCPT; // deg
  extern Double_t phi_pm_CPT;    // deg
  extern Double_t phi_00_nonCPT; // deg
  extern Double_t phi_00_CPT;    // deg
}

namespace KLOE
{
  // General
  extern const Double_t T0;        // ns
  extern const UInt_t MaxNumtrkv;  //!< Maximum number of tracks in an event
  extern const UInt_t MIN_CLU_ENE; // Minimum cluster energy in MeV

  extern Int_t firstFileMax;
  extern Int_t lastFileMax;
  extern Int_t numOfThreads;

  static constexpr UInt_t channNum = 7; //!< Number of analyzed channels

  extern const std::map<Int_t, TString> channName;    //!< Map of channel names
  extern const std::map<Int_t, TString> otherChannName;   //!< Map of other channel names
  extern const std::map<TString, TString> channTitle; //!< Map of channel titles
  extern const std::map<TString, TString> otherChannTitle; //!< Map of short channel titles
  extern const std::map<TString, Color_t> channColor; //!< Map of channel colors
  extern const std::map<TString, Color_t> otherChannColor; //!< Map of other channel colors
  extern const std::map<TString, TString> controlSampleTitle; //!< Map of control sample titles
  extern const std::map<TString, TString> controlSampleColor; //!< Map of control sample colors

  extern std::map<Int_t, Int_t> channEventCount; //!< Map of event counts per channel

  Int_t TotalCountMC();

  namespace Histograms
  {
    extern const std::vector<TString> varNames; //!< Vector of variable names

    struct HistConfig1D
    {
      Int_t nBins;
      Double_t xMin;
      Double_t xMax;
      TString title;
      TString xLabel;
      TString yLabel;

      HistConfig1D(Int_t bins = 100, Double_t xMin = -10., Double_t xMax = 10., const TString &t = "", const TString &xl = "", const TString &yl = "Counts")
          : nBins(bins), xMin(xMin), xMax(xMax), title(t), xLabel(xl), yLabel(yl) {}
    }; // struct HistConfig1D

    struct HistConfig2D
    {
      Int_t nBinsX, nBinsY;
      Double_t xMin, xMax, yMin, yMax;
      TString title;
      TString xLabel, yLabel, zLabel;

      HistConfig2D(Int_t binsX = 100, Int_t binsY = 100,
                   Double_t minX = -10., Double_t maxX = 10.,
                   Double_t minY = -10., Double_t maxY = 10.,
                   const TString &t = "", const TString &xl = "",
                   const TString &yl = "", const TString &zl = "Counts")
          : nBinsX(binsX), nBinsY(binsY), xMin(minX), xMax(maxX),
            yMin(minY), yMax(maxY), title(t), xLabel(xl), yLabel(yl), zLabel(zl) {}
    };

    // Mapy konfiguracji histogramów
    extern const std::map<TString, HistConfig1D> histConfigs1D;
    extern const std::map<TString, HistConfig2D> histConfigs2D;
    extern const std::map<TString, std::pair<TString, TString>> histConfigs2D_Variables; // Para zmiennych dla 2D

    TString RemoveQuotes(const TString &str);

    // Helper functions
    TH1F *CreateHist1D(const TString &varName, const TString &histName = "");
    TH1F *CreateHist1D(const TString &varName, const TString &channName, const TString &histName = "");
    TH1F *CreateHist1D(const TString &histName, const HistConfig1D &config);

    TH2F *CreateHist2D(const TString &var1, const TString &var2, const TString &histName);
    TH2F *CreateHist2D(const TString &configName, const TString &histName);
    TH2F *CreateHist2D(const TString &histName, const HistConfig2D &config);

    std::map<TString, HistConfig1D> LoadHistogramConfigs1D(const TString &filePath);
    std::map<TString, HistConfig2D> LoadHistogramConfigs2D(const TString &filePath);
  }

  void setGlobalStyle();

  struct BaseKinematics
  {
    BaseKinematics() : ipTriKinFit(3, 0.0),
                       KnetriKinFit(10, 0.0),
                       neuVtxTriKinFit(4, 0.0),
                       gammaMomTriKinFit1(8, 0.0),
                       gammaMomTriKinFit2(8, 0.0),
                       gammaMomTriKinFit3(8, 0.0),
                       gammaMomTriKinFit4(8, 0.0),
                       ipTriangle(3, 0.0),
                       Knerec(10, 0.0),
                       Knereclor(10, 0.0),
                       KnereclorNeutralFit(10, 0.0),
                       neuVtxTriangle(4, 0.0),
                       gammaMomTriangle1(8, 0.0),
                       gammaMomTriangle2(8, 0.0),
                       gammaMomTriangle3(8, 0.0),
                       gammaMomTriangle4(8, 0.0),
                       g4takenTriKinFit(4, 0),
                       trcfinal(4, 0.0),
                       trcfinalPMFit(4, 0.0),
                       CurvSmeared1(0.0),
                       PhivSmeared1(0.0),
                       CotvSmeared1(0.0),
                       CurvSmeared2(0.0),
                       PhivSmeared2(0.0),
                       CotvSmeared2(0.0),
                       KchrecFit(10, 0),
                       KchboostFit(10, 0),
                       ipFit(3, 0),
                       KnerecFit(10, 0),
                       KnereclorFit(10, 0),
                       pi01(6, 0.0),
                       pi02(6, 0.0),
                       pi01Fit(6, 0.0),
                       pi02Fit(6, 0.0),
                       cut(0),
                       trk1MC(4),
                       trk2MC(4),
                       muonAlertPlus(0),
                       muonAlertMinus(0),
                       KchboostKS(10, 0),
                       KchboostKL(10, 0),
                       ipKS(3, 0),
                       ipKL(3, 0),
                       Kchrecnew(10, 0),
                       Kchboostnew(10, 0),
                       KchrecElectron(10, 0),
                       KchboostElectron(10, 0),
                       KchrecMuon(10, 0),
                       KchboostMuon(10, 0),
                       vtakenElectron(3, 0),
                       vtakenMuon(3, 0),
                       KchrecPMFit(10, 0),
                       KchboostPMFit(10, 0),
                       ipPMFit(3, 0),
                       ipNeuFit(3, 0),
                       phiPMMomFit(4, 0),
                       phiNeuMomFit(4, 0),
                       pi01NeuFit(6, 0.0),
                       pi02NeuFit(6, 0.0),
                       KnerecPMFit(10, 0),
                       pi01PMFit(6, 0.0),
                       pi02PMFit(6, 0.0),
                       has_ks_pm(0),
                       has_kl_pm(0)
                       {}

    Double_t
        Kchboost[9] = {0.0},
        KchboostKSOld[9] = {0.0},
        KchboostKLOld[9] = {0.0},
        Kchrec[9] = {0.0},
        KchmcOld[9] = {0.0},
        KnemcOld[9] = {0.0},
        ip[3] = {0.0},
        ipmcOld[3] = {0.0},
        phi_mom[4] = {0.0},
        Dtmc = 0.0,
        Dtrec = 0.0,
        Dtboostlor = 0.0,
        TclOld[50] = {0.0},
        T0step1 = 0.0,
        Chi2 = 0.0,
        minv4gam = 0.0,
        minv4gamTriangle = 0.0,
        minv4gamPMFit = 0.0,
        Qmiss = 0.0,
        Pgamrec[4][4] = {{0.0}},
        omega[9] = {0.0},
        trk[2][4] = {{0.0}},
        pi0[2][6] = {{0.0}},
        CurvOld[200] = {0.0},
        PhivOld[200] = {0.0},
        CotvOld[200] = {0.0},
        xvOld[200] = {0.0},
        yvOld[200] = {0.0},
        zvOld[200] = {0.0},
        Bx = 0.0,
        By = 0.0,
        Bz = 0.0,
        Bsx = 0.0,
        Bsy = 0.0,
        Bsz = 0.0,
        Bpx = 0.0,
        Bpy = 0.0,
        Bpz = 0.0,
        Bpxerr = 0.0,
        Bpyerr = 0.0,
        Bpzerr = 0.0,
        Broots = 0.0,
        BrootsErr = 0.0,
        kaonChTimeCM = 0.0,
        kaonChTimeLAB = 0.0,
        kaonNeTimeLAB = 0.0,
        kaonNeTimeCM = 0.0,
        kaonNeTimeLABMC = 0.0,
        kaonNeTimeCMMC = 0.0,
        kaonChTimeLABMC = 0.0,
        kaonChTimeCMMC = 0.0,
        kaonKSTimeCMMC = 0.0,
        kaonKSTimeLABMC = 0.0,
        kaonKLTimeCMMC = 0.0,
        kaonKLTimeLABMC = 0.0,
        Chi2TriKinFit = 0.0,
        CurvSmeared1 = 0.0,
        PhivSmeared1 = 0.0,
        CotvSmeared1 = 0.0,
        CurvSmeared2 = 0.0,
        PhivSmeared2 = 0.0,
        CotvSmeared2 = 0.0,
        Chi2SignalKinFit = 0.0,
        Chi2OmegaKinFit = 0.0,
        Chi2PMKinFit = 0.0,
        Chi2PMKinFitKS = 0.0,
        Chi2PMKinFitKL = 0.0,
        Chi2NeuKinFit = 0.0,
        Chi2ThreePi0KinFit = 0.0,
        Chi2SemileptonicKinFit = 0.0,
        Curv1 = 0.0,
        Phiv1 = 0.0,
        Cotv1 = 0.0,
        Curv2 = 0.0,
        Phiv2 = 0.0,
        Cotv2 = 0.0,
        bestError = 999999.0,
        bestErrorFourTaken = 999999.0,
        TrcSumTriangle = 0.0;

    Int_t
        nevent = 0,
        ntmc = 0,
        nvtxmc = 0,
        nclu = 0,
        nv = 0,
        ntv = 0,
        mctruth_int = 0,
        mctruth = 0,
        errFlag = 0,
        errFlagKS = 0,
        errFlagKL = 0,
        errFlagClosest = 0,
        nev = 0,
        nrun = 0,
        necls = 0,
        eclfilfo = 0,
        eclfilfoword = 0,
        ntcl = 0,
        bunchnum = 0,
        errorCode = 0,
        doneTriKinFit = 0,
        mcflag = 0,
        cut = 0,
        muonAlertPlus = 0,
        muonAlertMinus = 0,
        semileptonic_flag = 0,
        other_flag = 0,
        isr_flag = 0,
        has_pm = 0,
        has_ks_00 = 0,
        has_kl_00 = 0,
        has_000 = 0,
        has_pm0 = 0,
        has_semileptonic = 0,
        has_ks_pm = 0,
        has_kl_pm = 0;

    std::vector<Double_t>
        Kchrecnew,
        KchrecKS,
        KchrecKL,
        KchrecClosest,
        trknew[2],
        trkKS[2],
        trkKL[2],
        trkClosest[2],
        KchrecKSTwoBody,
        KchrecKLTwoBody,
        trkKSTwoBody[2],
        trkKLTwoBody[2],
        Xcl,
        Ycl,
        Zcl,
        Tcl,
        TclCorr,
        Enecl,
        Curv,
        Phiv,
        Cotv,
        xv,
        yv,
        zv,
        xvmc,
        yvmc,
        zvmc,
        pxmc,
        pymc,
        pzmc,
        KchboostKS,
        KchboostKL,
        ipKS,
        ipKL,
        ipmc,
        Knemc,
        Kchmc,
        trkMC[2],
        trk1MC,
        trk2MC,
        trkKSmc[2],
        trkKLmc[2],
        Kchrecsmeared,
        Kchboostsmeared,
        trksmeared[2],
        Kchboostnew,
        ipnew,
        ipTriKinFit,
        KnetriKinFit,
        neuVtxTriKinFit,
        gammaMomTriKinFit1,
        gammaMomTriKinFit2,
        gammaMomTriKinFit3,
        gammaMomTriKinFit4,
        ipTriangle,
        neuVtxTriangle,
        gammaMomTriangle1,
        gammaMomTriangle2,
        gammaMomTriangle3,
        gammaMomTriangle4,
        gammaMomTriangleTotal1,
        gammaMomTriangleTotal2,
        gammaMomTriangleTotal3,
        gammaMomTriangleTotal4,
        gammaMomPMFit1,
        gammaMomPMFit2,
        gammaMomPMFit3,
        gammaMomPMFit4,
        gammaMomNeutralFit1,
        gammaMomNeutralFit2,
        gammaMomNeutralFit3,
        gammaMomNeutralFit4,
        trcfinal,
        trcfinalPMFit,
        CurvMC,
        PhivMC,
        CotvMC,
        pullsTriKinFit,
        trkFit[2],
        KchrecFit,
        KchboostFit,
        ipFit,
        photonFit[4],
        photonOmegaFit[4],
        photonNeutralFit[4],
        KnerecFit,
        KnereclorFit,
        ParamSignal,
        ErrorsSignal,
        ParamSignalFit,
        ErrorsSignalFit,
        pullsSignalFit,
        ParamOmega,
        ErrorsOmega,
        ParamOmegaFit,
        ErrorsOmegaFit,
        pullsOmegaFit,
        ParamPM,
        ErrorsPM,
        ParamPMFit,
        ErrorsPMFit,
        pullsPMFit,
        ParamPMKL,
        ErrorsPMKL,
        ParamPMFitKL,
        ErrorsPMFitKL,
        pullsPMFitKL,
        ParamPMKS,
        ErrorsPMKS,
        ParamPMFitKS,
        ErrorsPMFitKS,
        pullsPMFitKS,
        ParamNeutral,
        ErrorsNeutral,
        ParamNeutralFit,
        ErrorsNeutralFit,
        pullsNeutralFit,
        pi01,
        pi02,
        pi01Fit,
        pi02Fit,
        pi0OmegaFit[2],
        omegaFit,
        phiOmegaFit,
        trkOmegaFit[2],
        Knerec,
        Knereclor,
        KnerecSix,
        ipOmegaFit,
        pxtv,
        pytv,
        pztv,
        vtxcov[6],
        Assleng,
        KchrecElectron,
        KchboostElectron,
        KchrecMuon,
        KchboostMuon,
        trkElectron[2],
        trkMuon[2],
        trackClusterPathLength,
        trknewCluster[2],
        trknewDT[2],
        trkElectronCluster[2],
        trkMuonCluster[2],
        trkElectronDT[2],
        trkMuonDT[2],
        KnerecTriangle,
        KchrecPMFit,
        KchrecPMFitKS,
        KchboostPMFitKS,
        KchrecPMFitKL,
        KchboostPMFitKL,
        KnerecPMFit,
        KchboostPMFit,
        KnerecNeuFit,
        trkPMFit[2],
        trkPMFitKL[2],
        trkPMFitKS[2],
        photonFit00[4],
        pi01NeuFit,
        pi02NeuFit,
        pi01PMFit,
        pi02PMFit,
        ipPMFit,
        ipPMFitKL,
        ipPMFitKS,
        ipNeuFit,
        phiPMMomFit,
        phiPMMomFitKL,
        phiPMMomFitKS,
        phiNeuMomFit,
        KnereclorNeutralFit,
        
        cluster[5],
        bhabha_mom_err,
        bhabha_mom,
        bhabha_vtx;

    std::vector<Int_t>
        vtaken,
        vtakenKS,
        vtakenKL,
        vtakenClosest,
        eclstream,
        Asscl,
        iv,
        pidmc,
        vtxmc,
        mother,
        goodClusIndex,
        errors,
        cuts,
        g4takenTriKinFit,
        g4takenTriangle,
        g6takenSix,
        g6takenSixFourTaken,
        goodClustersTriKinFit,
        goodClustersTriangle,
        goodClustersSix,
        goodClustersSixFourTaken,
        ncll,
        Asstr,
        vtakenElectron,
        vtakenMuon,
        trackWithCluster,
        clusterWithTrack,
        chargedVtxList,
        neutralCluList;

    void resize()
    {
      clear();
      // Resize all std::vectors
      Kchrecnew.resize(10, 0.0);
      Kchboostnew.resize(10, 0.0);
      Kchboostsmeared.resize(10, 0.0);
      Kchrecsmeared.resize(10, 0.0);
      ipnew.resize(3, 0.0);
      KchrecKS.resize(10, 0.0);
      KchrecKL.resize(10, 0.0);
      KchrecClosest.resize(10, 0.0);
      KchrecKSTwoBody.resize(10, 0.0);
      KchrecKLTwoBody.resize(10, 0.0);
      Knerec.resize(10, 0.0);
      KnerecSix.resize(10, 0.0);
      Knereclor.resize(10, 0.0);
      KnerecTriangle.resize(10, 0.0);
      g4takenTriKinFit.resize(4, 0);
      g6takenSix.resize(6, 0);
      g4takenTriangle.resize(4, 0);
      goodClustersTriKinFit.resize(4, 0);
      goodClustersTriangle.resize(4, 0);
      goodClustersSix.resize(6, 0);
      pi01.resize(6, 0.0);
      pi02.resize(6, 0.0);
      pi01Fit.resize(6, 0.0);
      pi02Fit.resize(6, 0.0);
      ipTriKinFit.resize(3, 0.0);
      ipOmegaFit.resize(3, 0.0);
      KnetriKinFit.resize(10, 0.0);
      neuVtxTriKinFit.resize(4, 0.0);
      gammaMomTriKinFit1.resize(8, 0.0);
      gammaMomTriKinFit2.resize(8, 0.0);
      gammaMomTriKinFit3.resize(8, 0.0);
      gammaMomTriKinFit4.resize(8, 0.0);
      ipTriangle.resize(3, 0.0);
      neuVtxTriangle.resize(4, 0.0);
      gammaMomTriangle1.resize(8, 0.0);
      gammaMomTriangle2.resize(8, 0.0);
      gammaMomTriangle3.resize(8, 0.0);
      gammaMomTriangle4.resize(8, 0.0);
      gammaMomPMFit1.resize(8, 0.0);
      gammaMomPMFit2.resize(8, 0.0);
      gammaMomPMFit3.resize(8, 0.0);
      gammaMomPMFit4.resize(8, 0.0);
      gammaMomNeutralFit1.resize(8, 0.0);
      gammaMomNeutralFit2.resize(8, 0.0);
      gammaMomNeutralFit3.resize(8, 0.0);
      gammaMomNeutralFit4.resize(8, 0.0);
      trcfinal.resize(4, 0.0);
      trcfinalPMFit.resize(4, 0.0);
      pullsTriKinFit.resize(0, 0.0);
      trkFit[0].resize(4, 0.0);
      trkFit[1].resize(4, 0.0);
      KchrecFit.resize(10, 0);
      KchboostFit.resize(10, 0);
      ipFit.resize(3, 0);
      photonFit[0].resize(8, 0.0);
      photonFit[1].resize(8, 0.0);
      photonFit[2].resize(8, 0.0);
      photonFit[3].resize(8, 0.0);
      photonOmegaFit[0].resize(8, 0.0);
      photonOmegaFit[1].resize(8, 0.0);
      photonOmegaFit[2].resize(8, 0.0);
      photonOmegaFit[3].resize(8, 0.0);
      KnerecFit.resize(10, 0.0);
      KnereclorFit.resize(10, 0.0);
      ParamSignal.resize(5, 0.0);
      ErrorsSignal.resize(5, 0.0);
      ParamSignalFit.resize(5, 0.0);
      ErrorsSignalFit.resize(5, 0.0);
      pullsSignalFit.resize(0, 0.0);
      ParamOmega.resize(5, 0.0);
      ErrorsOmega.resize(5, 0.0);
      ParamOmegaFit.resize(5, 0.0);
      ErrorsOmegaFit.resize(5, 0.0);
      pullsOmegaFit.resize(0, 0.0);
      pi0OmegaFit[0].resize(6, 0.0);
      pi0OmegaFit[1].resize(6, 0.0);
      omegaFit.resize(9, 0.0);
      phiOmegaFit.resize(4, 0.0);
      trkOmegaFit[0].resize(4, 0.0);
      trkOmegaFit[1].resize(4, 0.0);
      // Resize trk vectors
      trknew[0].resize(4, 0.0);
      trknew[1].resize(4, 0.0);
      trkKS[0].resize(4, 0.0);
      trkKS[1].resize(4, 0.0);
      trkKL[0].resize(4, 0.0);
      trkKL[1].resize(4, 0.0);
      trkClosest[0].resize(4, 0.0);
      trkClosest[1].resize(4, 0.0);
      trkKSTwoBody[0].resize(4, 0.0);
      trkKSTwoBody[1].resize(4, 0.0);
      trkKLTwoBody[0].resize(4, 0.0);
      trkKLTwoBody[1].resize(4, 0.0);
      trkMC[0].resize(4, 0.0);
      trkMC[1].resize(4, 0.0);
      trkKSmc[0].resize(4, 0.0);
      trkKSmc[1].resize(4, 0.0);
      trkKLmc[0].resize(4, 0.0);
      trkKLmc[1].resize(4, 0.0);
      trksmeared[0].resize(4, 0.0);
      trksmeared[1].resize(4, 0.0);
      CurvMC.resize(200, 0.0);
      PhivMC.resize(200, 0.0);
      CotvMC.resize(200, 0.0);
      vtaken.resize(3, 0);
      vtakenKS.resize(3, 0);
      vtakenKL.resize(3, 0);
      vtakenClosest.resize(3, 0);
      trk1MC.resize(4, 0.0);
      trk2MC.resize(4, 0.0);
      trkElectron[0].resize(4, 0.0);
      trkElectron[1].resize(4, 0.0);
      trkMuon[0].resize(4, 0.0);
      trkMuon[1].resize(4, 0.0);
      KchrecElectron.resize(10, 0.0);
      KchboostElectron.resize(10, 0.0);
      KchrecMuon.resize(10, 0.0);
      KchboostMuon.resize(10, 0.0);
      vtakenElectron.resize(3, 0);
      vtakenMuon.resize(3, 0);
      trknewCluster[0].resize(5, -999.0);
      trknewCluster[1].resize(5, -999.0);
      trknewDT[0].resize(3, -999.0);
      trknewDT[1].resize(3, -999.0);
      trkElectronCluster[0].resize(5, -999.0);
      trkElectronCluster[1].resize(5, -999.0);
      trkElectronDT[0].resize(3, -999.0);
      trkElectronDT[1].resize(3, -999.0);
      trkMuonCluster[0].resize(5, -999.0);
      trkMuonCluster[1].resize(5, -999.0);
      trkMuonDT[0].resize(3, -999.0);
      trkMuonDT[1].resize(3, -999.0);
      trkPMFit[0].resize(4, 0.0);
      trkPMFit[1].resize(4, 0.0);
      trkPMFitKL[0].resize(4, 0.0);
      trkPMFitKL[1].resize(4, 0.0);
      trkPMFitKS[0].resize(4, 0.0);
      trkPMFitKS[1].resize(4, 0.0);
      KchrecPMFit.resize(10, 0.0);
      KchrecPMFitKL.resize(10, 0.0);
      KchboostPMFitKL.resize(10, 0.0);
      KchrecPMFitKS.resize(10, 0.0);
      KchboostPMFitKS.resize(10, 0.0);
      KchboostPMFit.resize(10, 0.0);
      KnerecNeuFit.resize(10, 0.0);
      ipPMFit.resize(3, 0.0);
      ipPMFitKL.resize(3, 0.0);
      ipPMFitKS.resize(3, 0.0);
      ipNeuFit.resize(3, 0.0);
      phiPMMomFit.resize(4, 0.0);
      phiPMMomFitKL.resize(4, 0.0);
      phiPMMomFitKS.resize(4, 0.0);
      phiNeuMomFit.resize(4, 0.0);
      pi01NeuFit.resize(6, 0.0);
      pi02NeuFit.resize(6, 0.0);
      KnerecPMFit.resize(10, 0.0);
      pi01PMFit.resize(6, 0.0);
      pi02PMFit.resize(6, 0.0);
      KnereclorNeutralFit.resize(10, 0.0);

      Kchmc.resize(10, 0.0);
      Knemc.resize(10, 0.0);
      ipmc.resize(3, 0.0);
      
    };

    /**
     * @brief Clear all data members of BaseKinematics (scalars to zero, vectors cleared/resized).
     */
    void clear()
    {
      // Clear all std::vectors
      Kchrecnew.clear();
      KchrecKS.clear();
      KchrecKL.clear();
      KchrecClosest.clear();
      KchrecKLTwoBody.clear();
      KchrecKSTwoBody.clear();
      Knerec.clear();
      KnerecSix.clear();
      Knereclor.clear();
      g4takenTriKinFit.clear();
      g6takenSix.clear();
      g4takenTriangle.clear();
      goodClustersTriKinFit.clear();
      goodClustersTriangle.clear();
      goodClustersSix.clear();
      pi01.clear();
      pi02.clear();
      pi01Fit.clear();
      pi02Fit.clear();
      ipTriKinFit.clear();
      KnetriKinFit.clear();
      neuVtxTriKinFit.clear();
      gammaMomTriKinFit1.clear();
      gammaMomTriKinFit2.clear();
      gammaMomTriKinFit3.clear();
      gammaMomTriKinFit4.clear();
      ipTriangle.clear();
      neuVtxTriangle.clear();
      gammaMomTriangle1.clear();
      gammaMomTriangle2.clear();
      gammaMomTriangle3.clear();
      gammaMomTriangle4.clear();
      gammaMomPMFit1.clear();
      gammaMomPMFit2.clear();
      gammaMomPMFit3.clear();
      gammaMomPMFit4.clear();
      gammaMomNeutralFit1.clear();
      gammaMomNeutralFit2.clear();
      gammaMomNeutralFit3.clear();
      gammaMomNeutralFit4.clear();
      trcfinal.clear();
      trcfinalPMFit.clear();
      pullsTriKinFit.clear();
      trkFit[0].clear();
      trkFit[1].clear();
      KchrecFit.clear();
      KchboostFit.clear();
      KnerecTriangle.clear();
      ipFit.clear();
      ipOmegaFit.clear();
      photonFit[0].clear();
      photonFit[1].clear();
      photonFit[2].clear();
      photonFit[3].clear();
      photonOmegaFit[0].clear();
      photonOmegaFit[1].clear();
      photonOmegaFit[2].clear();
      photonOmegaFit[3].clear();
      KnerecFit.clear();
      KnereclorFit.clear();
      ParamSignal.clear();
      ErrorsSignal.clear();
      ParamSignalFit.clear();
      ErrorsSignalFit.clear();
      pullsSignalFit.clear();
      ParamOmega.clear();
      ErrorsOmega.clear();
      ParamOmegaFit.clear();
      ErrorsOmegaFit.clear();
      pullsOmegaFit.clear();
      pi0OmegaFit[0].clear();
      pi0OmegaFit[1].clear();
      omegaFit.clear();
      phiOmegaFit.clear();
      trkOmegaFit[0].clear();
      trkOmegaFit[1].clear();
      // Clear trk vectors
      trknew[0].clear();
      trknew[1].clear();
      trkKS[0].clear();
      trkKS[1].clear();
      trkKL[0].clear();
      trkKL[1].clear();
      trkKSmc[0].clear();
      trkKSmc[1].clear();
      trkKLmc[0].clear();
      trkKLmc[1].clear();
      trkClosest[0].clear();
      trkClosest[1].clear();
      trkKLTwoBody[0].clear();
      trkKLTwoBody[1].clear();
      vtaken.clear();
      vtakenKS.clear();
      vtakenKL.clear();
      vtakenClosest.clear();
      trk1MC.clear();
      trk2MC.clear();
      muonAlertMinus = 0;
      muonAlertPlus = 0;
      Asstr.clear();
      Assleng.clear();
      KchrecElectron.clear();
      KchboostElectron.clear();
      KchrecMuon.clear();
      KchboostMuon.clear();
      vtakenElectron.clear();
      vtakenMuon.clear();
      trkElectron[0].clear();
      trkElectron[1].clear();
      trkMuon[0].clear();
      trkMuon[1].clear();
      trackWithCluster.clear();
      clusterWithTrack.clear();
      trackClusterPathLength.clear();
      trknewCluster[0].clear();
      trknewCluster[1].clear();
      trknewDT[0].clear();
      trknewDT[1].clear();
      trkElectronCluster[0].clear();
      trkElectronCluster[1].clear();
      trkElectronDT[0].clear();
      trkElectronDT[1].clear();
      trkMuonCluster[0].clear();
      trkMuonCluster[1].clear();
      trkMuonDT[0].clear();
      trkMuonDT[1].clear();
      trkPMFit[0].clear();
      trkPMFit[1].clear();
      KchrecPMFit.clear();
      KchboostPMFit.clear();
      ipPMFit.clear();
      phiPMMomFit.clear();
      phiNeuMomFit.clear();
      pi01NeuFit.clear();
      pi02NeuFit.clear();
      ipNeuFit.clear();
      KnerecNeuFit.clear();
      KnerecPMFit.clear();
      pi01PMFit.clear();
      pi02PMFit.clear();
      pullsNeutralFit.clear();
      ParamNeutral.clear();
      ErrorsNeutral.clear();
      ParamNeutralFit.clear();
      ErrorsNeutralFit.clear();
      KnereclorNeutralFit.clear();
      pullsPMFitKL.clear();
      pullsPMFitKS.clear();

      photonNeutralFit[0].clear();
      photonNeutralFit[1].clear();
      photonNeutralFit[2].clear();
      photonNeutralFit[3].clear();

      Kchmc.clear();
      Knemc.clear();
      ipmc.clear();

      CurvMC.clear();
      PhivMC.clear();
      CotvMC.clear();

      chargedVtxList.clear();
      neutralCluList.clear();

      cluster[0].clear();
      cluster[1].clear();
      cluster[2].clear();
      cluster[3].clear();
      cluster[4].clear();

      bhabha_mom.clear();
      bhabha_mom_err.clear();
      bhabha_vtx.clear();

      g6takenSixFourTaken.clear();
      goodClustersSixFourTaken.clear();
      bestErrorFourTaken = 999999.0;

      minv4gam = 0.0;
      minv4gamTriangle = 0.0;
      minv4gamPMFit = 0.0;
      Qmiss = 0.0;
      kaonChTimeCM = 0.0;
      kaonChTimeLAB = 0.0;
      kaonNeTimeLAB = 0.0;
      kaonNeTimeCM = 0.0;
      TrcSumTriangle = 999.0;
      bestError = 999999.;
      other_flag = 0;
      isr_flag = 0;
      mctruth_int = 0;
      mctruth = 0;
      mcflag = 0;
      has_ks_pm = 0;
      has_kl_pm = 0;
      has_pm0 = 0;

      Chi2SignalKinFit = 999999.;
      Chi2OmegaKinFit = 999999.;
      Chi2TriKinFit = 999999.;
      Chi2PMKinFit = 999999.;
      Chi2PMKinFitKS = 999999.;
      Chi2PMKinFitKL = 999999.;
      Chi2NeuKinFit = 999999.;
      Chi2ThreePi0KinFit = 999999.;
      Chi2SemileptonicKinFit = 999999.;
    }
  };
}

namespace Utils
{
  extern nlohmann::json constants;  //!< JSON object containing analysis constants
  extern nlohmann::json properties; //!< JSON object containing analysis properties

  void InitializeVariables(ErrorHandling::ErrorLogs &logger);
  TString elapsedTimeHMS(double totalSeconds);

  void JsonFieldLookupString(nlohmann::json &jsonObj, const std::string fieldPath, std::string &value, ErrorHandling::ErrorLogs &logger);
  void JsonFieldLookupBool(nlohmann::json &jsonObj, const std::string fieldPath, bool &value, ErrorHandling::ErrorLogs &logger);
  void JsonFieldLookupDouble(nlohmann::json &jsonObj, const std::string fieldPath, double &value, ErrorHandling::ErrorLogs &logger);
  void JsonFieldLookupInt(nlohmann::json &jsonObj, const std::string fieldPath, int &value, ErrorHandling::ErrorLogs &logger);
  void JsonFieldLookupLong(nlohmann::json &jsonObj, const std::string fieldPath, long &value, ErrorHandling::ErrorLogs &logger);
  int CountFiles(TChain *chain, bool isMC);
}
