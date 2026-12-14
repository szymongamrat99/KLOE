#ifndef GENERATED_VARIABLES_H
#define GENERATED_VARIABLES_H

#include <TMath.h>
#include <ErrorLogs.h>
#include <cylinder_intersection.h>
#include <map>
#include <string>
#include <vector>

struct RegenerationTruth
{
  // Origins: 0 = unavailable, 1 = produced by phi, 2 = regenerated from KL.
  Int_t status = 0;
  Int_t chargedOrigin = 0;
  Int_t neutralOrigin = 0;
  std::vector<Double_t> parentKL;
  // Four consecutive [px, py, pz, E] vectors from the neutral KS.
  std::vector<Double_t> photons;
  Double_t parentLab = 0., parentProper = 0.;
  Double_t regeneratedLab = 0., regeneratedProper = 0.;
  Double_t chargedLab = 0., chargedProper = 0.;
  Double_t neutralLab = 0., neutralProper = 0.;

  void AddTo(std::map<std::string, Int_t> &ints,
             std::map<std::string, Double_t> &floats,
             std::map<std::string, std::vector<Double_t>> &arrays,
             bool saveTimes) const;
};

class GeneratedVariables
{
private:
  ErrorHandling::ErrorCodes regenerationVariables(
      Int_t ntmc, Int_t nvtxmc, const Int_t *pidmc, const Int_t *vtxmc,
      const Int_t *mother, const Int_t *kine, const Int_t *kinmom,
      const Double_t *xvmc, const Double_t *yvmc, const Double_t *zvmc,
      const Double_t *pxmc, const Double_t *pymc, const Double_t *pzmc,
      std::vector<Double_t> &ipmc, std::vector<Double_t> &Knemc,
      std::vector<Double_t> &Kchmc, std::vector<std::vector<Double_t>> &trkMC,
      std::vector<Double_t> &CurvMC, std::vector<Double_t> &PhivMC,
      std::vector<Double_t> &CotvMC, Int_t &muonAlertPlus, Int_t &muonAlertMinus,
      RegenerationTruth &result);
  void IPGenerated(Int_t nvtxmc, const Int_t *mother, std::vector<Double_t> &ipmc, const Double_t *xvmc, const Double_t *yvmc, const Double_t *zvmc);
  void KSLGenerated(Int_t nvtxmc, const Int_t *mother, Double_t Kl[9], const Double_t *xvmc, const Double_t *yvmc, const Double_t *zvmc, Double_t Ks[9], Int_t ntmc, const Int_t *pidmc, const Double_t *pxmc, const Double_t *pymc, const Double_t *pzmc);
  void twoTracksFinder(Int_t ntmc, const Int_t *mother, const Int_t *vtxmc, const Int_t *pidmc, std::vector<Double_t> &Knemc, Double_t Kl[9], std::vector<Double_t> &Kchmc, Double_t Ks[9], std::vector<std::vector<Double_t>> &trkMC, const Double_t *pxmc, const Double_t *pymc, const Double_t *pzmc, Int_t mctruth, std::vector<Double_t> &CurvMC, std::vector<Double_t> &PhivMC, std::vector<Double_t> &CotvMC, Int_t &muonAlertPlus, Int_t &muonAlertMinus);
  void GeneratedClusterFinder(Int_t nclu, Int_t ind_gam[4], const Int_t max_count, std::vector<Double_t> &clus_diff, std::vector<std::vector<Double_t>> &cluster_rec, std::vector<std::vector<Double_t>> &pgammaMC, Int_t mc_ind[4], std::vector<bool> &clus_time, Int_t min_ind[4], Double_t &clus_diff_min, std::vector<Int_t> &good_clus_ind);
  void ClusterVariableFinder(Int_t ntmc, const Int_t *mother, const Int_t *vtxmc, const Int_t *pidmc, std::vector<std::vector<Double_t>> &pgammaMC, Int_t &count, const Double_t *pxmc, const Double_t *pymc, const Double_t *pzmc, Double_t neu_vtx[3], std::vector<Double_t> &Knemc, std::vector<Double_t> &region, KLOE::CylinderIntersection &CylIndObj, std::vector<Double_t> &cluster, std::vector<Double_t> &ipmc);

  struct MCNode
  {
    Int_t particleID; // PID of this particle instance
    Int_t motherID;    // PID (species) of its parent
    Int_t vertexID;    // production vertex of this particle
    Int_t parentKine;  // kine number of the specific parent instance
  };
  std::unordered_map<Int_t /*kine*/, MCNode> nodes;

  bool IsPrimaryFromPhi(Int_t kineId) const;
  bool IsFromKs(Int_t kineId) const;
  bool IsFromKl(Int_t kineId) const;

public:
  /**
   * @brief Classifies the MC channel and sets mctruth_int accordingly.
   * @param ntmc Number of MC particles
   * @param nvtxmc Number of MC vertices (not used in logic, but kept for compatibility)
   * @param pidmcOld Array of MC particle IDs (size >= ntmc)
   * @param vtxmcOld Array of MC vertex indices (size >= ntmc)
   * @param motherOld Array of MC motherOld IDs (size >= ntmc)
   * @param mcflag MC flag (1 = MC, 0 = data)
   * @param mctruth MC truth code (input from MC, used in logic)
   * @param[out] mctruth_int Output: classified channel code
   */
  void classifyChannel(
      ErrorHandling::ErrorLogs &logger,
      Int_t ntmc,
      Int_t nvtxmc,
      const Int_t *pidmcOld,
      const Int_t *vtxmcOld,
      const Int_t *motherOld,
      const Int_t *kine,
      const Int_t *kinmom,
      UInt_t mcflag,
      Int_t &mctruth,
      Int_t &semileptonic_flag,
      Int_t &other_flag,
      Int_t &isr_flag,
      Int_t &has_pm,
      Int_t &has_ks_00,
      Int_t &has_kl_00,
      Int_t &has_000,
      Int_t &has_semileptonic,
      Int_t &has_ks_pm,
      Int_t &has_kl_pm,
      Int_t &has_pm0);

  /**
   * @brief Find clusters not associated with any track.
   * @param nclu Number of clusters (Fortran: 1-based, C++: 1..nclu)
   * @param ntcl Number of tracks
   * @param asscl Array of associations (size ntcl), asscl[j] = cluster index (Fortran: 1-based)
   * @param NCLMIN Minimal number of clusters required
   * @param logger Error logger (ErrorHandling::ErrorLogs)
   * @param neuclulist Output: vector of cluster indices (1-based) not associated with any track
   * @return true if error (less than NCLMIN clusters found), false otherwise
   */
  static ErrorHandling::ErrorCodes FindNeutralCluster(
      Int_t nclu,
      Int_t ntcl,
      const Int_t *asscl,
      const Float_t *enecl,
      Int_t nPhotons,
      Double_t minEnergy,
      ErrorHandling::ErrorLogs &logger,
      std::vector<Int_t> &neuclulist);

  ErrorHandling::ErrorCodes genVars(
      Int_t ntmc,
      Int_t nvtxmc,
      Int_t nclu,
      const Int_t *pidmc,
      const Int_t *vtxmc,
      const Int_t *mother,
      const Double_t *xvmc,
      const Double_t *yvmc,
      const Double_t *zvmc,
      const Double_t *pxmc,
      const Double_t *pymc,
      const Double_t *pzmc,
      Int_t mcflag,
      Int_t mctruth,
      std::vector<Double_t> &ipmc,
      std::vector<Double_t> &Knemc,
      std::vector<Double_t> &Kchmc,
      std::vector<std::vector<Double_t>> &trkMC,
      const Int_t numberOfClusters,
      std::vector<std::vector<Double_t>> &pgammaMC,
      std::vector<Double_t> &CurvMC,
      std::vector<Double_t> &PhivMC,
      std::vector<Double_t> &CotvMC,
      std::vector<Int_t> &good_clus_ind,
      std::vector<std::vector<Double_t>> cluster_rec,
      Int_t &muonAlertPlus,
      Int_t &muonAlertMinus,
      const Int_t *kine,
      const Int_t *kinmom,
      RegenerationTruth &regeneration);

  void MCvsReconstructedClustersComparator(const std::vector<Int_t> neuclulist, const std::vector<Int_t> gtaken, const std::vector<Int_t> Pnum1, const Int_t ntmc, const std::vector<Int_t> mother, const std::vector<Int_t> vtxmc, const std::vector<Int_t> pidmc, const std::vector<Int_t> kine, const std::vector<Int_t> kinmom, std::vector<Int_t> &goodCluster);
};

#endif // GENERATED_VARIABLES_H
