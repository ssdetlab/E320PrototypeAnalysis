#pragma once

#include <cstddef>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "TCanvas.h"
#include "TChain.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH1.h"
#include "TH2.h"
#include "TLorentzVector.h"
#include "TMatrixD.h"
#include "TTree.h"
#include "TVector3.h"
#include "TVectorD.h"

class SimRootTrackAnalyzer {
 public:
  /// @brief diagnostic plots struct
  class Stats {
   public:
    struct Options {
      /// Chip ids
      std::set<std::size_t> chipIds;

      /// Flag to treat one of the chip ids as the constraint surface,
      /// which has no clusters and its own local track hits ranges
      bool hasConstraintSurface = false;
      /// Constraint surface id
      std::size_t constraintSurfaceId = 0;

      /// Captured track size
      std::size_t capturedTrackSizeBins;
      double capturedTrackSizeMin;
      double capturedTrackSizeMax;

      /// X count
      std::size_t xCountBins;
      double xCountMin;
      double xCountMax;

      /// Mag conf hist parameters
      std::size_t dipoleStrengthBins;
      double dipoleStrengthMin;
      double dipoleStrengthMax;

      std::size_t xCorrectorStrengthBins;
      double xCorrectorStrengthMin;
      double xCorrectorStrengthMax;

      /// Track multiplicity hist parameters
      std::size_t nTracksBins;
      double nTracksMin;
      double nTracksMax;

      /// Cluster multiplicity hist parameters
      std::size_t nClustersBins;
      double nClustersMin;
      double nClustersMax;

      /// Cluster size hist parameters
      std::size_t clusterSizeBins;
      double clusterSizeMin;
      double clusterSizeMax;

      std::size_t clusterDXBins;
      double clusterDXMin;
      double clusterDXMax;

      std::size_t clusteDYrBins;
      double clusterDYSizeMin;
      double clusterDYSizeMax;

      /// Chi2 hists parameters
      std::size_t chi2Bins;
      double chi2Min;
      double chi2Max;

      /// Local track hits hists parameters
      std::size_t trackHitsLocalBinsX;
      std::size_t trackHitsLocalBinsY;
      double trackHitsLocalMinX;
      double trackHitsLocalMaxX;
      double trackHitsLocalMinY;
      double trackHitsLocalMaxY;

      /// Local constraint surface track hits hists parameters
      std::size_t constraintTrackHitsLocalBinsX;
      std::size_t constraintTrackHitsLocalBinsY;
      double constraintTrackHitsLocalMinX;
      double constraintTrackHitsLocalMaxX;
      double constraintTrackHitsLocalMinY;
      double constraintTrackHitsLocalMaxY;

      /// Local track hits azimuth hists parameters
      std::size_t trackHitsLocalPhiBins;
      double trackHitsLocalPhiMin;
      double trackHitsLocalPhiMax;

      /// Track hits errors parameters
      std::size_t trackHitsErrorBinsX;
      std::size_t trackHitsErrorBinsY;
      double trackHitsErrorMinX;
      double trackHitsErrorMaxX;
      double trackHitsErrorMinY;
      double trackHitsErrorMaxY;

      // Track hits leave-one-out variance hists parameters
      std::size_t trackHitsLooErrorBinsX;
      std::size_t trackHitsLooErrorBinsY;
      double trackHitsLooErrorMinX;
      double trackHitsLooErrorMaxX;
      double trackHitsLooErrorMinY;
      double trackHitsLooErrorMaxY;

      /// Resiudals hists parameters
      std::size_t residualsXBins;
      double residualsXMin;
      double residualsXMax;

      std::size_t residualsYBins;
      double residualsYMin;
      double residualsYMax;

      /// Leave-one-out resiudals hists parameters
      std::size_t looResidualsXBins;
      double looResidualsXMin;
      double looResidualsXMax;

      std::size_t looResidualsYBins;
      double looResidualsYMin;
      double looResidualsYMax;

      /// Pulls hists parameters
      std::size_t pullsXBins;
      double pullsXMin;
      double pullsXMax;

      std::size_t pullsYBins;
      double pullsYMin;
      double pullsYMax;

      /// Reference surface hists parameters,
      /// in the Acts global frame (x along the beam line)
      struct ReferenceSurfaceOptions {
        /// Momentum hists parameters
        std::size_t momentumXBins;
        double momentumXMin;
        double momentumXMax;

        std::size_t momentumYBins;
        double momentumYMin;
        double momentumYMax;

        std::size_t momentumZBins;
        double momentumZMin;
        double momentumZMax;

        /// Momentum direction hists parameters
        std::size_t momentumDirXBins;
        double momentumDirXMin;
        double momentumDirXMax;

        std::size_t momentumDirYBins;
        double momentumDirYMin;
        double momentumDirYMax;

        std::size_t momentumDirZBins;
        double momentumDirZMin;
        double momentumDirZMax;

        std::size_t momentumPhiBins;
        double momentumPhiMin;
        double momentumPhiMax;

        std::size_t momentumThetaBins;
        double momentumThetaMin;
        double momentumThetaMax;

        /// Vertex hists parameters
        std::size_t vertexZBins;
        double vertexZMin;
        double vertexZMax;

        std::size_t vertexYBins;
        double vertexYMin;
        double vertexYMax;
      };

      /// Reference surfaces plots, per reference surface geometry id (extra)
      std::map<std::size_t, ReferenceSurfaceOptions> referenceSurfaces;

      /// Primary reference surface geometry id (extra), its track
      /// parameters are used in the plots against the track parameters
      std::size_t primaryReferenceSurfaceId;

      /// Local track hits binning of a surface
      struct TrackHitsLocalBinning {
        std::size_t binsX;
        std::size_t binsY;
        double minX;
        double maxX;
        double minY;
        double maxY;
      };

      /// @brief check whether the id is the constraint surface
      bool isConstraintSurface(std::size_t id) const;

      /// @brief local track hits binning of the chip or constraint surface
      TrackHitsLocalBinning trackHitsLocalBinning(std::size_t id) const;
    };

    /// @brief core plots block
    struct Core {
      void init(const std::string& prefix, const Options& opt);

      void normalize(std::size_t nBXs, const Options& opt);

      void print(TCanvas& c, const std::string& cOptionFirst,
                 const std::string& cOption, const Options& opt);

      /// Cut flow
      TH1D cutFlowHist;

      /// Captured track size
      TH1D capturedTrackSizeHist;

      /// X count
      TH1D xCountHist;

      /// Mag conf hist
      TH2D magnetConfHist;

      /// Number of tracks/BX vs number of clusters/BX
      std::map<std::size_t, TH1D> nClustersHist;
      TH1D nTracksHist;
      TH2D nTracksNClustersHist;

      /// Chi2
      TH1D chi2PredictedHist;
      TH1D chi2FilteredHist;
      TH1D chi2SmoothedHist;

      /// Chi2 functions
      TH2D chi2SmoothedXCountHist;
      TH2D chi2SmoothedCapturedTrackSizeHist;

      /// Local track hits
      std::map<std::size_t, TH2D> trackHitsLocalHists;

      /// Residuals
      TH1D predictedResidualsXCumulativeHist;
      TH1D filteredResidualsXCumulativeHist;
      TH1D smoothedResidualsXCumulativeHist;

      TH1D predictedResidualsYCumulativeHist;
      TH1D filteredResidualsYCumulativeHist;
      TH1D smoothedResidualsYCumulativeHist;

      std::map<std::size_t, TH2D> filteredResidualsXYHists;
      std::map<std::size_t, TH2D> smoothedResidualsXYHists;

      std::map<std::size_t, TH1D> predictedResidualsXHists;
      std::map<std::size_t, TH1D> filteredResidualsXHists;
      std::map<std::size_t, TH1D> smoothedResidualsXHists;

      std::map<std::size_t, TH1D> predictedResidualsYHists;
      std::map<std::size_t, TH1D> filteredResidualsYHists;
      std::map<std::size_t, TH1D> smoothedResidualsYHists;

      /// Pulls
      TH1D predictedPullsXCumulativeHist;
      TH1D filteredPullsXCumulativeHist;
      TH1D smoothedPullsXCumulativeHist;

      TH1D predictedPullsYCumulativeHist;
      TH1D filteredPullsYCumulativeHist;
      TH1D smoothedPullsYCumulativeHist;

      std::map<std::size_t, TH1D> predictedPullsXHists;
      std::map<std::size_t, TH1D> filteredPullsXHists;
      std::map<std::size_t, TH1D> smoothedPullsXHists;

      std::map<std::size_t, TH1D> predictedPullsYHists;
      std::map<std::size_t, TH1D> filteredPullsYHists;
      std::map<std::size_t, TH1D> smoothedPullsYHists;

      /// @brief reference surface plots
      struct ReferenceSurface {
        /// Momentum
        TH1D originMomentumEstPxHist;
        TH1D originMomentumEstPyHist;
        TH1D originMomentumEstPzHist;

        /// Momentum direction
        TH1D originMomentumEstDxHist;
        TH1D originMomentumEstDyHist;
        TH1D originMomentumEstDzHist;

        TH1D originMomentumEstPhiHist;
        TH1D originMomentumEstThetaHist;

        /// Vertex
        TH2D vertexEstZYHist;
        TH1D vertexEstZHist;
        TH1D vertexEstYHist;
      };

      /// Reference surfaces plots, per reference surface geometry id
      std::map<std::size_t, ReferenceSurface> referenceSurfaceHists;

      /// Track residuals vs track hit parameters
      std::map<std::size_t, TH2D> smoothedResidualsXTrackHitsLocalXHists;
      std::map<std::size_t, TH2D> smoothedResidualsXTrackHitsLocalYHists;
      std::map<std::size_t, TH2D> smoothedResidualsXTrackHitsLocalPhiHists;
      std::map<std::size_t, TH2D> smoothedResidualsYTrackHitsLocalXHists;
      std::map<std::size_t, TH2D> smoothedResidualsYTrackHitsLocalYHists;
      std::map<std::size_t, TH2D> smoothedResidualsYTrackHitsLocalPhiHists;

      /// Track residuals vs track parameters
      std::map<std::size_t, TH2D> smoothedResidualsXVertexEstZHists;
      std::map<std::size_t, TH2D> smoothedResidualsXVertexEstYHists;
      std::map<std::size_t, TH2D> smoothedResidualsYVertexEstZHists;
      std::map<std::size_t, TH2D> smoothedResidualsYVertexEstYHists;

      std::map<std::size_t, TH2D> smoothedResidualsXOriginMomentumEstPyHists;
      std::map<std::size_t, TH2D> smoothedResidualsYOriginMomentumEstPyHists;

      /// Track pulls vs track hit parameters
      std::map<std::size_t, TH2D> smoothedPullsXTrackHitsLocalXHists;
      std::map<std::size_t, TH2D> smoothedPullsXTrackHitsLocalYHists;
      std::map<std::size_t, TH2D> smoothedPullsYTrackHitsLocalXHists;
      std::map<std::size_t, TH2D> smoothedPullsYTrackHitsLocalYHists;
    };

    /// @brief leave-one-out plots block
    struct LeaveOneOut {
      void init(const std::string& prefix, const Options& opt);

      void normalize(std::size_t nBXs, const Options& opt);

      void print(TCanvas& c, const std::string& cOption, const Options& opt);

      /// Residuals
      std::map<std::size_t, TH2D> leaveOneOutResidualsXYHists;
      std::map<std::size_t, TH1D> leaveOneOutResidualsXHists;
      std::map<std::size_t, TH1D> leaveOneOutResidualsYHists;

      /// Pulls
      std::map<std::size_t, TH1D> leaveOneOutPullsXHists;
      std::map<std::size_t, TH1D> leaveOneOutPullsYHists;
    };

    /// @brief uncertainty analysis plots block
    struct Uncertainty {
      /// @brief running mean and variance (Welford)
      struct RunningMoments {
        std::size_t n = 0;
        double mean = 0;
        double m2 = 0;

        void add(double x);

        /// Population variance
        double variance() const;
      };

      /// @brief track hit quantities kept for the
      /// leave-one-out hit error estimation
      struct HitRecord {
        std::size_t geoId = 0;
        double hitLocalX = 0;
        double hitVarX = 0;
        double hitVarY = 0;
        double looStateVarX = 0;
        double looStateVarY = 0;
        double looResX = 0;
        double looResY = 0;
      };

      void init(const std::string& prefix, const Options& opt);

      /// Fill the leave-one-out hit error histograms
      /// from the cached track hits
      void finalize();

      void normalize(std::size_t nBXs, const Options& opt);

      void print(TCanvas& c, const std::string& cOption, const Options& opt);

      /// Track hits errors
      std::map<std::size_t, TH1D> trackHitsErrorXHists;
      std::map<std::size_t, TH1D> trackHitsErrorYHists;
      std::map<std::size_t, TH2D> trackHitsErrorXYHists;

      std::map<std::size_t, TH1D> leaveOneOutTrackHitsErrorXHists;
      std::map<std::size_t, TH1D> leaveOneOutTrackHitsErrorYHists;
      std::map<std::size_t, TH2D> leaveOneOutTrackHitsErrorXYHists;

      std::map<std::size_t, TH2D> looTrackHitsErrorModelTrackHitsErrorXHists;
      std::map<std::size_t, TH2D> looTrackHitsErrorModelTrackHitsErrorYHists;

      std::map<std::size_t, TH2D> looTrackHitsErrorXTrackHitsLocalXHists;

      /// Track residuals vs track hit errors
      std::map<std::size_t, TH2D> smoothedResidualsXTrackHitsErrorXHists;
      std::map<std::size_t, TH2D> smoothedResidualsYTrackHitsErrorYHists;

      /// Leave-one-out residuals moments per chip
      std::map<std::size_t, RunningMoments> looResMomentsX;
      std::map<std::size_t, RunningMoments> looResMomentsY;

      /// Cached track hits
      std::vector<HitRecord> hitRecords;
    };

    /// @brief global correlations plots block
    struct Correlations {
      void init(const std::string& prefix, const Options& opt);

      void normalize(std::size_t nBXs);

      void print(TCanvas& c, const std::string& cOption, const Options& opt,
                 TH1D& dummy);

      /// Local track hits correlations
      std::map<std::size_t, TH2D> trackHitsLocalXXHists;
      std::map<std::size_t, TH2D> trackHitsLocalYYHists;

      /// Smoothed residuals correlations
      std::map<std::size_t, TH2D> smoothedResidualsXXHists;
      std::map<std::size_t, TH2D> smoothedResidualsYYHists;
    };

    Stats() = default;

    Options opt;

    void init(const std::string& pfix, const Options& opt);

    void normalize(std::size_t nBXs);

    void reset();

    void print();

    std::string prefix = "";
    std::set<std::size_t> chipIds;

    /// Enabled plot blocks
    bool leaveOneOutEnabled = false;
    bool uncertaintyEnabled = false;
    bool correlationsEnabled = false;

    /// Counters and cut flow
    std::size_t nTotal = 0;
    std::size_t nPassedOccupancy = 0;
    std::size_t nPassedCapturedTracksSize = 0;
    std::size_t nPassedXCount = 0;
    std::size_t nPassedChi2Predicted = 0;
    std::size_t nPassedChi2Filtered = 0;
    std::size_t nPassedChi2Smoothed = 0;
    std::size_t nPassedVertexZ = 0;
    std::size_t nPassedVertexY = 0;
    std::size_t nPassedMomentumZ = 0;
    std::size_t nPassedResiduals = 0;

    /// Plot blocks
    Core core;
    LeaveOneOut leaveOneOut;
    Uncertainty uncertainty;
    Correlations correlations;
  };

  /// @brief nested configuration struct
  struct Config {
    /// Input track tree name
    std::string trackTreeName;
    /// Path to input track files directory
    std::string inTrackDir;
    /// Input cluster tree name
    std::string clusterTreeName;
    /// Path to input cluster files directory
    std::string inClusterDir;
  };

  /// @brief options struct
  struct Options {
    /// Prefix
    std::string prefix;
    /// Stats options
    Stats::Options statsOpt;
    /// Number of BXs
    std::size_t nBXs;
    /// True captured tracks size range
    std::size_t minCapturedTrackSize;
    std::size_t maxCapturedTrackSize;
    /// Cluster occupancy range
    std::size_t minOcc;
    std::size_t maxOcc;
    /// Per-chip cluster occupancy range, required on every chip
    std::size_t minChipOcc = 0;
    std::size_t maxChipOcc = std::numeric_limits<std::size_t>::max();
    /// Range of HT cell intersections counts
    std::size_t minXCount;
    std::size_t maxXCount;
    /// Chi2 predicted cut
    double minChi2Predicted = 0;
    double maxChi2Predicted = std::numeric_limits<double>::max();
    /// Chi2 filtered cut
    double minChi2Filtered = 0;
    double maxChi2Filtered = std::numeric_limits<double>::max();
    /// Chi2 smoothed cut
    double minChi2Smoothed = 0;
    double maxChi2Smoothed = std::numeric_limits<double>::max();
    /// Reference surface cut window per reference surface geometry id
    /// (extra), surfaces without a window are not cut on, tracks that
    /// missed a surface with a window fail the cut
    struct ReferenceSurfaceWindow {
      /// Vertex Z cut
      double minVertexZ = -std::numeric_limits<double>::max();
      double maxVertexZ = std::numeric_limits<double>::max();
      /// Vertex Y cut
      double minVertexY = -std::numeric_limits<double>::max();
      double maxVertexY = std::numeric_limits<double>::max();
      /// Momentum X cut
      double minMomentumX = -std::numeric_limits<double>::max();
      double maxMomentumX = std::numeric_limits<double>::max();
    };
    std::map<std::size_t, ReferenceSurfaceWindow> referenceSurfaceCuts;
    /// Residuals of the residual window cut
    enum ResidualType : int {
      predicted = 0,
      filtered = 1,
      smoothed = 2,
      leaveOneOut = 3
    };
    ResidualType residualCutType = smoothed;
    /// Residual window cut per chip, chips without
    /// a window are not cut on
    struct ResidualWindow {
      double minX;
      double maxX;
      double minY;
      double maxY;
    };
    std::map<std::size_t, ResidualWindow> residualCuts;
    /// Plot the leave-one-out block
    bool plotLeaveOneOut = false;
    /// Plot the uncertainty analysis block
    bool plotUncertainty = false;
    /// Plot the global correlations block
    bool plotCorrelations = false;
    /// Likelihood scan step of the selection probability errors
    double probErrorStepSize = 1e-5;
  };

  SimRootTrackAnalyzer(const SimRootTrackAnalyzer&) = delete;
  SimRootTrackAnalyzer(const SimRootTrackAnalyzer&&) = delete;

  /// @brief constructor
  explicit SimRootTrackAnalyzer(const Config& config);

  /// @brief write out data to the file
  void process(const Options& opt);

  /// Readonly access to the config
  const Config& config() const { return m_cfg; }

 private:
  /// Configuration
  Config m_cfg;

  /// Input track file
  TFile* m_trackFile = nullptr;

  /// Input track tree
  TTree* m_trackTree = nullptr;

  /// Track chain owner
  TChain* m_trackChainOwner = nullptr;

  /// Input cluster file
  TFile* m_clusterFile = nullptr;

  /// Input cluster tree
  TTree* m_clusterTree = nullptr;

  /// Cluster chain owner
  TChain* m_clusterChainOwner = nullptr;

  /// @brief collect the event IDs present in the track tree
  std::unordered_set<std::size_t> collectTrackEventIds();

  /// @brief enable only the track tree branches
  /// needed by the cuts and the enabled plot blocks
  void enableTrackBranches(const Options& opt);

  /// @brief fill the core plots with the current track
  void fillCore(
      Stats& stats,
      const std::unordered_map<std::size_t, std::size_t>& clustersPerChip);

  /// @brief fill the leave-one-out plots with the current track
  void fillLeaveOneOut(Stats& stats);

  /// @brief check the residual window cut on the current track
  bool passResidualCuts(const Options& opt) const;

  /// @brief reference surface quantities of the reference surface cuts
  enum class ReferenceSurfaceCut { vertexZ, vertexY, momentumX };

  /// @brief check the reference surface window cut on the current track
  bool passReferenceSurfaceCuts(const Options& opt,
                                ReferenceSurfaceCut cut) const;

  /// @brief index of the reference surface in the current track,
  /// the number of track reference surfaces if the track does not have it
  std::size_t referenceSurfaceIndex(std::size_t id) const;

  /// @brief fill the uncertainty plots with the current track
  void fillUncertainty(Stats& stats);

  /// @brief fill the global correlations plots with the current track
  void fillCorrelations(Stats& stats);

 protected:
  ///--------------------------------------
  /// Cluster tree branches

  /// Event ID
  std::size_t m_clusterEventId = 0;

  /// Surface geometry ID
  std::size_t m_geoId = 0;

  ///--------------------------------------
  /// Track tree branches

  /// Quadrupole triplet focuing energy
  double m_quadTripletFocusingEnergy = 0;

  /// Quadrupole triplet object z
  double m_quadTripletObjectZ = 0;

  /// Quadrupole triplet image z
  double m_quadTripletImageZ = 0;

  /// Quadrupole triplet M12 transport matrix element
  double m_quadTripletM12 = 0;

  /// Quadrupole triplet M34 transport matrix element
  double m_quadTripletM34 = 0;

  /// Magnet configuration as seen by track
  double m_quad1Grad = 0;
  double m_quad2Grad = 0;
  double m_quad3Grad = 0;
  double m_xCorrectorStrength = 0;
  double m_dipoleStrength = 0;

  /// True track hits in the surface frame
  std::vector<TVector2>* m_trueTrackHitsLocal = nullptr;

  /// True track hits in the global frame
  std::vector<TVector3>* m_trueTrackHitsGlobal = nullptr;

  /// True track momentum on the surface in the track frame
  std::vector<TLorentzVector>* m_onSurfaceMomentumTruth = nullptr;

  /// Signal/background flag of the track's clusters
  std::vector<int>* m_isSignal = nullptr;

  /// Measurement hits in the surface frame
  std::vector<TVector2>* m_trackHitsLocal = nullptr;

  /// Measurement hits in the global frame
  std::vector<TVector3>* m_trackHitsGlobal = nullptr;

  /// Direction measurements in the track frame
  std::vector<TVector3>* m_onSurfaceTrackDirection = nullptr;

  /// Covariances of the track hits
  std::vector<TMatrixD>* m_trackHitCovs = nullptr;

  /// Covariances of the track agnles
  std::vector<TMatrixD>* m_trackAngleCovs = nullptr;

  /// Geometry ids of the track hits
  std::vector<std::size_t>* m_geometryIds = nullptr;

  /// KF predicted track hits in the surface frame
  std::vector<TVector2>* m_predictedTrackHitsLocal = nullptr;
  std::vector<TVector2>* m_filteredTrackHitsLocal = nullptr;
  std::vector<TVector2>* m_smoothedTrackHitsLocal = nullptr;

  std::vector<TVector2>* m_leaveOneOutTrackHitsLocal = nullptr;

  /// KF predicted track hits in the global frame
  std::vector<TVector3>* m_predictedTrackHitsGlobal = nullptr;
  std::vector<TVector3>* m_filteredTrackHitsGlobal = nullptr;
  std::vector<TVector3>* m_smoothedTrackHitsGlobal = nullptr;

  std::vector<TVector3>* m_leaveOneOutTrackHitsGlobal = nullptr;

  /// KF predicted on surface momenta in the track frame
  std::vector<TLorentzVector>* m_predictedOnSurfaceMomentum = nullptr;
  std::vector<TLorentzVector>* m_filteredOnSurfaceMomentum = nullptr;
  std::vector<TLorentzVector>* m_smoothedOnSurfaceMomentum = nullptr;

  /// KF residuals with respect to the true hits
  std::vector<TVector2>* m_truePredictedHitResiduals = nullptr;
  std::vector<TVector2>* m_trueFilteredHitResiduals = nullptr;
  std::vector<TVector2>* m_trueSmoothedHitResiduals = nullptr;

  std::vector<TVector2>* m_truePredictedAngleResiduals = nullptr;
  std::vector<TVector2>* m_trueFilteredAngleResiduals = nullptr;
  std::vector<TVector2>* m_trueSmoothedAngleResiduals = nullptr;

  std::vector<TVector2>* m_trueLeaveOneOutHitResiduals = nullptr;

  /// KF residuals with respect to the measurements
  std::vector<TVector2>* m_predictedHitResiduals = nullptr;
  std::vector<TVector2>* m_filteredHitResiduals = nullptr;
  std::vector<TVector2>* m_smoothedHitResiduals = nullptr;

  std::vector<TVector2>* m_predictedAngleResiduals = nullptr;
  std::vector<TVector2>* m_filteredAngleResiduals = nullptr;
  std::vector<TVector2>* m_smoothedAngleResiduals = nullptr;

  std::vector<TVector2>* m_leaveOneOutHitResiduals = nullptr;

  /// KF pulls with respect to the true hits
  std::vector<TVector2>* m_truePredictedHitPulls = nullptr;
  std::vector<TVector2>* m_trueFilteredHitPulls = nullptr;
  std::vector<TVector2>* m_trueSmoothedHitPulls = nullptr;

  std::vector<TVector2>* m_truePredictedAnglePulls = nullptr;
  std::vector<TVector2>* m_trueFilteredAnglePulls = nullptr;
  std::vector<TVector2>* m_trueSmoothedAnglePulls = nullptr;

  std::vector<TVector2>* m_trueLeaveOneOutHitPulls = nullptr;

  /// KF pulls with respect to the measurements
  std::vector<TVector2>* m_predictedHitPulls = nullptr;
  std::vector<TVector2>* m_filteredHitPulls = nullptr;
  std::vector<TVector2>* m_smoothedHitPulls = nullptr;

  std::vector<TVector2>* m_predictedAnglePulls = nullptr;
  std::vector<TVector2>* m_filteredAnglePulls = nullptr;
  std::vector<TVector2>* m_smoothedAnglePulls = nullptr;

  std::vector<TVector2>* m_leaveOneOutHitPulls = nullptr;

  /// KF states covariances
  std::vector<TMatrixD>* m_predictedTrackStateCovs = nullptr;
  std::vector<TMatrixD>* m_filteredTrackStateCovs = nullptr;
  std::vector<TMatrixD>* m_smoothedTrackStateCovs = nullptr;
  std::vector<TMatrixD>* m_leaveOneOutTrackStateCovs = nullptr;

  /// Guessed bound track parameters
  TVectorD* m_boundTrackParametersGuess = nullptr;
  TMatrixD* m_boundTrackCovGuess = nullptr;

  /// Geometry ids (extra) of the track reference surfaces
  std::vector<std::size_t>* m_referenceSurfaceGeometryIds = nullptr;

  /// Whether the track reached the reference surfaces
  std::vector<bool>* m_referenceSurfaceReached = nullptr;

  /// KF predicted bound track parameters at the reference surfaces
  std::vector<TVectorD>* m_boundTrackParametersEst = nullptr;
  std::vector<TMatrixD>* m_boundTrackCovEst = nullptr;

  /// True bound track parameters
  TVectorD* m_boundTrackParametersTruth = nullptr;
  TMatrixD* m_boundTrackCovTruth = nullptr;

  /// Initial guess of the momentum at the IP
  TLorentzVector* m_originMomentumGuess = nullptr;

  /// Initial guess of the vertex at the IP
  TVector3* m_vertexGuess = nullptr;

  /// KF predicted momentum at the reference surfaces
  std::vector<TLorentzVector>* m_originMomentumEst = nullptr;

  /// KF predicted vertex at the reference surfaces
  std::vector<TVector3>* m_vertexEst = nullptr;

  /// True momentum at the IP
  TLorentzVector* m_originMomentumTruth = nullptr;

  /// True vertex at the IP
  TVector3* m_vertexTruth = nullptr;

  /// Chi2 of the track
  /// with respect ot the
  /// measurement
  double m_chi2Predicted = 0;
  double m_chi2Filtered = 0;
  double m_chi2Smoothed = 0;

  /// Number of degrees of freedom
  /// of the track
  std::size_t m_ndf = 0;

  /// Track IDs of track states' sim clusters
  std::vector<std::size_t>* m_stateTrackId = nullptr;
  std::vector<std::size_t>* m_stateParentTrackId = nullptr;
  std::vector<std::size_t>* m_stateRunId = nullptr;

  /// Track IDs of the track selected
  /// as the majority among the clusters' track IDs
  std::size_t m_trackId = 0;
  std::size_t m_parentTrackId = 0;
  std::size_t m_runId = 0;

  /// Event ID
  std::size_t m_eventId = 0;

  /// True number of clusters in the track
  std::size_t m_trueTrackSize = 0;

  /// Number of captured clusters in the track
  std::size_t m_capturedTrackSize = 0;

  /// PDG ID
  int m_pdgId = 0;

  /// Charge
  int m_charge = 0;

  /// HT cell intersections count
  std::size_t m_xCount = 0;
};
