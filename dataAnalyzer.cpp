#include <cmath>

#include "RootTrackAnalyzer.hpp"

int main() {
  std::string prefix = "alignment-bkg-dc-filtered-low-chi2";

  RootTrackAnalyzer::Config analyzerCfg;
  analyzerCfg.clusterTreeName = "data";
  analyzerCfg.inClusterDir =
      "/home/romanurmanov/work/E320/E320Prototype/"
      "E320Prototype_dataInRootFormat/local_alignment_data/processed/sig";
  analyzerCfg.trackTreeName = "fitted-tracks";
  analyzerCfg.inTrackDir =
      "/home/romanurmanov/work/E320/E320Prototype/E320Prototype_analysis/"
      "data/alignment/local_2026_data/production_alignment/"
      "sig/filtered";

  RootTrackAnalyzer analyzer(analyzerCfg);

  RootTrackAnalyzer::Stats::Options statsOpt{};
  statsOpt.chipIds = {8, 10, 12, 14, 16, 18};
  statsOpt.chipIdsMap = {{8, 10}, {6, 12}, {4, 14}, {2, 16}, {0, 18}};

  // Constraint surface (IP measurement)
  statsOpt.hasConstraintSurface = true;
  statsOpt.constraintSurfaceId = 8;

  double chipHalfX = 14.97088;
  double chipHalfY = 6.88128;

  // X count
  statsOpt.xCountBins = 20;
  statsOpt.xCountMin = 0;
  statsOpt.xCountMax = 20;

  // Mag conf hist parameters
  statsOpt.dipoleStrengthBins = 100;
  statsOpt.dipoleStrengthMin = -0.4;
  statsOpt.dipoleStrengthMax = 0.0;

  statsOpt.xCorrectorStrengthBins = 100;
  statsOpt.xCorrectorStrengthMin = -0.1;
  statsOpt.xCorrectorStrengthMax = 0.1;

  // Track multiplicity hist parameters
  statsOpt.nTracksBins = 110;
  statsOpt.nTracksMin = 0;
  statsOpt.nTracksMax = 110;

  // Cluster multiplicity hist parameters
  statsOpt.nClustersBins = 210;
  statsOpt.nClustersMin = 0;
  statsOpt.nClustersMax = 210;

  // Cluster size hist parameters
  statsOpt.clusterSizeBins = 4;
  statsOpt.clusterSizeMin = 0;
  statsOpt.clusterSizeMax = 4;

  // Cluster-shape-specific plots chips
  statsOpt.clusterShapeChipIds = {14};

  // Chi2 hists parameters
  statsOpt.chi2Bins = 400;
  statsOpt.chi2Min = 0;
  statsOpt.chi2Max = 4000;

  // Local track hits hists parameters
  statsOpt.trackHitsLocalBinsX = 1024;
  statsOpt.trackHitsLocalBinsY = 512;
  statsOpt.trackHitsLocalMinX = -chipHalfX;
  statsOpt.trackHitsLocalMaxX = chipHalfX;
  statsOpt.trackHitsLocalMinY = -chipHalfY;
  statsOpt.trackHitsLocalMaxY = chipHalfY;

  // Local constraint surface track hits hists parameters
  statsOpt.constraintTrackHitsLocalBinsX = 1024;
  statsOpt.constraintTrackHitsLocalBinsY = 512;
  statsOpt.constraintTrackHitsLocalMinX = -0.45;
  statsOpt.constraintTrackHitsLocalMaxX = -0.3;
  statsOpt.constraintTrackHitsLocalMinY = 2.3;
  statsOpt.constraintTrackHitsLocalMaxY = 2.5;

  statsOpt.trackHitsLocalPhiBins = 100;
  statsOpt.trackHitsLocalPhiMin = -M_PI / 2;
  statsOpt.trackHitsLocalPhiMax = M_PI / 2;

  // Track hits error hists parameters
  statsOpt.trackHitsErrorBinsX = 1024;
  statsOpt.trackHitsErrorBinsY = 512;
  statsOpt.trackHitsErrorMinX = 3e-3;
  statsOpt.trackHitsErrorMaxX = 6e-3;
  statsOpt.trackHitsErrorMinY = 3e-3;
  statsOpt.trackHitsErrorMaxY = 6e-3;

  // Track hits leave-one-out variance hists parameters
  statsOpt.trackHitsLooErrorBinsX = 1024;
  statsOpt.trackHitsLooErrorBinsY = 512;
  statsOpt.trackHitsLooErrorMinX = 0.003;
  statsOpt.trackHitsLooErrorMaxX = 0.007;
  statsOpt.trackHitsLooErrorMinY = 0.003;
  statsOpt.trackHitsLooErrorMaxY = 0.007;

  // Resiudals hists parameters
  statsOpt.residualsXBins = 300;
  statsOpt.residualsXMin = -0.1;
  statsOpt.residualsXMax = 0.1;

  statsOpt.residualsYBins = 300;
  statsOpt.residualsYMin = -0.1;
  statsOpt.residualsYMax = 0.1;

  // Leave-one-out resiudals hists parameters
  statsOpt.looResidualsXBins = 300;
  statsOpt.looResidualsXMin = -0.03;
  statsOpt.looResidualsXMax = 0.03;

  statsOpt.looResidualsYBins = 300;
  statsOpt.looResidualsYMin = -0.03;
  statsOpt.looResidualsYMax = 0.03;

  // Pulls hists parameters
  statsOpt.pullsXBins = 100;
  statsOpt.pullsXMin = -5;
  statsOpt.pullsXMax = 5;

  statsOpt.pullsYBins = 100;
  statsOpt.pullsYMin = -5;
  statsOpt.pullsYMax = 5;

  // Reference surfaces hists parameters, the primary reference surface is
  // the tracking reference surface (geometry id extra 2)
  statsOpt.primaryReferenceSurfaceId = 2;
  RootTrackAnalyzer::Stats::Options::ReferenceSurfaceOptions primaryRefOpt{};

  // Momentum hists parameters
  primaryRefOpt.momentumXBins = 300;
  primaryRefOpt.momentumXMin = 0;
  primaryRefOpt.momentumXMax = 10;

  primaryRefOpt.momentumYBins = 100;
  primaryRefOpt.momentumYMin = 0.03;
  primaryRefOpt.momentumYMax = 0.07;

  primaryRefOpt.momentumZBins = 300;
  primaryRefOpt.momentumZMin = -0.05;
  primaryRefOpt.momentumZMax = 0.05;

  // Momentum direction hists parameters
  primaryRefOpt.momentumDirXBins = 300;
  primaryRefOpt.momentumDirXMin = 0.9;
  primaryRefOpt.momentumDirXMax = 1;

  primaryRefOpt.momentumDirYBins = 1000;
  primaryRefOpt.momentumDirYMin = 0.02;
  primaryRefOpt.momentumDirYMax = 0.045;

  primaryRefOpt.momentumDirZBins = 300;
  primaryRefOpt.momentumDirZMin = -0.1;
  primaryRefOpt.momentumDirZMax = 0.1;

  primaryRefOpt.momentumPhiBins = 300;
  primaryRefOpt.momentumPhiMin = 0.02;
  primaryRefOpt.momentumPhiMax = 0.05;

  primaryRefOpt.momentumThetaBins = 300;
  primaryRefOpt.momentumThetaMin = 1.55;
  primaryRefOpt.momentumThetaMax = 1.59;

  // Vertex hists parameters
  primaryRefOpt.vertexZBins = 300;
  primaryRefOpt.vertexZMin = -100;
  primaryRefOpt.vertexZMax = 100;

  primaryRefOpt.vertexYBins = 300;
  primaryRefOpt.vertexYMin = -100;
  primaryRefOpt.vertexYMax = 100;

  statsOpt.referenceSurfaces = {{2, primaryRefOpt}};

  RootTrackAnalyzer::Options analyzerOpt;
  analyzerOpt.prefix = prefix;
  analyzerOpt.statsOpt = statsOpt;

  analyzerOpt.nBXs = 54500;  // Sig

  // Plot blocks
  analyzerOpt.plotLeaveOneOut = true;
  analyzerOpt.plotUncertainty = true;
  analyzerOpt.plotCorrelations = true;

  // --------------------------------------------------
  // No cuts
  analyzerOpt.minOcc = 0;
  analyzerOpt.maxOcc = 1e9;
  analyzerOpt.requireEpicsParity = false;
  analyzerOpt.epicsParity = 0;
  analyzerOpt.minXCount = 0;
  analyzerOpt.maxXCount = 20;
  analyzerOpt.minChi2Predicted = 0;
  analyzerOpt.maxChi2Predicted = 1e9;
  analyzerOpt.minChi2Filtered = 0;
  analyzerOpt.maxChi2Filtered = 1e9;
  analyzerOpt.minChi2Smoothed = 0;
  analyzerOpt.maxChi2Smoothed = 1e9;
  analyzerOpt.referenceSurfaceCuts = {{2, {-1e9, 1e9, -1e9, 1e9, 0.0, 10.0}}};

  // // --------------------------------------------------
  // // High chi2 filtered
  // analyzerOpt.minOcc = 0;
  // analyzerOpt.maxOcc = 1e9;
  // analyzerOpt.requireEpicsParity = false;
  // analyzerOpt.epicsParity = 0;
  // analyzerOpt.minXCount = 5;
  // analyzerOpt.maxXCount = 5;
  // analyzerOpt.minChi2Predicted = 0;
  // analyzerOpt.maxChi2Predicted = 1e9;
  // analyzerOpt.minChi2Filtered = 0;
  // analyzerOpt.maxChi2Filtered = 1e9;
  // analyzerOpt.minChi2Smoothed = 1750;
  // analyzerOpt.maxChi2Smoothed = 3400;
  // analyzerOpt.referenceSurfaceCuts = {{2, {-30, 0, -30, 0, 0.0, 10.0}}};
  // analyzerOpt.residualCutType = RootTrackAnalyzer::Options::smoothed;
  // analyzerOpt.residualCuts = {{16, {0.0, 0.06, -0.075, -0.005}}};

  // // High chi2 aligned
  // analyzerOpt.minOcc = 0;
  // analyzerOpt.maxOcc = 1e3;
  // analyzerOpt.requireEpicsParity = false;
  // analyzerOpt.epicsParity = 0;
  // analyzerOpt.minXCount = 10;
  // analyzerOpt.maxXCount = 10;
  // analyzerOpt.minChi2Predicted = 0;
  // analyzerOpt.maxChi2Predicted = 1e9;
  // analyzerOpt.minChi2Filtered = 0;
  // analyzerOpt.maxChi2Filtered = 1e9;
  // analyzerOpt.minChi2Smoothed = 0;
  // analyzerOpt.maxChi2Smoothed = 30;
  // analyzerOpt.referenceSurfaceCuts = {{2, {-20, 0, -20, 0, 0, 10}}};

  // // --------------------------------------------------
  // // Low chi2 filtered
  // analyzerOpt.minOcc = 0;
  // analyzerOpt.maxOcc = 1e9;
  // analyzerOpt.requireEpicsParity = false;
  // analyzerOpt.epicsParity = 0;
  // analyzerOpt.minXCount = 5;
  // analyzerOpt.maxXCount = 5;
  // analyzerOpt.minChi2Predicted = 0;
  // analyzerOpt.maxChi2Predicted = 1e9;
  // analyzerOpt.minChi2Filtered = 0;
  // analyzerOpt.maxChi2Filtered = 1e9;
  // analyzerOpt.minChi2Smoothed = 750;
  // analyzerOpt.maxChi2Smoothed = 2000;
  // analyzerOpt.referenceSurfaceCuts = {{2, {-10, 10, -10, 10, 1.0, 10.0}}};
  // analyzerOpt.residualCutType = RootTrackAnalyzer::Options::smoothed;
  // analyzerOpt.residualCuts = {{16, {0.0, 0.06, -0.075, -0.005}}};

  // // --------------------------------------------------
  // // Low chi2 aligned
  // analyzerOpt.minOcc = 0;
  // analyzerOpt.maxOcc = 1e9;
  // analyzerOpt.requireEpicsParity = false;
  // analyzerOpt.epicsParity = 0;
  // analyzerOpt.minXCount = 10;
  // analyzerOpt.maxXCount = 10;
  // analyzerOpt.minChi2Predicted = 0;
  // analyzerOpt.maxChi2Predicted = 1e9;
  // analyzerOpt.minChi2Filtered = 0;
  // analyzerOpt.maxChi2Filtered = 1e9;
  // analyzerOpt.minChi2Smoothed = 0;
  // analyzerOpt.maxChi2Smoothed = 1e9;
  // analyzerOpt.referenceSurfaceCuts = {{2, {-1e9, 1e9, -1e9, 1e9,
  // 0.0, 10.0}}};

  analyzer.process(analyzerOpt);

  return 0;
}
