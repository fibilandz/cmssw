#ifndef TauParT_Producers_TauParTv3Encoder_h
#define TauParT_Producers_TauParTv3Encoder_h

// TauParTv3 inputs from raw per-tau records. The raw records hold the TauMLTools (prod2018_v2) tuple branches with
// the same types and fill values; the encoder is a port of LZ4_TauParTv3Processor (b-hive,
// utils/coffea_processors/taupartv3_processor.py), in double precision, cast to float by the caller.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace taupartv3 {

  constexpr float kDefaultFloat = std::numeric_limits<float>::lowest();
  constexpr int kDefaultInt = std::numeric_limits<int>::lowest();

  // Field lists, X(type, tuple branch name). Python validation (test/validate_encoder.py) parses these lists.
#define TAUPARTV3_TAU_FIELDS(X)                   \
  X(float, tau_pt)                                \
  X(float, tau_eta)                               \
  X(float, tau_phi)                               \
  X(float, tau_mass)                              \
  X(int, tau_charge)                              \
  X(int, tau_decayMode)                           \
  X(float, tau_chargedIsoPtSum)                   \
  X(float, tau_chargedIsoPtSumdR03)               \
  X(float, tau_footprintCorrection)               \
  X(float, tau_neutralIsoPtSum)                   \
  X(float, tau_neutralIsoPtSumWeight)             \
  X(float, tau_neutralIsoPtSumWeightdR03)         \
  X(float, tau_neutralIsoPtSumdR03)               \
  X(float, tau_photonPtSumOutsideSignalCone)      \
  X(float, tau_puCorrPtSum)                       \
  X(float, tau_dxy)                               \
  X(float, tau_dxy_error)                         \
  X(float, tau_ip3d)                              \
  X(float, tau_ip3d_error)                        \
  X(float, tau_dz)                                \
  X(float, tau_dz_error)                          \
  X(int, tau_hasSecondaryVertex)                  \
  X(float, tau_flightLength_x)                    \
  X(float, tau_flightLength_y)                    \
  X(float, tau_flightLength_z)                    \
  X(float, tau_flightLength_sig)                  \
  X(float, tau_pt_weighted_deta_strip)            \
  X(float, tau_pt_weighted_dphi_strip)            \
  X(float, tau_pt_weighted_dr_signal)             \
  X(float, tau_pt_weighted_dr_iso)                \
  X(float, tau_leadingTrackNormChi2)              \
  X(float, tau_e_ratio)                           \
  X(float, tau_gj_angle_diff)                     \
  X(int, tau_n_photons)                           \
  X(float, tau_emFraction)                        \
  X(int, tau_inside_ecal_crack)                   \
  X(float, tau_leadChargedCand_etaAtEcalEntrance) \
  X(int, jet_index)                               \
  X(float, jet_pt)                                \
  X(float, jet_eta)                               \
  X(float, jet_phi)                               \
  X(float, jet_mass)                              \
  X(int, jet_nConstituents)                       \
  X(int, jet_chargedMultiplicity)                 \
  X(int, jet_neutralMultiplicity)                 \
  X(float, jet_neutralHadronEnergyFraction)       \
  X(float, jet_neutralEmEnergyFraction)           \
  X(float, rho)                                   \
  X(float, pv_x)                                  \
  X(float, pv_y)                                  \
  X(float, pv_z)

  // pfCand_*
#define TAUPARTV3_CAND_FIELDS(X) \
  X(float, pt)                   \
  X(float, eta)                  \
  X(float, phi)                  \
  X(float, mass)                 \
  X(int, charge)                 \
  X(int, particleType)           \
  X(int, tauSignal)              \
  X(int, tauIso)                 \
  X(int, tauLeadChargedHadrCand) \
  X(int, jetDaughter)            \
  X(int, pvAssociationQuality)   \
  X(int, fromPV)                 \
  X(float, puppiWeight)          \
  X(float, puppiWeightNoLep)     \
  X(int, lostInnerHits)          \
  X(int, nHits)                  \
  X(int, nPixelHits)             \
  X(int, nPixelLayers)           \
  X(int, nStripLayers)           \
  X(int, hasTrackDetails)        \
  X(float, dxy)                  \
  X(float, dxy_error)            \
  X(float, dz)                   \
  X(float, dz_error)             \
  X(float, track_chi2)           \
  X(float, track_ndof)           \
  X(float, hcalFraction)         \
  X(float, rawCaloFraction)      \
  X(float, rawHcalFraction)      \
  X(float, vertex_x)             \
  X(float, vertex_y)             \
  X(float, vertex_z)

  // ele_*
#define TAUPARTV3_ELE_FIELDS(X)              \
  X(float, pt)                               \
  X(float, eta)                              \
  X(float, phi)                              \
  X(float, mass)                             \
  X(float, cc_ele_energy)                    \
  X(float, cc_gamma_energy)                  \
  X(int, cc_n_gamma)                         \
  X(float, trackMomentumAtVtx)               \
  X(float, trackMomentumAtCalo)              \
  X(float, trackMomentumOut)                 \
  X(float, trackMomentumAtEleClus)           \
  X(float, trackMomentumAtVtxWithConstraint) \
  X(float, ecalEnergy)                       \
  X(float, ecalEnergy_error)                 \
  X(float, eSuperClusterOverP)               \
  X(float, eSeedClusterOverP)                \
  X(float, eSeedClusterOverPout)             \
  X(float, eEleClusterOverPout)              \
  X(float, deltaEtaSuperClusterTrackAtVtx)   \
  X(float, deltaEtaSeedClusterTrackAtCalo)   \
  X(float, deltaEtaEleClusterTrackAtCalo)    \
  X(float, deltaEtaSeedClusterTrackAtVtx)    \
  X(float, deltaPhiEleClusterTrackAtCalo)    \
  X(float, deltaPhiSuperClusterTrackAtVtx)   \
  X(float, deltaPhiSeedClusterTrackAtCalo)   \
  X(int, mvaInput_earlyBrem)                 \
  X(int, mvaInput_lateBrem)                  \
  X(float, mvaInput_sigmaEtaEta)             \
  X(float, mvaInput_hadEnergy)               \
  X(float, mvaInput_deltaEta)                \
  X(float, gsfTrack_normalizedChi2)          \
  X(int, gsfTrack_numberOfValidHits)         \
  X(float, gsfTrack_pt)                      \
  X(float, gsfTrack_pt_error)                \
  X(float, closestCtfTrack_normalizedChi2)   \
  X(int, closestCtfTrack_numberOfValidHits)  \
  X(float, full5x5_sigmaIetaIeta)            \
  X(float, full5x5_r9)                       \
  X(float, full5x5_hcalDepth1OverEcal)       \
  X(float, dxy)                              \
  X(float, dxy_error)                        \
  X(float, ip3d)

  // muon_*
#define TAUPARTV3_MUON_FIELDS(X) \
  X(float, pt)                   \
  X(float, eta)                  \
  X(float, phi)                  \
  X(float, mass)                 \
  X(float, dxy)                  \
  X(float, dxy_error)            \
  X(float, normalizedChi2)       \
  X(int, numberOfValidHits)      \
  X(float, segmentCompatibility) \
  X(float, caloCompatibility)    \
  X(float, pfEcalEnergy)         \
  X(unsigned, type)              \
  X(int, n_matches_DT_1)         \
  X(int, n_matches_DT_2)         \
  X(int, n_matches_DT_3)         \
  X(int, n_matches_DT_4)         \
  X(int, n_matches_CSC_1)        \
  X(int, n_matches_CSC_2)        \
  X(int, n_matches_CSC_3)        \
  X(int, n_matches_CSC_4)        \
  X(int, n_matches_RPC_1)        \
  X(int, n_matches_RPC_2)        \
  X(int, n_matches_RPC_3)        \
  X(int, n_matches_RPC_4)        \
  X(int, n_hits_DT_1)            \
  X(int, n_hits_DT_2)            \
  X(int, n_hits_DT_3)            \
  X(int, n_hits_DT_4)            \
  X(int, n_hits_CSC_1)           \
  X(int, n_hits_CSC_2)           \
  X(int, n_hits_CSC_3)           \
  X(int, n_hits_CSC_4)           \
  X(int, n_hits_RPC_1)           \
  X(int, n_hits_RPC_2)           \
  X(int, n_hits_RPC_3)           \
  X(int, n_hits_RPC_4)

#define TAUPARTV3_DECLARE(type, name) type name{};
#define TAUPARTV3_APPEND(type, name) out.push_back(static_cast<float>(r.name));

  struct RawTau {
    TAUPARTV3_TAU_FIELDS(TAUPARTV3_DECLARE)
  };
  struct RawCand {
    TAUPARTV3_CAND_FIELDS(TAUPARTV3_DECLARE)
  };
  struct RawElectron {
    TAUPARTV3_ELE_FIELDS(TAUPARTV3_DECLARE)
  };
  struct RawMuon {
    TAUPARTV3_MUON_FIELDS(TAUPARTV3_DECLARE)
  };

  inline void append(const RawTau& r, std::vector<float>& out) { TAUPARTV3_TAU_FIELDS(TAUPARTV3_APPEND) }
  inline void append(const RawCand& r, std::vector<float>& out) { TAUPARTV3_CAND_FIELDS(TAUPARTV3_APPEND) }
  inline void append(const RawElectron& r, std::vector<float>& out) { TAUPARTV3_ELE_FIELDS(TAUPARTV3_APPEND) }
  inline void append(const RawMuon& r, std::vector<float>& out) { TAUPARTV3_MUON_FIELDS(TAUPARTV3_APPEND) }

#undef TAUPARTV3_DECLARE
#undef TAUPARTV3_APPEND

  // Feature names in the order the encoder writes them (that of the current exports; the producer maps them onto
  // the order of the model JSON by name).
  inline constexpr std::array<const char*, 63> kGlobNames = {"tau_pt",
                                                             "tau_eta",
                                                             "tau_phi",
                                                             "tau_energy",
                                                             "tau_mass",
                                                             "tau_charge",
                                                             "tau_dm0",
                                                             "tau_dm1",
                                                             "tau_dm5",
                                                             "tau_dm6",
                                                             "tau_dm10",
                                                             "tau_dm11",
                                                             "tau_logChIso",
                                                             "tau_chIso03over05",
                                                             "tau_logFootprint",
                                                             "tau_logNeuIso",
                                                             "tau_neuIsoWover",
                                                             "tau_neuIsoW03over",
                                                             "tau_neuIso03over05",
                                                             "tau_logPhotonOutside",
                                                             "tau_logPuCorr",
                                                             "tau_dxyValid",
                                                             "tau_dxy",
                                                             "tau_dxySig",
                                                             "tau_ip3dValid",
                                                             "tau_ip3d",
                                                             "tau_ip3dSig",
                                                             "tau_dz",
                                                             "tau_dzSigValid",
                                                             "tau_dzSig",
                                                             "tau_hasSV",
                                                             "tau_flx",
                                                             "tau_fly",
                                                             "tau_flz",
                                                             "tau_flSig",
                                                             "tau_ptwDetaStrip",
                                                             "tau_ptwDphiStrip",
                                                             "tau_ptwDrSignal",
                                                             "tau_ptwDrIso",
                                                             "tau_logLeadTrkChi2",
                                                             "tau_eRatioValid",
                                                             "tau_eRatio",
                                                             "tau_gjAngleValid",
                                                             "tau_gjAngleDiff",
                                                             "tau_nPhotons",
                                                             "tau_emFractionValid",
                                                             "tau_emFraction",
                                                             "tau_insideEcalCrack",
                                                             "tau_leadEtaAtEcalMinusEta",
                                                             "pu_rho",
                                                             "tau_jetValid",
                                                             "tau_jetLogPtRatio",
                                                             "tau_jetDr",
                                                             "tau_jetLogMass",
                                                             "tau_jetNConst",
                                                             "tau_jetChMult",
                                                             "tau_jetNeuMult",
                                                             "tau_jetNHEF",
                                                             "tau_jetNEEF",
                                                             "tau_nCpfCone",
                                                             "tau_nNpfCone",
                                                             "tau_nEleCone",
                                                             "tau_nMuonCone"};

  inline constexpr std::array<const char*, 37> kCpfNames = {"Cpfcan_logpt",
                                                            "Cpfcan_logptrel",
                                                            "Cpfcan_deta",
                                                            "Cpfcan_dphi",
                                                            "Cpfcan_dr",
                                                            "Cpfcan_charge",
                                                            "Cpfcan_isChHad",
                                                            "Cpfcan_isEle",
                                                            "Cpfcan_isMu",
                                                            "Cpfcan_tauSignal",
                                                            "Cpfcan_tauIso",
                                                            "Cpfcan_tauLeadChHad",
                                                            "Cpfcan_jetDaughter",
                                                            "Cpfcan_puppiw",
                                                            "Cpfcan_puppiwNoLep",
                                                            "Cpfcan_fromPV",
                                                            "Cpfcan_pvAssocQuality",
                                                            "Cpfcan_lostInnerHits",
                                                            "Cpfcan_nHits",
                                                            "Cpfcan_nPixelHits",
                                                            "Cpfcan_nPixelLayers",
                                                            "Cpfcan_nStripLayers",
                                                            "Cpfcan_hasTrackDetails",
                                                            "Cpfcan_dxy",
                                                            "Cpfcan_dz",
                                                            "Cpfcan_dxysig",
                                                            "Cpfcan_dzsig",
                                                            "Cpfcan_chi2ndof",
                                                            "Cpfcan_ndof",
                                                            "Cpfcan_rawCaloFrac",
                                                            "Cpfcan_rawHcalFrac",
                                                            "Cpfcan_vtx_dx",
                                                            "Cpfcan_vtx_dy",
                                                            "Cpfcan_px",
                                                            "Cpfcan_py",
                                                            "Cpfcan_pz",
                                                            "Cpfcan_e"};

  inline constexpr std::array<const char*, 28> kNpfNames = {"Npfcan_logpt",
                                                            "Npfcan_logptrel",
                                                            "Npfcan_deta",
                                                            "Npfcan_dphi",
                                                            "Npfcan_dr",
                                                            "Npfcan_isGamma",
                                                            "Npfcan_isNHad",
                                                            "Npfcan_isHFHad",
                                                            "Npfcan_isHFEm",
                                                            "Npfcan_tauSignal",
                                                            "Npfcan_tauIso",
                                                            "Npfcan_jetDaughter",
                                                            "Npfcan_puppiw",
                                                            "Npfcan_puppiwNoLep",
                                                            "Npfcan_hcalFrac",
                                                            "Npfcan_fromPV",
                                                            "Npfcan_pvAssocQuality",
                                                            "Npfcan_lostInnerHits",
                                                            "Npfcan_nPixelHits",
                                                            "Npfcan_hasTrackDetails",
                                                            "Npfcan_dxy",
                                                            "Npfcan_dz",
                                                            "Npfcan_dxysig",
                                                            "Npfcan_dzsig",
                                                            "Npfcan_px",
                                                            "Npfcan_py",
                                                            "Npfcan_pz",
                                                            "Npfcan_e"};

  inline constexpr std::array<const char*, 51> kEleNames = {"Ele_logpt",
                                                            "Ele_logptrel",
                                                            "Ele_deta",
                                                            "Ele_dphi",
                                                            "Ele_dr",
                                                            "Ele_ccValid",
                                                            "Ele_ccEleRelE",
                                                            "Ele_ccGammaRelE",
                                                            "Ele_ccNGamma",
                                                            "Ele_rel_trackMomentumAtVtx",
                                                            "Ele_rel_trackMomentumAtCalo",
                                                            "Ele_rel_trackMomentumOut",
                                                            "Ele_rel_trackMomentumAtEleClus",
                                                            "Ele_rel_trackMomentumAtVtxWithConstraint",
                                                            "Ele_rel_ecalEnergy",
                                                            "Ele_ecalEnergySig",
                                                            "Ele_eSuperClusterOverP",
                                                            "Ele_eSeedClusterOverP",
                                                            "Ele_eSeedClusterOverPout",
                                                            "Ele_eEleClusterOverPout",
                                                            "Ele_deltaEtaSuperClusterTrackAtVtx",
                                                            "Ele_deltaEtaSeedClusterTrackAtCalo",
                                                            "Ele_deltaEtaEleClusterTrackAtCalo",
                                                            "Ele_deltaEtaSeedClusterTrackAtVtx",
                                                            "Ele_deltaPhiEleClusterTrackAtCalo",
                                                            "Ele_deltaPhiSuperClusterTrackAtVtx",
                                                            "Ele_deltaPhiSeedClusterTrackAtCalo",
                                                            "Ele_bremValid",
                                                            "Ele_earlyBrem",
                                                            "Ele_lateBrem",
                                                            "Ele_mvaSigmaEtaEta",
                                                            "Ele_mvaHadEnergy",
                                                            "Ele_mvaDeltaEta",
                                                            "Ele_gsfNormChi2",
                                                            "Ele_gsfNValidHits",
                                                            "Ele_gsfRelPt",
                                                            "Ele_gsfPtSig",
                                                            "Ele_ctfValid",
                                                            "Ele_ctfNormChi2",
                                                            "Ele_ctfNValidHits",
                                                            "Ele_showerValid",
                                                            "Ele_sigmaIetaIeta",
                                                            "Ele_r9",
                                                            "Ele_hOverE",
                                                            "Ele_dxy",
                                                            "Ele_dxysig",
                                                            "Ele_ip3d",
                                                            "Ele_px",
                                                            "Ele_py",
                                                            "Ele_pz",
                                                            "Ele_e"};

  inline constexpr std::array<const char*, 47> kMuNames = {"Muon_logpt",
                                                           "Muon_logptrel",
                                                           "Muon_deta",
                                                           "Muon_dphi",
                                                           "Muon_dr",
                                                           "Muon_dxy",
                                                           "Muon_dxysig",
                                                           "Muon_normChi2Valid",
                                                           "Muon_normChi2",
                                                           "Muon_nValidHits",
                                                           "Muon_segComp",
                                                           "Muon_caloComp",
                                                           "Muon_pfEcalValid",
                                                           "Muon_pfEcalRel",
                                                           "Muon_isGlobal",
                                                           "Muon_isTracker",
                                                           "Muon_isStandAlone",
                                                           "Muon_isPF",
                                                           "Muon_isRPC",
                                                           "Muon_nMatches_DT_1",
                                                           "Muon_nMatches_DT_2",
                                                           "Muon_nMatches_DT_3",
                                                           "Muon_nMatches_DT_4",
                                                           "Muon_nMatches_CSC_1",
                                                           "Muon_nMatches_CSC_2",
                                                           "Muon_nMatches_CSC_3",
                                                           "Muon_nMatches_CSC_4",
                                                           "Muon_nMatches_RPC_1",
                                                           "Muon_nMatches_RPC_2",
                                                           "Muon_nMatches_RPC_3",
                                                           "Muon_nMatches_RPC_4",
                                                           "Muon_nHits_DT_1",
                                                           "Muon_nHits_DT_2",
                                                           "Muon_nHits_DT_3",
                                                           "Muon_nHits_DT_4",
                                                           "Muon_nHits_CSC_1",
                                                           "Muon_nHits_CSC_2",
                                                           "Muon_nHits_CSC_3",
                                                           "Muon_nHits_CSC_4",
                                                           "Muon_nHits_RPC_1",
                                                           "Muon_nHits_RPC_2",
                                                           "Muon_nHits_RPC_3",
                                                           "Muon_nHits_RPC_4",
                                                           "Muon_px",
                                                           "Muon_py",
                                                           "Muon_pz",
                                                           "Muon_e"};

  using GlobArray = std::array<double, kGlobNames.size()>;
  using CpfArray = std::array<double, kCpfNames.size()>;
  using NpfArray = std::array<double, kNpfNames.size()>;
  using EleArray = std::array<double, kEleNames.size()>;
  using MuArray = std::array<double, kMuNames.size()>;

  namespace detail {
    constexpr double kPi = M_PI;
    constexpr double kTwoPi = 2.0 * M_PI;

    // not -FLT_MAX, not INT_MIN, finite
    inline bool ok(double x) { return std::isfinite(x) && x > -1e30 && x > -2.0e9; }

    inline double sign(double x) { return x > 0 ? 1.0 : (x < 0 ? -1.0 : x); }

    inline double slog(double x, double unit = 1.0) { return sign(x) * std::log1p(std::abs(x) / unit); }

    // numpy clip: NaN stays NaN
    inline double clip(double x, double lo, double hi) { return std::isnan(x) ? x : std::min(std::max(x, lo), hi); }

    inline double l1p(double x, double hi = 1e4) { return std::log1p(clip(x, 0.0, hi)); }

    inline double lratio(double a, double b) {
      double r = b > 0 ? a / b : 1.0;
      if (!(std::isfinite(r) && r > 0))
        r = 1.0;
      return std::log(clip(r, 1e-3, 1e3));
    }

    inline double sdiv(double a, double b, bool valid = true) {
      if (!valid)
        return 0.0;
      const double r = b > 0 ? a / b : 0.0;
      return std::isfinite(r) ? r : 0.0;
    }

    // (a - b + pi) % 2pi - pi with numpy's float remainder
    inline double dphi(double a, double b) {
      double r = std::fmod(a - b + kPi, kTwoPi);
      if (r != 0) {
        if (r < 0)
          r += kTwoPi;
      } else
        r = 0.0;
      return r - kPi;
    }

    struct P4 {
      double px, py, pz, e;
    };

    inline P4 fourVector(double pt, double eta, double phi, double mass) {
      const double m = std::max(std::isfinite(mass) ? mass : 0.0, 0.0);
      const double pc = pt * std::cosh(eta);
      return {pt * std::cos(phi), pt * std::sin(phi), pt * std::sinh(eta), std::sqrt(pc * pc + m * m)};
    }

    inline double flag(bool b) { return b ? 1.0 : 0.0; }

    // logpt, logptrel, deta, dphi, dr at out[0..4], px, py, pz, e at out[n-4..n-1]
    template <std::size_t N>
    void kinematics(const RawTau& tau, double pt, double eta, double phi, double mass, std::array<double, N>& out) {
      const double deta = eta - static_cast<double>(tau.tau_eta);
      const double dph = dphi(phi, tau.tau_phi);
      out[0] = std::log(std::max(pt, 1e-3));
      out[1] = std::log(std::max(pt, 1e-3) / static_cast<double>(tau.tau_pt));
      out[2] = deta;
      out[3] = dph;
      out[4] = std::hypot(deta, dph);
      const P4 p = fourVector(pt, eta, phi, mass);
      out[N - 4] = p.px;
      out[N - 3] = p.py;
      out[N - 2] = p.pz;
      out[N - 1] = p.e;
    }
  }  // namespace detail

  struct ConeSelection {
    std::vector<std::size_t> kept;  // pt-descending, truncated
    std::size_t nInCone = 0;        // before truncation
  };

  // _cone_sorted_indices: keep & finite & pt > 0 & deta^2 + dphi^2 < coneDR^2 around the tau axis, stable pt sort.
  template <typename Kin, typename Keep>
  ConeSelection coneSelect(std::size_t n,
                           Kin kin,
                           Keep keep,
                           const RawTau& tau,
                           double coneDR,
                           std::size_t nMax,
                           std::vector<double>& ptBuf) {
    ConeSelection sel;
    const double axEta = tau.tau_eta, axPhi = tau.tau_phi, cone2 = coneDR * coneDR;
    ptBuf.resize(n);
    for (std::size_t j = 0; j < n; ++j) {
      if (!keep(j))
        continue;
      const auto [fpt, feta, fphi] = kin(j);
      const double pt = fpt, eta = feta, phi = fphi;
      if (!(std::isfinite(pt) && std::isfinite(eta) && std::isfinite(phi)) || !(pt > 0.0))
        continue;
      double dph = phi - axPhi;
      while (dph > detail::kPi)
        dph -= detail::kTwoPi;
      while (dph < -detail::kPi)
        dph += detail::kTwoPi;
      const double deta = eta - axEta;
      if (deta * deta + dph * dph < cone2) {
        sel.kept.push_back(j);
        ptBuf[j] = pt;
      }
    }
    sel.nInCone = sel.kept.size();
    std::stable_sort(
        sel.kept.begin(), sel.kept.end(), [&](std::size_t a, std::size_t b) { return ptBuf[a] > ptBuf[b]; });
    if (sel.kept.size() > nMax)
      sel.kept.resize(nMax);
    return sel;
  }

  // _globals
  inline void encodeGlob(
      const RawTau& t, std::size_t nCpf, std::size_t nNpf, std::size_t nEle, std::size_t nMu, GlobArray& g) {
    using namespace detail;
    const double pt = t.tau_pt, eta = t.tau_eta, phi = t.tau_phi;
    std::size_t i = 0;
    g[i++] = pt;
    g[i++] = eta;
    g[i++] = phi;
    g[i++] = fourVector(pt, eta, phi, t.tau_mass).e;
    g[i++] = t.tau_mass;
    g[i++] = t.tau_charge;
    for (int dm : {0, 1, 5, 6, 10, 11})
      g[i++] = flag(t.tau_decayMode == dm);

    const double ch05 = t.tau_chargedIsoPtSum, ch03 = t.tau_chargedIsoPtSumdR03, ne05 = t.tau_neutralIsoPtSum;
    g[i++] = l1p(ch05);
    g[i++] = clip(sdiv(ch03, ch05), 0.0, 1.0);
    g[i++] = l1p(t.tau_footprintCorrection);
    g[i++] = l1p(ne05);
    g[i++] = clip(sdiv(t.tau_neutralIsoPtSumWeight, ne05), 0.0, 1.0);
    g[i++] = clip(sdiv(t.tau_neutralIsoPtSumWeightdR03, ne05), 0.0, 1.0);
    g[i++] = clip(sdiv(t.tau_neutralIsoPtSumdR03, ne05), 0.0, 1.0);
    g[i++] = l1p(t.tau_photonPtSumOutsideSignalCone);
    g[i++] = l1p(t.tau_puCorrPtSum);

    const double dxy = t.tau_dxy, dxyErr = t.tau_dxy_error, ip3d = t.tau_ip3d, ipErr = t.tau_ip3d_error;
    const double dz = t.tau_dz, dzErr = t.tau_dz_error;
    const bool dxyOk = ok(dxy) && dxy > -10 && ok(dxyErr) && dxyErr > 0;
    const bool ipOk = ok(ip3d) && ip3d > -10 && ok(ipErr) && ipErr > 0;
    const bool dzOk = ok(dzErr) && dzErr > 0;
    const bool hasSV = t.tau_hasSecondaryVertex == 1;
    g[i++] = flag(dxyOk);
    g[i++] = dxyOk ? slog(dxy, 0.01) : 0.0;
    g[i++] = dxyOk ? slog(sdiv(dxy, dxyErr)) : 0.0;
    g[i++] = flag(ipOk);
    g[i++] = ipOk ? slog(ip3d, 0.01) : 0.0;
    g[i++] = ipOk ? slog(sdiv(ip3d, ipErr)) : 0.0;
    g[i++] = slog(ok(dz) && dz > -900 ? dz : 0.0, 0.01);
    g[i++] = flag(dzOk);
    g[i++] = dzOk && ok(dz) ? slog(sdiv(dz, dzErr)) : 0.0;
    g[i++] = flag(hasSV);
    for (double x : {t.tau_flightLength_x, t.tau_flightLength_y, t.tau_flightLength_z})
      g[i++] = hasSV && ok(x) ? slog(x, 0.01) : 0.0;
    const double flSig = t.tau_flightLength_sig;
    g[i++] = hasSV && ok(flSig) ? slog(flSig) : 0.0;

    for (double x : {t.tau_pt_weighted_deta_strip,
                     t.tau_pt_weighted_dphi_strip,
                     t.tau_pt_weighted_dr_signal,
                     t.tau_pt_weighted_dr_iso})
      g[i++] = clip(x, 0.0, 1.0) * 10.0;
    const double chi2 = t.tau_leadingTrackNormChi2;
    g[i++] = l1p(ok(chi2) ? chi2 : 0.0);
    const double eRatio = t.tau_e_ratio, gj = t.tau_gj_angle_diff, emf = t.tau_emFraction;
    const bool eOk = ok(eRatio) && eRatio > 0, gjOk = ok(gj), emfOk = ok(emf) && emf >= 0;
    g[i++] = flag(eOk);
    g[i++] = eOk ? clip(eRatio, 0.0, 1.0) : 0.0;
    g[i++] = flag(gjOk);
    g[i++] = gjOk ? gj : 0.0;
    g[i++] = t.tau_n_photons / 10.0;
    g[i++] = flag(emfOk);
    g[i++] = emfOk ? clip(emf, 0.0, 1.0) : 0.0;
    g[i++] = t.tau_inside_ecal_crack;
    const double leadEta = t.tau_leadChargedCand_etaAtEcalEntrance;
    g[i++] = ok(leadEta) ? slog(leadEta - eta, 0.01) : 0.0;
    const double rho = t.rho;
    g[i++] = (ok(rho) ? rho : 0.0) / 10.0;

    const double jetPt = t.jet_pt;
    const bool jetOk = t.jet_index >= 0 && ok(jetPt) && jetPt > 0;
    auto jz = [jetOk](double x) { return jetOk && ok(x) ? x : 0.0; };
    const double jdr = std::hypot(jz(t.jet_eta) - eta, dphi(jz(t.jet_phi), phi));
    g[i++] = flag(jetOk);
    g[i++] = jetOk ? lratio(jz(jetPt), pt) : 0.0;
    g[i++] = jetOk ? std::min(jdr, 5.0) : 0.0;
    g[i++] = l1p(jz(t.jet_mass));
    g[i++] = jz(t.jet_nConstituents) / 10.0;
    g[i++] = jz(t.jet_chargedMultiplicity) / 10.0;
    g[i++] = jz(t.jet_neutralMultiplicity) / 10.0;
    g[i++] = clip(jz(t.jet_neutralHadronEnergyFraction), 0.0, 1.0);
    g[i++] = clip(jz(t.jet_neutralEmEnergyFraction), 0.0, 1.0);

    g[i++] = nCpf / 10.0;
    g[i++] = nNpf / 10.0;
    g[i++] = static_cast<double>(nEle);
    g[i++] = static_cast<double>(nMu);
  }

  // _pf_block, charged
  inline void encodeCpf(const RawCand& c, const RawTau& t, CpfArray& f) {
    using namespace detail;
    kinematics(t, c.pt, c.eta, c.phi, c.mass, f);
    const bool trk = c.hasTrackDetails == 1;
    const double dxy = c.dxy, dz = c.dz, dxyErr = c.dxy_error, dzErr = c.dz_error;
    const double chi2 = c.track_chi2, ndof = c.track_ndof;
    const bool ndofOk = trk && ok(ndof) && ndof > 0 && ok(chi2) && chi2 >= 0;
    std::size_t i = 5;
    f[i++] = c.charge;
    f[i++] = flag(c.particleType == 1);
    f[i++] = flag(c.particleType == 2);
    f[i++] = flag(c.particleType == 3);
    f[i++] = c.tauSignal;
    f[i++] = c.tauIso;
    f[i++] = c.tauLeadChargedHadrCand;
    f[i++] = c.jetDaughter;
    f[i++] = c.puppiWeight;
    f[i++] = c.puppiWeightNoLep;
    f[i++] = c.fromPV / 3.0;
    f[i++] = c.pvAssociationQuality / 7.0;
    f[i++] = c.lostInnerHits;
    f[i++] = c.nHits / 10.0;
    f[i++] = c.nPixelHits / 10.0;
    f[i++] = c.nPixelLayers / 10.0;
    f[i++] = c.nStripLayers / 10.0;
    f[i++] = flag(trk);
    f[i++] = slog(ok(dxy) ? dxy : 0.0, 0.01);
    f[i++] = slog(ok(dz) ? dz : 0.0, 0.01);
    f[i++] = slog(sdiv(dxy, dxyErr, trk && ok(dxyErr)));
    f[i++] = slog(sdiv(dz, dzErr, trk && ok(dzErr)));
    f[i++] = ndofOk ? std::log1p(sdiv(chi2, ndof)) : 0.0;
    f[i++] = (ndofOk ? ndof : 0.0) / 10.0;
    f[i++] = clip(c.rawCaloFraction, 0.0, 5.0);
    f[i++] = clip(c.rawHcalFraction, 0.0, 5.0);
    f[i++] = slog(static_cast<double>(c.vertex_x) - static_cast<double>(t.pv_x), 0.01);
    f[i++] = slog(static_cast<double>(c.vertex_y) - static_cast<double>(t.pv_y), 0.01);
  }

  // _pf_block, neutral
  inline void encodeNpf(const RawCand& c, const RawTau& t, NpfArray& f) {
    using namespace detail;
    kinematics(t, c.pt, c.eta, c.phi, c.mass, f);
    const bool trk = c.hasTrackDetails == 1;
    const double dxy = c.dxy, dz = c.dz, dxyErr = c.dxy_error, dzErr = c.dz_error;
    std::size_t i = 5;
    f[i++] = flag(c.particleType == 4);
    f[i++] = flag(c.particleType == 5);
    f[i++] = flag(c.particleType == 6);
    f[i++] = flag(c.particleType == 7);
    f[i++] = c.tauSignal;
    f[i++] = c.tauIso;
    f[i++] = c.jetDaughter;
    f[i++] = c.puppiWeight;
    f[i++] = c.puppiWeightNoLep;
    f[i++] = clip(c.hcalFraction, 0.0, 5.0);
    f[i++] = c.fromPV / 3.0;
    f[i++] = c.pvAssociationQuality / 7.0;
    f[i++] = c.lostInnerHits;
    f[i++] = c.nPixelHits / 10.0;
    f[i++] = flag(trk);
    f[i++] = slog(ok(dxy) ? dxy : 0.0, 0.01);
    f[i++] = slog(ok(dz) ? dz : 0.0, 0.01);
    f[i++] = slog(sdiv(dxy, dxyErr, trk && ok(dxyErr)));
    f[i++] = slog(sdiv(dz, dzErr, trk && ok(dzErr)));
  }

  // _ele_block
  inline void encodeEle(const RawElectron& e, const RawTau& t, EleArray& f) {
    using namespace detail;
    kinematics(t, e.pt, e.eta, e.phi, e.mass, f);
    const double pt = e.pt;
    auto z = [](double x) { return ok(x) ? x : 0.0; };
    const double ccE = e.cc_ele_energy, ccG = e.cc_gamma_energy;
    const bool ccOk = ok(ccE) && ccE >= 0;
    std::size_t i = 5;
    f[i++] = flag(ccOk);
    f[i++] = ccOk ? lratio(ccE, pt) : 0.0;
    f[i++] = ccOk ? l1p(sdiv(ccG, ccE), 1e3) : 0.0;
    f[i++] = (ccOk && ok(e.cc_n_gamma) ? static_cast<double>(e.cc_n_gamma) : 0.0) / 10.0;
    for (double x : {e.trackMomentumAtVtx,
                     e.trackMomentumAtCalo,
                     e.trackMomentumOut,
                     e.trackMomentumAtEleClus,
                     e.trackMomentumAtVtxWithConstraint,
                     e.ecalEnergy})
      f[i++] = l1p(sdiv(z(x), pt), 1e3);
    const double ecal = e.ecalEnergy, ecalErr = e.ecalEnergy_error;
    f[i++] = l1p(sdiv(ecal, ecalErr, ok(ecal) && ok(ecalErr)), 1e4);
    for (double x : {e.eSuperClusterOverP, e.eSeedClusterOverP, e.eSeedClusterOverPout, e.eEleClusterOverPout})
      f[i++] = l1p(z(x), 1e3);
    for (double x : {e.deltaEtaSuperClusterTrackAtVtx,
                     e.deltaEtaSeedClusterTrackAtCalo,
                     e.deltaEtaEleClusterTrackAtCalo,
                     e.deltaEtaSeedClusterTrackAtVtx,
                     e.deltaPhiEleClusterTrackAtCalo,
                     e.deltaPhiSuperClusterTrackAtVtx,
                     e.deltaPhiSeedClusterTrackAtCalo})
      f[i++] = slog(z(x), 0.01);
    const double early = e.mvaInput_earlyBrem, late = e.mvaInput_lateBrem;
    const bool bremOk = ok(early) && ok(late) && early >= 0 && late >= 0;
    f[i++] = flag(bremOk);
    f[i++] = bremOk ? early : 0.0;
    f[i++] = bremOk ? late : 0.0;
    f[i++] = l1p(z(e.mvaInput_sigmaEtaEta) * 100.0);
    f[i++] = l1p(z(e.mvaInput_hadEnergy));
    f[i++] = l1p(z(e.mvaInput_deltaEta) * 100.0);
    f[i++] = l1p(z(e.gsfTrack_normalizedChi2));
    f[i++] = z(e.gsfTrack_numberOfValidHits) / 10.0;
    const double gsfPt = e.gsfTrack_pt, gsfErr = e.gsfTrack_pt_error;
    f[i++] = ok(gsfPt) ? lratio(gsfPt, pt) : 0.0;
    f[i++] = l1p(sdiv(gsfPt, gsfErr, ok(gsfPt) && ok(gsfErr)), 1e4);
    const double ctfChi2 = e.closestCtfTrack_normalizedChi2;
    const bool ctfOk = ok(ctfChi2) && ctfChi2 >= 0;
    f[i++] = flag(ctfOk);
    f[i++] = ctfOk ? l1p(ctfChi2) : 0.0;
    f[i++] = (ctfOk ? static_cast<double>(e.closestCtfTrack_numberOfValidHits) : 0.0) / 10.0;
    const double sieie = e.full5x5_sigmaIetaIeta, r9 = e.full5x5_r9, hoe = e.full5x5_hcalDepth1OverEcal;
    const bool shOk = ok(sieie) && sieie >= 0;
    f[i++] = flag(shOk);
    f[i++] = shOk ? sieie * 100.0 : 0.0;
    f[i++] = shOk && ok(r9) ? clip(r9, 0.0, 2.0) : 0.0;
    f[i++] = shOk && ok(hoe) ? l1p(hoe) : 0.0;
    const double dxy = e.dxy, dxyErr = e.dxy_error;
    f[i++] = slog(z(dxy), 0.01);
    f[i++] = slog(sdiv(dxy, dxyErr, ok(dxy) && ok(dxyErr)));
    f[i++] = slog(z(e.ip3d), 0.01);
  }

  // _muon_block
  inline void encodeMu(const RawMuon& m, const RawTau& t, MuArray& f) {
    using namespace detail;
    kinematics(t, m.pt, m.eta, m.phi, m.mass, f);
    const double pt = m.pt;
    auto z = [](double x) { return ok(x) ? x : 0.0; };
    auto zpos = [](double x) { return ok(x) && x >= 0 ? x : 0.0; };
    const double dxy = m.dxy, dxyErr = m.dxy_error, chi2 = m.normalizedChi2, ecal = m.pfEcalEnergy;
    const bool chi2Ok = ok(chi2) && chi2 >= 0, ecalOk = ok(ecal) && ecal >= 0;
    std::size_t i = 5;
    f[i++] = slog(z(dxy), 0.01);
    f[i++] = slog(sdiv(dxy, dxyErr, ok(dxy) && ok(dxyErr)));
    f[i++] = flag(chi2Ok);
    f[i++] = chi2Ok ? l1p(chi2) : 0.0;
    f[i++] = zpos(m.numberOfValidHits) / 10.0;
    f[i++] = clip(z(m.segmentCompatibility), 0.0, 1.0);
    f[i++] = clip(z(m.caloCompatibility), 0.0, 1.0);
    f[i++] = flag(ecalOk);
    f[i++] = ecalOk ? l1p(sdiv(ecal, pt), 1e3) : 0.0;
    for (unsigned bit : {1u, 2u, 3u, 5u, 6u})
      f[i++] = flag((m.type >> bit) & 1u);
    for (int x : {m.n_matches_DT_1,
                  m.n_matches_DT_2,
                  m.n_matches_DT_3,
                  m.n_matches_DT_4,
                  m.n_matches_CSC_1,
                  m.n_matches_CSC_2,
                  m.n_matches_CSC_3,
                  m.n_matches_CSC_4,
                  m.n_matches_RPC_1,
                  m.n_matches_RPC_2,
                  m.n_matches_RPC_3,
                  m.n_matches_RPC_4})
      f[i++] = zpos(x);
    for (int x : {m.n_hits_DT_1,
                  m.n_hits_DT_2,
                  m.n_hits_DT_3,
                  m.n_hits_DT_4,
                  m.n_hits_CSC_1,
                  m.n_hits_CSC_2,
                  m.n_hits_CSC_3,
                  m.n_hits_CSC_4,
                  m.n_hits_RPC_1,
                  m.n_hits_RPC_2,
                  m.n_hits_RPC_3,
                  m.n_hits_RPC_4})
      f[i++] = zpos(x) / 10.0;
  }

}  // namespace taupartv3

#endif
