// TauParTv3 on MiniAOD taus: rebuilds the TauMLTools (prod2018_v2) raw quantities, encodes them as the b-hive
// LZ4_TauParTv3Processor does (TauParTv3Encoder.h), runs the exported ONNX graph and stores the outputs as userFloats
// of a copy of the input taus. Guide: TauParTv3/CMSSW.md in the b-hive repository.

#include <array>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include <nlohmann/json.hpp>

#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/Common/interface/View.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/MuonReco/interface/MuonChamberMatch.h"
#include "DataFormats/PatCandidates/interface/Electron.h"
#include "DataFormats/PatCandidates/interface/Jet.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/PatCandidates/interface/PackedCandidate.h"
#include "DataFormats/PatCandidates/interface/Tau.h"
#include "DataFormats/TrackReco/interface/HitPattern.h"
#include "DataFormats/TrackingRecHit/interface/TrackingRecHit.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/EDGetToken.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "PhysicsTools/ONNXRuntime/interface/ONNXRuntime.h"
#include "RecoTauTag/RecoTau/interface/PFRecoTauClusterVariables.h"

#include "TauParTv3Encoder.h"

namespace taupartv3 {

  enum Block { kGlob = 0, kCpf, kNpf, kEle, kMu, kNBlocks };

  struct InputLayout {
    std::array<std::size_t, kNBlocks> nSlots{}, nFeatures{};
    std::array<std::vector<std::size_t>, kNBlocks> perm;  // graph feature position -> encoder feature index
    bool operator==(const InputLayout&) const = default;
  };

  // DM variants: tau{p,m}<dm> classes; b-hive utils/evaluation/taupartv3.py (DECAY_MODES, RECO_DM)
  const std::array<std::string, 5> kTauDMs = {{"1h0p", "1h1p", "1h2p", "3h0p", "3h1p"}};
  const std::array<int, 5> kTauDMsHPS = {{0, 1, 2, 10, 11}};

  struct ModelInfo {
    std::string prefix;
    std::unique_ptr<cms::Ort::ONNXRuntime> ort;
    std::vector<std::string> classes, chargeLabels, regrComponents, regrColumns;
    int regrPx = -1, regrPy = -1;  // positions in regrComponents
    struct Discriminant {
      std::string name;
      std::vector<std::size_t> signal, background;
    };
    std::vector<Discriminant> discriminants;
    std::array<std::vector<std::size_t>, 5> dmClasses;  // both charges, per kTauDMs entry
    std::vector<std::size_t> tauPlus, tauMinus;
    bool hasDM() const { return !tauPlus.empty() || !tauMinus.empty(); }
  };

  struct Cache {
    InputLayout layout;  // shared by all models: the inputs are encoded once
    std::vector<ModelInfo> models;
  };

}  // namespace taupartv3

namespace {

  using namespace taupartv3;

  const std::array<std::string, kNBlocks> kInputNames = {{"glob", "cpf", "npf", "ele", "mu"}};

  // absolute, relative to the working directory, or on the CMSSW search path
  std::string resolvePath(const std::string& path) {
    if (path.empty() || path.front() == '/')
      return path;
    if (std::filesystem::exists(path))
      return std::filesystem::absolute(path).string();
    return edm::FileInPath(path).fullPath();
  }

  template <std::size_t N>
  std::vector<std::size_t> permutation(const std::array<const char*, N>& names, const nlohmann::json& features) {
    std::vector<std::size_t> perm;
    for (const auto& f : features) {
      const std::string name = f.get<std::string>();
      const auto it = std::find_if(names.begin(), names.end(), [&](const char* n) { return name == n; });
      if (it == names.end())
        throw cms::Exception("TauParTv3") << "model input feature '" << name << "' is not computed by the encoder";
      perm.push_back(it - names.begin());
    }
    if (perm.size() != N)
      throw cms::Exception("TauParTv3") << "model input has " << perm.size() << " features, the encoder " << N;
    return perm;
  }

  std::size_t indexOf(const std::vector<std::string>& v, const std::string& x) {
    const auto it = std::find(v.begin(), v.end(), x);
    if (it == v.end())
      throw cms::Exception("TauParTv3") << "unknown class '" << x << "' in the model JSON";
    return it - v.begin();
  }

  // TauMLTools AnalysisTypes.h
  int pfParticleType(int pdgId) {
    switch (std::abs(pdgId)) {
      case 211:
        return 1;
      case 11:
        return 2;
      case 13:
        return 3;
      case 22:
        return 4;
      case 130:
        return 5;
      case 1:
        return 6;
      case 2:
        return 7;
      default:
        return 0;
    }
  }

  // TauMLTools TauAnalysis.cc
  float gjAngleDiff(const pat::Tau& tau) {
    if (tau.hasSecondaryVertex()) {
      constexpr double mTau = 1.77682;
      const double mAOne = tau.p4().M();
      const double pAOneMag = tau.p();
      const double argMax = (mTau * mTau - mAOne * mAOne) / (2 * mTau * pAOneMag);
      const double argMeas = tau.p4().Vect().Dot(tau.flightLength()) / (pAOneMag * tau.flightLength().R());
      if (std::abs(argMax) <= 1. && std::abs(argMeas) <= 1.)
        return static_cast<float>(std::acos(argMeas) - std::asin(argMax));
    }
    return kDefaultFloat;
  }

  // TauMLTools MuonHitMatch, DT/CSC/RPC only (station 0 = ME0 skipped, as in the Run 3 version)
  void muonHitMatch(const pat::Muon& muon,
                    std::array<std::array<int, 4>, 3>& nMatches,
                    std::array<std::array<int, 4>, 3>& nHits) {
    for (auto& a : nMatches)
      a.fill(0);
    for (auto& a : nHits)
      a.fill(0);
    for (const auto& segment : muon.matches()) {
      if (segment.segmentMatches.empty() && segment.rpcMatches.empty() && segment.gemMatches.empty() &&
          segment.me0Matches.empty())
        continue;
      const int det = segment.detector(), station = segment.station();
      if (det >= 1 && det <= 3 && station >= 1 && station <= 4)
        ++nMatches[det - 1][station - 1];
    }
    if (muon.outerTrack().isNonnull() && muon.outerTrack().isAvailable()) {
      const auto& hp = muon.outerTrack()->hitPattern();
      for (int i = 0; i < hp.numberOfAllHits(reco::HitPattern::TRACK_HITS); ++i) {
        const auto id = hp.getHitPattern(reco::HitPattern::TRACK_HITS, i);
        if (id == 0)
          break;
        if (!reco::HitPattern::muonHitFilter(id))
          continue;
        const auto type = reco::HitPattern::getHitType(id);
        if (type != TrackingRecHit::valid && type != TrackingRecHit::bad)
          continue;
        const int station = reco::HitPattern::getMuonStation(id);
        if (station < 1 || station > 4)
          continue;
        int det = -1;
        if (reco::HitPattern::muonDTHitFilter(id))
          det = 0;
        else if (reco::HitPattern::muonCSCHitFilter(id))
          det = 1;
        else if (reco::HitPattern::muonRPCHitFilter(id))
          det = 2;
        if (det >= 0)
          ++nHits[det][station - 1];
      }
    }
  }

  float tauIDOrDefault(const pat::Tau& tau, const std::string& name) {
    if (!tau.isTauIDAvailable(name))
      throw cms::Exception("TauParTv3") << "tau ID '" << name << "' is missing from the input taus";
    return tau.tauID(name);
  }

  bool sameCand(const reco::CandidatePtr& ptr, edm::ProductID id, std::size_t key) {
    return ptr.isNonnull() && ptr.id() == id && ptr.key() == key;
  }

}  // namespace

class TauParTv3Producer : public edm::stream::EDProducer<edm::GlobalCache<Cache>> {
public:
  explicit TauParTv3Producer(const edm::ParameterSet&, const Cache*);
  static std::unique_ptr<Cache> initializeGlobalCache(const edm::ParameterSet&);
  static void globalEndJob(const Cache*) {}
  static void fillDescriptions(edm::ConfigurationDescriptions&);

private:
  void produce(edm::Event&, const edm::EventSetup&) override;

  RawTau fillTau(const pat::Tau&, const pat::JetCollection&, const reco::Vertex*, float rho) const;
  RawCand fillCand(const pat::PackedCandidate&) const;
  RawElectron fillElectron(const pat::Electron&) const;
  RawMuon fillMuon(const pat::Muon&) const;

  template <std::size_t N>
  void write(const std::array<double, N>& internal, Block b, float* out) const {
    const auto& perm = globalCache()->layout.perm[b];
    for (std::size_t j = 0; j < perm.size(); ++j) {
      const float x = static_cast<float>(internal[perm[j]]);
      out[j] = std::isfinite(x) ? x : 0.f;
    }
  }

  const edm::EDGetTokenT<edm::View<pat::Tau>> tausToken_;
  const edm::EDGetTokenT<pat::PackedCandidateCollection> candsToken_;
  const edm::EDGetTokenT<pat::ElectronCollection> electronsToken_;
  const edm::EDGetTokenT<pat::MuonCollection> muonsToken_;
  const edm::EDGetTokenT<pat::JetCollection> jetsToken_;
  const edm::EDGetTokenT<reco::VertexCollection> verticesToken_;
  const edm::EDGetTokenT<double> rhoToken_;
  const double minPt_, maxPt_, maxAbsEta_, coneDR_, jetMatchDR_, jetMaxAbsEta_, debugConeDR_;
  const std::vector<int> decayModes_;
  const bool requireDMFinding_, storeChargeLogits_, storeDebug_;
};

namespace {

  ModelInfo loadModel(const edm::ParameterSet& cfg, InputLayout& layout) {
    ModelInfo model;
    ModelInfo* info = &model;
    info->prefix = cfg.getParameter<std::string>("prefix");
    const std::string modelPath = resolvePath(cfg.getParameter<std::string>("modelPath"));
    std::string jsonPath = cfg.getParameter<std::string>("jsonPath");
    if (jsonPath.empty()) {
      jsonPath = modelPath;
      const auto pos = jsonPath.rfind(".onnx");
      if (pos == std::string::npos)
        throw cms::Exception("TauParTv3") << "set jsonPath: cannot derive it from " << modelPath;
      jsonPath.replace(pos, 5, ".json");
    } else
      jsonPath = resolvePath(jsonPath);

    std::ifstream in(jsonPath);
    if (!in)
      throw cms::Exception("TauParTv3") << "cannot open " << jsonPath;
    const auto js = nlohmann::json::parse(in);

    std::array<bool, kNBlocks> seen{};
    for (const auto& input : js.at("inputs")) {
      const std::string name = input.at("name");
      const auto it = std::find(kInputNames.begin(), kInputNames.end(), name);
      if (it == kInputNames.end())
        throw cms::Exception("TauParTv3")
            << "unsupported model input '" << name << "' (pair-block models are not supported)";
      const auto b = static_cast<Block>(it - kInputNames.begin());
      const auto& shape = input.at("shape");
      const auto& features = input.at("features");
      switch (b) {
        case kGlob:
          layout.perm[b] = permutation(kGlobNames, features);
          break;
        case kCpf:
          layout.perm[b] = permutation(kCpfNames, features);
          break;
        case kNpf:
          layout.perm[b] = permutation(kNpfNames, features);
          break;
        case kEle:
          layout.perm[b] = permutation(kEleNames, features);
          break;
        default:
          layout.perm[b] = permutation(kMuNames, features);
      }
      layout.nFeatures[b] = shape.back().get<std::size_t>();
      layout.nSlots[b] = b == kGlob ? 1 : shape.at(1).get<std::size_t>();
      if (layout.nFeatures[b] != layout.perm[b].size() || shape.size() != (b == kGlob ? 2u : 3u))
        throw cms::Exception("TauParTv3") << "model input '" << name << "' has an unexpected shape";
      seen[b] = true;
    }
    for (std::size_t b = 0; b < kNBlocks; ++b)
      if (!seen[b])
        throw cms::Exception("TauParTv3") << "model JSON lacks input '" << kInputNames[b] << "'";

    for (const auto& out : js.at("outputs")) {
      const std::string name = out.at("name");
      if (name == "prob")
        info->classes = out.at("classes").get<std::vector<std::string>>();
      else if (name == "charge_logits")
        info->chargeLabels = out.at("classes").get<std::vector<std::string>>();
      else if (name == "regression") {
        info->regrComponents = out.at("components").get<std::vector<std::string>>();
        info->regrColumns = out.at("columns").get<std::vector<std::string>>();
      }
    }
    if (info->classes.empty() || info->chargeLabels.empty() || info->regrComponents.empty() ||
        info->regrColumns.size() != 3)
      throw cms::Exception("TauParTv3") << "model JSON lacks the prob / charge_logits / regression outputs";
    for (std::size_t c = 0; c < info->regrComponents.size(); ++c) {
      if (info->regrComponents[c] == "px")
        info->regrPx = static_cast<int>(c);
      else if (info->regrComponents[c] == "py")
        info->regrPy = static_cast<int>(c);
    }
    for (const auto& [name, d] : js.at("discriminants").items()) {
      if (!d.is_object())
        continue;
      ModelInfo::Discriminant disc{name, {}, {}};
      for (const auto& c : d.at("signal"))
        disc.signal.push_back(indexOf(info->classes, c));
      for (const auto& c : d.at("background"))
        disc.background.push_back(indexOf(info->classes, c));
      info->discriminants.push_back(std::move(disc));
    }
    for (std::size_t c = 0; c < info->classes.size(); ++c) {
      const std::string& name = info->classes[c];
      for (std::size_t d = 0; d < kTauDMs.size(); ++d)
        for (const char q : {'p', 'm'})
          if (name == std::string("tau") + q + kTauDMs[d]) {
            info->dmClasses[d].push_back(c);
            (q == 'p' ? info->tauPlus : info->tauMinus).push_back(c);
          }
    }

    info->ort = std::make_unique<cms::Ort::ONNXRuntime>(modelPath);
    return model;
  }

}  // namespace

std::unique_ptr<Cache> TauParTv3Producer::initializeGlobalCache(const edm::ParameterSet& cfg) {
  auto cache = std::make_unique<Cache>();
  for (const auto& pset : cfg.getParameter<std::vector<edm::ParameterSet>>("models")) {
    InputLayout layout;
    ModelInfo model = loadModel(pset, layout);
    if (cache->models.empty())
      cache->layout = layout;
    else if (!(layout == cache->layout))
      throw cms::Exception("TauParTv3")
          << "model '" << model.prefix
          << "' has a different input layout from the first model; run it in its own module";
    for (const auto& other : cache->models)
      if (other.prefix == model.prefix)
        throw cms::Exception("TauParTv3") << "duplicate prefix '" << model.prefix << "'";
    cache->models.push_back(std::move(model));
  }
  if (cache->models.empty())
    throw cms::Exception("TauParTv3") << "no models configured";
  return cache;
}

TauParTv3Producer::TauParTv3Producer(const edm::ParameterSet& cfg, const Cache* cache)
    : tausToken_(consumes(cfg.getParameter<edm::InputTag>("taus"))),
      candsToken_(consumes(cfg.getParameter<edm::InputTag>("pfCandidates"))),
      electronsToken_(consumes(cfg.getParameter<edm::InputTag>("electrons"))),
      muonsToken_(consumes(cfg.getParameter<edm::InputTag>("muons"))),
      jetsToken_(consumes(cfg.getParameter<edm::InputTag>("jets"))),
      verticesToken_(consumes(cfg.getParameter<edm::InputTag>("vertices"))),
      rhoToken_(consumes(cfg.getParameter<edm::InputTag>("rho"))),
      minPt_(cfg.getParameter<double>("minPt")),
      maxPt_(cfg.getParameter<double>("maxPt")),
      maxAbsEta_(cfg.getParameter<double>("maxAbsEta")),
      coneDR_(cfg.getParameter<double>("coneDR")),
      jetMatchDR_(cfg.getParameter<double>("jetMatchDR")),
      jetMaxAbsEta_(cfg.getParameter<double>("jetMaxAbsEta")),
      debugConeDR_(cfg.getParameter<double>("debugConeDR")),
      decayModes_(cfg.getParameter<std::vector<int>>("decayModes")),
      requireDMFinding_(cfg.getParameter<bool>("requireDecayModeFindingNewDMs")),
      storeChargeLogits_(cfg.getParameter<bool>("storeChargeLogits")),
      storeDebug_(cfg.getParameter<bool>("storeDebug")) {
  produces<pat::TauCollection>();
  if (storeDebug_) {
    for (const char* name : {"inputs", "rawTaus", "rawCands", "rawElectrons", "rawMuons"})
      produces<std::vector<float>>(name);
    for (std::size_t m = 0; m < cache->models.size(); ++m)
      produces<std::vector<float>>("outputs" + std::to_string(m));
  }
}

void TauParTv3Producer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("taus", edm::InputTag("slimmedTaus"));
  desc.add<edm::InputTag>("pfCandidates", edm::InputTag("packedPFCandidates"));
  desc.add<edm::InputTag>("electrons", edm::InputTag("slimmedElectrons"));
  desc.add<edm::InputTag>("muons", edm::InputTag("slimmedMuons"));
  desc.add<edm::InputTag>("jets", edm::InputTag("slimmedJets"));
  desc.add<edm::InputTag>("vertices", edm::InputTag("offlineSlimmedPrimaryVertices"));
  desc.add<edm::InputTag>("rho", edm::InputTag("fixedGridRhoAll"));
  edm::ParameterSetDescription modelDesc;
  modelDesc.add<std::string>("modelPath")
      ->setComment("absolute path, or relative to the working directory or to the CMSSW search path");
  modelDesc.add<std::string>("jsonPath", "")->setComment("empty: modelPath with .onnx replaced by .json");
  modelDesc.add<std::string>("prefix")->setComment("userFloat names are <prefix>:<output>");
  std::vector<edm::ParameterSet> defaults;
  for (const std::string name : {"TauParTv3_DM_L2", "TauParTv3_DM_L2_tautoken"}) {
    edm::ParameterSet pset;
    pset.addParameter<std::string>(
        "modelPath",
        "/eos/cms/store/group/phys_tau/fbilandz/TauParTv3/ONNXExport/TauParTv3/" + name + "/" + name + ".onnx");
    pset.addParameter<std::string>("jsonPath", "");
    pset.addParameter<std::string>("prefix", name);
    defaults.push_back(pset);
  }
  desc.addVPSet("models", modelDesc, defaults)->setComment("all models share one input encoding");
  desc.add<double>("minPt", 0.)->setComment("minPt <= pt < maxPt; no pt cut by default (trained on 20 <= pt < 1001)");
  desc.add<double>("maxPt", 1e9);
  desc.add<double>("maxAbsEta", 2.5)->setComment("training phase space: -maxAbsEta <= eta < maxAbsEta");
  desc.add<std::vector<int>>("decayModes", {0, 1, 5, 6, 10, 11});
  desc.add<bool>("requireDecayModeFindingNewDMs", true)
      ->setComment("HPS taus only: skips the jet-seeded taus of the Run 3 hybrid slimmedTaus");
  desc.add<double>("coneDR", 0.5);
  desc.add<double>("jetMatchDR", 0.4)->setComment("TauMLTools tau_jet_dR");
  desc.add<double>("jetMaxAbsEta", 3.4)->setComment("TauMLTools jet_maxAbsEta");
  desc.add<bool>("storeChargeLogits", false);
  desc.add<bool>("storeDebug", false)->setComment("store raw records and inputs as vector<float> for validation");
  desc.add<double>("debugConeDR", 0.8)->setComment("cone of the raw candidate records stored with storeDebug");
  descriptions.add("tauParTv3", desc);
}

RawTau TauParTv3Producer::fillTau(const pat::Tau& tau,
                                  const pat::JetCollection& jets,
                                  const reco::Vertex* pv,
                                  float rho) const {
  RawTau r;
  r.tau_pt = static_cast<float>(tau.polarP4().pt());
  r.tau_eta = static_cast<float>(tau.polarP4().eta());
  r.tau_phi = static_cast<float>(tau.polarP4().phi());
  r.tau_mass = static_cast<float>(tau.polarP4().mass());
  r.tau_charge = tau.charge();
  r.tau_decayMode = tau.decayMode();
  r.tau_chargedIsoPtSum = tauIDOrDefault(tau, "chargedIsoPtSum");
  r.tau_chargedIsoPtSumdR03 = tauIDOrDefault(tau, "chargedIsoPtSumdR03");
  r.tau_footprintCorrection = tauIDOrDefault(tau, "footprintCorrection");
  r.tau_neutralIsoPtSum = tauIDOrDefault(tau, "neutralIsoPtSum");
  r.tau_neutralIsoPtSumWeight = tauIDOrDefault(tau, "neutralIsoPtSumWeight");
  r.tau_neutralIsoPtSumWeightdR03 = tauIDOrDefault(tau, "neutralIsoPtSumWeightdR03");
  r.tau_neutralIsoPtSumdR03 = tauIDOrDefault(tau, "neutralIsoPtSumdR03");
  r.tau_photonPtSumOutsideSignalCone = tauIDOrDefault(tau, "photonPtSumOutsideSignalCone");
  r.tau_puCorrPtSum = tauIDOrDefault(tau, "puCorrPtSum");
  r.tau_dxy = tau.dxy();
  r.tau_dxy_error = tau.dxy_error();
  r.tau_ip3d = tau.ip3d();
  r.tau_ip3d_error = tau.ip3d_error();
  const auto lead = tau.leadChargedHadrCand();
  const auto* leadPacked = lead.isNonnull() ? dynamic_cast<const pat::PackedCandidate*>(lead.get()) : nullptr;
  r.tau_dz = leadPacked ? leadPacked->dz() : kDefaultFloat;
  r.tau_dz_error = leadPacked && leadPacked->hasTrackDetails() ? leadPacked->dzError() : kDefaultFloat;
  r.tau_hasSecondaryVertex = tau.hasSecondaryVertex();
  r.tau_flightLength_x = tau.flightLength().x();
  r.tau_flightLength_y = tau.flightLength().y();
  r.tau_flightLength_z = tau.flightLength().z();
  r.tau_flightLength_sig = tau.flightLengthSig();
  r.tau_pt_weighted_deta_strip = reco::tau::pt_weighted_deta_strip(tau, tau.decayMode());
  r.tau_pt_weighted_dphi_strip = reco::tau::pt_weighted_dphi_strip(tau, tau.decayMode());
  r.tau_pt_weighted_dr_signal = reco::tau::pt_weighted_dr_signal(tau, tau.decayMode());
  r.tau_pt_weighted_dr_iso = reco::tau::pt_weighted_dr_iso(tau, tau.decayMode());
  r.tau_leadingTrackNormChi2 = tau.leadingTrackNormChi2();
  r.tau_e_ratio = reco::tau::eratio(tau);
  r.tau_gj_angle_diff = gjAngleDiff(tau);
  r.tau_n_photons = static_cast<int>(reco::tau::n_photons_total(tau));
  r.tau_emFraction = tau.emFraction_MVA();
  const double absEta = std::abs(tau.polarP4().eta());
  r.tau_inside_ecal_crack = absEta > 1.46 && absEta < 1.558;
  r.tau_leadChargedCand_etaAtEcalEntrance = tau.etaAtEcalEntranceLeadChargedCand();

  // TauJetBuilder without gen: closest jet within jetMatchDR, lowest index on ties
  int best = -1;
  double bestDR = jetMatchDR_;
  for (std::size_t i = 0; i < jets.size(); ++i) {
    const auto& p4 = jets[i].polarP4();
    if (!(std::abs(p4.eta()) < jetMaxAbsEta_))
      continue;
    const double dR = reco::deltaR(p4, tau.polarP4());
    if (dR < bestDR) {
      bestDR = dR;
      best = static_cast<int>(i);
    }
  }
  r.jet_index = best;
  if (best >= 0) {
    const pat::Jet& jet = jets[best];
    const pat::Jet raw = jet.jecSetsAvailable() ? jet.correctedJet("Uncorrected") : jet;
    const bool details = jet.isPFJet() || jet.isJPTJet();
    r.jet_pt = static_cast<float>(jet.polarP4().pt());
    r.jet_eta = static_cast<float>(jet.polarP4().eta());
    r.jet_phi = static_cast<float>(jet.p4().phi());
    r.jet_mass = static_cast<float>(jet.p4().mass());
    r.jet_nConstituents = raw.nConstituents();
    r.jet_chargedMultiplicity = details ? raw.chargedMultiplicity() : kDefaultInt;
    r.jet_neutralMultiplicity = details ? raw.neutralMultiplicity() : kDefaultInt;
    r.jet_neutralHadronEnergyFraction = details ? raw.neutralHadronEnergyFraction() : kDefaultFloat;
    r.jet_neutralEmEnergyFraction = details ? raw.neutralEmEnergyFraction() : kDefaultFloat;
  } else {
    r.jet_pt = r.jet_eta = r.jet_phi = r.jet_mass = kDefaultFloat;
    r.jet_nConstituents = r.jet_chargedMultiplicity = r.jet_neutralMultiplicity = kDefaultInt;
    r.jet_neutralHadronEnergyFraction = r.jet_neutralEmEnergyFraction = kDefaultFloat;
  }

  r.rho = rho;
  r.pv_x = pv ? static_cast<float>(pv->position().x()) : kDefaultFloat;
  r.pv_y = pv ? static_cast<float>(pv->position().y()) : kDefaultFloat;
  r.pv_z = pv ? static_cast<float>(pv->position().z()) : kDefaultFloat;
  return r;
}

RawCand TauParTv3Producer::fillCand(const pat::PackedCandidate& c) const {
  RawCand r;
  r.pt = static_cast<float>(c.polarP4().pt());
  r.eta = static_cast<float>(c.polarP4().eta());
  r.phi = static_cast<float>(c.polarP4().phi());
  r.mass = static_cast<float>(c.polarP4().mass());
  r.charge = c.charge();
  r.particleType = pfParticleType(c.pdgId());
  r.pvAssociationQuality = static_cast<int>(c.pvAssociationQuality());
  r.fromPV = static_cast<int>(c.fromPV());
  r.puppiWeight = c.puppiWeight();
  r.puppiWeightNoLep = c.puppiWeightNoLep();
  r.lostInnerHits = static_cast<int>(c.lostInnerHits());
  r.nHits = c.numberOfHits();
  r.nPixelHits = c.numberOfPixelHits();
  r.nPixelLayers = c.pixelLayersWithMeasurement();
  r.nStripLayers = c.stripLayersWithMeasurement();
  const bool trk = c.hasTrackDetails();
  r.hasTrackDetails = trk;
  r.dxy = c.dxy();
  r.dxy_error = trk ? c.dxyError() : kDefaultFloat;
  r.dz = c.dz();
  r.dz_error = trk ? c.dzError() : kDefaultFloat;
  r.track_chi2 = trk ? static_cast<float>(c.bestTrack()->chi2()) : kDefaultFloat;
  r.track_ndof = trk ? static_cast<float>(c.bestTrack()->ndof()) : kDefaultFloat;
  r.hcalFraction = c.hcalFraction();
  r.rawCaloFraction = c.rawCaloFraction();
  r.rawHcalFraction = c.rawHcalFraction();
  r.vertex_x = static_cast<float>(c.vertex().x());
  r.vertex_y = static_cast<float>(c.vertex().y());
  r.vertex_z = static_cast<float>(c.vertex().z());
  return r;
}

RawElectron TauParTv3Producer::fillElectron(const pat::Electron& ele) const {
  RawElectron r;
  r.pt = static_cast<float>(ele.polarP4().pt());
  r.eta = static_cast<float>(ele.polarP4().eta());
  r.phi = static_cast<float>(ele.polarP4().phi());
  r.mass = static_cast<float>(ele.polarP4().mass());

  const auto& sc = ele.superCluster();
  if (sc.isNonnull() && sc.isAvailable() && sc->clusters().isNonnull() && sc->clusters().isAvailable()) {
    r.cc_ele_energy = r.cc_gamma_energy = 0;
    r.cc_n_gamma = 0;
    for (auto it = sc->clustersBegin(); it != sc->clustersEnd(); ++it) {
      const float energy = static_cast<float>((*it)->energy());
      if (it == sc->clustersBegin())
        r.cc_ele_energy += energy;
      else {
        r.cc_gamma_energy += energy;
        ++r.cc_n_gamma;
      }
    }
  } else {
    r.cc_ele_energy = r.cc_gamma_energy = kDefaultFloat;
    r.cc_n_gamma = kDefaultInt;
  }

  r.trackMomentumAtVtx = ele.trackMomentumAtVtx().R();
  r.trackMomentumAtCalo = ele.trackMomentumAtCalo().R();
  r.trackMomentumOut = ele.trackMomentumOut().R();
  r.trackMomentumAtEleClus = ele.trackMomentumAtEleClus().R();
  r.trackMomentumAtVtxWithConstraint = ele.trackMomentumAtVtxWithConstraint().R();
  r.dxy = ele.dB(pat::Electron::PV2D);
  r.dxy_error = ele.edB(pat::Electron::PV2D);
  r.ip3d = ele.ip3d();
  r.ecalEnergy = ele.ecalEnergy();
  r.ecalEnergy_error = ele.ecalEnergyError();
  r.eSuperClusterOverP = ele.eSuperClusterOverP();
  r.eSeedClusterOverP = ele.eSeedClusterOverP();
  r.eSeedClusterOverPout = ele.eSeedClusterOverPout();
  r.eEleClusterOverPout = ele.eEleClusterOverPout();
  r.deltaEtaSuperClusterTrackAtVtx = ele.deltaEtaSuperClusterTrackAtVtx();
  r.deltaEtaSeedClusterTrackAtCalo = ele.deltaEtaSeedClusterTrackAtCalo();
  r.deltaEtaEleClusterTrackAtCalo = ele.deltaEtaEleClusterTrackAtCalo();
  r.deltaEtaSeedClusterTrackAtVtx = ele.deltaEtaSeedClusterTrackAtVtx();
  r.deltaPhiEleClusterTrackAtCalo = ele.deltaPhiEleClusterTrackAtCalo();
  r.deltaPhiSuperClusterTrackAtVtx = ele.deltaPhiSuperClusterTrackAtVtx();
  r.deltaPhiSeedClusterTrackAtCalo = ele.deltaPhiSeedClusterTrackAtCalo();

  const bool isHGCAL = ele.hasUserFloat("hgcElectronID:sigmaUU");
  r.mvaInput_earlyBrem = !isHGCAL ? ele.mvaInput().earlyBrem : kDefaultInt;
  r.mvaInput_lateBrem = !isHGCAL ? ele.mvaInput().lateBrem : kDefaultInt;
  r.mvaInput_sigmaEtaEta = !isHGCAL ? ele.mvaInput().sigmaEtaEta : kDefaultFloat;
  r.mvaInput_hadEnergy = !isHGCAL ? ele.mvaInput().hadEnergy : kDefaultFloat;
  r.mvaInput_deltaEta = !isHGCAL ? ele.mvaInput().deltaEta : kDefaultFloat;

  const bool shape = !isHGCAL && ele.polarP4().pt() > 5;
  r.full5x5_sigmaIetaIeta = shape ? ele.full5x5_sigmaIetaIeta() : kDefaultFloat;
  r.full5x5_r9 = shape ? ele.full5x5_r9() : kDefaultFloat;
  // full5x5_hcalDepth1OverEcal() in 10_2, full5x5_hcalOverEcal(1) since 12_X (TauMLTools Run 3 branch)
  r.full5x5_hcalDepth1OverEcal = shape ? ele.full5x5_hcalOverEcal(1) : kDefaultFloat;

  const auto& gsf = ele.gsfTrack();
  const bool hasGsf = gsf.isNonnull() && gsf.isAvailable();
  r.gsfTrack_normalizedChi2 = hasGsf ? static_cast<float>(gsf->normalizedChi2()) : kDefaultFloat;
  r.gsfTrack_numberOfValidHits = hasGsf ? gsf->numberOfValidHits() : kDefaultInt;
  r.gsfTrack_pt = hasGsf ? static_cast<float>(gsf->pt()) : kDefaultFloat;
  r.gsfTrack_pt_error = hasGsf ? static_cast<float>(gsf->ptError()) : kDefaultFloat;
  const auto& ctf = ele.closestCtfTrackRef();
  const bool hasCtf = ctf.isNonnull() && ctf.isAvailable();
  r.closestCtfTrack_normalizedChi2 = hasCtf ? static_cast<float>(ctf->normalizedChi2()) : kDefaultFloat;
  r.closestCtfTrack_numberOfValidHits = hasCtf ? ctf->numberOfValidHits() : kDefaultInt;
  return r;
}

RawMuon TauParTv3Producer::fillMuon(const pat::Muon& muon) const {
  RawMuon r;
  r.pt = static_cast<float>(muon.polarP4().pt());
  r.eta = static_cast<float>(muon.polarP4().eta());
  r.phi = static_cast<float>(muon.polarP4().phi());
  r.mass = static_cast<float>(muon.polarP4().mass());
  r.dxy = static_cast<float>(muon.dB(pat::Muon::PV2D));
  r.dxy_error = static_cast<float>(muon.edB(pat::Muon::PV2D));
  r.normalizedChi2 = muon.globalTrack().isNonnull() ? static_cast<float>(muon.normChi2()) : kDefaultFloat;
  r.numberOfValidHits = muon.innerTrack().isNonnull() ? static_cast<int>(muon.numberOfValidHits()) : kDefaultInt;
  r.segmentCompatibility = static_cast<float>(muon.segmentCompatibility());
  r.caloCompatibility = muon.caloCompatibility();
  r.pfEcalEnergy = muon.pfEcalEnergy();
  r.type = muon.type();

  std::array<std::array<int, 4>, 3> m, h;
  muonHitMatch(muon, m, h);
  int* matches[3][4] = {{&r.n_matches_DT_1, &r.n_matches_DT_2, &r.n_matches_DT_3, &r.n_matches_DT_4},
                        {&r.n_matches_CSC_1, &r.n_matches_CSC_2, &r.n_matches_CSC_3, &r.n_matches_CSC_4},
                        {&r.n_matches_RPC_1, &r.n_matches_RPC_2, &r.n_matches_RPC_3, &r.n_matches_RPC_4}};
  int* hits[3][4] = {{&r.n_hits_DT_1, &r.n_hits_DT_2, &r.n_hits_DT_3, &r.n_hits_DT_4},
                     {&r.n_hits_CSC_1, &r.n_hits_CSC_2, &r.n_hits_CSC_3, &r.n_hits_CSC_4},
                     {&r.n_hits_RPC_1, &r.n_hits_RPC_2, &r.n_hits_RPC_3, &r.n_hits_RPC_4}};
  for (int d = 0; d < 3; ++d)
    for (int s = 0; s < 4; ++s) {
      *matches[d][s] = m[d][s];
      *hits[d][s] = h[d][s];
    }
  return r;
}

void TauParTv3Producer::produce(edm::Event& event, const edm::EventSetup&) {
  const Cache& cache = *globalCache();
  const auto& taus = event.get(tausToken_);
  const auto candsHandle = event.getHandle(candsToken_);
  const auto& cands = *candsHandle;
  const auto& electrons = event.get(electronsToken_);
  const auto& muons = event.get(muonsToken_);
  const auto& jets = event.get(jetsToken_);
  const auto& vertices = event.get(verticesToken_);
  const float rho = static_cast<float>(event.get(rhoToken_));
  const reco::Vertex* pv = vertices.empty() ? nullptr : &vertices.front();

  // selection on the tuple's float values
  std::vector<std::size_t> selected;
  for (std::size_t i = 0; i < taus.size(); ++i) {
    const auto& tau = taus[i];
    const float pt = static_cast<float>(tau.polarP4().pt()), eta = static_cast<float>(tau.polarP4().eta());
    const bool dmOk = std::find(decayModes_.begin(), decayModes_.end(), tau.decayMode()) != decayModes_.end();
    // Run 3 slimmedTaus also hold jet-seeded UTag taus (decayModeFindingNewDMs = -1, no HPS isolation)
    const bool hpsOk = !requireDMFinding_ ||
                       (tau.isTauIDAvailable("decayModeFindingNewDMs") && tau.tauID("decayModeFindingNewDMs") > 0.5f);
    if (pt >= minPt_ && pt < maxPt_ && eta >= -maxAbsEta_ && eta < maxAbsEta_ && dmOk && hpsOk)
      selected.push_back(i);
  }
  const std::size_t nTaus = selected.size();

  const auto& ns = cache.layout.nSlots;
  const auto& nf = cache.layout.nFeatures;
  cms::Ort::FloatArrays data(kNBlocks);
  for (std::size_t b = 0; b < kNBlocks; ++b)
    data[b].assign(nTaus * ns[b] * nf[b], 0.f);

  std::vector<float> dbgInputs, dbgTaus, dbgCands, dbgEles, dbgMus;

  if (nTaus > 0) {
    const edm::ProductID candsID = candsHandle.id();
    std::vector<std::tuple<float, float, float>> candKin(cands.size());
    for (std::size_t j = 0; j < cands.size(); ++j) {
      const auto& p4 = cands[j].polarP4();
      candKin[j] = {static_cast<float>(p4.pt()), static_cast<float>(p4.eta()), static_cast<float>(p4.phi())};
    }
    std::vector<RawCand> candCache(cands.size());
    std::vector<char> candFilled(cands.size(), 0);
    auto rawCand = [&](std::size_t j) -> const RawCand& {
      if (!candFilled[j]) {
        candCache[j] = fillCand(cands[j]);
        candFilled[j] = 1;
      }
      return candCache[j];
    };
    std::vector<RawElectron> rawEles;
    for (const auto& e : electrons)
      rawEles.push_back(fillElectron(e));
    std::vector<RawMuon> rawMus;
    for (const auto& m : muons)
      rawMus.push_back(fillMuon(m));

    auto candKinFn = [&](std::size_t j) { return candKin[j]; };
    auto eleKinFn = [&](std::size_t j) { return std::make_tuple(rawEles[j].pt, rawEles[j].eta, rawEles[j].phi); };
    auto muKinFn = [&](std::size_t j) { return std::make_tuple(rawMus[j].pt, rawMus[j].eta, rawMus[j].phi); };
    auto charged = [&](std::size_t j) { return cands[j].charge() != 0; };
    auto neutral = [&](std::size_t j) { return cands[j].charge() == 0; };
    auto all = [](std::size_t) { return true; };
    std::vector<double> ptBuf;

    GlobArray glob;
    CpfArray cpf;
    NpfArray npf;
    EleArray ele;
    MuArray mu;

    for (std::size_t n = 0; n < nTaus; ++n) {
      const pat::Tau& tau = taus[selected[n]];
      const RawTau rt = fillTau(tau, jets, pv, rho);

      std::vector<std::size_t> signalKeys, isoKeys, jetKeys;
      for (const auto& p : tau.signalCands())
        if (p.id() == candsID)
          signalKeys.push_back(p.key());
      for (const auto& p : tau.isolationCands())
        if (p.id() == candsID)
          isoKeys.push_back(p.key());
      if (rt.jet_index >= 0) {
        const pat::Jet& jet = jets[rt.jet_index];
        for (std::size_t d = 0; d < jet.numberOfDaughters(); ++d) {
          const auto p = jet.daughterPtr(d);
          if (p.id() == candsID)
            jetKeys.push_back(p.key());
        }
      }
      const auto lead = tau.leadChargedHadrCand();
      auto has = [](const std::vector<std::size_t>& v, std::size_t k) {
        return std::find(v.begin(), v.end(), k) != v.end();
      };
      auto candWithFlags = [&](std::size_t j) {
        RawCand c = rawCand(j);
        c.tauSignal = has(signalKeys, j);
        c.tauIso = has(isoKeys, j);
        c.tauLeadChargedHadrCand = sameCand(lead, candsID, j);
        c.jetDaughter = has(jetKeys, j);
        return c;
      };

      const auto selCpf = coneSelect(cands.size(), candKinFn, charged, rt, coneDR_, ns[kCpf], ptBuf);
      const auto selNpf = coneSelect(cands.size(), candKinFn, neutral, rt, coneDR_, ns[kNpf], ptBuf);
      const auto selEle = coneSelect(rawEles.size(), eleKinFn, all, rt, coneDR_, ns[kEle], ptBuf);
      const auto selMu = coneSelect(rawMus.size(), muKinFn, all, rt, coneDR_, ns[kMu], ptBuf);

      encodeGlob(rt, selCpf.nInCone, selNpf.nInCone, selEle.nInCone, selMu.nInCone, glob);
      write(glob, kGlob, &data[kGlob][n * nf[kGlob]]);
      for (std::size_t k = 0; k < selCpf.kept.size(); ++k) {
        encodeCpf(candWithFlags(selCpf.kept[k]), rt, cpf);
        write(cpf, kCpf, &data[kCpf][(n * ns[kCpf] + k) * nf[kCpf]]);
      }
      for (std::size_t k = 0; k < selNpf.kept.size(); ++k) {
        encodeNpf(candWithFlags(selNpf.kept[k]), rt, npf);
        write(npf, kNpf, &data[kNpf][(n * ns[kNpf] + k) * nf[kNpf]]);
      }
      for (std::size_t k = 0; k < selEle.kept.size(); ++k) {
        encodeEle(rawEles[selEle.kept[k]], rt, ele);
        write(ele, kEle, &data[kEle][(n * ns[kEle] + k) * nf[kEle]]);
      }
      for (std::size_t k = 0; k < selMu.kept.size(); ++k) {
        encodeMu(rawMus[selMu.kept[k]], rt, mu);
        write(mu, kMu, &data[kMu][(n * ns[kMu] + k) * nf[kMu]]);
      }

      if (storeDebug_) {
        const float slot = static_cast<float>(n);
        dbgInputs.push_back(static_cast<float>(selected[n]));
        for (std::size_t b = 0; b < kNBlocks; ++b) {
          const auto first = data[b].begin() + n * ns[b] * nf[b];
          dbgInputs.insert(dbgInputs.end(), first, first + ns[b] * nf[b]);
        }
        dbgTaus.push_back(static_cast<float>(selected[n]));
        append(rt, dbgTaus);
        auto inDebugCone = [&](float pt, float eta, float phi) {
          return pt > 0 && reco::deltaR2(eta, phi, rt.tau_eta, rt.tau_phi) < debugConeDR_ * debugConeDR_;
        };
        for (std::size_t j = 0; j < cands.size(); ++j) {
          const auto [pt, eta, phi] = candKin[j];
          if (!inDebugCone(pt, eta, phi))
            continue;
          dbgCands.push_back(slot);
          append(candWithFlags(j), dbgCands);
        }
        for (const auto& e : rawEles)
          if (inDebugCone(e.pt, e.eta, e.phi)) {
            dbgEles.push_back(slot);
            append(e, dbgEles);
          }
        for (const auto& m : rawMus)
          if (inDebugCone(m.pt, m.eta, m.phi)) {
            dbgMus.push_back(slot);
            append(m, dbgMus);
          }
      }
    }
  }

  const std::size_t nModels = cache.models.size();
  std::vector<cms::Ort::FloatArrays> outputs(nModels);
  if (nTaus > 0) {
    std::vector<std::vector<int64_t>> shapes;
    for (std::size_t b = 0; b < kNBlocks; ++b) {
      if (b == kGlob)
        shapes.push_back({static_cast<int64_t>(nTaus), static_cast<int64_t>(nf[b])});
      else
        shapes.push_back({static_cast<int64_t>(nTaus), static_cast<int64_t>(ns[b]), static_cast<int64_t>(nf[b])});
    }
    const std::vector<std::string> inputNames(kInputNames.begin(), kInputNames.end());
    for (std::size_t m = 0; m < nModels; ++m)
      outputs[m] = cache.models[m].ort->run(inputNames, data, shapes, {"prob", "charge_logits", "regression"}, nTaus);
  }

  auto out = std::make_unique<pat::TauCollection>(taus.begin(), taus.end());
  std::vector<int> slotOf(taus.size(), -1);
  for (std::size_t n = 0; n < nTaus; ++n)
    slotOf[selected[n]] = static_cast<int>(n);
  for (std::size_t m = 0; m < nModels; ++m) {
    const ModelInfo& model = cache.models[m];
    const std::string& prefix = model.prefix;
    const std::size_t nClasses = model.classes.size(), nCharge = model.chargeLabels.size();
    const std::size_t nComp = model.regrComponents.size();
    for (std::size_t i = 0; i < out->size(); ++i) {
      pat::Tau& tau = (*out)[i];
      const int n = slotOf[i];
      const float* prob = n >= 0 ? &outputs[m][0][n * nClasses] : nullptr;
      const float* charge = n >= 0 ? &outputs[m][1][n * nCharge] : nullptr;
      const float* regr = n >= 0 ? &outputs[m][2][n * nComp * 3] : nullptr;
      auto sum = [prob](const std::vector<std::size_t>& ids) {
        double s = 0;
        for (auto c : ids)
          s += prob[c];
        return s;
      };
      tau.addUserInt(prefix + ":evaluated", n >= 0);
      for (std::size_t c = 0; c < nClasses; ++c)
        tau.addUserFloat(prefix + ":prob_" + model.classes[c], prob ? prob[c] : -1.f);
      for (const auto& d : model.discriminants) {
        float value = -1.f;
        if (prob) {
          const double s = sum(d.signal), bkg = sum(d.background);
          if (s + bkg > 0)
            value = static_cast<float>(s / (s + bkg));
        }
        tau.addUserFloat(prefix + ":" + d.name, value);
      }
      for (std::size_t c = 0; c < nComp; ++c) {
        const float mean = regr ? regr[c * 3] : -1.f;
        const float qa = regr ? regr[c * 3 + 1] : -1.f, qb = regr ? regr[c * 3 + 2] : -1.f;
        const std::string base = prefix + ":regr_" + model.regrComponents[c] + "_";
        tau.addUserFloat(base + model.regrColumns[0], mean);
        tau.addUserFloat(base + model.regrColumns[1], std::min(qa, qb));
        tau.addUserFloat(base + model.regrColumns[2], std::max(qa, qb));
      }
      // pt(gen vis) / pt(reco): reco (px, py) scaled by the regression means
      float ptCorr = -1.f;
      if (regr && model.regrPx >= 0 && model.regrPy >= 0) {
        const double phi = static_cast<float>(tau.polarP4().phi());
        ptCorr = static_cast<float>(
            std::hypot(std::cos(phi) * regr[model.regrPx * 3], std::sin(phi) * regr[model.regrPy * 3]));
      }
      tau.addUserFloat(prefix + ":ptCorr", ptCorr);
      if (model.hasDM()) {
        // CMSSW.md section 7: P(DM) = P(tau+ DM) + P(tau- DM), predicted DM = argmax, charge from tau+ vs tau-
        int best = -1;
        double bestP = -1;
        for (std::size_t d = 0; d < kTauDMs.size(); ++d) {
          const double p = prob ? sum(model.dmClasses[d]) : -1.0;
          tau.addUserFloat(prefix + ":dm_prob_" + kTauDMs[d], static_cast<float>(p));
          if (prob && !model.dmClasses[d].empty() && p > bestP) {
            bestP = p;
            best = static_cast<int>(d);
          }
        }
        tau.addUserInt(prefix + ":decayMode", best >= 0 ? kTauDMsHPS[best] : -1);
        float pm = -1.f;
        if (prob) {
          const double plus = sum(model.tauPlus), minus = sum(model.tauMinus);
          if (plus + minus > 0)
            pm = static_cast<float>(plus / (plus + minus));
        }
        tau.addUserFloat(prefix + ":taupvstaum", pm);
        tau.addUserInt(prefix + ":charge", pm > 0.5f ? 1 : (pm >= 0.f && pm < 0.5f ? -1 : 0));
      }
      if (storeChargeLogits_)
        for (std::size_t c = 0; c < nCharge; ++c)
          tau.addUserFloat(prefix + ":charge_" + model.chargeLabels[c], charge ? charge[c] : -1.f);
    }
  }
  event.put(std::move(out));

  if (storeDebug_) {
    for (std::size_t m = 0; m < nModels; ++m) {
      std::vector<float> dbgOutputs;
      for (std::size_t n = 0; n < nTaus; ++n) {
        dbgOutputs.push_back(static_cast<float>(selected[n]));
        for (std::size_t k = 0; k < 3; ++k) {
          const std::size_t len = outputs[m][k].size() / nTaus;
          dbgOutputs.insert(dbgOutputs.end(), outputs[m][k].begin() + n * len, outputs[m][k].begin() + (n + 1) * len);
        }
      }
      event.put(std::make_unique<std::vector<float>>(std::move(dbgOutputs)), "outputs" + std::to_string(m));
    }
    event.put(std::make_unique<std::vector<float>>(std::move(dbgInputs)), "inputs");
    event.put(std::make_unique<std::vector<float>>(std::move(dbgTaus)), "rawTaus");
    event.put(std::make_unique<std::vector<float>>(std::move(dbgCands)), "rawCands");
    event.put(std::make_unique<std::vector<float>>(std::move(dbgEles)), "rawElectrons");
    event.put(std::make_unique<std::vector<float>>(std::move(dbgMus)), "rawMuons");
  }
}

DEFINE_FWK_MODULE(TauParTv3Producer);
