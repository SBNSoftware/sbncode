////////////////////////////////////////////////////////////////////////
/// \file   DeletePi0Photon_module.cc
/// \brief  Single-photon training samples: decays generator-level pi0s,
///         deletes one photon and optionally filters on the photon count.
///
/// Runs after GENIEGen (relabelled, e.g. "rawgenerator") and re-publishes
/// its products under this module's label so downstream stages run
/// unchanged. The input label must be dropped on output, or larg4Main
/// simulates both interactions. GTruth, MCFlux and MCNeutrino still
/// describe the unmodified interaction.
////////////////////////////////////////////////////////////////////////

#include "sbncode/EventGenerator/SinglePhoton/PhotonTruthTools.h"

#include "art/Framework/Core/EDFilter.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Run.h"
#include "art/Framework/Principal/SubRun.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art/Persistency/Common/PtrMaker.h"
#include "canvas/Persistency/Common/Assns.h"
#include "canvas/Persistency/Common/Ptr.h"
#include "canvas/Persistency/Common/FindOneP.h"
#include "canvas/Utilities/InputTag.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"
#include "messagefacility/MessageLogger/MessageLogger.h"
#include "nurandom/RandomUtils/NuRandomService.h"

#include "larcore/Geometry/Geometry.h"
#include "larcoreobj/SummaryData/POTSummary.h"
#include "larcoreobj/SummaryData/RunData.h"
#include "lardataobj/Simulation/BeamGateInfo.h"
#include "nusimdata/SimulationBase/GTruth.h"
#include "nusimdata/SimulationBase/MCFlux.h"
#include "nusimdata/SimulationBase/MCTruth.h"

#include "dk2nu/tree/NuChoice.h"
#include "dk2nu/tree/dk2nu.h"

#include "CLHEP/Random/RandomEngine.h"

#include <memory>
#include <string>
#include <vector>

namespace sbn {

  class DeletePi0Photon : public art::EDFilter {
  public:
    explicit DeletePi0Photon(fhicl::ParameterSet const& p);

    bool filter(art::Event& e) override;
    bool beginRun(art::Run& r) override;
    bool endSubRun(art::SubRun& sr) override;
    void endJob() override;

  private:
    art::InputTag const fInputTag;
    bool const fDecayPi0s;
    bool const fDeletePhoton;
    bool const fOnlyDeletePi0Photons;
    singlephoton::PhotonCount const fCountPhotons;
    int const fRequiredNPhotons;
    bool const fForwardDk2Nu;
    bool const fVerbose;

    CLHEP::HepRandomEngine& fEngine;

    unsigned long fNEvents = 0;
    unsigned long fNPassed = 0;
    unsigned long fNPi0sDecayed = 0;
    unsigned long fNPhotonsDeleted = 0;
    unsigned long fNRejectedNonPi0 = 0;
  };

} // namespace sbn

//------------------------------------------------------------------------------
namespace {

  sbn::singlephoton::PhotonCount ParsePhotonCount(std::string const& s)
  {
    using sbn::singlephoton::PhotonCount;
    if (s == "pi0") return PhotonCount::kPi0Only;
    if (s == "all") return PhotonCount::kAll;
    if (s == "nonnuclear") return PhotonCount::kNonNuclear;
    throw cet::exception("DeletePi0Photon")
      << "CountPhotons must be \"pi0\", \"all\" or \"nonnuclear\", not \"" << s << "\".\n";
  }

} // namespace

//------------------------------------------------------------------------------
sbn::DeletePi0Photon::DeletePi0Photon(fhicl::ParameterSet const& p)
  : EDFilter{p}
  , fInputTag{p.get<art::InputTag>("InputLabel")}
  , fDecayPi0s{p.get<bool>("DecayPi0s", true)}
  , fDeletePhoton{p.get<bool>("DeletePhoton", true)}
  , fOnlyDeletePi0Photons{p.get<bool>("OnlyDeletePi0Photons", false)}
  , fCountPhotons{ParsePhotonCount(
      p.get<std::string>("CountPhotons", fOnlyDeletePi0Photons ? "pi0" : "all"))}
  , fRequiredNPhotons{p.get<int>("RequiredNPhotons", -1)}
  , fForwardDk2Nu{p.get<bool>("ForwardDk2Nu", false)}
  , fVerbose{p.get<bool>("Verbose", false)}
  , fEngine(art::ServiceHandle<rndm::NuRandomService>()->registerAndSeedEngine(
      createEngine(0, "HepJamesRandom", "deletepi0photon"),
      "HepJamesRandom",
      "deletepi0photon",
      p,
      "Seed"))
{
  // GENIE does not decay pi0s, so there would be nothing to delete.
  if (fDeletePhoton && fOnlyDeletePi0Photons && !fDecayPi0s)
    throw cet::exception("DeletePi0Photon")
      << "OnlyDeletePi0Photons requires DecayPi0s: true (GENIE does not decay pi0s).\n";

  produces<std::vector<simb::MCTruth>>();
  produces<std::vector<simb::MCFlux>>();
  produces<std::vector<simb::GTruth>>();
  produces<art::Assns<simb::MCTruth, simb::MCFlux>>();
  produces<art::Assns<simb::MCTruth, simb::GTruth>>();
  produces<std::vector<sim::BeamGateInfo>>();
  produces<sumdata::POTSummary, art::InSubRun>();
  produces<sumdata::RunData, art::InRun>();

  if (fForwardDk2Nu) {
    produces<std::vector<bsim::Dk2Nu>>();
    produces<std::vector<bsim::NuChoice>>();
    produces<art::Assns<simb::MCTruth, bsim::Dk2Nu>>();
    produces<art::Assns<simb::MCTruth, bsim::NuChoice>>();
  }
}

//------------------------------------------------------------------------------
namespace {

  /// Copy the T associated with each input MCTruth, in MCTruth order
  /// (CAFMaker indexes MCFlux and Dk2Nu by MCTruth position).
  template <typename T, typename H>
  void CopyAssociated(art::Event& e,
                      H const& inTruthH,
                      art::InputTag const& tag,
                      art::PtrMaker<simb::MCTruth> const& truthPtr,
                      std::vector<T>& outCol,
                      art::Assns<simb::MCTruth, T>& outAssn,
                      char const* what)
  {
    art::FindOneP<T> const fop(inTruthH, e, tag);
    art::PtrMaker<T> const makePtr{e};
    for (std::size_t i = 0; i < inTruthH->size(); ++i) {
      art::Ptr<T> const& in = fop.at(i);
      if (in.isNull())
        throw cet::exception("DeletePi0Photon")
          << "MCTruth #" << i << " from '" << tag.encode() << "' has no associated " << what
          << ".\n";
      outCol.push_back(*in);
      outAssn.addSingle(truthPtr(i), makePtr(outCol.size() - 1));
    }
  }

} // namespace

//------------------------------------------------------------------------------
bool sbn::DeletePi0Photon::filter(art::Event& e)
{
  ++fNEvents;

  auto const inTruthH = e.getValidHandle<std::vector<simb::MCTruth>>(fInputTag);

  // CAFMaker needs the Dk2Nu products of dk2nu fluxes (e.g. SBND G4BNB).
  if (!fForwardDk2Nu && e.getHandle<std::vector<bsim::Dk2Nu>>(fInputTag))
    throw cet::exception("DeletePi0Photon")
      << "Input '" << fInputTag.encode() << "' has bsim::Dk2Nu products (dk2nu flux) but "
      << "ForwardDk2Nu is false; set ForwardDk2Nu: true.\n";

  auto outTruth = std::make_unique<std::vector<simb::MCTruth>>();
  outTruth->reserve(inTruthH->size());

  unsigned int nPhotons = 0;
  unsigned int nPi0Photons = 0;
  for (std::size_t i = 0; i < inTruthH->size(); ++i) {
    simb::MCTruth truth = (*inTruthH)[i];

    if (fDecayPi0s) {
      simb::MCTruth decayed;
      fNPi0sDecayed += singlephoton::DecayPi0sToTwoPhotons(truth, decayed, fEngine);
      truth = std::move(decayed);
    }

    if (fDeletePhoton) {
      simb::MCTruth deleted;
      int const idx =
        singlephoton::DeleteOneRandomPhoton(truth, deleted, fEngine, fOnlyDeletePi0Photons);
      if (idx >= 0) {
        ++fNPhotonsDeleted;
        if (fVerbose) {
          auto const& g = truth.GetParticle(idx);
          mf::LogInfo("DeletePi0Photon")
            << "Event " << e.id() << " MCTruth #" << i << ": deleted photon track ID "
            << g.TrackId() << " (mother " << g.Mother() << ", E = " << g.E() << " GeV)";
        }
      }
      truth = std::move(deleted);
    }

    nPhotons += singlephoton::CountFinalStatePhotons(truth, fCountPhotons);
    nPi0Photons += singlephoton::CountFinalStatePhotons(truth, singlephoton::PhotonCount::kPi0Only);
    outTruth->push_back(std::move(truth));
  }

  art::PtrMaker<simb::MCTruth> const truthPtr{e};

  auto outFlux = std::make_unique<std::vector<simb::MCFlux>>();
  auto outFluxAssn = std::make_unique<art::Assns<simb::MCTruth, simb::MCFlux>>();
  CopyAssociated(e, inTruthH, fInputTag, truthPtr, *outFlux, *outFluxAssn, "MCFlux");

  auto outGTruth = std::make_unique<std::vector<simb::GTruth>>();
  auto outGTruthAssn = std::make_unique<art::Assns<simb::MCTruth, simb::GTruth>>();
  CopyAssociated(e, inTruthH, fInputTag, truthPtr, *outGTruth, *outGTruthAssn, "GTruth");

  auto outGates = std::make_unique<std::vector<sim::BeamGateInfo>>(
    *e.getValidHandle<std::vector<sim::BeamGateInfo>>(fInputTag));

  e.put(std::move(outTruth));
  e.put(std::move(outFlux));
  e.put(std::move(outGTruth));
  e.put(std::move(outFluxAssn));
  e.put(std::move(outGTruthAssn));
  e.put(std::move(outGates));

  if (fForwardDk2Nu) {
    auto outDk2Nu = std::make_unique<std::vector<bsim::Dk2Nu>>();
    auto outDk2NuAssn = std::make_unique<art::Assns<simb::MCTruth, bsim::Dk2Nu>>();
    CopyAssociated(e, inTruthH, fInputTag, truthPtr, *outDk2Nu, *outDk2NuAssn, "Dk2Nu");

    auto outNuChoice = std::make_unique<std::vector<bsim::NuChoice>>();
    auto outNuChoiceAssn = std::make_unique<art::Assns<simb::MCTruth, bsim::NuChoice>>();
    CopyAssociated(
      e, inTruthH, fInputTag, truthPtr, *outNuChoice, *outNuChoiceAssn, "NuChoice");

    e.put(std::move(outDk2Nu));
    e.put(std::move(outNuChoice));
    e.put(std::move(outDk2NuAssn));
    e.put(std::move(outNuChoiceAssn));
  }

  if (fRequiredNPhotons < 0) {
    ++fNPassed;
    return true;
  }

  auto const nRequired = static_cast<unsigned int>(fRequiredNPhotons);
  if (nPhotons == nRequired) {
    ++fNPassed;
    return true;
  }

  // Rejected only for non-pi0 photons (e.g. from eta or omega decays).
  if (nPi0Photons == nRequired) {
    ++fNRejectedNonPi0;
    if (fVerbose)
      mf::LogInfo("DeletePi0Photon") << "Event " << e.id() << " rejected: " << nPhotons
                                     << " counted photons, " << nPi0Photons << " from pi0s";
  }
  return false;
}

//------------------------------------------------------------------------------
bool sbn::DeletePi0Photon::beginRun(art::Run& r)
{
  art::ServiceHandle<geo::Geometry const> geo;
  r.put(std::make_unique<sumdata::RunData>(geo->DetectorName()), art::fullRun());
  return true;
}

//------------------------------------------------------------------------------
bool sbn::DeletePi0Photon::endSubRun(art::SubRun& sr)
{
  // GENIEGen writes its POTSummary in endSubRun, so it must run first.
  auto const pot = sr.getHandle<sumdata::POTSummary>(fInputTag);
  if (!pot)
    throw cet::exception("DeletePi0Photon")
      << "No sumdata::POTSummary found under '" << fInputTag.encode()
      << "' in endSubRun. Is this module after the generator in the path?\n";
  sr.put(std::make_unique<sumdata::POTSummary>(*pot), art::subRunFragment());
  return true;
}

//------------------------------------------------------------------------------
void sbn::DeletePi0Photon::endJob()
{
  mf::LogInfo("DeletePi0Photon")
    << "Summary:"
    << "\n  events read:                         " << fNEvents
    << "\n  pi0s decayed:                        " << fNPi0sDecayed
    << "\n  photons deleted:                     " << fNPhotonsDeleted
    << "\n  rejected only for non-pi0 photons:   " << fNRejectedNonPi0
    << "\n  events passed (RequiredNPhotons = " << fRequiredNPhotons << "): " << fNPassed;
}

DEFINE_ART_MODULE(sbn::DeletePi0Photon)
