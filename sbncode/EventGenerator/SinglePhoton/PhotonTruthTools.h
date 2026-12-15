////////////////////////////////////////////////////////////////////////
/// \file   PhotonTruthTools.h
/// \brief  MCTruth helpers: decay pi0s to two photons, delete or count photons.
///
/// Ported from the MicroBooNE implementation (L. Hagaman, E. Yandel;
/// uboone/ubsim PR #17), with a seeded CLHEP engine and unique photon
/// track IDs.
////////////////////////////////////////////////////////////////////////

#ifndef SBNCODE_EVENTGENERATOR_SINGLEPHOTON_PHOTONTRUTHTOOLS_H
#define SBNCODE_EVENTGENERATOR_SINGLEPHOTON_PHOTONTRUTHTOOLS_H

#include "nusimdata/SimulationBase/MCParticle.h"
#include "nusimdata/SimulationBase/MCTruth.h"

#include "CLHEP/Random/RandFlat.h"
#include "CLHEP/Random/RandomEngine.h"

#include "TLorentzVector.h"
#include "TVector3.h"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace sbn::singlephoton {

  // genie::GHepStatus_t
  constexpr int kStableFinalState = 1;
  constexpr int kDecayedState = 3;

  constexpr int kPdgPhoton = 22;
  constexpr int kPdgPi0 = 111;

  /// PDG nuclear codes are 10LZZZAAAI.
  inline bool IsNucleusPdg(int pdg) { return pdg >= 1000000000; }

  /// Copy origin, generator info and neutrino from `in` to `out`; call
  /// after adding particles to `out`.
  inline void CopyTruthHeader(simb::MCTruth const& in, simb::MCTruth& out)
  {
    out.SetOrigin(in.Origin());
    simb::MCGeneratorInfo const& gen = in.GeneratorInfo();
    out.SetGeneratorInfo(gen.generator, gen.generatorVersion, gen.generatorConfig);
    if (!in.NeutrinoSet()) return;
    simb::MCNeutrino const& nu = in.GetNeutrino();
    // SetNeutrino rebuilds from the neutrino and lepton, which are unchanged.
    out.SetNeutrino(nu.CCNC(),
                    nu.Mode(),
                    nu.InteractionType(),
                    nu.Target(),
                    nu.HitNuc(),
                    nu.HitQuark(),
                    nu.W(),
                    nu.X(),
                    nu.Y(),
                    nu.QSqr());
  }

  inline bool IsFinalStatePhoton(simb::MCParticle const& p)
  {
    return p.PdgCode() == kPdgPhoton && p.StatusCode() == kStableFinalState;
  }

  /// Mother of `p` by track ID, or nullptr. GENIE2ART uses GHep indices as
  /// track IDs, so this follows GENIE's parentage.
  inline simb::MCParticle const* FindMother(simb::MCTruth const& truth, simb::MCParticle const& p)
  {
    for (int j = 0; j < truth.NParticles(); ++j) {
      simb::MCParticle const& m = truth.GetParticle(j);
      if (m.TrackId() == p.Mother()) return &m;
    }
    return nullptr;
  }

  inline bool IsPi0Daughter(simb::MCTruth const& truth, simb::MCParticle const& p)
  {
    simb::MCParticle const* m = FindMother(truth, p);
    return m && m->PdgCode() == kPdgPi0;
  }

  /// GENIE assigns nuclear de-excitation photons to the target nucleus.
  inline bool IsNuclearPhoton(simb::MCTruth const& truth, simb::MCParticle const& p)
  {
    simb::MCParticle const* m = FindMother(truth, p);
    return m && IsNucleusPdg(m->PdgCode());
  }

  enum class PhotonCount { kPi0Only, kAll, kNonNuclear };

  /// Copy of `p` with a new status and extra daughters (no status setter).
  inline simb::MCParticle WithStatus(simb::MCParticle const& p,
                                     int status,
                                     std::vector<int> const& extraDaughters = {})
  {
    simb::MCParticle out(p.TrackId(), p.PdgCode(), p.Process(), p.Mother(), p.Mass(), status);
    for (unsigned int i = 0; i < p.NumberTrajectoryPoints(); ++i)
      out.AddTrajectoryPoint(p.Position(i), p.Momentum(i));
    for (int i = 0; i < p.NumberDaughters(); ++i)
      out.AddDaughter(p.Daughter(i));
    for (int d : extraDaughters)
      out.AddDaughter(d);
    out.SetGvtx(p.GetGvtx());
    out.SetRescatter(p.Rescatter());
    out.SetWeight(p.Weight());
    out.SetPolarization(p.Polarization());
    out.SetEndProcess(p.EndProcess());
    return out;
  }

  /// Decay each status-1 pi0 isotropically to two photons (no Dalitz).
  /// The pi0 is kept with status 3 so LArG4 skips it. Returns the count.
  inline unsigned int DecayPi0sToTwoPhotons(simb::MCTruth const& in,
                                            simb::MCTruth& out,
                                            CLHEP::HepRandomEngine& engine)
  {
    CLHEP::RandFlat flat(engine);

    int nextTrackId = 0;
    for (int i = 0; i < in.NParticles(); ++i)
      nextTrackId = std::max(nextTrackId, in.GetParticle(i).TrackId() + 1);

    unsigned int nDecayed = 0;
    for (int i = 0; i < in.NParticles(); ++i) {
      simb::MCParticle const& p = in.GetParticle(i);

      if (p.PdgCode() != kPdgPi0 || p.StatusCode() != kStableFinalState) {
        out.Add(p);
        continue;
      }

      int const id1 = nextTrackId++;
      int const id2 = nextTrackId++;

      TLorentzVector const& x = p.Position();
      TLorentzVector const& P = p.Momentum();
      double const m = P.M(); // photons then sum exactly to P

      double const cosTheta = flat.fire(-1., 1.);
      double const sinTheta = std::sqrt(std::max(0., 1. - cosTheta * cosTheta));
      double const phi = flat.fire(0., 2. * M_PI);
      double const e = 0.5 * m;
      TVector3 const dir(sinTheta * std::cos(phi), sinTheta * std::sin(phi), cosTheta);

      TLorentzVector p1(e * dir, e);
      TLorentzVector p2(-e * dir, e);
      TVector3 const boost = P.BoostVector();
      p1.Boost(boost);
      p2.Boost(boost);

      out.Add(WithStatus(p, kDecayedState, {id1, id2}));

      for (auto const& [id, mom] : {std::pair{id1, p1}, std::pair{id2, p2}}) {
        simb::MCParticle gamma(id, kPdgPhoton, "primary", p.TrackId(), 0.0, kStableFinalState);
        gamma.AddTrajectoryPoint(x, mom);
        gamma.SetGvtx(p.GetGvtx());
        out.Add(gamma);
      }
      ++nDecayed;
    }

    CopyTruthHeader(in, out);
    return nDecayed;
  }

  /// Delete one random final-state photon (optionally only pi0 daughters).
  /// Returns its index in `in`, or -1 if there was no candidate.
  inline int DeleteOneRandomPhoton(simb::MCTruth const& in,
                                   simb::MCTruth& out,
                                   CLHEP::HepRandomEngine& engine,
                                   bool onlyFromPi0 = false)
  {
    std::vector<int> candidates;
    for (int i = 0; i < in.NParticles(); ++i) {
      simb::MCParticle const& p = in.GetParticle(i);
      if (!IsFinalStatePhoton(p)) continue;
      if (onlyFromPi0 && !IsPi0Daughter(in, p)) continue;
      candidates.push_back(i);
    }

    int deleted = -1;
    if (!candidates.empty()) {
      CLHEP::RandFlat flat(engine);
      deleted = candidates[flat.fireInt(static_cast<long>(candidates.size()))];
    }

    for (int i = 0; i < in.NParticles(); ++i)
      if (i != deleted) out.Add(in.GetParticle(i));

    CopyTruthHeader(in, out);
    return deleted;
  }

  inline unsigned int CountFinalStatePhotons(simb::MCTruth const& truth, PhotonCount mode)
  {
    unsigned int n = 0;
    for (int i = 0; i < truth.NParticles(); ++i) {
      simb::MCParticle const& p = truth.GetParticle(i);
      if (!IsFinalStatePhoton(p)) continue;
      if (mode == PhotonCount::kPi0Only && !IsPi0Daughter(truth, p)) continue;
      if (mode == PhotonCount::kNonNuclear && IsNuclearPhoton(truth, p)) continue;
      ++n;
    }
    return n;
  }

} // namespace sbn::singlephoton

#endif // SBNCODE_EVENTGENERATOR_SINGLEPHOTON_PHOTONTRUTHTOOLS_H
