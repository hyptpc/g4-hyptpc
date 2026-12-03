// -*- C++ -*-

#include "SteppingAction.hh"

#include <cmath>
#include <unordered_map>

#include <G4Element.hh>
#include <G4Material.hh>
#include <G4PhysicalConstants.hh>
#include <G4LogicalVolume.hh>
#include <G4ParticleDefinition.hh>
#include <G4ParticleTypes.hh>
#include <G4SteppingManager.hh>
#include <G4Step.hh>
#include <G4StepPoint.hh>
#include <G4Track.hh>
#include <G4TrackStatus.hh>
#include <G4VPhysicalVolume.hh>
#include <G4RunManager.hh> 

#include "ConfMan.hh"
#include "PrintHelper.hh"
#include "AnaManager.hh"
#include "PrimaryGeneratorAction.hh"

namespace
{
auto& gAnaMan = AnaManager::GetInstance();
const auto& gConf = ConfMan::GetInstance();

// Reaction weight per unit length for a K-p reaction in the given material,
// expressed as LH2-equivalent density (proton count * m_H), so that pure LH2
// gives exactly its mass density and the Combine thickness gate is unchanged.
// Free protons (H) count 1; protons bound in a nucleus of mass number A are
// scaled by A^(kFrameNuclearAlpha-1) (1 = plain proton count).
constexpr G4double kFrameNuclearAlpha = 1.0;

G4double
ProtonEquivalentDensity(const G4Material* material)
{
  static std::unordered_map<const G4Material*, G4double> cache;
  auto itr = cache.find(material);
  if (itr != cache.end()) return itr->second;

  static const G4double proton_mass_unit =
    1.008*CLHEP::g/CLHEP::mole / CLHEP::Avogadro;

  const auto n_atoms = material->GetVecNbOfAtomsPerVolume();
  G4double density = 0.;
  for (std::size_t i = 0; i < material->GetNumberOfElements(); ++i) {
    const auto element = material->GetElement(i);
    const G4int z = element->GetZasInt();
    const G4double factor =
      (z == 1) ? 1.0 : z * std::pow(element->GetN(), kFrameNuclearAlpha - 1.0);
    density += n_atoms[i] * factor * proton_mass_unit;
  }
  G4cout << "[SteppingAction] " << material->GetName()
         << " : mass density = "
         << material->GetDensity()/(CLHEP::g/CLHEP::cm3)
         << " g/cm3, proton-equivalent density = "
         << density/(CLHEP::g/CLHEP::cm3)
         << " g/cm3 (alpha = " << kFrameNuclearAlpha << ")" << G4endl;
  cache[material] = density;
  return density;
}
}

//_____________________________________________________________________________
SteppingAction::SteppingAction()
  : G4UserSteppingAction()
{
}

//_____________________________________________________________________________
SteppingAction::~SteppingAction()
{
}

//_____________________________________________________________________________
void
SteppingAction::UserSteppingAction(const G4Step* theStep)
{
  static const G4bool KillStepInIron = gConf.Get<G4bool>("KillStepInIron");

  auto theTrack        = theStep->GetTrack();
  auto theParticle     = theTrack->GetParticleDefinition();
  auto particleName    = theParticle->GetParticleName();
  auto particlePdgCode = theParticle->GetPDGEncoding();
  auto prePoint        = theStep->GetPreStepPoint();
  auto prePV           = prePoint->GetPhysicalVolume();
  auto prePVName       = prePV->GetName();
  auto postPoint       = theStep->GetPostStepPoint();
  auto theProcess      = postPoint->GetProcessDefinedStep()->GetProcessName();
  auto stepLength      = theTrack->GetStepLength();
  G4ThreeVector stepMiddlePosition = (prePoint->GetPosition() + postPoint->GetPosition())/2.0;
  G4ParticleTable* particleTable   = G4ParticleTable::GetParticleTable();

  // for debug
  // if (prePoint->GetStepStatus() == fGeomBoundary) {
  //   G4cout << "!!! VISUAL DEBUG: " << particleName
  //            << " ENTERED -> " << prePVName
  //            << " (TrackID: " << theTrack->GetTrackID() << ")" << G4endl;
  // }

  // Register gun primaries by Geant4 track ID (ParentID==0 and listed PDG).
  // Before path collection so Combine beam steps can gate on IsPrimaryTrackID.
  PrimaryGeneratorAction* generatorAction =
    (PrimaryGeneratorAction*) G4RunManager::GetRunManager()->GetUserPrimaryGeneratorAction();
  if (theTrack->GetParentID() == 0) {
    for (G4int i = 0; i < MaxPrimaryParticle; ++i) {
      if (particlePdgCode == generatorAction->m_primary_pdg[i]) {
        gAnaMan.RegisterPrimaryTrackID(theTrack->GetTrackID());
        break;
      }
    }
  }

  // Effective thickness / frame path: FirstGenerator primary track
  // (Combine reaction gate and non-Combine diagnostics both use these).
  if (prePVName == "TargetPV" ||
      prePVName == "TargetKaptonPV" ||
      prePVName == "TargetAlPV" ||
      prePVName == "TargetMylarPV" ||
      prePVName == "TargetGFRPPV" ||
      prePVName == "TargetG10TopPV" ||
      prePVName == "TargetG10BottomPV") {
    const G4bool is_beam =
      gAnaMan.GetNextGenerator() == gAnaMan.GetFirstGenerator() &&
      gAnaMan.IsPrimaryTrackID(theTrack->GetTrackID());
    if (is_beam) {
      const G4int volume_id = prePV->GetCopyNo();
      if (gConf.GetOrDefault<G4bool>("IncludeTargetFrame", false)) {
        const auto density = ProtonEquivalentDensity(
          prePV->GetLogicalVolume()->GetMaterial());
        const auto areal_density =
          density * stepLength / (CLHEP::g / CLHEP::cm2);
        gAnaMan.AddReactionPathSegment(volume_id,
                                       prePoint->GetPosition(),
                                       postPoint->GetPosition(),
                                       stepLength, areal_density,
                                       prePoint->GetMomentum(),
                                       postPoint->GetMomentum());
      }

      if (volume_id == 1000) {
        G4double effective_thickness = gAnaMan.GetEffectiveThickness();
        if (effective_thickness == -1.0) gAnaMan.SetEffectiveThickness(stepLength);
        else gAnaMan.SetEffectiveThickness((G4double) effective_thickness + stepLength);
      }
    }
  }

  // Tag focus-particle Decay: mother TrackID is the focus parent for TPC matching.
  // Accept primary focus (ParentID==0) or a child of a registered primary (e.g. 7205 Σ0→Λ).
  // If the decay vertex is inside HTOF, record the first secondary PDG as decay_particle_code.
  {
    G4int generator = gAnaMan.GetNextGenerator();
    G4String focus_name = gAnaMan.GetFocusParticle(generator);
    if (theProcess == "Decay" && focus_name != "none" && particleName == focus_name) {
      const G4int parent_id = theTrack->GetParentID();
      const G4bool in_lineage =
        (parent_id == 0) || gAnaMan.IsPrimaryTrackID(parent_id);
      if (in_lineage) {
        gAnaMan.SetFocusParentID(theTrack->GetTrackID());
        if (gAnaMan.IsInsideHtof(stepMiddlePosition)) {
          const std::vector<const G4Track*>* secTracks =
            theStep->GetSecondaryInCurrentStep();
          if (secTracks && !secTracks->empty() && (*secTracks)[0]->GetDefinition()) {
            gAnaMan.SetDecayParticleCode(
              (*secTracks)[0]->GetDefinition()->GetPDGEncoding());
          }
        }
      }
    }
  }

  // SEC truth: only when the dying mother is a registered primary track.
  if (theTrack->GetTrackStatus() == fStopAndKill &&
      gAnaMan.IsPrimaryTrackID(theTrack->GetTrackID())) {
    const std::vector<const G4Track*>* secTracks = theStep->GetSecondaryInCurrentStep();
    if (secTracks && !secTracks->empty()) {
      for (const auto& secTrack : *secTracks) {
        if (secTrack->GetCreatorProcess()) {
          G4int motherPdgCode = particlePdgCode;
          G4int daughterPdgCode = secTrack->GetDefinition()->GetPDGEncoding();
          G4int motherTrackID = theTrack->GetTrackID();
          G4int daughterTrackID = secTrack->GetTrackID();
          G4ThreeVector mom_se = secTrack->GetMomentum();
          G4LorentzVector v_se(secTrack->GetPosition(), 0);
          const G4double daughterMass = secTrack->GetDefinition()->GetPDGMass();
          G4LorentzVector p_se(mom_se,
                               std::sqrt(std::pow(daughterMass, 2)
                                         + std::pow(mom_se.mag(), 2)));

          gAnaMan.SetSecondaryVertex(daughterPdgCode, motherPdgCode, p_se, v_se,
                                     daughterTrackID, motherTrackID);
        } else {
          G4cout << "Secondary particle has no creator process!" << G4endl;
        }
      }
    }
  }

#ifdef DEBUG
  PrintHelper helper(3, std::ios::fixed, G4cout);
  auto time = prePoint->GetGlobalTime();
  auto track_id = theTrack->GetTrackID();
  std::stringstream particle_ss;
  particle_ss << particleName << "(" << track_id << ") ";
  if(theProcess != "eIoni" &&
     theProcess != "hIoni" &&
     theProcess != "msc" &&
     theProcess != "eBeam" &&
     theProcess != "Transportation"){
    G4cout << "   " << time/CLHEP::ns << " ns : "
	   << particle_ss.str() << theProcess << G4endl;
  }

  auto secondary = theStep->GetSecondaryInCurrentStep();
  for(const auto& s : *secondary){
    auto particle = s->GetDefinition();
    auto name = particle->GetParticleName();
    // auto type = particle->GetParticleType();
    if(true
       || (particleName == "lambda" && name == "proton")){
      G4cout << "   " << particle_ss.str() << "\tP" << prePoint->GetMomentum()
	     << " X" << prePoint->GetPosition()
	     << "\t-> " << name << " P" << s->GetMomentum() << G4endl;
    }
  }

  if(false
     && particleName == "proton"){
    auto preMaterial = prePoint->GetMaterial();
    G4double edep = theStep->GetTotalEnergyDeposit();
    G4cout << "   " << particleName << " " << theProcess
	   << " " << theTrack->GetTrackStatus()
	   << " " << preMaterial->GetName()
	   << " x=" << prePoint->GetPosition()
	   << " p=" << prePoint->GetMomentum()
	   << " edep=" << edep
	   << G4endl;
  }
#endif

  if(KillStepInIron){
    auto preMaterial = prePoint->GetMaterial();
    if(preMaterial->GetName() == "Iron"){
      theTrack->SetTrackStatus(fStopAndKill);
      return;
    }
  }

  if(particleName == "e-" || particleName == "e+"){
    theTrack->SetTrackStatus(fStopAndKill);
    return;
  }

  // if(prePVName.contains("Coil") || prePVName.contains("Guard")){
  //   theTrack->SetTrackStatus(fStopAndKill);
  //   return;
  // }
}
