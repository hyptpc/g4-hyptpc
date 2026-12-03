// -*- C++ -*-

#include "BeamMan.hh"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <sstream>
#include <vector>

#include <CLHEP/Units/SystemOfUnits.h>
#include <G4ThreeVector.hh>
#include <Randomize.hh>

#include <TFile.h>
#include <TTree.h>

#include "ConfMan.hh"
#include "DCGeomMan.hh"
#include "FuncName.hh"
#include "PrintHelper.hh"

//_____________________________________________________________________________
void
BeamInfo::Print() const
{
  PrintHelper helper(4, std::ios::fixed, G4cout);
  G4cout << "   BeamInfo : "
         << "pos=" << pos << ",  "
         << "mom=" << mom << G4endl;
}

//_____________________________________________________________________________
BeamMan::BeamMan()
  : m_is_ready(false),
    m_file_name(),
    m_file(),
    m_param_array(),
    m_n_param()
{
}

//_____________________________________________________________________________
BeamMan::~BeamMan()
{
}

//_____________________________________________________________________________
G4bool
BeamMan::Initialize()
{
  const auto& gConf = ConfMan::GetInstance();
  const auto& gGeom = DCGeomMan::GetInstance();
  const G4double p0 = gConf.Get<G4double>("BeamMom");

  if(m_file_name.empty())
    return true;

  m_file = new TFile(m_file_name);
  if(!m_file->IsOpen())
    return false;

  m_param_array.clear();
  BeamInfo beam;

  // K18Tracking output (tree "k18")
  if(auto k18 = dynamic_cast<TTree*>(m_file->Get("k18"))){
    // start plane in the analyzer (BcOut) frame [mm]; xout/yout are at its z = 0, x(z) = xout + uout*z,
    // and z_sim = z_analyzer + 150.071 (BH2 -745.7 -> -595.6, target -293.1 -> -143)
    const G4double start_pos = -900.;
    std::vector<Double_t> *px = nullptr, *py = nullptr, *pz = nullptr;
    std::vector<Double_t> *xout = nullptr, *yout = nullptr, *uout = nullptr, *vout = nullptr;
    k18->SetBranchAddress("px", &px);
    k18->SetBranchAddress("py", &py);
    k18->SetBranchAddress("pz", &pz);
    k18->SetBranchAddress("xout", &xout);
    k18->SetBranchAddress("yout", &yout);
    k18->SetBranchAddress("uout", &uout);
    k18->SetBranchAddress("vout", &vout);
    for(Long64_t i=0, n=k18->GetEntries(); i<n; ++i){
      k18->GetEntry(i);
      const auto ntrack = std::min({px->size(), py->size(), pz->size(),
                                    xout->size(), yout->size(),
                                    uout->size(), vout->size()});
      for(std::size_t it=0; it<std::min<std::size_t>(ntrack, 1); ++it){
        if(pz->at(it) < 0) continue;
        beam.x = xout->at(it) + start_pos*uout->at(it);
        beam.y = yout->at(it) + start_pos*vout->at(it);
        beam.z = start_pos + 150.071;
        beam.px = px->at(it);
        beam.py = py->at(it);
        beam.pz = pz->at(it);
        beam.pos.set(beam.x, beam.y, beam.z);
        beam.pos *= CLHEP::mm;
        beam.mom.set(beam.px, beam.py, beam.pz);
        beam.mom *= CLHEP::GeV;
        m_param_array.push_back(beam);
      }
    }
    m_file->Close();
    m_n_param = m_param_array.size();
    m_is_ready = m_n_param > 0;
    return m_is_ready;
  }

  TTree* tree = dynamic_cast<TTree*>(m_file->Get("tr"));
  if(!tree)
    return false;

  tree->SetBranchAddress("pointInx", &beam.x);
  tree->SetBranchAddress("pointIny", &beam.y);
  tree->SetBranchAddress("pointInz", &beam.z);
  tree->SetBranchAddress("pInx", &beam.px);
  tree->SetBranchAddress("pIny", &beam.py);
  tree->SetBranchAddress("pInz", &beam.pz);

  double mom_sum = 0.;
  for(Long64_t i=0, n=tree->GetEntries(); i<n; ++i){
    tree->GetEntry(i);
    mom_sum += sqrt(beam.px*beam.px+beam.py*beam.py+beam.pz*beam.pz);
  }
  double mom_center = mom_sum / tree->GetEntries();

  for(Long64_t i=0, n=tree->GetEntries(); i<n; ++i){
    tree->GetEntry(i);
    beam.pos.set(beam.x, beam.y, beam.z);
    beam.pos *= CLHEP::mm;
    
    G4double scale = p0/mom_center;
    beam.mom.set(beam.px * scale , beam.py * scale, beam.pz * scale);
    beam.mom *= CLHEP::GeV;
    m_param_array.push_back(beam);
  }

  m_file->Close();
  m_n_param = m_param_array.size();
  m_is_ready = true;
  return true;
}

//_____________________________________________________________________________
G4bool
BeamMan::Initialize(const G4String& filename)
{
  m_file_name = filename;
  return Initialize();
}

//_____________________________________________________________________________
const BeamInfo&
BeamMan::Get() const
{
  if (m_is_ready && m_n_param > 0){
    return m_param_array.at(G4RandFlat::shootInt(m_n_param));
  } else {
    static BeamInfo nullinfo;
    return nullinfo;
  }
}

//_____________________________________________________________________________
void
BeamMan::Print() const
{
  PrintHelper helper(4, std::ios::fixed, G4cout);
  G4cout << FUNC_NAME << G4endl;
  for(const auto& b : m_param_array){
    G4cout << "   "
	   << "pos=" << b.pos << ",  "
	   << "mom=" << b.mom << G4endl;
  }
  G4cout << "   nparam = " << m_param_array.size() << G4endl;
}
