// -*- C++ -*-

#include "AnaManager.hh"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <sstream>
#include <tuple>
#include <vector>

#include <CLHEP/Units/SystemOfUnits.h>
#include <G4Material.hh>
#include <G4ParticleDefinition.hh>
#include <G4ParticleTable.hh>
#include <G4ThreeVector.hh>
#include <Randomize.hh>

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TNamed.h>
#include <TParticle.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include "ConfMan.hh"
#include "DCGeomMan.hh"
#include "DetSizeMan.hh"
#include "DetectorConstruction.hh"
#include "DiffCrossSectionMan.hh"
#include "FuncName.hh"
#include "HistMan.hh"
#include "Kinematics.hh"
#include "ResHypTPC.hh"
#include "TPCPadHelper.hh"
#include "VHitInfo.hh"
#include "track.hh"

namespace
{
const auto& gConf   = ConfMan::GetInstance();
const auto& gHist   = HistMan::GetInstance();
const auto& gGeom   = DCGeomMan::GetInstance();
const auto& gSize   = DetSizeMan::GetInstance();
const auto& gDcsMan = DiffCrossSectionMan::GetInstance();

Event event;
std::map<TString, TH1*> hmap;

enum TriggerBit {
  kBeamBit    = 1 << 4, // beam condition satisfied
  kKVCBit     = 1 << 3, // Cherenkov above threshold in KVC
  kHTOFMpBit  = 1 << 2, // HTOF segment multiplicity above cut
  kHTOFFwdBit = 1 << 1, // HTOF forward-segment edep above cut
  kTPCBit     = 1 << 0  // all TPC checklist species above layer-multiplicity cut
};

G4bool
IsSlotLayerSeen(const std::bitset<NumOfPadTPC>* seen,
                const CounterData* data, G4int hitnum,
                G4int ntrk, G4int iLay)
{
  if (ntrk >= 0 && ntrk < MaxTrack &&
      iLay >= 0 && iLay < NumOfPadTPC) {
    return seen[ntrk].test(static_cast<std::size_t>(iLay));
  }
  // Out of bitset range: fall back to the old linear scan over counterData.
  for (G4int i = 0; i < hitnum; ++i) {
    if (data[i].iLay == iLay && data[i].ntrk == ntrk)
      return true;
  }
  return false;
}

void
MarkSlotLayerSeen(std::bitset<NumOfPadTPC>* seen, G4int ntrk, G4int iLay)
{
  if (ntrk >= 0 && ntrk < MaxTrack &&
      iLay >= 0 && iLay < NumOfPadTPC) {
    seen[ntrk].set(static_cast<std::size_t>(iLay));
  }
}

G4bool
IncludeTargetFrameEnabled()
{
  return gConf.GetOrDefault<G4bool>("IncludeTargetFrame", false);
}
}

//_____________________________________________________________________________
AnaManager::AnaManager()
  : m_file(),
    m_tree(new TTree("g4hyptpc", "GEANT4 simulation for HypTPC")),
    m_tree_light(new TTree("g4hyptpc_light", "GEANT4 simulation for HypTPC")),
    m_effective_thickness(-1.0),
    m_vtx_volume_id(-1),
    m_reaction_path_volume_id(),
    m_reaction_path_x_start(),
    m_reaction_path_y_start(),
    m_reaction_path_z_start(),
    m_reaction_path_x_end(),
    m_reaction_path_y_end(),
    m_reaction_path_z_end(),
    m_reaction_path_length(),
    m_reaction_path_weight(),
    m_reaction_path_px_start(),
    m_reaction_path_py_start(),
    m_reaction_path_pz_start(),
    m_reaction_path_px_end(),
    m_reaction_path_py_end(),
    m_reaction_path_pz_end(),
    m_mom_kaon_lab(0.0),
    m_cos_theta(-9999.),
    m_cos_theta_lambda(-9999.),
    m_combine_beam_accepted(false),
    m_do_generate_beam(true),
    m_do_combine(false),
    m_effective_evnum(0),
    m_next_generator(-1),
    m_first_generator(-1),
    m_second_generator(-1),
    m_next_pos(0.0, 0.0, 0.0),
    m_next_mom(0.0, 0.0, 0.0),
    m_reaction_mom(0.0, 0.0, 0.0),
    m_threshold_con(true),
    m_trig_tpc_layer_multi(kTrigTpcLayerMultiDefault),
    m_trig_htof_fwd_edep(kTrigHtofFwdEdepDefault),
    m_trig_htof_multi(kTrigHtofMultiDefault),
    m_selected_bh2_seg(kSelectedBh2Seg),
    m_htof_mp_off_segments(kHtofMpOffSegments),
    m_htof_fwd_proton_segments(kHtofFwdProtonSegments),
    m_decay_particle_code(0),
    m_trig_flag_int(0),
    m_focus_parent_id(-1),
    m_kaon_beam_flag(false),
    m_pad_config(0)
{
}

//_____________________________________________________________________________
AnaManager::~AnaManager()
{
  if (gFile && gFile->IsOpen())
    gFile->Close();
}

//_____________________________________________________________________________
void
AnaManager::MakeBranch(const G4String& sd_name)
{
  static const Int_t bufsize = 32000;
  m_tree->Branch(sd_name.data(),
                 "std::vector<TParticle>",
                 &event.hits[sd_name], bufsize, -1);
}

//_____________________________________________________________________________
void
AnaManager::MakeHistogram(const G4String& sd_name)
{
  for(const auto& suffix: std::vector<G4String>
        { "Nhits", "HitPat", "X", "Y", "Z", "U", "V",
          "Y%X", "V%U", "U%X", "V%Y" }){
    TString key = sd_name + suffix;
    TString title = sd_name + " " + suffix;
    const auto& params = gHist.Get(key);
    if(G4StrUtil::contains(suffix, "%")){
      hmap[key] = new TH2D(key, title,
                           params.at(0), params.at(1), params.at(2),
                           params.at(3), params.at(4), params.at(5));
    }else{
      hmap[key] = new TH1D(key, title,
                           params.at(0), params.at(1), params.at(2));
    }
  }
}

//_____________________________________________________________________________
void
AnaManager::BeginOfRunAction(G4int /* runnum */)
{
  G4cout << FUNC_NAME << G4endl;
  m_file = new TFile(gConf.Get<G4String>("ROOT"), "RECREATE");
  static auto obj = new TNamed("conf", gConf.ConfBuf());
  obj->Write();
  static auto git = new TNamed
    ("git", ("\n"+gSystem->GetFromPipe("git log -1")).Data());
  git->Write();
  m_tree->Reset();
  m_tree->Branch("evnum", &event.evnum, "evnum/I");
  m_tree->Branch("effective_evnum", &m_effective_evnum, "effective_evnum/I");
  m_tree->Branch("generator", &m_next_generator, "generator/I");
  m_tree->Branch("effective_thickness", &m_effective_thickness, "effective_thickness/D");
  m_tree->Branch("reaction_path_volume_id", &m_reaction_path_volume_id);
  m_tree->Branch("reaction_path_x_start", &m_reaction_path_x_start);
  m_tree->Branch("reaction_path_y_start", &m_reaction_path_y_start);
  m_tree->Branch("reaction_path_z_start", &m_reaction_path_z_start);
  m_tree->Branch("reaction_path_x_end", &m_reaction_path_x_end);
  m_tree->Branch("reaction_path_y_end", &m_reaction_path_y_end);
  m_tree->Branch("reaction_path_z_end", &m_reaction_path_z_end);
  m_tree->Branch("reaction_path_length", &m_reaction_path_length);
  m_tree->Branch("reaction_path_weight", &m_reaction_path_weight);
  m_tree->Branch("reaction_path_px_start", &m_reaction_path_px_start);
  m_tree->Branch("reaction_path_py_start", &m_reaction_path_py_start);
  m_tree->Branch("reaction_path_pz_start", &m_reaction_path_pz_start);
  m_tree->Branch("reaction_path_px_end", &m_reaction_path_px_end);
  m_tree->Branch("reaction_path_py_end", &m_reaction_path_py_end);
  m_tree->Branch("reaction_path_pz_end", &m_reaction_path_pz_end);
  m_tree->Branch("mom_kaon_lab", &m_mom_kaon_lab, "mom_kaon_lab/D");
  m_tree->Branch("cos_theta", &m_cos_theta, "cos_theta/D");
  m_tree->Branch("cos_theta_lambda", &m_cos_theta_lambda, "cos_theta_lambda/D");
  m_tree->Branch("decay_particle_code", &m_decay_particle_code, "decay_particle_code/I");
  m_tree->Branch("mode",&event.mode,"mode/I");
  m_tree->Branch("inc",&event.inc,"inc/I");
  m_tree->Branch("trig_flag", &m_trig_flag_int, "trig_flag/I");

  // -- for trigger study ---
  m_tree_light->Reset();
  m_tree_light->Branch("mom_kaon_lab", &m_mom_kaon_lab, "mom_kaon_lab/D");
  m_tree_light->Branch("cos_theta", &m_cos_theta, "cos_theta/D");
  m_tree_light->Branch("cos_theta_lambda", &m_cos_theta_lambda, "cos_theta_lambda/D");
  m_tree_light->Branch("trig_flag", &m_trig_flag_int, "trig_flag/I");
  m_tree_light->Branch("decay_particle_code", &m_decay_particle_code, "decay_particle_code/I");

  MakeBranch("BEAM");
  MakeBranch("PRM");
  MakeBranch("SEC");

  for(const auto& sd_name: DetectorConstruction::GetSDList()){
    if (sd_name != "TPCPad" && sd_name != "TPCEdep") {
      G4cout << "   make branch : " << sd_name << G4endl;
      MakeBranch(sd_name);
      MakeHistogram(sd_name);
    }
  }
  
  //for TPC tracking
  if(gConf.Get<G4bool>("TPCPadOn")){
    m_tree->Branch("nhittpc", &event.nhittpc);
    m_tree->Branch("ntrk", &event.ntrk);
    m_tree->Branch("trackidtpc", &event.trackidtpc);
    m_tree->Branch("pidtpc", &event.pidtpc);
    m_tree->Branch("xtpc", &event.xtpc);
    m_tree->Branch("ytpc", &event.ytpc);
    m_tree->Branch("ztpc", &event.ztpc);
    m_tree->Branch("x0tpc", &event.x0tpc);
    m_tree->Branch("y0tpc", &event.y0tpc);
    m_tree->Branch("z0tpc", &event.z0tpc);
    m_tree->Branch("resoX", &event.resoX);
    m_tree->Branch("resxtpc", &event.resxtpc);
    m_tree->Branch("resytpc", &event.resytpc);
    m_tree->Branch("resztpc", &event.resztpc);
    m_tree->Branch("pxtpc", &event.pxtpc);
    m_tree->Branch("pytpc", &event.pytpc);
    m_tree->Branch("pztpc", &event.pztpc);
    m_tree->Branch("pptpc", &event.pptpc);
    m_tree->Branch("timetpc", &event.timetpc);
    m_tree->Branch("betatpc", &event.betatpc);
    m_tree->Branch("edeptpc", &event.edeptpc);
    m_tree->Branch("dedxtpc", &event.dedxtpc);
    m_tree->Branch("slengthtpc", &event.slengthtpc);
    m_tree->Branch("tlengthtpc", &event.tlengthtpc);
    m_tree->Branch("padtpc", &event.padtpc);
    m_tree->Branch("layertpc", &event.layertpc);
    m_tree->Branch("rowtpc", &event.rowtpc);
    m_tree->Branch("parentidtpc", &event.parentidtpc);
    m_tree->Branch("parentpidtpc", &event.parentpidtpc);
    m_tree->Branch("xtpc_pad", &event.xtpc_pad);//pad center position
    m_tree->Branch("ytpc_pad", &event.ytpc_pad);//pad center position (dummy = ytpc)
    m_tree->Branch("ztpc_pad", &event.ztpc_pad);//pad center position
    m_tree->Branch("dxtpc_pad", &event.dxtpc_pad);//x0tpc - xtpc_pad
    m_tree->Branch("dytpc_pad", &event.dytpc_pad);//y0tpc - ytpc_pad (dummy = 0)
    m_tree->Branch("dztpc_pad", &event.dztpc_pad);//z0tpc - ztpc_pad
    m_tree->Branch("ntrack", &event.ntrack, "ntrack/I");
    m_tree->Branch("trackid", &event.trackid);
    m_tree->Branch("trackpid", &event.trackpid);
    m_tree->Branch("charge_track", &event.charge_track);
    m_tree->Branch("mom0_track", &event.mom0_track);
    m_tree->Branch("dedx_track", &event.dedx_track);
    m_tree->Branch("trackparentid", &event.trackparentid);
    m_tree->Branch("nvtx", &event.nvtx, "nvtx/I");
    m_tree->Branch("vtx_type", &event.vtx_type);
    m_tree->Branch("vtx_motherpid", &event.vtx_motherpid);
    m_tree->Branch("vtx_x", &event.vtx_x);
    m_tree->Branch("vtx_y", &event.vtx_y);
    m_tree->Branch("vtx_z", &event.vtx_z);
    m_tree->Branch("vtx_volume_id", &m_vtx_volume_id,
                   "vtx_volume_id/I");
    m_tree->Branch("vtx_trackid", &event.vtx_trackid);
    m_tree->Branch("vtx_trackpid", &event.vtx_trackpid);
    m_tree->Branch("vtx_px", &event.vtx_px);
    m_tree->Branch("vtx_py", &event.vtx_py);
    m_tree->Branch("vtx_pz", &event.vtx_pz);
  }

  for(auto& h: hmap){
    h.second->Reset();
  }

  event.evnum = -1;
  m_effective_evnum = 0;
  m_vertex_pos = gGeom.GetGlobalPosition("SHSTarget")*CLHEP::mm;

  // -- initialize combination generator -----
  m_do_combine       = gConf.Get<G4bool>("Combine");
  m_next_generator   = gConf.Get<G4int>("FirstGenerator");
  m_first_generator  = gConf.Get<G4int>("FirstGenerator");
  m_second_generator = gConf.Get<G4int>("SecondGenerator");
  m_experiment       = gConf.Get<G4int>("Experiment");
  m_do_accep_study   = gConf.Get<G4bool>("AcceptanceStudy");

  m_trig_tpc_layer_multi = gConf.GetOrDefault<G4int>(
    "TrigTpcLayerMulti", kTrigTpcLayerMultiDefault);
  m_trig_htof_fwd_edep = gConf.GetOrDefault<G4double>(
    "TrigHtofFwdEdep", kTrigHtofFwdEdepDefault);
  m_trig_htof_multi = gConf.GetOrDefault<G4int>(
    "TrigHtofMulti", kTrigHtofMultiDefault);

  m_selected_bh2_seg = gConf.GetOrDefaultIntList(
    "TrigBh2Seg", kSelectedBh2Seg);
  m_htof_mp_off_segments = gConf.GetOrDefaultIntList(
    "TrigHtofMpOffSeg", kHtofMpOffSegments);
  m_htof_fwd_proton_segments = gConf.GetOrDefaultIntList(
    "TrigHtofFwdSeg", kHtofFwdProtonSegments);

  // Effective trigger settings (JSON text) for offline / Python readers.
  auto* trig_param = new TNamed("trig_param", FormatTrigParamJson().data());
  trig_param->Write();
 
#if 0
  G4double target_pos_z=TPCPadHelper::GetZTarget();
  truncated_mean_cut = gConf.Get<G4double>("TruncatedMeanCut");
  //m_experiment = gConf.Get<G4int>("Experiment");
  //out side less 100 mm. 10+5*x < 100 mm is pad_in_num
  pad_length_in = gConf.Get<G4double>("PadLengthIn");
  pad_length_out = gConf.Get<G4double>("PadLengthOut");
  pad_gap = gConf.Get<G4double>("PadGap");
  
  ////pad configure
  m_pad_config = gConf.Get<G4int>("PadConfigure");
  pad_in_num = gConf.Get<G4int>("PadNumIn");
  pad_out_num = gConf.Get<G4int>("PadNumOut");
  pad_in_width = gConf.Get<G4double>("PadWidthOut");
  pad_out_width = gConf.Get<G4double>("PadWidthOut");

  m_on_off_helm = gConf.Get<G4int>("ShsFieldMap");

  for (G4int i = 0; i < 40; i++) {
    angle[i] = 0;
    seg_angle[i] = 0;
    seg_width[i] = 0;
    numpads[i] = 0;

    pad_in[i] = 0;
    pad_out[i] = 0;
  }
  tpc_rad = 250;
  G4double cen_diff = std::fabs(target_pos_z);

  if(m_pad_config == 1){
    for(G4int i=0; i<pad_in_num+pad_out_num; i++){
      if(i < pad_in_num){
        pad_in[i]  = 10.+(pad_length_in+pad_gap)*i;
        pad_out[i] = 10.+(pad_length_in+pad_gap)*i+pad_length_in;
        angle[i]   = 360.;
      }else{
        pad_in[i]  = 10.+(pad_length_in+pad_gap)*pad_in_num
                     +(pad_length_out+pad_gap)*(i-pad_in_num);
        pad_out[i] = 10.+(pad_length_in+pad_gap)*pad_in_num
                     +(pad_length_out+pad_gap)*(i-pad_in_num)+pad_length_out;
        angle[i]   = 180.-std::acos((std::pow(pad_out[i],2)+std::pow(cen_diff,2)
                                    -std::pow(tpc_rad,2))/(2*pad_out[i]*cen_diff))
                     *180./CLHEP::pi;
      }
      //      G4cout<<angle[i]<<G4endl;
      //      G4cout<<pad_in[i]<<G4endl;
    }


  }else if(m_pad_config == 2){
    for(G4int i=0; i<pad_in_num+pad_out_num; i++){
      if(i < pad_in_num){
        pad_in[i]  = 10.+(pad_length_in+pad_gap)*i;
        pad_out[i] = 10.+(pad_length_in+pad_gap)*i+pad_length_in;
        angle[i]   = 360.;
        if(i == 0){
          numpads[i] = 48.;
        }else if(i < pad_in_num){
          numpads[i] = 24.*2.*(i+1.)/2.;
        }
      }else{
        pad_in[i]  = 10.+(pad_length_in+pad_gap)*pad_in_num
                     +(pad_length_out+pad_gap)*(i-pad_in_num);
        pad_out[i] = 10.+(pad_length_in+pad_gap)*pad_in_num
                     +(pad_length_out+pad_gap)*(i-pad_in_num)+pad_length_out;
      }
    }
    angle[10]=180.-155.35;
    angle[11]=180.-144.8;
    angle[12]=180.-138.;
    angle[13]=180.-116.73;
    angle[14]=180.-106.;
    angle[15]=180.-98.77;
    angle[16]=180.-94.29;
    angle[17]=180.-89.8;
    angle[18]=180.-87.18;
    angle[19]=180.-84.16;
    angle[20]=180.-81.48;
    angle[21]=180.-73.39;
    angle[22]=180.-65.51011;
    angle[23]=180.-60.19;
    angle[24]=180.-56.35239;
    angle[25]=180.-52.85;
    angle[26]=180.-50.14;
    angle[27]=180.-47.17;
    angle[28]=180.-41.24;
    angle[29]=180.-29.;
    angle[30]=180.-23.23;
    angle[31]=180.-18.69;

    numpads[10]=208.;
    numpads[11]=218.;
    numpads[12]=230.;
    numpads[13]=214.;
    numpads[14]=212.;
    numpads[15]=214.;
    numpads[16]=220.;
    numpads[17]=224.;
    numpads[18]=232.;
    numpads[19]=238.;
    numpads[20]=244.;
    numpads[21]=232.;
    numpads[22]=218.;
    numpads[23]=210.;
    numpads[24]=206.;
    numpads[25]=202.;
    numpads[26]=200.;
    numpads[27]=196.;
    numpads[28]=178.;
    numpads[29]=130.;
    numpads[30]=108.;
    numpads[31]=90.;
    G4int all_channels=0;
    G4int all_channels2=0;
    G4int num_pad_check=0;

     
    for(G4int i=0; i<pad_in_num+pad_out_num; i++){
      if(i < pad_in_num){
        seg_angle[i] = 360./G4double(numpads[i]);
        seg_width[i] = pad_in[i]*(angle[i])*CLHEP::pi/180./numpads[i];
        num_pad_check = angle[i]/seg_angle[i];
      }else if(i >= pad_in_num){
        seg_angle[i]  = (180.-angle[i])*2/G4double(numpads[i]);
        seg_width[i]  = pad_in[i]*(180-angle[i])*2.*CLHEP::pi/180./numpads[i];
        num_pad_check = (180.-angle[i])*2/seg_angle[i];
      }

      G4cout<<i<<" degree :"<<seg_angle[i]<<G4endl;
      G4cout<<i<<" width :"<<seg_angle[i]*CLHEP::pi/180.*pad_in[i]<<G4endl;

      all_channels = all_channels+numpads[i];
      all_channels2 = all_channels2+num_pad_check;
    }
    G4cout<<"------------------------"<<G4endl;
    G4cout<<"Total pads:"<<all_channels<<G4endl;
    G4cout<<"Total pads(check):"<<all_channels<<G4endl;
    G4cout<<"------------------------"<<G4endl;
  }
#endif
}

//_____________________________________________________________________________
void
AnaManager::EndOfRunAction()
{
  m_file->cd();
  gConf.Get<G4bool>("AcceptanceStudy") ? m_tree_light->Write() : m_tree->Write();
  for(auto& h: hmap){
    h.second->Write();
  }
  m_file->Close();
}

//_____________________________________________________________________________
void
AnaManager::BeginOfEventAction()
{
  HitNum=0;
  tpctrNum=0;

  for (G4int i = 0; i < MaxTrack; ++i)
    m_slot_layer_seen[i].reset();
  
  //for K+
  HitNum_K=0;
  //  tpctrNum_K=0;

  //for proton
  HitNum_p=0;
  //  tpctrNum_K=0;

  event.ClearTPCPadHits();
  event.HitNum_K=-1;

  event.HitNum_p=-1;

  // for trigger check
  m_focus_parent_id = -1;
  m_trig_flag_int = 0;
  m_primary_track_ids.clear();

  // for checking decay particle
  m_decay_particle_code = 0;
  
}

//_____________________________________________________________________________
G4int
AnaManager::EndOfEventAction()
{
  event.evnum++;
  // Pad payload is vector-backed; save all hits accumulated up to MaxTrack.
  // (Do not drop everything when HitNum >= MaxHitsTPC — that left nhittpc=0.)
  if (HitNum > 0) {
      event.ResizeTPCPadHits(HitNum);
      for (G4int i = 0; i < HitNum; i++) {
        const G4int ihit = i;

        event.ntrk[ihit] = counterData[i].ntrk;

        event.xtpc[ihit] = counterData[i].pos[0] / CLHEP::mm;
        event.ytpc[ihit] = counterData[i].pos[1] / CLHEP::mm;
        event.ztpc[ihit] = counterData[i].pos[2] / CLHEP::mm;

        event.x0tpc[ihit] = counterData[i].pos0[0] / CLHEP::mm;
        event.y0tpc[ihit] = counterData[i].pos0[1] / CLHEP::mm;
        event.z0tpc[ihit] = counterData[i].pos0[2] / CLHEP::mm;

        event.resoX[ihit] = counterData[i].resoX;
        event.resxtpc[ihit] = counterData[i].res[0] / CLHEP::mm;
        event.resytpc[ihit] = counterData[i].res[1] / CLHEP::mm;
        event.resztpc[ihit] = counterData[i].res[2] / CLHEP::mm;

        event.pxtpc[ihit] = counterData[i].mom[0] / CLHEP::GeV;
        event.pytpc[ihit] = counterData[i].mom[1] / CLHEP::GeV;
        event.pztpc[ihit] = counterData[i].mom[2] / CLHEP::GeV;
        event.pptpc[ihit] = std::hypot(counterData[i].mom[0],
                                       counterData[i].mom[1],
                                       counterData[i].mom[2])/CLHEP::GeV;
        event.trackidtpc[ihit]     = counterData[i].trackID;
        event.pidtpc[ihit]         = counterData[i].particleID;
        event.charge_tpc_hit[ihit] = counterData[i].charge;
        event.layertpc[ihit]       = counterData[i].iLay;

        event.rowtpc[ihit]   = counterData[i].iRow;
        event.padtpc[ihit]   = TPCPadHelper::GetPadID(event.layertpc[ihit],
                                                      event.rowtpc[ihit]);
        G4ThreeVector Point  = TPCPadHelper::GetPosition(event.padtpc[ihit]);
        event.xtpc_pad[ihit] = Point.x();
        event.ytpc_pad[ihit] = event.ytpc[ihit];
        event.ztpc_pad[ihit] = Point.z();

        event.dxtpc_pad[ihit] = event.x0tpc[ihit] - event.xtpc_pad[ihit];
        event.dytpc_pad[ihit] = event.y0tpc[ihit] - event.ytpc_pad[ihit];
        event.dztpc_pad[ihit] = event.z0tpc[ihit] - event.ztpc_pad[ihit];

        event.timetpc[ihit] = counterData[i].time / CLHEP::ns;
        event.betatpc[ihit] = counterData[i].beta;
        event.edeptpc[ihit] = counterData[i].edep / (CLHEP::MeV / CLHEP::mm);
        event.dedxtpc[ihit] = counterData[i].dedx;
        event.slengthtpc[ihit]   = counterData[i].slength / CLHEP::mm;
        event.tlengthtpc[ihit]   = counterData[i].tlength / CLHEP::mm;
        event.parentidtpc[ihit]  = counterData[i].parentID;
        event.parentpidtpc[ihit] = counterData[i].parentPID;
      }
  }//trigger parts

  if(gConf.Get<G4bool>("TPCPadOn")){
    BuildVtxInfo();
  }

  // trig_flag: always evaluate (independent of AcceptanceStudy / Combine).
  if (m_next_generator == m_first_generator) {
    EvaluateBeamTrigger(/*require_tgt=*/ !m_do_combine);
  } else if (m_do_combine && HasTpcChecklist(m_next_generator)) {
    EvaluateReactionTrigger();
  }

  // Combine beam step: decide whether this beam proceeds to the reaction generator.
  if (m_do_combine && m_next_generator == m_first_generator) {
    AcceptCombineBeamEvent();
  }

  // Tree Fill + Combine state transitions (all Fill() calls are here).
  // Modes differ: Combine beam / Combine reaction / non-Combine.
  if (m_do_combine) {
    // Beam event: thickness gate → optional BeamEventSave Fill → switch to reaction.
    if (m_next_generator == m_first_generator && m_combine_beam_accepted) {
      if (PassCombineThicknessGate()) {
        if (gConf.Get<G4bool>("BeamEventSave")) {
          m_tree->Fill();
        }
        SwitchToReactionGenerator();
      }
    } else if (m_next_generator == m_second_generator) {
      // Reaction event: Fill if above threshold, then back to beam.
      // Light only when AcceptanceStudy (same rule as non-Combine).
      if (GetThresholdCondition()) {
        m_tree->Fill();
        if (m_do_accep_study) m_tree_light->Fill();
      }
      ReturnToBeamGenerator();
    }
  } else {
    // Single-generator: Fill only above threshold; light only when AcceptanceStudy.
    if (GetThresholdCondition()) {
      if (m_do_accep_study) m_tree_light->Fill();
      m_tree->Fill();
      m_effective_evnum++;
      m_effective_thickness = -1.0;
    }
    // IncludeTargetFrame records every beam step.  In non-Combine mode there
    // is no ReturnToBeamGenerator() transition to clear these vectors, so
    // reset them after the event has been written to avoid cross-event growth.
    ClearEffectiveVolumePaths();
  }

  event.hits.at("BEAM").clear();
  event.hits.at("PRM").clear();
  event.hits.at("SEC").clear();
  for (const auto& sd_name: DetectorConstruction::GetSDList()) {
    if(sd_name != "TPCPad" && sd_name != "TPCEdep"){
      event.hits.at(sd_name).clear();
    }
  }

  return 0;
}

//_____________________________________________________________________________
void
AnaManager::SetNhits(const G4String& sd_name, G4int nhits)
{
  hmap[sd_name + "Nhits"]->Fill(nhits);
}

//_____________________________________________________________________________
void
AnaManager::SetHitData(const VHitInfo* hit)
{
  if(hit && hit->GetParticle()){
    const auto& name = hit->GetDetectorName();
    const auto& p = hit->GetParticle();
    event.hits.at(name).push_back(*p);
    hmap[name + "HitPat"]->Fill(p->GetMother(1));
    hmap[name + "X"]->Fill(p->Vx());
    hmap[name + "Y"]->Fill(p->Vy());
    hmap[name + "Z"]->Fill(p->Vz());
    hmap[name + "U"]->Fill(p->Px()/p->Pz());
    hmap[name + "V"]->Fill(p->Py()/p->Pz());
    hmap[name + "Y%X"]->Fill(p->Vx(), p->Vy());
    hmap[name + "V%U"]->Fill(p->Px()/p->Pz(), p->Py()/p->Pz());
    hmap[name + "U%X"]->Fill(p->Vx(), p->Px()/p->Pz());
    hmap[name + "V%Y"]->Fill(p->Vy(), p->Py()/p->Pz());
  }
}

//_____________________________________________________________________________
void
AnaManager::BuildVtxInfo()
{
  event.ntrack = 0;
  event.trackid.clear();
  event.trackpid.clear();
  event.charge_track.clear();
  event.mom0_track.clear();
  event.dedx_track.clear();
  event.trackparentid.clear();
  event.nvtx = 0;
  event.vtx_type.clear();
  event.vtx_motherpid.clear();
  event.vtx_x.clear();
  event.vtx_y.clear();
  event.vtx_z.clear();
  event.vtx_trackid.clear();
  event.vtx_trackpid.clear();
  event.vtx_px.clear();
  event.vtx_py.clear();
  event.vtx_pz.clear();

  for (G4int i=0; i<event.nhittpc; ++i) {
    const G4int id = event.trackidtpc[i];
    if (std::find(event.trackid.begin(), event.trackid.end(), id) != event.trackid.end()) continue;
    event.ntrack++;
    event.trackid.push_back(id);
    event.trackpid.push_back(event.pidtpc[i]);
    event.charge_track.push_back(event.charge_tpc_hit[i]);
    G4double mom0 = 0.;
    G4double min_abs_y = 1.e99;
    std::vector<G4double> track_dedx;
    for (G4int j=0; j<event.nhittpc; ++j) {
      if (event.trackidtpc[j] != id) continue;
      if (std::abs(event.y0tpc[j]) < min_abs_y) {
        min_abs_y = std::abs(event.y0tpc[j]);
        mom0 = event.pptpc[j];
      }
      track_dedx.push_back(event.dedxtpc[j]);
    }
    event.mom0_track.push_back(mom0);
    std::sort(track_dedx.begin(), track_dedx.end());
    const G4int n_trunc = std::max(1, static_cast<G4int>(0.8*track_dedx.size()));
    G4double dedx_sum = 0.;
    for (G4int j=0; j<n_trunc; ++j) dedx_sum += track_dedx[j];
    event.dedx_track.push_back(n_trunc > 0 ? dedx_sum/n_trunc : 0.);
    event.trackparentid.push_back(event.parentidtpc[i]);
  }

  auto append_vtx = [&](G4int type, G4int motherpid, G4double x, G4double y, G4double z,
                        const std::vector<G4int>& member_trackid,
                        const std::vector<G4int>& member_pdg,
                        const std::vector<G4double>& member_px,
                        const std::vector<G4double>& member_py,
                        const std::vector<G4double>& member_pz) {
    event.vtx_type.push_back(type);
    event.vtx_motherpid.push_back(motherpid);
    event.vtx_x.push_back(x);
    event.vtx_y.push_back(y);
    event.vtx_z.push_back(z);
    event.vtx_trackid.push_back(member_trackid);
    event.vtx_trackpid.push_back(member_pdg);
    event.vtx_px.push_back(member_px);
    event.vtx_py.push_back(member_py);
    event.vtx_pz.push_back(member_pz);

    event.nvtx = event.vtx_type.size();
  };

  if (!HasTpcChecklist(m_next_generator)) return;

  if (!event.hits.at("PRM").empty()) {
    const auto& primary = event.hits.at("PRM");
    std::vector<G4int> pdg;
    std::vector<G4int> trackid;
    std::vector<G4double> px;
    std::vector<G4double> py;
    std::vector<G4double> pz;
    pdg.reserve(primary.size());
    trackid.reserve(primary.size());
    px.reserve(primary.size());
    py.reserve(primary.size());
    pz.reserve(primary.size());
    for (const auto& p: primary) {
      pdg.push_back(p.GetPdgCode());
      trackid.push_back(-1);
      px.push_back(p.Px()/CLHEP::GeV);
      py.push_back(p.Py()/CLHEP::GeV);
      pz.push_back(p.Pz()/CLHEP::GeV);
    }
    append_vtx(0, m_next_generator, primary.front().Vx(), primary.front().Vy(), primary.front().Vz(),
               trackid, pdg, px, py, pz);
  }

  auto find_daughter_trackids = [&](G4int mother_trackid, G4int daughter_pdg) {
    std::vector<G4int> matched_trackid;
    for (G4int i=0; i<event.nhittpc; ++i) {
      if (event.parentidtpc[i] != mother_trackid) continue;
      if (event.pidtpc[i] != daughter_pdg) continue;
      const G4int id = event.trackidtpc[i];
      if (std::find(matched_trackid.begin(), matched_trackid.end(), id) == matched_trackid.end()) {
        matched_trackid.push_back(id);
      }
    }
    if (matched_trackid.empty()) matched_trackid.push_back(-1);
    return matched_trackid;
  };

  std::map<std::tuple<G4int, G4int, G4double, G4double, G4double>, G4int> decay_vtx_index;
  for (const auto& p: event.hits.at("SEC")) {
    const G4int mother_pdg = p.GetMother(0);
    const G4int mother_trackid = p.GetMother(1);
    const G4int daughter_pdg = p.GetPdgCode();
    const auto daughter_trackids = find_daughter_trackids(mother_trackid, daughter_pdg);
    const G4double daughter_px = p.Px()/CLHEP::GeV;
    const G4double daughter_py = p.Py()/CLHEP::GeV;
    const G4double daughter_pz = p.Pz()/CLHEP::GeV;
    auto key = std::make_tuple(mother_pdg, mother_trackid, p.Vx(), p.Vy(), p.Vz());
    auto it = decay_vtx_index.find(key);
    if (it == decay_vtx_index.end()) {
      std::vector<G4int> daughter_pdgs(daughter_trackids.size(), daughter_pdg);
      std::vector<G4double> daughter_pxs(daughter_trackids.size(), daughter_px);
      std::vector<G4double> daughter_pys(daughter_trackids.size(), daughter_py);
      std::vector<G4double> daughter_pzs(daughter_trackids.size(), daughter_pz);
      append_vtx(1, mother_pdg, p.Vx(), p.Vy(), p.Vz(),
                 daughter_trackids, daughter_pdgs,
                 daughter_pxs, daughter_pys, daughter_pzs);
      decay_vtx_index[key] = event.nvtx - 1;
    } else {
      const G4int ivtx = it->second;
      for (const auto daughter_trackid: daughter_trackids) {
        event.vtx_trackid[ivtx].push_back(daughter_trackid);
        event.vtx_trackpid[ivtx].push_back(daughter_pdg);
        event.vtx_px[ivtx].push_back(daughter_px);
        event.vtx_py[ivtx].push_back(daughter_py);
        event.vtx_pz[ivtx].push_back(daughter_pz);
      }
    }
  }
}

//_____________________________________________________________________________
// Position Smearing with constant sigma_T (related to x&z) & sigma_y
void
AnaManager::SetCounterDataSimple(G4int ntrk, G4double time, G4ThreeVector pos,
                                 G4ThreeVector mom,
                                 G4int track, G4int particle,
                                 G4int iLay, G4int iRow, G4double beta,
                                 G4double edep, G4int parentid, G4int parentpid,
                                 G4int charge, G4double tlength, G4double slength)
{
  G4int hitnum = HitNum;
  if (hitnum >= MaxTrack) {
    G4cerr << "AnaManager::SetCounterData Too Much multiplicity " << hitnum
           << G4endl;
    return;
  }

  G4ThreeVector tar_pos(0., 0., TPCPadHelper::GetZTarget());
  G4ThreeVector sh_pos = pos - tar_pos;

  G4double sh_r = sh_pos.r();
  G4double sh_theta = sh_pos.theta();
  G4double sh_phi = sh_pos.phi();

  G4double sh_x = sh_r*std::sin(sh_theta)*std::cos(sh_phi);
  G4double sh_y = sh_r*std::sin(sh_theta)*std::sin(sh_phi);
  G4double sh_z = sh_r*std::cos(sh_theta);

  // Existing quirk: write even when this (slot,iLay) is later skipped as duplicate.
  counterData[hitnum].particleID = particle;
  // Sign map +1/0/-1. Neutrals do not reach here today (TPC*SD rejects PDGCharge==0).
  counterData[hitnum].charge = (charge > 0) ? 1 : ((charge < 0) ? -1 : 0);

  if (IsSlotLayerSeen(m_slot_layer_seen, counterData, hitnum, ntrk, iLay))
    return;

  counterData[hitnum].ntrk    = ntrk;
  counterData[hitnum].time    = time;
  counterData[hitnum].beta    = beta;
  counterData[hitnum].dedx    = edep/slength;
  counterData[hitnum].edep    = edep;
  counterData[hitnum].slength = slength;
  counterData[hitnum].tlength = tlength;

  G4double sh_alpha  = std::atan2(sh_x, sh_z);
  G4double sh_rho    = std::hypot(sh_x, sh_z);
  G4double sh_sigmaY = 1.00*CLHEP::mm;

  // Currently unused; kept for possible future angular use.
  // G4double ang_sh = std::atan2(sh_pos.getY(), sh_pos.getX());
  // if(ang_sh > CLHEP::pi) ang_sh -= 2*CLHEP::pi;

  G4double compx   = GetTransverseRes(sh_y);
  G4double s_compx = CLHEP::RandGauss::shoot(0., compx);

  G4double sh_dalpha = std::atan2(s_compx, sh_rho);
  G4double sh_smear_alpha = sh_alpha+sh_dalpha;

  counterData[hitnum].resoX = compx;

  counterData[hitnum].pos[G4ThreeVector::Z]
    = sh_rho*std::cos(sh_smear_alpha) + tar_pos.getZ();
  counterData[hitnum].pos[G4ThreeVector::X] = sh_rho*std::sin(sh_smear_alpha);
  counterData[hitnum].pos[G4ThreeVector::Y] = CLHEP::RandGauss::shoot(sh_y, sh_sigmaY);

  counterData[hitnum].pos0[G4ThreeVector::X] = pos.getX();
  counterData[hitnum].pos0[G4ThreeVector::Y] = pos.getY();
  counterData[hitnum].pos0[G4ThreeVector::Z] = pos.getZ();

  counterData[hitnum].mom[G4ThreeVector::X] = mom.getX();
  counterData[hitnum].mom[G4ThreeVector::Y] = mom.getY();
  counterData[hitnum].mom[G4ThreeVector::Z] = mom.getZ();

  counterData[hitnum].trackID = track;
  counterData[hitnum].iLay    = iLay;

  // Unreachable: m_pad_config is only assigned inside #if 0 in BeginOfRunAction.
#if 0
  G4int iPad = 0;
  if (m_pad_config == 2) {
    G4bool pass_check = true;
    G4double cur_angle = (CLHEP::pi-std::atan2(sh_x, sh_z))*180./CLHEP::pi;

    if (iLay < pad_in_num) {
      G4double check_num_pads = cur_angle/seg_angle[iLay];
      iPad = G4int(check_num_pads);
    } else if (iLay >= pad_in_num) {
      G4double check_num_pads = (cur_angle-angle[iLay])/seg_angle[iLay];
      iPad = G4int(check_num_pads);
    }
    if (iPad > numpads[iLay]) {
      G4cout << "this code has a error(iPad:numpads)-->" << iPad << ":"
             << numpads[iLay] << G4endl;
    }
    if (pass_check) {
      counterData[hitnum].iPad = iPad;
    } else {
      G4cout << "wrong:" << iLay << G4endl;
    }
  }
#endif

  counterData[hitnum].iRow = iRow;
  counterData[hitnum].parentID = parentid;
  counterData[hitnum].parentPID = parentpid;
  MarkSlotLayerSeen(m_slot_layer_seen, ntrk, iLay);
  HitNum++;

  if (particle == 321)
    HitNum_K++;

  if (particle == 2212)
    HitNum_p++;
}

//_____________________________________________________________________________
// Position Smearing with sigma_T (related to x&z) & sigma_y from E42 data
void
AnaManager::SetCounterDataExp(G4int ntrk, G4double time, G4ThreeVector pos,
                              G4ThreeVector mom,
                              G4int track, G4int particle,
                              G4int iLay, G4int iRow, G4double beta,
                              G4double edep, G4int parentid, G4int parentpid,
                              G4int charge, G4double tlength, G4double slength)
{
  G4int hitnum = HitNum;
  if (hitnum >= MaxTrack) {
    G4cerr << "AnaManager::SetCounterData Too Much multiplicity " << hitnum
           << G4endl;
    return;
  }

  G4ThreeVector tar_pos(0., 0., TPCPadHelper::GetZTarget());
  G4ThreeVector sh_pos = pos - tar_pos;

  // Existing quirk: write even when this (slot,iLay) is later skipped as duplicate.
  counterData[hitnum].particleID = particle;
  // Sign map +1/0/-1. Neutrals do not reach here today (TPC*SD rejects PDGCharge==0).
  counterData[hitnum].charge = (charge > 0) ? 1 : ((charge < 0) ? -1 : 0);

  if (IsSlotLayerSeen(m_slot_layer_seen, counterData, hitnum, ntrk, iLay))
    return;

  counterData[hitnum].ntrk    = ntrk;
  counterData[hitnum].time    = time;
  counterData[hitnum].beta    = beta;
  counterData[hitnum].dedx    = edep/slength;
  counterData[hitnum].edep    = edep;
  counterData[hitnum].slength = slength;
  counterData[hitnum].tlength = tlength;

  // Currently unused in Exp path (smearing uses GetSmearingVector); kept for possible reuse.
  // G4double sh_r = sh_pos.r();
  // G4double sh_theta = sh_pos.theta();
  // G4double sh_phi = sh_pos.phi();
  // G4double sh_x = sh_r*std::sin(sh_theta)*std::cos(sh_phi);
  // G4double sh_y = sh_r*std::sin(sh_theta)*std::sin(sh_phi);
  // G4double sh_z = sh_r*std::cos(sh_theta);
  // G4double sh_alpha = std::atan2(sh_x, sh_z);
  // G4double sh_rho = std::hypot(sh_x, sh_z);
  // G4double sh_sigmaY = 1.00*CLHEP::mm;
  // G4double ang_sh = std::atan2(sh_pos.getY(), sh_pos.getX());
  // if(ang_sh > CLHEP::pi) ang_sh -= 2*CLHEP::pi;

  // Resolution parameters when HS on:
  //   res_xz^2 = p0^2 + p2^2/(exp(-p1*y)/p3*y) + p4^2/12*tan(alpha)^2/p5
  //   res_y^2  = p6^2 + p7^2/(exp(-p1*y)/p8*y)
  G4double ResPar[9];
  if (iLay < 10) {
    ResPar[0] = 0.7503;
    ResPar[1] = 0.;
    ResPar[2] = 0.0953;
    ResPar[3] = 100.;
    ResPar[4] = 9.;
    ResPar[5] = 1.6908;
    ResPar[6] = 1.;
    ResPar[7] = 0.;
    ResPar[8] = 1.;
  } else {
    ResPar[0] = 0.3871;
    ResPar[1] = 0.;
    ResPar[2] = 0.0953;
    ResPar[3] = 100.;
    ResPar[4] = 12.5;
    ResPar[5] = 3.6502;
    ResPar[6] = 1.;
    ResPar[7] = 0.;
    ResPar[8] = 1.;
  }

  G4double par_t[6] = {ResPar[0], ResPar[1], ResPar[2], ResPar[3], ResPar[4], ResPar[5]};
  G4double par_y[4] = {ResPar[6], ResPar[1], ResPar[7], ResPar[8]};

  const G4ThreeVector SmearingVector = GetSmearingVector(sh_pos, mom, par_y, par_t);
  const G4ThreeVector ResVector = GetResVector(sh_pos, mom, par_y, par_t);
  counterData[hitnum].resoX = ResVector.mag();
  counterData[hitnum].res[G4ThreeVector::X] = ResVector.x();
  counterData[hitnum].res[G4ThreeVector::Y] = ResVector.y();
  counterData[hitnum].res[G4ThreeVector::Z] = ResVector.z();

  counterData[hitnum].pos[G4ThreeVector::X] = SmearingVector.x() + pos.x();
  counterData[hitnum].pos[G4ThreeVector::Y] = SmearingVector.y() + pos.y();
  counterData[hitnum].pos[G4ThreeVector::Z] = SmearingVector.z() + pos.z();

  counterData[hitnum].pos0[G4ThreeVector::X] = pos.getX();
  counterData[hitnum].pos0[G4ThreeVector::Y] = pos.getY();
  counterData[hitnum].pos0[G4ThreeVector::Z] = pos.getZ();

  counterData[hitnum].mom[G4ThreeVector::X] = mom.getX();
  counterData[hitnum].mom[G4ThreeVector::Y] = mom.getY();
  counterData[hitnum].mom[G4ThreeVector::Z] = mom.getZ();

  counterData[hitnum].trackID = track;
  counterData[hitnum].iLay    = iLay;

  // Unreachable: m_pad_config is only assigned inside #if 0 in BeginOfRunAction.
#if 0
  G4double sh_r = sh_pos.r();
  G4double sh_theta = sh_pos.theta();
  G4double sh_phi = sh_pos.phi();
  G4double sh_x = sh_r*std::sin(sh_theta)*std::cos(sh_phi);
  G4double sh_z = sh_r*std::cos(sh_theta);
  G4int iPad = 0;
  if (m_pad_config == 2) {
    G4bool pass_check = true;
    G4double cur_angle = (CLHEP::pi-std::atan2(sh_x, sh_z))*180./CLHEP::pi;

    if (iLay < pad_in_num) {
      G4double check_num_pads = cur_angle/seg_angle[iLay];
      iPad = G4int(check_num_pads);
    } else if (iLay >= pad_in_num) {
      G4double check_num_pads = (cur_angle-angle[iLay])/seg_angle[iLay];
      iPad = G4int(check_num_pads);
    }
    if (iPad > numpads[iLay]) {
      G4cout << "this code has a error(iPad:numpads)-->" << iPad << ":"
             << numpads[iLay] << G4endl;
    }
    if (pass_check) {
      counterData[hitnum].iPad = iPad;
    } else {
      G4cout << "wrong:" << iLay << G4endl;
    }
  }
#endif

  counterData[hitnum].iRow = iRow;
  counterData[hitnum].parentID = parentid;
  counterData[hitnum].parentPID = parentpid;
  MarkSlotLayerSeen(m_slot_layer_seen, ntrk, iLay);

  HitNum++;
  if (particle == 321)
    HitNum_K++;

  if (particle == 2212)
    HitNum_p++;
}

//_____________________________________________________________________________
void
AnaManager::SetFermiMomentum(const G4ThreeVector& p)
{
  // for(G4int i=0; i<G4ThreeVector::SIZE; ++i){
  //   TString key = Form("Fermi%d", i);
  //   hmap[key]->Fill(p[i]*CLHEP::GeV);
  // }
}

//_____________________________________________________________________________
void
AnaManager::SetTPCData(G4int tpctr2, G4int tpcpid2, G4int tpcparentid2,
                       G4int tpcparentid_pid2, G4double tpcpx2,
                       G4double tpcpy2, G4double tpcpz2,
                       G4double /* tpcpp2 */,
                       G4int tpcqq2, G4double tpcpm2, G4double tpcde2,
                       G4double tpclen2, G4int tpclay2,
                       G4double vtxpxtpc2, G4double vtxpytpc2,
                       G4double vtxpztpc2,
                       G4double vtxxtpc2, G4double vtxytpc2,
                       G4double vtxztpc2, G4double vtxene2)
{
  G4int hitnum = tpctr2;

  // G4double theta=acos(tpcpz2/tpcpp2);

  tpcData[hitnum].tpctr = tpctr2;
  tpcData[hitnum].tpcpid = tpcpid2;
  tpcData[hitnum].tpcparentid = tpcparentid2;
  tpcData[hitnum].tpcparentid_pid = tpcparentid_pid2;

  //// w/o smearing
  tpcData[hitnum].tpcpx = tpcpx2;
  tpcData[hitnum].tpcpy = tpcpy2;
  tpcData[hitnum].tpcpz = tpcpz2;
  //// with smearing
  //    tpcData[hitnum].tpcpx = px;
  //    tpcData[hitnum].tpcpz = pz;
  //    tpcData[hitnum].tpcpy = py;


  // kine E = sqrt(p^2+m^2)-m
  // p = sqrt((E+m)^2-m^2)
  const G4double em = vtxene2 + tpcpm2;
  G4double totalmom = std::sqrt(em*em - tpcpm2*tpcpm2);
  tpcData[hitnum].tpcvtxpx = totalmom*vtxpxtpc2;
  tpcData[hitnum].tpcvtxpy = totalmom*vtxpytpc2;
  tpcData[hitnum].tpcvtxpz = totalmom*vtxpztpc2;

  tpcData[hitnum].tpcvtxx = vtxxtpc2;
  tpcData[hitnum].tpcvtxy = vtxytpc2;
  tpcData[hitnum].tpcvtxz = vtxztpc2;

  //// with smearing
  //  tpcData[hitnum].tpcpp = std::hypot(px, py, pz);

  //// w/o smearing
  tpcData[hitnum].tpcpp = std::hypot(tpcpx2, tpcpy2, tpcpz2);
  //  tpcData[hitnum].tpcppfit = sqrt(pow(,2)+pow(tpcpy2,2));

  tpcData[hitnum].tpcqq = tpcqq2;
  tpcData[hitnum].tpcpm = tpcpm2;
  tpcData[hitnum].tpclen = tpclen2;
  tpcData[hitnum].tpcdedx = tpcde2;
  tpcData[hitnum].tpclay = tpclay2;
  tpctrNum++;
  return;
}

//_____________________________________________________________________________
void
AnaManager::SetPrimaryParticle(G4int id, G4int pdg,
                               const G4LorentzVector& p,
                               const G4LorentzVector& v,
                               G4bool is_virtual_beam)
{
  G4int id1 = is_virtual_beam ? -1 : 1;
  G4int id2 = id;
  for (const auto& ptcl: event.hits.at("PRM")) {
    if (ptcl.GetMother(0) == id1 && ptcl.GetMother(1) == id2) {
      G4cerr << FUNC_NAME << " id1=" << id1 << ", id2=" << id2
             << " is already set" << G4endl;
    }
  }
  TParticle particle(pdg,
                     0, // fStatus
                     id1, // fMother[0]
                     id2, // fMother[1]
                     0, // fDaughter[0]
                     0, // fDaughter[1]
                     TLorentzVector(p.px(), p.py(), p.pz(), p.e()),
                     TLorentzVector(v.x(), v.y(), v.z(), v.t()));
  event.hits.at("PRM").push_back(particle);
}

//_____________________________________________________________________________
void
AnaManager::SetSecondaryVertex(G4int pdg, G4int motherPdg,
                               const G4LorentzVector& p,
             const G4LorentzVector& v,
                               G4int daughterTrackID,
                               G4int motherTrackID)
{
  TParticle particle(pdg,
                     0, // fStatus
                     motherPdg, // fMother[0]
                     motherTrackID, // fMother[1]
                     daughterTrackID, // fDaughter[0]
                     0, // fDaughter[1]
                     TLorentzVector(p.px(), p.py(), p.pz(), p.e()),
                     TLorentzVector(v.x(), v.y(), v.z(), v.t()));
  event.hits.at("SEC").push_back(particle);
}

//_____________________________________________________________________________
//Stores the beam information used to create the vertex
void 
AnaManager::SetBeamInfo(G4int pdg,
                        const G4LorentzVector& p,
                        const G4LorentzVector& v)
{
  G4LorentzVector beam_p = p;
  // Keep the existing BEAM branch value (the target-entry momentum) while
  // reaction generators use the momentum at the selected reaction vertex.
  if (m_do_combine && m_next_generator == m_second_generator &&
      !gConf.Get<G4bool>("IncludeTargetFrame")) {
    auto* particle_def = G4ParticleTable::GetParticleTable()->FindParticle(pdg);
    if (particle_def) {
      const auto p_surface = m_next_mom * CLHEP::GeV;
      const auto mass = particle_def->GetPDGMass();
      const auto e_surface = std::sqrt(p_surface.mag2() + mass*mass);
      beam_p = G4LorentzVector(p_surface, e_surface);
    }
  }
  TParticle particle(pdg,
                     0, // fStatus
                     0, // fMother[0]
                     0, // fMother[1]
                     0, // fDaughter[0]
                     0, // fDaughter[1]
                     TLorentzVector(beam_p.px(), beam_p.py(), beam_p.pz(), beam_p.e()),
                     TLorentzVector(v.x(), v.y(), v.z(), v.t()));
  event.hits.at("BEAM").push_back(particle);
}


//_____________________________________________________________________________
void
AnaManager::SetGeneratorID(G4int generator)
{
  event.generator = generator;
}

//_____________________________________________________________________________
void
AnaManager::SetModeID(G4int mode)
{
  event.mode = mode;
}

//_____________________________________________________________________________
void
AnaManager::SetIncID(G4int inc)
{
  event.inc = inc;
}

//_____________________________________________________________________________
void
AnaManager::SetEffectiveThickness(G4double effective_thickness)
{
  m_effective_thickness = effective_thickness;
}

//_____________________________________________________________________________
G4double
AnaManager::GetEffectiveThickness()
{
  return m_effective_thickness;
}

void
AnaManager::ClearEffectiveVolumePaths()
{
  m_reaction_path_volume_id.clear();
  m_reaction_path_x_start.clear();
  m_reaction_path_y_start.clear();
  m_reaction_path_z_start.clear();
  m_reaction_path_x_end.clear();
  m_reaction_path_y_end.clear();
  m_reaction_path_z_end.clear();
  m_reaction_path_length.clear();
  m_reaction_path_weight.clear();
  m_reaction_path_px_start.clear();
  m_reaction_path_py_start.clear();
  m_reaction_path_pz_start.clear();
  m_reaction_path_px_end.clear();
  m_reaction_path_py_end.clear();
  m_reaction_path_pz_end.clear();
}

void
AnaManager::AddReactionPathSegment(G4int volume_id,
                                   const G4ThreeVector& start,
                                   const G4ThreeVector& end,
                                   G4double step_length,
                                   G4double areal_density,
                                   const G4ThreeVector& momentum_start,
                                   const G4ThreeVector& momentum_end)
{
  m_reaction_path_volume_id.push_back(volume_id);
  m_reaction_path_x_start.push_back(start.x() / CLHEP::mm);
  m_reaction_path_y_start.push_back(start.y() / CLHEP::mm);
  m_reaction_path_z_start.push_back(start.z() / CLHEP::mm);
  m_reaction_path_x_end.push_back(end.x() / CLHEP::mm);
  m_reaction_path_y_end.push_back(end.y() / CLHEP::mm);
  m_reaction_path_z_end.push_back(end.z() / CLHEP::mm);
  m_reaction_path_length.push_back(step_length / CLHEP::mm);
  m_reaction_path_weight.push_back(areal_density);
  m_reaction_path_px_start.push_back(momentum_start.x() / CLHEP::GeV);
  m_reaction_path_py_start.push_back(momentum_start.y() / CLHEP::GeV);
  m_reaction_path_pz_start.push_back(momentum_start.z() / CLHEP::GeV);
  m_reaction_path_px_end.push_back(momentum_end.x() / CLHEP::GeV);
  m_reaction_path_py_end.push_back(momentum_end.y() / CLHEP::GeV);
  m_reaction_path_pz_end.push_back(momentum_end.z() / CLHEP::GeV);
}

//_____________________________________________________________________________
void
AnaManager::SetMomKaonLab(G4double mom_kaon_lab)
{
  m_mom_kaon_lab = mom_kaon_lab;
}

//_____________________________________________________________________________
void
AnaManager::SetCosTheta(G4double cos_theta)
{
  m_cos_theta = cos_theta;
}

//_____________________________________________________________________________
void
AnaManager::SetCosThetaLambda(G4double cos_theta_lambda)
{
  m_cos_theta_lambda = cos_theta_lambda;
}


//  +----------------------------------+
//  | conbine beam and event generator |
//  +----------------------------------+
//_____________________________________________________________________________
void
AnaManager::SetCombineBeamAccepted(G4bool accepted)
{
  m_combine_beam_accepted = accepted;
}

//_____________________________________________________________________________
G4bool
AnaManager::GetCombineBeamAccepted() const
{
  return m_combine_beam_accepted;
}

//_____________________________________________________________________________
void
AnaManager::SetDoGenerateBeam(G4bool do_generate_beam)
{
  m_do_generate_beam = do_generate_beam;
}
G4bool
AnaManager::GetDoGenerateBeam()
{
  return m_do_generate_beam;
}

//_____________________________________________________________________________
void
AnaManager::SetDoCombine(G4bool do_combine)
{
  m_do_combine = do_combine;
}
G4bool
AnaManager::GetDoCombine()
{
  return m_do_combine;
}

//_____________________________________________________________________________
void
AnaManager::SetThresholdCondition(G4bool threshold_con)
{
  m_threshold_con = threshold_con;
}

G4bool
AnaManager::GetThresholdCondition()
{
  return m_threshold_con;
}

//_____________________________________________________________________________
void
AnaManager::SetEffectiveEvnum(G4int effective_evnum)
{
  m_effective_evnum = effective_evnum;
}
G4int
AnaManager::GetEffectiveEvnum()
{
  return m_effective_evnum;
}

//_____________________________________________________________________________
void
AnaManager::SetNextGenerator(G4int next_generator)
{
  m_next_generator = next_generator;
}
G4int
AnaManager::GetNextGenerator()
{
  return m_next_generator;
}

//_____________________________________________________________________________
void
AnaManager::SetFirstGenerator(G4int first_generator)
{
  m_first_generator = first_generator;
}
G4int
AnaManager::GetFirstGenerator()
{
  return m_first_generator;
}

//_____________________________________________________________________________
void
AnaManager::SetSecondGenerator(G4int second_generator)
{
  m_second_generator = second_generator;
}
G4int
AnaManager::GetSecondGenerator()
{
  return m_second_generator;
}

//_____________________________________________________________________________
void
AnaManager::SetNextPos(G4double vx, G4double vy, G4double vz)
{
  m_next_pos.set(vx, vy, vz);
}
G4ThreeVector
AnaManager::GetNextPos()
{
  return m_next_pos;
}

//_____________________________________________________________________________
void
AnaManager::SetNextMom(G4double px, G4double py, G4double pz)
{
  m_next_mom.set(px, py, pz);
}
G4ThreeVector
AnaManager::GetNextMom()
{
  return m_next_mom;
}

void
AnaManager::SetReactionMom(const G4ThreeVector& momentum)
{
  m_reaction_mom = momentum;
}

G4ThreeVector
AnaManager::GetReactionMom()
{
  return m_reaction_mom;
}

//_____________________________________________________________________________
void
AnaManager::SetVertexPos(G4double vx, G4double vy, G4double vz)
{
  m_vertex_pos.set(vx, vy, vz);
}
G4ThreeVector
AnaManager::GetVertexPos()
{
  return m_vertex_pos;
}

//_____________________________________________________________________________
void
AnaManager::SetDebugPos(G4double vx, G4double vy, G4double vz)
{
  m_debug_pos.set(vx, vy, vz);
}
G4ThreeVector
AnaManager::GetDebugPos()
{
  return m_debug_pos;
}

//  +-------------------------+
//  | decay / trigger helpers  |
//  +-------------------------+
//_____________________________________________________________________________
G4bool
AnaManager::HasTpcChecklist(G4int generator_id) const
{
  auto it = m_trig_channel.find(generator_id);
  return it != m_trig_channel.end() && !it->second.tpc_pdg.empty();
}

//_____________________________________________________________________________
G4bool
AnaManager::BetaAboveCherenkovThreshold(G4int pdg, G4double mom,
                                        G4double refractive_index) const
{
  G4ParticleTable* particle_table = G4ParticleTable::GetParticleTable();
  G4ParticleDefinition* particle = particle_table->FindParticle(pdg);
  if (!particle) return false;
  G4double mass = particle->GetPDGMass(); // MeV/c^2
  G4double beta = mom/std::sqrt(mass*mass + mom*mom);
  return beta > 1.0/refractive_index;
}

//_____________________________________________________________________________
// Map beam-window upper/lower pair members to the representative (lo) segment id.
G4int
AnaManager::MapHtofMpPairSeg(G4int seg) const
{
  for (const auto& pair : kHtofMpMergePairs) {
    const G4int lo = pair.first;
    const G4int hi = pair.second;
    if (seg == lo || seg == hi) return lo;
  }
  return seg;
}

//_____________________________________________________________________________
void
AnaManager::EvaluateBeamTrigger(G4bool require_tgt)
{
  m_kaon_beam_flag = false;

  // BH2: unique selected segments with edep above kTrigEdepThreshold.
  // Size z is in mm; divide by 10 to convert path length to cm.
  const auto& bh2_size = gSize.GetSize("Bh2Seg") * CLHEP::mm;
  std::set<G4int> bh2_seg_unique;
  for (const auto& it : event.hits.at("BH2")) {
    G4int seg = it.GetMother(1);
    if (m_selected_bh2_seg.count(seg) == 0) continue;
    if (it.GetWeight() >= kTrigEdepThreshold * bh2_size.z() / 10.0) {
      bh2_seg_unique.insert(seg);
    }
  }
  const G4int bh2_multi = static_cast<G4int>(bh2_seg_unique.size());

  // BAC: veto if any hit has beta above Cherenkov threshold.
  G4bool bac_veto_passed = true;
  for (const auto& it : event.hits.at("BAC")) {
    if (BetaAboveCherenkovThreshold(it.GetPdgCode(), it.P(), kRefractiveIndexBac)) {
      bac_veto_passed = false;
      break;
    }
  }

  G4bool beam_ok = (bh2_multi != 0) && bac_veto_passed;
  if (require_tgt) {
    beam_ok = beam_ok && !event.hits.at("TGT").empty();
  }

  m_kaon_beam_flag = beam_ok;
  m_trig_flag_int = m_kaon_beam_flag ? kBeamBit : 0;
}

//_____________________________________________________________________________
void
AnaManager::EvaluateReactionTrigger()
{
  const TrigChannel& channel = m_trig_channel.at(m_next_generator);

  // TPC: for each checklist PDG, require one track with enough unique layers in [0, 32).
  // Do not union layers across different Geant4 tracks of the same PDG.
  const G4int n_species = static_cast<G4int>(channel.tpc_pdg.size());
  std::vector<std::map<G4int, std::set<G4int>>> layers_by_track(n_species);
  auto add_hit = [&](G4int pdg, G4int parent_id, G4int layer, G4int track_id) {
    if (layer < 0 || layer >= 32) return;
    for (G4int i = 0; i < n_species; ++i) {
      if (pdg != channel.tpc_pdg[i]) continue;
      if (channel.require_focus_parent && parent_id != m_focus_parent_id) continue;
      layers_by_track[i][track_id].insert(layer);
    }
  };
  static const G4bool tpc_pad_on = gConf.Get<G4bool>("TPCPadOn");
  if (tpc_pad_on) {
    // Pads use TPCPadSD; their hits are in counterData (pidtpc/parentidtpc/layertpc).
    // TPCSD only covers the gas volume, so its TParticle copy number is no layer.
    const G4int n_tpc_hit = std::min<G4int>(HitNum, MaxTrack);
    for (G4int ih = 0; ih < n_tpc_hit; ++ih)
      add_hit(counterData[ih].particleID, counterData[ih].parentID,
              counterData[ih].iLay, counterData[ih].trackID);
  } else {
    // Pads use TPCSD: mother 0 = parent track ID, mother 1 = layer,
    // daughter 0 = Geant4 track ID (see VHitInfo).
    for (const auto& it : event.hits.at("TPC"))
      add_hit(it.GetPdgCode(), it.GetMother(0), it.GetMother(1), it.GetDaughter(0));
  }

  G4int n_detected_track = 0;
  for (G4int i = 0; i < n_species; ++i) {
    G4int max_layers = 0;
    for (const auto& track_layers : layers_by_track[i]) {
      const G4int n_layers = static_cast<G4int>(track_layers.second.size());
      if (n_layers > max_layers) max_layers = n_layers;
    }
    if (max_layers >= m_trig_tpc_layer_multi) {
      ++n_detected_track;
    }
  }

  // HTOF Mp: unique segments after MpOff skip and beam-window pair merge.
  // Size z is in mm; /10 converts thickness to cm for the density cut.
  // HTOF Fwd: any segment in m_htof_fwd_proton_segments above m_trig_htof_fwd_edep.
  const auto& htof_size = gSize.GetSize("HtofSeg") * CLHEP::mm;
  std::set<G4int> htof_seg_unique;
  G4bool is_forward_htof = false;
  for (const auto& it : event.hits.at("HTOF")) {
    const G4int seg = it.GetMother(1);
    if (it.GetWeight() > kTrigEdepThreshold * htof_size.z() / 10.0) {
      if (m_htof_mp_off_segments.count(seg) == 0) {
        htof_seg_unique.insert(MapHtofMpPairSeg(seg));
      }
    }
    if (it.GetWeight() > m_trig_htof_fwd_edep &&
        m_htof_fwd_proton_segments.count(seg) != 0) {
      is_forward_htof = true;
    }
  }
  const G4int htof_multi = static_cast<G4int>(htof_seg_unique.size());

  G4bool hit_kvc_anyseg = false;
  for (const auto& it : event.hits.at("KVC")) {
    if (BetaAboveCherenkovThreshold(it.GetPdgCode(), it.P(), kRefractiveIndexKvc)) {
      hit_kvc_anyseg = true;
      break;
    }
  }

  m_trig_flag_int = 0;
  if (m_kaon_beam_flag) m_trig_flag_int |= kBeamBit;
  if (hit_kvc_anyseg) m_trig_flag_int |= kKVCBit;
  if (htof_multi >= m_trig_htof_multi) m_trig_flag_int |= kHTOFMpBit;
  if (is_forward_htof) m_trig_flag_int |= kHTOFFwdBit;
  // kTPCBit requires every checklist species to pass the layer-multiplicity cut.
  if (n_detected_track >= n_species) m_trig_flag_int |= kTPCBit;
}

// Decide whether this beam event may proceed to the Combine reaction generator.
// Rejected beams are not filled; the next Geant4 event stays on the beam generator.
//_____________________________________________________________________________
void
AnaManager::AcceptCombineBeamEvent()
{
  m_combine_beam_accepted = false;

  G4bool has_path_kinematics = false;
  if (!m_reaction_path_volume_id.empty() &&
      m_reaction_path_px_start.size() == m_reaction_path_volume_id.size() &&
      m_reaction_path_py_start.size() == m_reaction_path_volume_id.size() &&
      m_reaction_path_pz_start.size() == m_reaction_path_volume_id.size() &&
      m_reaction_path_px_end.size() == m_reaction_path_volume_id.size() &&
      m_reaction_path_py_end.size() == m_reaction_path_volume_id.size() &&
      m_reaction_path_pz_end.size() == m_reaction_path_volume_id.size()) {
    for (std::size_t i = 0; i < m_reaction_path_px_start.size(); ++i) {
      const G4double p_start2 =
        m_reaction_path_px_start[i] * m_reaction_path_px_start[i] +
        m_reaction_path_py_start[i] * m_reaction_path_py_start[i] +
        m_reaction_path_pz_start[i] * m_reaction_path_pz_start[i];
      const G4double p_end2 =
        m_reaction_path_px_end[i] * m_reaction_path_px_end[i] +
        m_reaction_path_py_end[i] * m_reaction_path_py_end[i] +
        m_reaction_path_pz_end[i] * m_reaction_path_pz_end[i];
      if (p_start2 > 0. || p_end2 > 0.) {
        has_path_kinematics = true;
        break;
      }
    }
  }

  // Prefer a TGT (LH2) hit from a registered gun primary track.
  // TParticle Daughter[0] holds Geant4 TrackID (see VHitInfo).
  for (const auto& p : event.hits.at("TGT")) {
    if (!IsPrimaryTrackID(p.GetDaughter(0))) continue;
    m_next_pos.set(p.Vx() / CLHEP::mm, p.Vy() / CLHEP::mm, p.Vz() / CLHEP::mm);
    m_next_mom.set(p.Px() / CLHEP::GeV, p.Py() / CLHEP::GeV, p.Pz() / CLHEP::GeV);
    G4ParticleTable* particle_table = G4ParticleTable::GetParticleTable();
    G4ParticleDefinition* particle = particle_table->FindParticle(p.GetPdgCode());
    G4double mass = particle->GetPDGMass() / CLHEP::MeV;
    G4LorentzVector v_beam(m_next_pos);
    G4ThreeVector p3_beam(p.Px() / CLHEP::MeV, p.Py() / CLHEP::MeV,
                          p.Pz() / CLHEP::MeV);
    G4LorentzVector p_beam(p3_beam, std::hypot(p3_beam.mag(), mass));
    if (event.hits.at("BEAM").empty()) {
      SetBeamInfo(p.GetPdgCode(), p_beam, v_beam);
    }
    m_combine_beam_accepted = true;
    return;
  }

  // Frame BG path: accept only when IncludeTargetFrame is on and path has mom.
  // m_next_pos/mom are finalized in SwitchToReactionGenerator from the chosen segment.
  if (IncludeTargetFrameEnabled() && has_path_kinematics) {
    m_combine_beam_accepted = true;
  }
}

// Random accept using LH2 thickness (default) or density-weighted target/frame path.
//_____________________________________________________________________________
G4bool
AnaManager::PassCombineThicknessGate()
{
  const auto target_size = gSize.GetSize("Target") * CLHEP::mm;
  const G4double rand_thickness =
    G4RandFlat::shoot(0.0, target_size.getY() + 5.0);

  if (!IncludeTargetFrameEnabled()) {
    if (0 < m_effective_thickness &&
        rand_thickness <= m_effective_thickness)
      return true;
  } else {
    // Upper bound of the per-beam proton-equivalent path weight [g/cm2].
    // The longest path is a chord through a G10 end cap
    // (80 mm x 0.88 g/cm3 = 7.05 g/cm2), so the probability never saturates.
    constexpr G4double kFrameReferenceWeight = 8.0;
    G4double total_weight = 0.0;
    for (const auto weight : m_reaction_path_weight)
      total_weight += weight;

    if (total_weight > kFrameReferenceWeight) {
      G4cerr << FUNC_NAME << " path weight " << total_weight
             << " g/cm2 exceeds reference " << kFrameReferenceWeight
             << " g/cm2, acceptance saturated" << G4endl;
    }
    if (total_weight > 0.0 &&
        G4RandFlat::shoot() < total_weight / kFrameReferenceWeight)
      return true;
  }
  m_effective_thickness = -1.0;
  ClearEffectiveVolumePaths();
  return false;
}

// Set reaction vertex (and beam kinematics for frame path) then switch to reaction.
//_____________________________________________________________________________
void
AnaManager::SwitchToReactionGenerator()
{
  const auto target_pos = gGeom.GetGlobalPosition("SHSTarget") * CLHEP::mm;
  const auto target_size = gSize.GetSize("Target") * CLHEP::mm;
  G4double total_weight = 0.;
  for (const auto weight : m_reaction_path_weight)
    total_weight += weight;

  const G4bool use_frame_path =
    IncludeTargetFrameEnabled() &&
    total_weight > 0. &&
    m_reaction_path_weight.size() == m_reaction_path_volume_id.size() &&
    m_reaction_path_px_start.size() == m_reaction_path_volume_id.size() &&
    m_reaction_path_py_start.size() == m_reaction_path_volume_id.size() &&
    m_reaction_path_pz_start.size() == m_reaction_path_volume_id.size() &&
    m_reaction_path_px_end.size() == m_reaction_path_volume_id.size() &&
    m_reaction_path_py_end.size() == m_reaction_path_volume_id.size() &&
    m_reaction_path_pz_end.size() == m_reaction_path_volume_id.size();

  if (use_frame_path) {
    const G4double selected_weight =
      G4RandFlat::shoot(0., total_weight);
    G4double cumulative_weight = 0.;
    std::size_t selected = m_reaction_path_weight.size() - 1;
    for (std::size_t i = 0; i < m_reaction_path_weight.size(); ++i) {
      cumulative_weight += m_reaction_path_weight[i];
      if (selected_weight <= cumulative_weight) {
        selected = i;
        break;
      }
    }

    const G4ThreeVector start(
      m_reaction_path_x_start[selected] * CLHEP::mm,
      m_reaction_path_y_start[selected] * CLHEP::mm,
      m_reaction_path_z_start[selected] * CLHEP::mm);
    const G4ThreeVector end(
      m_reaction_path_x_end[selected] * CLHEP::mm,
      m_reaction_path_y_end[selected] * CLHEP::mm,
      m_reaction_path_z_end[selected] * CLHEP::mm);
    const G4double fraction = G4RandFlat::shoot();
    m_vertex_pos = start + fraction * (end - start);
    m_vtx_volume_id = m_reaction_path_volume_id[selected];
    m_next_pos = m_vertex_pos;
    const G4ThreeVector p_start(
      m_reaction_path_px_start[selected] * CLHEP::GeV,
      m_reaction_path_py_start[selected] * CLHEP::GeV,
      m_reaction_path_pz_start[selected] * CLHEP::GeV);
    const G4ThreeVector p_end(
      m_reaction_path_px_end[selected] * CLHEP::GeV,
      m_reaction_path_py_end[selected] * CLHEP::GeV,
      m_reaction_path_pz_end[selected] * CLHEP::GeV);
    SetReactionMom((p_start + fraction * (p_end - p_start)) / CLHEP::GeV);
  } else {
    m_vertex_pos =
      Kinematics::RandomVertex(m_next_pos, m_next_mom, target_pos, target_size);
    m_vtx_volume_id = -1;
    SetReactionMom(m_next_mom);
  }
  m_next_generator = m_second_generator;
  m_do_generate_beam = false;
}

// After reaction event: switch second -> first and clear Combine beam state.
//_____________________________________________________________________________
void
AnaManager::ReturnToBeamGenerator()
{
  m_next_generator = m_first_generator;
  m_do_generate_beam = true;
  m_effective_evnum++;
  m_effective_thickness = -1.0;
  m_vtx_volume_id = -1;
  m_combine_beam_accepted = false;
  m_next_pos.set(0., 0., 0.);
  m_next_mom.set(0., 0., 0.);
  ClearEffectiveVolumePaths();
}

namespace
{
std::string
JsonEscape(const std::string& s)
{
  std::string out;
  out.reserve(s.size() + 8);
  for (char c : s) {
    switch (c) {
    case '\\': out += "\\\\"; break;
    case '"':  out += "\\\""; break;
    case '\n': out += "\\n"; break;
    case '\r': out += "\\r"; break;
    case '\t': out += "\\t"; break;
    default:   out += c; break;
    }
  }
  return out;
}

void
JsonComma(std::ostringstream& os, G4bool& first)
{
  if (!first) os << ',';
  first = false;
}

void
JsonKey(std::ostringstream& os, G4bool& first, const char* key)
{
  JsonComma(os, first);
  os << '"' << key << "\":";
}

void
JsonBool(std::ostringstream& os, G4bool& first, const char* key, G4bool value)
{
  JsonKey(os, first, key);
  os << (value ? "true" : "false");
}

void
JsonInt(std::ostringstream& os, G4bool& first, const char* key, G4int value)
{
  JsonKey(os, first, key);
  os << value;
}

void
JsonDouble(std::ostringstream& os, G4bool& first, const char* key, G4double value)
{
  JsonKey(os, first, key);
  os << value;
}

void
JsonString(std::ostringstream& os, G4bool& first, const char* key,
           const std::string& value)
{
  JsonKey(os, first, key);
  os << '"' << JsonEscape(value) << '"';
}

void
JsonIntArray(std::ostringstream& os, G4bool& first, const char* key,
             const std::vector<G4int>& values)
{
  JsonKey(os, first, key);
  os << '[';
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (i > 0) os << ',';
    os << values[i];
  }
  os << ']';
}

std::vector<G4int>
SortedInts(const std::set<G4int>& values)
{
  return std::vector<G4int>(values.begin(), values.end());
}
}

// Effective trigger configuration as JSON (written to TNamed "trig_param").
//_____________________________________________________________________________
G4String
AnaManager::FormatTrigParamJson() const
{
  std::ostringstream os;
  os << '{';

  G4bool top_first = true;
  JsonKey(os, top_first, "run");
  {
    os << '{';
    G4bool first = true;
    JsonBool(os, first, "Combine", m_do_combine);
    JsonBool(os, first, "AcceptanceStudy", m_do_accep_study);
    JsonInt(os, first, "FirstGenerator", m_first_generator);
    JsonInt(os, first, "SecondGenerator", m_second_generator);
    JsonInt(os, first, "Experiment", m_experiment);
    os << '}';
  }

  JsonKey(os, top_first, "cuts");
  {
    os << '{';
    G4bool first = true;
    JsonInt(os, first, "TrigTpcLayerMulti", m_trig_tpc_layer_multi);
    JsonDouble(os, first, "TrigHtofFwdEdep", m_trig_htof_fwd_edep);
    JsonInt(os, first, "TrigHtofMulti", m_trig_htof_multi);
    JsonDouble(os, first, "TrigEdepThreshold", kTrigEdepThreshold);
    os << '}';
  }

  JsonKey(os, top_first, "segments");
  {
    os << '{';
    G4bool first = true;
    JsonIntArray(os, first, "TrigBh2Seg", SortedInts(m_selected_bh2_seg));
    JsonIntArray(os, first, "TrigHtofMpOffSeg",
                 SortedInts(m_htof_mp_off_segments));
    JsonIntArray(os, first, "TrigHtofFwdSeg",
                 SortedInts(m_htof_fwd_proton_segments));
    os << '}';
  }

  JsonKey(os, top_first, "fixed");
  {
    os << '{';
    G4bool first = true;
    JsonKey(os, first, "HtofMpMergePairs");
    os << '[';
    for (std::size_t i = 0; i < kHtofMpMergePairs.size(); ++i) {
      if (i > 0) os << ',';
      os << '[' << kHtofMpMergePairs[i].first << ','
         << kHtofMpMergePairs[i].second << ']';
    }
    os << ']';
    os << '}';
  }

  JsonKey(os, top_first, "channels");
  {
    os << '[';
    G4bool chan_first = true;
    std::vector<G4int> used_generators{m_first_generator};
    if (m_do_combine && m_second_generator != m_first_generator) {
      used_generators.push_back(m_second_generator);
    }
    for (G4int gen : used_generators) {
      auto it = m_trig_channel.find(gen);
      if (it == m_trig_channel.end()) continue;
      const TrigChannel& ch = it->second;
      JsonComma(os, chan_first);
      os << '{';
      G4bool first = true;
      JsonInt(os, first, "generator", gen);
      JsonString(os, first, "focus", std::string(ch.focus_name.data()));
      JsonBool(os, first, "require_focus_parent", ch.require_focus_parent);
      JsonIntArray(os, first, "tpc_pdg", ch.tpc_pdg);
      os << '}';
    }
    os << ']';
  }

  os << '}';
  return G4String(os.str().c_str());
}

//_____________________________________________________________________________
G4String
AnaManager::GetFocusParticle(G4int generator_id) const
{
  auto it = m_trig_channel.find(generator_id);
  return it != m_trig_channel.end() ? it->second.focus_name : G4String("none");
}

//_____________________________________________________________________________
void
AnaManager::SetDecayParticleCode(G4int decay_particle_code)
{
  m_decay_particle_code = decay_particle_code;
}

//_____________________________________________________________________________
G4int
AnaManager::GetDecayParticleCode()
{
  return m_decay_particle_code;
}

//_____________________________________________________________________________
G4bool
AnaManager::IsInsideHtof(G4ThreeVector position) const
{
  G4double pos_x = std::abs(position.getX());
  G4double pos_y = std::abs(position.getY());
  G4double pos_z = std::abs(position.getZ());

  // Same sources as ConstructHTOF: inner face l = LocalZ - half thickness,
  // half height h = HtofSeg.y/2 (E72: 337-5=332, 800/2=400). Cached once
  // (DetSize/DCGeom do not change after init).
  static const G4ThreeVector half =
    gSize.GetSize("HtofSeg") * 0.5 * CLHEP::mm;
  static const G4double l =
    gGeom.GetLocalZ("HTOF") * CLHEP::mm - half.z();
  static const G4double h = half.y();
  static const G4double tan_pi_over_8 = std::tan(CLHEP::pi / 8.0);

  if (pos_x > l || pos_z > l || pos_y > h) return false;

  if (pos_x < l * tan_pi_over_8) return true;
  else if (pos_z < -pos_x + l * (1.0 + tan_pi_over_8)) return true;
  else return false;
}

//_____________________________________________________________________________
void
AnaManager::SetFocusParentID(G4int focus_parent_id)
{
  // First Decay that qualifies wins; later same-name decays do not overwrite.
  if (m_focus_parent_id >= 0) return;
  m_focus_parent_id = focus_parent_id;
}

//_____________________________________________________________________________
void
AnaManager::RegisterPrimaryTrackID(G4int track_id)
{
  if (track_id <= 0) return;
  if (IsPrimaryTrackID(track_id)) return;
  m_primary_track_ids.push_back(track_id);
}

//_____________________________________________________________________________
G4bool
AnaManager::IsPrimaryTrackID(G4int track_id) const
{
  return std::find(m_primary_track_ids.begin(), m_primary_track_ids.end(),
                   track_id) != m_primary_track_ids.end();
}





/*************************************
 *************************************/
void initTrack(Track* tracks){
  static const std::string funcname = "[InitTrack]";
  G4int i, j;
  //  G4cout<<"init track"<<G4endl;
  for(i = 0; i < MAX_TRACK; i++){
    tracks[i].nout   =  0;
    tracks[i].ngood  =  0;
    tracks[i].igroup = -1;
    tracks[i].trkQual = -1;
    tracks[i].numHits = 0;
    ////    tracks[i].numSectors = 0;
    tracks[i].numLayers = 0;
    tracks[i].charge = 1000;
    tracks[i].totalLength = 0.0;
    tracks[i].totalLengthTOF = 0.0; /*NTPC TOF*/
    tracks[i].meanAdc = -1.0;
    tracks[i].chi2Pad = -1.0;
    tracks[i].chi2Z       = -1.0;
    tracks[i].chi2Prob = -1.0;
    tracks[i].chi2 = -1.0;
    tracks[i].radius = 0.0;
    tracks[i].center[0] = tracks[i].center[1] = 1000;
    tracks[i].rKNumIter = -1;
    tracks[i].CrossOuter = -1;
    tracks[i].mom[0] = tracks[i].mom[1] =
      tracks[i].mom[2] = 10000.0;
    tracks[i].mom[3] = -1.0;
    tracks[i].resVirtual[0] = tracks[i].resVirtual[1]
      =tracks[i].resVirtual[2] = tracks[i].resVirtual[3] = -100;
    tracks[i].xOnTrack[0] = tracks[i].xOnTrack[1]
      = tracks[i].xOnTrack[2] = 1000.0;
    tracks[i].RKPFinal[0] =
      tracks[i].RKPFinal[1] = tracks[i].RKPFinal[2]  = -1000;
    //    for(j=0 ; j<NUM_SECTOR ; j++){
    //      tracks[i].numLayersinSec[j] = 0;
    //    }
    for(j=0; j < MAX_ITERATION; j++){
      tracks[i].rKChi2[j] = 1000.;
    }

    for(j=0; j < NUM_PARA_RK; j++){
      tracks[i].rKInitPara[j] =
        tracks[i].rKFinalPara[j] = -1000.;
    }

    /*  tracks[i].hitPattern = 0;*/
    for(j = 0; j < MAX_HIT_IN_TRACK; j++){
      tracks[i].ibad[j]  = 10;
      tracks[i].zbad[j]  = 10;
      //      tracks[i].hit[j]    = NULL;
      tracks[i].resPad[j] = 1000;
      tracks[i].resPady[j] = 1000; /*NTPC*/
      tracks[i].resZ[j]   = 1000;
      tracks[i].sector[j] = 100;
      tracks[i].lay[j] = 100;
      tracks[i].x[j][0] = 1000.;/*originally 100.*/
      tracks[i].x[j][1] = 1000.;/*originally 100.*/
      tracks[i].x[j][2] = -10000.;
      tracks[i].err[j][0] = tracks[i].err[j][1]
        = tracks[i].err[j][2] = 1000.;
      tracks[i].arcLen[j] = -1.0;
      tracks[i].resPad[j] = tracks[i].resPady[j] = tracks[i].resZ[j] =
        tracks[i].rKresXYZ[j][0] = tracks[i].rKresXYZ[j][1] =
        tracks[i].rKresXYZ[j][2] = tracks[i].rKresXYZ[j][3] =
        tracks[i].initRes[j][0] = tracks[i].initRes[j][1] =
        tracks[i].initRes[j][2] = tracks[i].phi_local[j]
        = -10000.;

    }
  }
}


void initTrack_ku(Track* tracks){
  static const std::string funcname = "[InitTrack]";
  G4int i, j;
  //  G4cout<<"init track"<<G4endl;
  for(i = 0; i < MAX_TRACK; i++){
    tracks[i].nout   =  0;
    tracks[i].ngood  =  0;
    tracks[i].igroup = -1;
    tracks[i].trkQual = -1;
    tracks[i].numHits = 0;
    ////    tracks[i].numSectors = 0;
    tracks[i].numLayers = 0;
    tracks[i].charge = 1000;
    tracks[i].totalLength = 0.0;
    tracks[i].totalLengthTOF = 0.0; /*NTPC TOF*/
    tracks[i].meanAdc = -1.0;
    tracks[i].chi2Pad = -1.0;
    tracks[i].chi2Z       = -1.0;
    tracks[i].chi2Prob = -1.0;
    tracks[i].chi2 = -1.0;
    tracks[i].radius = 0.0;
    tracks[i].center[0] = tracks[i].center[1] = 1000;
    tracks[i].rKNumIter = -1;
    tracks[i].CrossOuter = -1;
    tracks[i].mom[0] = tracks[i].mom[1] =
      tracks[i].mom[2] = 10000.0;
    tracks[i].mom[3] = -1.0;
    tracks[i].resVirtual[0] = tracks[i].resVirtual[1]
      =tracks[i].resVirtual[2] = tracks[i].resVirtual[3] = -100;
    tracks[i].xOnTrack[0] = tracks[i].xOnTrack[1]
      = tracks[i].xOnTrack[2] = 1000.0;
    tracks[i].RKPFinal[0] =
      tracks[i].RKPFinal[1] = tracks[i].RKPFinal[2]  = -1000;
    //    for(j=0 ; j<NUM_SECTOR ; j++){
    //      tracks[i].numLayersinSec[j] = 0;
    //    }
    for(j=0; j < MAX_ITERATION; j++){
      tracks[i].rKChi2[j] = 1000.;
    }

    for(j=0; j < NUM_PARA_RK; j++){
      tracks[i].rKInitPara[j] =
        tracks[i].rKFinalPara[j] = -1000.;
    }

    /*  tracks[i].hitPattern = 0;*/
    for(j = 0; j < MAX_HIT_IN_TRACK; j++){
      tracks[i].ibad[j]  = 10;
      tracks[i].zbad[j]  = 10;
      //      tracks[i].hit[j]    = NULL;
      tracks[i].resPad[j] = 1000;
      tracks[i].resPady[j] = 1000; /*NTPC*/
      tracks[i].resZ[j]   = 1000;
      tracks[i].sector[j] = 100;
      tracks[i].lay[j] = 100;
      tracks[i].x[j][0] = 1000.;/*originally 100.*/
      tracks[i].x[j][1] = 1000.;/*originally 100.*/
      tracks[i].x[j][2] = -10000.;
      tracks[i].res[j] = 0.;
      tracks[i].err[j][0] = tracks[i].err[j][1]
        = tracks[i].err[j][2] = 1000.;
      tracks[i].arcLen[j] = -1.0;
      tracks[i].resPad[j] = tracks[i].resPady[j] = tracks[i].resZ[j] =
        tracks[i].rKresXYZ[j][0] = tracks[i].rKresXYZ[j][1] =
        tracks[i].rKresXYZ[j][2] = tracks[i].rKresXYZ[j][3] =
        tracks[i].initRes[j][0] = tracks[i].initRes[j][1] =
        tracks[i].initRes[j][2] = tracks[i].phi_local[j]
        = -10000.;

    }
  }
}

/*************************************
 *************************************/
/*void setTrack(Track* tracks,int ntrk, double* x, double* y, double* z, double* ede, double* nhit){
  static const std::string funcname = "[SetTrack]";
  int i,j;
  for(i = 0; i < ntrk; i++){
  for(j = 0; j < nhit[i]; j++){
  tracks[i].lay[j] = 100;
  tracks[i].x[j][0] = x[j];
  tracks[i].x[j][1] = y[j];
  tracks[i].x[j][2] = z[j];
  }
  }
  }
*/
/*************************************
 *************************************/
