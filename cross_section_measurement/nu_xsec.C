#include "TLegend.h"
//#include "GenieGenerator.h"
#include <map>
//launch with root -l
//>>.L nu_xsec.C
//inacceptance(); //to get the neutrinos in acceptance
//nu_xsec(); //to get the cross section from the neutrinos in acceptance and the interacting neutrinos from GENIE

void inacceptance(){
  //propatage flux neutrino banally tx * dz and check which are in dx and dy
  const float dz = 22.86; //note: GENIE units are in m!
  const float targetdx = 0.2; //half size of the target in m
  const float targetdy = 0.2; //half size of the target in m

  const float normpot = 5e+13; //number of POT for the run
  const float normgen = 1.4646e+09; //number of generated neutrinos in the flux file

  auto df = ROOT::RDataFrame("flux","shuffled_Mbias2026_finaltarget_Cascade2026P8_merged_nuflux_gsimple.root");
  auto dftx_ty = df.Define("tx","px/pz").Define("ty","py/pz");
  auto dfacc = dftx_ty.Define("xdet",TString::Format("tx*%.2f", dz).Data())
                         .Define("ydet",TString::Format("ty*%.2f", dz).Data())
                         .Filter(TString::Format("abs(xdet)<%.2f && abs(ydet)<%.2f", targetdx, targetdy).Data());
                         //select only electron neutrinos here
  ROOT::RDF::TH1DModel hnu_E_model("hnu_E", "Neutrino energy in acceptance;E [GeV];Entries", 400, 0, 400);
  //prepare histograms for neutrinos and antineutrinos
  //save histograms to file
  TFile *fout = new TFile("neutrinos_inacceptance.root","RECREATE");
  const int nflavours = 6;
  int neutrinopdgs[nflavours] = {14,12,16,-14,-12,-16};
  string neutrinonames[nflavours] = {"mu","e","tau","mubar","ebar","taubar"};
  for (int i = 0; i < nflavours; i++){ //start loop over neutrino flavours
    auto dfnuacc = dfacc.Filter(TString::Format("pdg==%d", neutrinopdgs[i]).Data());
    hnu_E_model.fName = TString::Format("hnu_%s", neutrinonames[i].data()).Data();
    auto hnu_E = dfnuacc.Histo1D(hnu_E_model, "E", "wgt");
    hnu_E->Scale(normpot/normgen); //scale
    hnu_E->Write();
  }
  fout->Close();
}

void applyefficiency(){
  TFile *fnuint = TFile::Open("Calibrated_energies_ccdis.root");
  TH1D *hspectrum_int = (TH1D*)fnuint->Get("h_Epred");

  TFile *fefficiency = TFile::Open("efficiency.root");
  TEfficiency *hefficiency = (TEfficiency*) fefficiency->Get("hERun4_clone");
  hefficiency->Draw("AP*");
  TH1D *hinteracting = new TH1D("hinteracting","Interacting neutrinos;E [GeV];Entries",20,0,200);
  for (int n = 0; n < hspectrum_int->GetNbinsX(); n++){
   if (hefficiency->GetEfficiency(n+1) == 0) continue;
   double Ninteracting = hspectrum_int->GetBinContent(n+1)/hefficiency->GetEfficiency(n+1);
   hinteracting->SetBinContent(n+1,Ninteracting);
  }
  TCanvas *cinteracting = new TCanvas();
  hinteracting->Draw();




}

Double_t nu_xsec(){     
  TFile *fnuint = TFile::Open("Calibrated_energies_ccdis.root");
  double npot_int = 2e+19;
  //TFile *flux = TFile::Open("neutrinos_detector.root");
  
  //TH1D *hfluxnu = (TH1D*) flux->Get("hnu_e");
  TFile *flux = TFile::Open("neutrinos_inacceptance.root");
  TH1D *hfluxnu = (TH1D*) flux->Get("hnu_e");
  double npot_flux = 5e+13;
  //rescaling flux to interacting POT normalization (i.e. how many POT i have measured or simulated);
  hfluxnu->Scale(npot_int/npot_flux);

  const Int_t A = 184; //Tungsten as passive material
  const Int_t Z = 74;

  Float_t Ninteracting = 0.;
  Double_t errN = 0.; //error of Ninteracting
  Double_t mass = 645*1e+3; //mass in grams (SND Silicon/W target in muon shield)
  Double_t surface = 40. * 40.; //surface in square centimetres (squared configuration) (dx and dy here are of course full size, not half size)
   
  Double_t avogadro = 6.022e+23;
  Double_t NT = mass/A * avogadro;  
  Double_t x, y ,ysec, Lumi;

  int nbins = hfluxnu->GetNbinsX();
  double Emin = hfluxnu->GetXaxis()->GetXmin();
  double Emax = hfluxnu->GetXaxis()->GetXmax();

  //cout<<"Reading histogram with nbins "<<nbins<<" from minimum energy "<<Emin<<" to maximum energy "<<Emax<<endl;

  //TH1D *hspectrum_int = (TH1D*)fnuint->Get("hEv");
  TH1D *hspectrum_int = (TH1D*)fnuint->Get("h_Epred");

  TFile *fefficiency = TFile::Open("efficiency.root");
  TEfficiency *hefficiency = (TEfficiency*) fefficiency->Get("hERun4_clone");
  hefficiency->Draw("AP*");

  TGraphErrors *g_xsec = new TGraphErrors();
  TGraphErrors *g_xsec_overE = new TGraphErrors();
  hfluxnu->Rebin(10);

  for (int n = 0; n < hspectrum_int->GetNbinsX(); n++){
   if (hfluxnu->GetBinContent(n+1) == 0) continue;
   if (hefficiency->GetEfficiency(n+1) == 0) continue;
   y = hfluxnu->GetBinContent(n+1);
   x = hfluxnu->GetXaxis()->GetBinCenter(n+1);
   cout<<n<<" "<<hefficiency->GetEfficiency(n+1)<<endl;
   //Ninteracting = hspectrum_int->GetBinContent(n+1)/0.8; //flat efficiency
   Ninteracting = hspectrum_int->GetBinContent(n+1)/hefficiency->GetEfficiency(n+1);
   errN = TMath::Sqrt(hspectrum_int->GetBinContent(n+1))/hefficiency->GetEfficiency(n+1);
   //Ninteracting = ysec *1e-38 * NT * y/surface;  
   Lumi = 1e-38 * NT * y/surface;  //integrated luminosity, for N = L sigma
   cout<<n<<" "<<Ninteracting<<" "<<Lumi<<endl; 
   ysec = Ninteracting/Lumi; //assume flux and energy without errors for now
   //hspectrum_int->GetXaxis()->SetRange(1,nbins);
   g_xsec->AddPointError(x,ysec, x/10., errN/Lumi);
   //propagate the error
   double dE = 1./10 + (errN/Lumi)/ysec;
   g_xsec_overE->AddPointError(x,ysec/(x*A), x/10., dE * ysec/(x*A));
  }

  //drawing also xsec from GENIE as reference
  TFile *genieref = TFile::Open("../genie_xsec_ref.root");
  TGraph *refxsec = (TGraph*) genieref->Get("xsec");
  TGraph *refxsecN_E = (TGraph*) refxsec->Clone();
  int npoints = refxsecN_E->GetN();
  for (int ipoint = 0; ipoint < npoints; ipoint++){
    float x = refxsecN_E->GetPointX(ipoint);
    refxsecN_E->SetPoint(ipoint,x,refxsecN_E->GetPointY(ipoint)/(x*A));
  }

  TCanvas *cxsec = new TCanvas();
  g_xsec->Draw("APE");
  g_xsec->SetTitle("Neutrino cross section;E [GeV];#sigma [10^{-38}cm^{2}]");
  refxsec->SetLineColor(kRed);
  refxsec->Draw("SAME");
  cxsec->Draw();

  TCanvas *cxsec2 = new TCanvas();
  g_xsec_overE->SetTitle("Neutrino cross section over energy;E [GeV];#sigma/E [10^{-38}cm^{2}/GeV]");
  g_xsec_overE->Draw("APE");
  refxsecN_E->SetLineColor(kRed);
  refxsecN_E->Draw("SAME");
  cxsec2->Draw();
  return 0;
}