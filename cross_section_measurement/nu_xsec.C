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

Double_t nu_xsec(){     
  TFile *fnuint = TFile::Open("nue_bar_CCDIS_1year.root");
  double npot_int = 4e+19;
  //TFile *flux = TFile::Open("neutrinos_detector.root");
  
  //TH1D *hfluxnu = (TH1D*) flux->Get("hnu_e");
  TFile *flux = TFile::Open("neutrinos_inacceptance.root");
  TH1D *hfluxnu = (TH1D*) flux->Get("hnu_ebar");
  double npot_flux = 5e+13;
  //rescaling flux to interacting POT normalization (i.e. how many POT i have measured or simulated);
  hfluxnu->Scale(npot_int/npot_flux);

  const Int_t A = 184; //Tungsten as passive material
  const Int_t Z = 74;

  Float_t Ninteracting = 0.;
  Double_t errN = 0.; //error of Ninteracting
  Double_t mass = 1290*1e+3; //mass in grams (SND Silicon/W target in muon shield)
  Double_t surface = 40. * 40.; //surface in square centimetres (squared configuration) (dx and dy here are of course full size, not half size)
   
  Double_t avogadro = 6.022e+23;
  Double_t NT = mass/A * avogadro;  
  Double_t x, y ,ysec, Lumi;

  int nbins = hfluxnu->GetNbinsX();
  double Emin = hfluxnu->GetXaxis()->GetXmin();
  double Emax = hfluxnu->GetXaxis()->GetXmax();

  //cout<<"Reading histogram with nbins "<<nbins<<" from minimum energy "<<Emin<<" to maximum energy "<<Emax<<endl;

  //TH1D *hspectrum_int = (TH1D*)fnuint->Get("hEv");
  TH1D *hspectrum_int = (TH1D*)fnuint->Get("hEv_nue");
  TGraphErrors *g_xsec = new TGraphErrors();
  TGraphErrors *g_xsec_overE = new TGraphErrors();
  hfluxnu->Rebin(10);

  for (int n = 0; n < hspectrum_int->GetNbinsX(); n++){
  
   y = hfluxnu->GetBinContent(n+1);
   x = hfluxnu->GetXaxis()->GetBinCenter(n+1);

   Ninteracting = hspectrum_int->GetBinContent(n+1);
   errN = TMath::Sqrt(Ninteracting);
   //Ninteracting = ysec *1e-38 * NT * y/surface;  
   Lumi = 1e-38 * NT * y/surface;  //integrated luminosity, for N = L sigma
   cout<<n<<" "<<Ninteracting<<" "<<Lumi<<endl; 
   ysec = Ninteracting/Lumi; //assume flux and energy without errors for now
   //hspectrum_int->GetXaxis()->SetRange(1,nbins);
   g_xsec->AddPointError(x,ysec, 0., errN/Lumi);
   g_xsec_overE->AddPointError(x,ysec/(x*A), 0., errN/(Lumi*x*A));
  }

  //drawing also xsec from GENIE as reference
  TFile *genieref = TFile::Open("genie_xsec_ref_antinue.root");
  TGraph *refxsec = (TGraph*) genieref->Get("xsec");
  TGraph *refxsecN_E = (TGraph*) refxsec->Clone();
  int npoints = refxsecN_E->GetN();
  for (int ipoint = 0; ipoint < npoints; ipoint++){
    float x = refxsecN_E->GetPointX(ipoint);
    refxsecN_E->SetPoint(ipoint,x,refxsecN_E->GetPointY(ipoint)/(x*A));
  }

  TCanvas *cxsec = new TCanvas();
  g_xsec->Draw("APE");
  refxsec->SetLineColor(kRed);
  refxsec->Draw("SAME");
  cxsec->Draw();

  TCanvas *cxsec2 = new TCanvas();
  g_xsec_overE->Draw("APE");
  refxsecN_E->SetLineColor(kRed);
  refxsecN_E->Draw("SAME");
  cxsec2->Draw();
  return 0;
}