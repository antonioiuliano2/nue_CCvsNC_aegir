#include "TLegend.h"
//#include "GenieGenerator.h"
#include "TGeoBBox.h"
#include <map>
//launch with root -l
//>>.L nu_yield.C
//generate_neutrinos()
//now with an options for logbinnins!

void inacceptance(){
  //propatage flux neutrino banally tx * dz and check which are in dx and dy
  const float dz = 22.86; //note: GENIE units are in m!
  auto df = ROOT::RDataFrame("flux","shuffled_Mbias2026_finaltarget_Cascade2026P8_merged_nuflux_gsimple.root");
  //select only electron neutrinos here
  auto dfnue = df.Filter("pdg==-12");
  auto dftx_ty = dfnue.Define("tx","px/pz").Define("ty","py/pz");
  auto dfnueacc = dftx_ty.Define("xdet","tx*22.86")
                         .Define("ydet","ty*22.86")
                         .Filter("abs(xdet)<0.2 && abs(ydet)<0.2");
  //fill histogram of neutrino energy in acceptance
  auto hnueacc = dfnueacc.Histo1D({"hnueacc","Electron neutrinos in acceptance;E[GeV];N",400,0,400},"E","wgt");
  //save histogram to file
  TFile *fout = new TFile("nuebar_inacceptance.root","RECREATE");
  hnueacc->Scale(5e+13/1.4646e+09);
  hnueacc->Write();
  fout->Close();
}

void generate_neutrinos(int neutrinosource = 2, bool uselogbins=false){ //generate neutrino produced spectra according to Thomas histograms

 //400,0,400
 int nbins = 400;
 double Emin = 0.;
 double Emax = 400.;
 if (uselogbins){
  nbins = 30;
  Emin = 0.;
  Emax = 3.;
 }

 cout<<"Propagating neutrino spectra with option (0 no charm, 1 only charm, 2 with charm): "<<neutrinosource<<endl;
 TString inputfilenames[3] = {"pythia8_Geant4_1.0_c_nu.root","pythia8_Geant4_charm_nu_1.0.root","neutrinos_histograms_merged_gsimple.root"};

 TFile * fInputFile = TFile::Open(inputfilenames[neutrinosource].Data());
 map<Int_t, TH1D*> hnu_p;
 //getting 1D spectra
 if(neutrinosource > 1){
  hnu_p[12] =  (TH1D*) fInputFile->Get("1012");
  hnu_p[14] =  (TH1D*) fInputFile->Get("1014");
  hnu_p[16] =  (TH1D*) fInputFile->Get("1016");
  hnu_p[-12] =  (TH1D*) fInputFile->Get("2012");
  hnu_p[-14] =  (TH1D*) fInputFile->Get("2014");
  hnu_p[-16] =  (TH1D*) fInputFile->Get("2016");
 }
 else{
  hnu_p[12] =  (TH1D*) fInputFile->Get("12");
  hnu_p[14] =  (TH1D*) fInputFile->Get("14");
  hnu_p[16] =  (TH1D*) fInputFile->Get("16");
  hnu_p[-12] =  (TH1D*) fInputFile->Get("-12");
  hnu_p[-14] =  (TH1D*) fInputFile->Get("-14");
  hnu_p[-16] =  (TH1D*) fInputFile->Get("-16");
 }

 Float_t deltaz = 2206.; //distance between scoring plane and center of neutrino target
 //Float_t deltaz = 2500.; //used in SHiP ECN3 Proposal(we do not have the geometry yet)
 //Float_t deltaz = 3190.; //old SHiP ECN3 before Guglielmo's work in muon shield
 Double_t targetdx = 20.; //for geometrical acceptance requirement (half-size!)
 Double_t targetdy = 20.;

 Float_t pzv;
 Double_t pt = -10000.;
 Double_t start[3];

 Int_t idbase=1200;
 char ts[20];
 TH1D* pxhist[3000];//!
 TH1D* pyslice[3000][100];//!
 printf("Reading (log10(p),log10(pt)) Hists from file: %s\n",fInputFile->GetName());

//gRandom->SetSeed(0); //set 0 to make it change everytime

 for (Int_t idnu=12;idnu<17;idnu+=2){
    for (Int_t idadd=-1;idadd<2;idadd+=2){
  	  Int_t idhnu=idbase+idnu;
      if (idadd<0) idhnu+=1000; //note, we use it in all cases, even if not present in histo names. It is used to map arrays later
      if (neutrinosource > 1) sprintf(ts,"%d",idhnu); //in the with charm files, 2D histograms have names 1212, 2212
      else sprintf(ts,"2d25_%d",idnu*idadd); //in the no charm and only charm files, 2D histograms have 2d25_12, 2d25_-12 names
	    //pickup corresponding (log10(p),log10(pt)) histogram
      if (fInputFile->FindObjectAny(ts)){
           TH2F* h2tmp = (TH2F*) fInputFile->Get(ts);
           printf("HISTID=%s, Title:%s\n",ts,h2tmp->GetTitle());
	         sprintf(ts,"px_%d",idhnu);
           //make its x-projection, to later be able to convert log10(p) to its bin-number
           pxhist[idhnu]=h2tmp->ProjectionX(ts,1,-1);
           Int_t nbinx=h2tmp->GetNbinsX();
           //printf("idhnu=%d  ts=%s  nbinx=%d\n",idhnu,ts,nbinx);
	         //project all slices on the y-axis
           for (Int_t k=1;k<nbinx+1;k+=1){
	           sprintf(ts,"h%d%d",idhnu,k);
             //printf("idnu %d idhnu %d bin%d  ts=%s\n",idnu,idhnu,k,ts);
             pyslice[idhnu][k]=h2tmp->ProjectionY(ts,k,k);
	  		   }
      } //end if find object
	  } //end for loop over neutrino/antineutrinos
   } //end for loop over neutrino flavours

 //loop over histogram entries


 int neutrinopdgs[6] = {14,12,16,-14,-12,-16};
 //histogram and counters to be filled
 map<Int_t, TH1D*> hthetanu;
 map<Int_t, TH1D*> htxnu;
 map<Int_t, TH1D*> hspectrumdet;
 map<Int_t, Double_t> nall = {{12, 0.},{-12,0.},{14,0.},{-14,0.},{16,0.},{-16,0.}}; //neutrinos produced, mapped per pdg
 map<Int_t, Double_t> ndet = {{12, 0.},{-12,0.},{14,0.},{-14,0.},{16,0.},{-16,0.}}; //neutrinos arrived at det

 TString outputfilenames[3] = {"neutrinos_detector_nocharm.root","neutrinos_detector_charm.root","neutrinos_detector.root"};
 if (uselogbins) outputfilenames[neutrinosource] = "logbinning_"+outputfilenames[neutrinosource];
 TFile *outfile = new TFile(outputfilenames[neutrinosource],"RECREATE"); 

 hspectrumdet[12] = new TH1D("hnu_e","Spectrum electron neutrinos arrived at detector;P[GeV/c]",nbins,Emin,Emax);
 hspectrumdet[-12] = new TH1D("hnu_e_bar","Spectrum electron antineutrinos arrived at detector;P[GeV/c]",nbins,Emin,Emax);
 htxnu[12] = new TH1D("htx_nu_e","Electron Neutrino angular spectrum; TX",20,-0.1,0.1);
 htxnu[-12] = new TH1D("htx_nu_e_bar","Electron Antineutrino angular spectrum; TX",20,-0.1,0.1);

 hspectrumdet[14] = new TH1D("hnu_mu","Spectrum muon neutrinos arrived at detector;P[GeV/c]",nbins,Emin,Emax);
 hspectrumdet[-14] = new TH1D("hnu_mu_bar","Spectrum muon antineutrinos arrived at detector;P[GeV/c]",nbins,Emin,Emax);

 htxnu[14] = new TH1D("htx_nu_mu","Muon Neutrino angular spectrum; TX",20,-0.1,0.1);
 htxnu[-14] = new TH1D("htx_nu_mu_bar","Muon Antineutrino angular spectrum; TX",20,-0.1,0.1);

 hspectrumdet[16] = new TH1D("hnu_tau","Spectrum tau neutrinos arrived at detector;P[GeV/c]",nbins,Emin,Emax);
 hspectrumdet[-16] = new TH1D("hnu_tau_bar","Spectrum tau antineutrinos arrived at detector;P[GeV/c]",nbins,Emin,Emax);

 htxnu[16] = new TH1D("htx_nu_tau","Tau Neutrino angular spectrum; TX",20,-0.1,0.1);
 htxnu[-16] = new TH1D("htx_nu_tau_bar","Tau Antineutrino angular spectrum; TX",20,-0.1,0.1); 
 
 //theta angles neutrinos
 hthetanu[12] = new TH1D("htheta_nu_e","Electron Neutrino angular spectrum; #theta[rad]",10,0.,0.1);
 hthetanu[-12] = new TH1D("htheta_nu_e_bar","Electron Antineutrino angular spectrum; #theta[rad]",10,0.,0.1);

 hthetanu[14] = new TH1D("htheta_nu_mu","Muon Neutrino angular spectrum; #theta[rad]",10,0.,0.1);
 hthetanu[-14] = new TH1D("htheta_nu_mu_bar","Muon Antineutrino angular spectrum; #theta[rad]",10,0.,0.1);

 hthetanu[16] = new TH1D("htheta_nu_tau","Tau Neutrino angular spectrum; #theta[rad]",10,0.,0.1);
 hthetanu[-16] = new TH1D("htheta_nu_tau_bar","Tau Antineutrino angular spectrum; #theta[rad]",10,0.,0.1); 
 

for (auto &neu:neutrinopdgs){ //start loop over neutrino flavours
 int Nentries = hnu_p[neu]->GetEntries();
 Int_t idhnu=TMath::Abs(neu)+idbase;
 if (neu<0) idhnu+=1000;
 cout<<neu<<" "<<idhnu<<endl;
 cout<<"Nentries totali: "<<Nentries<<endl;
 Double_t w = hnu_p[neu]->Integral()/hnu_p[neu]->GetEntries(); //i assume each neutrino to have the same weight (I cannot infer the original weights)
 
 for (int i = 0; i < Nentries; i++){
  pzv = hnu_p[neu]->GetRandom(); //getting p randomly from 1D histogram (pzv==pz in GENIE reference == p)
  //if (i%100000==0) cout<<i<<endl;

  // Incoming neutrino, get a random px,py
  Double_t pout[3];
  pout[2]=-1.;
  Double_t txnu=0;
  Double_t tynu=0;
  while (pout[2]<0.) {
      //Get pt of this neutrino from 2D hists.
      //Int_t idhnu=TMath::Abs(neu)+idbase;
     // if (neu<0) idhnu+=1000;
      //cout<<neu<<" "<<idhnu<<endl;
      Int_t nbinmx=pxhist[idhnu]->GetNbinsX();
      Double_t pl10=log10(pzv);
      Int_t nbx=pxhist[idhnu]->FindBin(pl10);
      //printf("idhnu %d, p %f log10(p) %f bin,binmx %d %d \n",idhnu,pzv,pl10,nbx,nbinmx);
      if (nbx<1) nbx=1;
      if (nbx>nbinmx) nbx=nbinmx;
      Double_t ptlog10=pyslice[idhnu][nbx]->GetRandom();
      //hist was filled with: log10(pt+0.01)
      pt=pow(10.,ptlog10)-0.01;
      //rotate pt in phi:
      Double_t phi=gRandom->Uniform(0.,2*TMath::Pi());
      pout[0] = cos(phi)*pt;
      pout[1] = sin(phi)*pt;
      pout[2] = pzv*pzv-pt*pt;

      if (pout[2]>=0.) {
        pout[2]=TMath::Sqrt(pout[2]);
        if (gRandom->Uniform(-1.,1.)<0.) pout[0]=-pout[0];
        if (gRandom->Uniform(-1.,1.)<0.) pout[1]=-pout[1];

        txnu=pout[0]/pout[2];
        tynu=pout[1]/pout[2];
        //cout << "Info GenieGenerator: neutrino pxyz " << pout[0] << ", " << pout[1] << ", " << pout[2] << endl;
        //printf("param %e %e %e \n",bparam,mparam[6],mparam[7]);
       }
  }
  Double_t thetanu = TMath::ASin(pt/pzv); //adding solid angle theta to the study (pt is psintheta, and pzv==pt)
  //if (i%100000==0) cout<<pout[0]<<" "<<pout[1]<<" "<<pout[2]<<" "<<pzv<<endl;
   //end px,py,pz generation, now I can follow my previous procedure for neutrino fluxes
  htxnu[neu]->Fill(txnu, w); //I want to study the spectrum of neutrinos, even if they do not enter my detector
  hthetanu[neu]->Fill(thetanu,w);

  start[0] = txnu * deltaz; //projecting produced neutrinos to neutrino detector, aggiungere x e y non cambia significativamente il risultato
  start[1] = tynu * deltaz;
  start[2] = -deltaz;

  nall[neu] +=w;

  if(TMath::Abs(start[0]) < targetdx && TMath::Abs(start[1]) < targetdy){ //checking how many neutrinos are inside the detector
    ndet[neu] += w;
    if (uselogbins) hspectrumdet[neu]->Fill(TMath::Log10(pzv),w);
    else hspectrumdet[neu]->Fill(pzv,w);
   }
  } //end main loop over neutrinos of the same flavour
 cout<<"neutrinos of flavour "<<neu<<endl;
 cout<<nall[neu]<<endl;
 cout<<ndet[neu]<<endl; //dovrebbe escludere underflow and overflow
 cout<<"Ratio arriving at det: "<<ndet[neu]/nall[neu]<<endl;
 new TCanvas();
 hspectrumdet[neu]->Draw();
 
 }//end loop over neutrino flavours
 outfile->Write();
 outfile->Close();
}
///////////////STARTING METHOD FOR ESTIMATING CROSS SECTION/////////////////////////////////////////////////////


void BinLogX(TH1 *h)
{
   TAxis *axis = h->GetXaxis();
   int bins = axis->GetNbins();
   Axis_t from = axis->GetXmin();
   Axis_t to = axis->GetXmax();
   Axis_t width = (to - from) / bins;
   Axis_t *new_bins = new Axis_t[bins + 1];
   for (int i = 0; i <= bins; i++) {
     new_bins[i] = TMath::Power(10, from + i * width);
   }
   axis->Set(bins, new_bins);
   delete[] new_bins;
}

//general layout with FORM to estimate number of neutrino interactions 
Double_t nu_xsec(bool uselogbins = false){     
  TFile *fnuint = TFile::Open("nue_bar_CCDIS_1year.root");
  double npot_int = 4e+19;
  //TFile *flux = TFile::Open("neutrinos_detector.root");
  
  //TH1D *hfluxnu = (TH1D*) flux->Get("hnu_e");
  TFile *flux = TFile::Open("nuebar_inacceptance.root");
  TH1D *hfluxnu = (TH1D*) flux->Get("hnueacc");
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
   //if log10 was used to fill the histogram, we have to get back to their value in base 10
   if(uselogbins) x = pow(10,hfluxnu->GetXaxis()->GetBinCenter(n+1)); 
   else x = hfluxnu->GetXaxis()->GetBinCenter(n+1);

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