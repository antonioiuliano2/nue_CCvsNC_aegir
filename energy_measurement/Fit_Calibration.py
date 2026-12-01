'''Fit energy calibration function according to energy deposit in each subdetector'''
import ROOT as r
import sys

#open input files

aegirinfofile = r.TFile.Open(sys.argv[1])
aegirinfotree = aegirinfofile.Get("nu_aegir_info")

genieinfofile = r.TFile.Open(sys.argv[2])
genieinfotree = genieinfofile.Get("nu_genie_info")

aegirinfotree.AddFriend(genieinfotree)

#initialize energy histogram

hE_vsEdeps = r.TProfile3D("hE_vsEdeps","Neutrino Energy vs deposits in each subdetector;Edep_HGC[GeV];Edep_MGC[GeV];Edep_MTC[GeV];E[GeV]", \
                     60,0.,1.5,50,0.,1.,50,0.,5.0)
hE_vsEdeps_noMTC = r.TProfile2D("hE_vsEdeps_noMTC","Neutrino Energy vs deposits in each subdetector;Edep_HGC[GeV];Edep_MGC[GeV];E[GeV]", \
                     60,0.,1.5,50,0.,1.)

#1D plots
h_EvsEDep_HGC = r.TProfile("h_EvsEdep_HGC","Neutrino Energy vs deposit in HGC;Edep_HGC[GeV];E[GeV]",60,0.,1.5)
h_EvsEDep_MGC = r.TProfile("h_EvsEdep_MGC","Neutrino Energy vs deposit in MGC;Edep_MGC[GeV];E[GeV]",50,0.,1.)
h_EvsEDep_MTC = r.TProfile("h_EvsEdep_MTC","Neutrino Energy vs deposit in MTC;Edep_MTC[GeV];E[GeV]",50,0.,5.0)

fcalib3D = r.TF3("fcalib3D","[0]*x+[1]*y+[2]*z",0,1.5,0,1.,0,5.0)
fcalib2D_noMTC = r.TF2("fcalib2D_noMTC","[0]*x+[1]*y",0,1.5,0,1.)

#start loop over entries
for event in aegirinfotree:
    #process only nue CC
    if r.TMath.Abs(event.nu_pdg) != 12 or not event.is_cc:
        continue
    #3D plot
    hE_vsEdeps.Fill(event.totEdep_HGC, event.totEdep_MGC, event.totEdep_MTC, event.nu_E)
    #2D plots
    hE_vsEdeps_noMTC.Fill(event.totEdep_HGC, event.totEdep_MGC, event.nu_E)
    #1D plots
    h_EvsEDep_HGC.Fill(event.totEdep_HGC, event.nu_E)
    h_EvsEDep_MGC.Fill(event.totEdep_MGC, event.nu_E)
    h_EvsEDep_MTC.Fill(event.totEdep_MTC, event.nu_E)

#show fit stats
r.gStyle.SetOptFit(1111)
c1 = r.TCanvas()
hE_vsEdeps.Fit(fcalib3D)
hE_vsEdeps.Draw()

c2 = r.TCanvas()
hE_vsEdeps_noMTC.Fit(fcalib2D_noMTC)
hE_vsEdeps_noMTC.Draw("lego")
#fcalib2D_noMTC.Draw("surf && same")

c1D = r.TCanvas("c1D")
c1D.Divide(2,2)
c1D.cd(1)
h_EvsEDep_HGC.Fit("pol1")
h_EvsEDep_HGC.Draw()
c1D.cd(2)
h_EvsEDep_MGC.Fit("pol1")
h_EvsEDep_MGC.Draw()
c1D.cd(3)
h_EvsEDep_MTC.Fit("pol1")
h_EvsEDep_MTC.Draw()
c1D.Update()