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

#half HGC cut for Run4 configuration
minvz = 23700.000
#minvz = 10000.000 #unmasked
vxborder = 190 #mm
vyborder = 190

#linearity region (do not cut on unknown energy, as it is not known in real data)
#Emin = 60
#Emax = 140

minHGCdep = 0.2
maxHGCdep = 1.2

# histogram ranges and nbins
h_Edep_HGC_range = (60, 0., 1.5)
h_Edep_MGC_range = (50, 0., 1.)
h_Edep_MTC_range = (50, 0., 5.0)

#1D plots (profile)
h_EvsEDep_HGC = r.TProfile("h_EvsEdep_HGC","Neutrino Energy vs deposit in HGC;Edep_HGC[GeV];E[GeV]",*h_Edep_HGC_range)
h_EvsEDep_MGC = r.TProfile("h_EvsEdep_MGC","Neutrino Energy vs deposit in MGC;Edep_MGC[GeV];E[GeV]",*h_Edep_MGC_range)
h_EvsEDep_MTC = r.TProfile("h_EvsEdep_MTC","Neutrino Energy vs deposit in MTC;Edep_MTC[GeV];E[GeV]",*h_Edep_MTC_range)

#2D plots (distributions)
hcolz_EvsEDep_HGC = r.TH2F("hcolz_EvsEdep_HGC","Neutrino Energy vs deposit in HGC;Edep_HGC[GeV];E[GeV]",*h_Edep_HGC_range,200,0.,200.)
hcolz_EvsEDep_MGC = r.TH2F("hcolz_EvsEdep_MGC","Neutrino Energy vs deposit in MGC;Edep_MGC[GeV];E[GeV]",*h_Edep_MGC_range,200,0.,200.)
hcolz_EvsEDep_MTC = r.TH2F("hcolz_EvsEdep_MTC","Neutrino Energy vs deposit in MTC;Edep_MTC[GeV];E[GeV]",*h_Edep_MTC_range,200,0.,200.)

residuals_range = (100, -1., 1.)
ratio_range = (100, 0., 2.)

h_Epred = r.TH1F("h_Epred","Predicted neutrino energy;Epred[GeV];Entries",20,0.,200.)
h_Eresiduals_3D = r.TH1F("h_Eresiduals_3D","Residuals of 3D fit;(Epred-Etrue)/Etrue;Entries",*residuals_range)
h_Eresiduals_1D = r.TH1F("h_Eresiduals_1D","Residuals of 1D fit;(Epred-Etrue)/Etrue;Entries",*residuals_range)


h_Eratio_3D = r.TH1F("h_Eratio_3D","Ratio of 3D fit;Epred/Etrue;Entries",*ratio_range)

fcalib3D = r.TF3("fcalib3D","[0]*x+[1]*y+[2]*z",minHGCdep,maxHGCdep,0,1.,0,5.0)
fcalib2D_noMTC = r.TF2("fcalib2D_noMTC","[0]*x+[1]*y",minHGCdep,maxHGCdep,0,1.)

print("Starting loop over even entries for fit")
for ievent, event in enumerate(aegirinfotree):
    if (ievent % 2 == 1):
        #process only even events for fit, odd events will be used for residuals
        continue
    if event.vz < minvz:
        #skip events with vertex in the first half of HGC, as they are not well reconstructed
        continue
    if r.TMath.Abs(event.vx) > vxborder or r.TMath.Abs(event.vy) > vyborder:
        #skip events with vertex outside the fiducial volume, as they are not well reconstructed
        continue
    #process only nue CC
    if event.nu_pdg != 12 or not (event.is_cc and event.is_dis):
        continue
    #3D plot
    hE_vsEdeps.Fill(event.totEdep_HGC, event.totEdep_MGC, event.totEdep_MTC, event.nu_E)
    #2D plots
    hE_vsEdeps_noMTC.Fill(event.totEdep_HGC, event.totEdep_MGC, event.nu_E)
    #1D plots
    h_EvsEDep_HGC.Fill(event.totEdep_HGC, event.nu_E)
    h_EvsEDep_MGC.Fill(event.totEdep_MGC, event.nu_E)
    h_EvsEDep_MTC.Fill(event.totEdep_MTC, event.nu_E)
    #2D plots for colz display
    hcolz_EvsEDep_HGC.Fill(event.totEdep_HGC, event.nu_E)
    hcolz_EvsEDep_MGC.Fill(event.totEdep_MGC, event.nu_E)
    hcolz_EvsEDep_MTC.Fill(event.totEdep_MTC, event.nu_E)

#show fit stats
r.gStyle.SetOptFit(1111)
c1 = r.TCanvas()
hE_vsEdeps.Fit(fcalib3D) #fit only in range of valid HGC deposits 
hE_vsEdeps.Draw()

c2 = r.TCanvas()
hE_vsEdeps_noMTC.Fit(fcalib2D_noMTC)
hE_vsEdeps_noMTC.Draw("lego")
#fcalib2D_noMTC.Draw("surf && same")

c1D = r.TCanvas("c1D")
c1D.Divide(2,2)
c1D.cd(1)
h_EvsEDep_HGC.Fit("pol1","","",minHGCdep,maxHGCdep)
h_EvsEDep_HGC.Draw()
c1D.cd(2)
h_EvsEDep_MGC.Fit("pol1")
h_EvsEDep_MGC.Draw()
c1D.cd(3)
h_EvsEDep_MTC.Fit("pol1")
h_EvsEDep_MTC.Draw()
c1D.Update()

c1D_colz = r.TCanvas("c1D_colz")
c1D_colz.Divide(2,2)
c1D_colz.cd(1)
hcolz_EvsEDep_HGC.Draw("colz")
c1D_colz.cd(2)
hcolz_EvsEDep_MGC.Draw("colz")
c1D_colz.cd(3)
hcolz_EvsEDep_MTC.Draw("colz")
c1D_colz.Update()

print("Starting loop over odd entries for residuals")
for ievent, event in enumerate(aegirinfotree):
    if (ievent % 2 == 0):
        #process only odd events for residuals, even events were used for fit
        continue
    if event.vz < minvz:
        #skip events with vertex in the first half of HGC, as they are not well reconstructed
        continue
    if r.TMath.Abs(event.vx) > vxborder or r.TMath.Abs(event.vy) > vyborder:
        #skip events with vertex outside the fiducial volume, as they are not well reconstructed
        continue
    #process only nue CC
    if event.nu_pdg != 12 or not (event.is_cc and event.is_dis):
        continue
    if event.totEdep_HGC < minHGCdep or event.totEdep_HGC > maxHGCdep:
        #skip events with very low energy deposits or very high energy deposits, as they are not well reconstructed
        continue
    
    #compute and fill residuals
    Epred_3D = fcalib3D.Eval(event.totEdep_HGC, event.totEdep_MGC, event.totEdep_MTC)
    h_Epred.Fill(Epred_3D)
    h_Eresiduals_3D.Fill((Epred_3D - event.nu_E)/event.nu_E)
    h_Eratio_3D.Fill(Epred_3D/event.nu_E)
    Epred_1D_HGC = h_EvsEDep_HGC.GetFunction("pol1").Eval(event.totEdep_HGC)
    #print(ievent, event.totEdep_HGC, event.nu_E, Epred_1D_HGC, (Epred_1D_HGC - event.nu_E)/event.nu_E)
    h_Eresiduals_1D.Fill((Epred_1D_HGC - event.nu_E)/event.nu_E)
    
#draw residuals, gaussian fit for resolution
c_residuals = r.TCanvas("c_residuals")
h_Eresiduals_3D.Fit("gaus")
h_Eresiduals_3D.Draw()
c_residuals.Update()

c_residuals_1D = r.TCanvas("c_residuals_1D")
h_Eresiduals_1D.Fit("gaus")
h_Eresiduals_1D.Draw()
c_residuals_1D.Update()

c_ratio_3D = r.TCanvas("c_ratio_3D")
h_Eratio_3D.Fit("gaus")
h_Eratio_3D.Draw()
c_ratio_3D.Update()

c_pred = r.TCanvas("c_pred")
h_Epred.Draw()
c_pred.Update()

outfile = r.TFile("Calibrated_energies_ccdis.root","RECREATE")
h_Epred.Write()
h_Eratio_3D.Write()
outfile.Close()