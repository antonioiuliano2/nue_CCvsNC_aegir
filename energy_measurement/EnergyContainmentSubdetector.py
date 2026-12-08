'''See how much energy was deposited in each subdetector, with respect to dz'''
import ROOT as r
import sys

#open input files

aegirinfofile = r.TFile.Open(sys.argv[1])
aegirinfotree = aegirinfofile.Get("nu_aegir_info")

genieinfofile = r.TFile.Open(sys.argv[2])
genieinfotree = genieinfofile.Get("nu_genie_info")

aegirinfotree.AddFriend(genieinfotree)
mm2m = 0.001
vzmin = aegirinfotree.GetMinimum("vz") * mm2m
vzmax = aegirinfotree.GetMaximum("vz") * mm2m

hEdepHGC_vz = r.TProfile("hEdepHGC_vz","Fraction of energy deposited in HGC vs vertex z;vz[m];Edep/E",60,vzmin, vzmax)
hEdepMGC_vz = r.TProfile("hEdepMGC_vz","Fraction of energy deposited in MGC vs vertex z;vz[m];Edep/E",60,vzmin, vzmax)
hEdepMTC_vz = r.TProfile("hEdepMTC_vz","Fraction of energy deposited in MTC vs vertex z;vz[m];Edep/E",60,vzmin, vzmax)

for event in aegirinfotree:
    #exclude numuCC
    if r.TMath.Abs(event.nu_pdg) == 14 and event.is_cc:
        continue
    
    hEdepHGC_vz.Fill(event.vz * mm2m, event.totEdep_HGC/event.nu_E)
    hEdepMGC_vz.Fill(event.vz * mm2m, event.totEdep_MGC/event.nu_E)
    hEdepMTC_vz.Fill(event.vz * mm2m, event.totEdep_MTC/event.nu_E)
r.gStyle.SetOptStat(0)    
#plotting the histograms
cEdep_vz = r.TCanvas("cEdep_vz","cEdep_vz",1200,400)
hEdepHGC_vz.SetLineColor(r.kRed)
hEdepMGC_vz.SetLineColor(r.kBlue)
hEdepMTC_vz.SetLineColor(r.kGreen)
hEdepHGC_vz.Draw("histo")
hEdepMGC_vz.Draw("histo,same")
hEdepMTC_vz.Draw("histo,same")
cEdep_vz.BuildLegend(0.7,0.7,0.9,0.9)