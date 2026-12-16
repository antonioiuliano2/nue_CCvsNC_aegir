#apply preselection cuts and evaluate efficiency vs energy
import ROOT as r
import sys

#open input files

aegirinfofile = r.TFile.Open(sys.argv[1])
aegirinfotree = aegirinfofile.Get("nu_aegir_info")

genieinfofile = r.TFile.Open(sys.argv[2])
genieinfotree = genieinfofile.Get("nu_genie_info")

aegirinfotree.AddFriend(genieinfotree)

df = r.RDataFrame(aegirinfotree)

#half HGC cut for Run4 configuration
minvz = 23700.000
#minvz = 10000.000 #unmasked
vxborder = 190 #mm
vyborder = 190

#linearity region (do not cut on unknown energy, as it is not known in real data)
minHGCdep = 0.2
maxHGCdep = 1.2
#same preselection cuts as in Fit_Calibration.py
dfRun4 = df.Filter(f"vz>{minvz}").Filter("nu_pdg==12").Filter("is_cc==true").Filter("is_dis==true")
hERun4 = dfRun4.Histo1D(("hERun4","Neutrino Energy;E[GeV];Entries",20,0.,200.),"nu_E")

#the following cuts are applied to select events for efficiency evaluation
dfacceptance = dfRun4.Filter(f"abs(vx)<{vxborder} && abs(vy)<{vyborder}")
dfHGCdep = dfacceptance.Filter(f"totEdep_HGC>{minHGCdep} && totEdep_HGC<{maxHGCdep}")
hESel = dfHGCdep.Histo1D(("hESel","Selected Neutrino Energy;E[GeV];Entries",20,0.,200.),"nu_E")

hefficiency = r.TEfficiency(hESel.GetPtr(),hERun4.GetPtr())
ceff = r.TCanvas("ceff","Efficiency vs Energy",800,600)
hefficiency.SetTitle("Efficiency vs Energy;E[GeV];Efficiency")
hefficiency.Draw()
ceff.Draw()
outfile = r.TFile("efficiency.root","RECREATE")
hefficiency.Write()
