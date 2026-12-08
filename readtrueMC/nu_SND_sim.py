#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 CERN for the benefit of the SHiP Collaboration
# SPDX-License-Identifier: LGPL-3.0-or-later
"""
Example of reading a SND simulation file and plotting some distributions.
Tested in pixi aegir shell
"""

import collections
import argparse

import ROOT
import SND_SubDetInfo as SND
import simhits_helpers
import yaml

#define script arguments
parser = argparse.ArgumentParser()

parser.add_argument("-f","--aegirfile",help="Path to aegir simulation file",required = True)
parser.add_argument("-f1","--geniefile",help="Path to GENIE gRooTracker simulation file",required = False, default = "NONE")
parser.add_argument("-c","--configfile",help="Path to SD yaml config file", required = True)

options = parser.parse_args()
SDconfigfile = open(options.configfile,"r")
SDconfig = yaml.load(SDconfigfile, Loader=yaml.BaseLoader)

def finish():
    SND.finish()  # leave without PyROOT's teardown, which can crash

path = options.aegirfile
grootrackerpath = options.geniefile

geniefile = None
genietree = None
if grootrackerpath != "NONE":
 geniefile = ROOT.TFile.Open(grootrackerpath)
 genietree = geniefile.Get("gRooTracker")

# An aegir file holds one RNTuple, "events", with one entry per event. A view
# reads one field; calling it with an entry number gives that entry's value.
reader = ROOT.RNTupleReader.Open("events", path)
hits = reader.GetView["std::vector<SHiP::SimHit>"]("sim_hits")
#simparticles = reader.GetView["std::vector<SHiP::SimParticle>"]("sim_particles")
mcparticles = reader.GetView["std::vector<SHiP::MCParticle>"]("mc_particles")
eventheader = reader.GetView["SHiP::EventHeader>"]("event_header")

per_detector = collections.Counter()
h_z = ROOT.TH1D("SND_z", "SND hits;z [m];hits", 6000, 26, 32)
h_xy = ROOT.TH2D("SND_xy", "SND hits;x [m];y [m]; hits", 100, -0.5, 0.5,100,-0.5,0.5)
h_zy = ROOT.TH2D("SND_zy", "SND hits;z [m];y [m]; hits", 100, 26, 32,100,-0.5,0.5)
h_ID = ROOT.TH1D("SND_detID","SND Detector ID (here being main subdetector)",10,0,10)

h_hitP = ROOT.TH1D("hitP","Momentum of hits;p[GeV/c]",400,0,400)
h_Ev = ROOT.TH1D("Ev","Initial Neutrino Energy;E[GeV]",400,0,400)

h_HGC_ids = ROOT.TH1D("HGC_detIDs","HGC Plane ID Hits",125,0,125)
h_MGC_ids = ROOT.TH1D("MGC detIDs","MGC Plane ID Hits",10,0,10)
h_MTC_ids = ROOT.TH1D("MTC detIDs","MTC Plane ID Hits",43,0,43)

h_subids = {"HGC":h_HGC_ids,"MGC":h_MGC_ids,"MTC":h_MTC_ids}

ROOT.gStyle.SetOptStat(111111)

mm2m = 0.001

geniereader = None
genieP4 = None

if genietree:
 genietree.BuildIndex("EvtNum")
 geniereader = ROOT.TTreeReader(genietree)
 genieP4 = ROOT.TTreeReaderArray("Double_t")(geniereader,"StdHepP4")

print(f"{path}: {reader.GetNEntries()} events")
for i in range(reader.GetNEntries()):
    nhits_muMTC = 0
    #print(f"Event {i}: {hits(i).size()} hits, first particle is {mcparticles(i)[0].pdg_code} with pz {mcparticles(i)[0].momentum[2]}")
    #print(eventheader(i).original_event_id)
    
    Ev = -999
    #retrieve neutrino info only if GENIE file is open
    if genietree:
     grootracker_index = genietree.GetEntryNumberWithIndex(eventheader(i).original_event_id)
     genietree.GetEntry(grootracker_index)
     #print(genietree.fString.Data())
     geniereader.SetEntry(grootracker_index)
     Ev = genieP4[3] #energy of the initial neutrino, not stored in the aegir file, but in the original genie file

    for h in hits(i):  # the hits of event i
        #store only charged hits
        if (simhits_helpers.charge(h) == 0):
            continue
        h_z.Fill(h.position[2] * mm2m)
        h_xy.Fill(h.position[0] * mm2m, h.position[1] * mm2m)
        h_zy.Fill(h.position[2] * mm2m, h.position[1] * mm2m)
        h_ID.Fill(h.detector_id)
        #now, get subdetector_id, according to detector_id
        subdetectorID, detname = SND.get_subdetID(h.detector_id,h.position[2],SDconfig)
        #Fill histograms and counters        
        per_detector[detname] += 1
        h_subids[detname].Fill(subdetectorID)
        h_hitP.Fill(simhits_helpers.momentum(h))
        h_Ev.Fill(Ev)

for name, n in per_detector.most_common():
    print(f"  {name!s:12} {n:7d} hits")

canvas = ROOT.TCanvas("c", "", 800, 600)
h_z.Draw("hist")
#canvas.SaveAs("snd_z.pdf")

c2D = ROOT.TCanvas("c2D", "", 800, 800)
h_xy.Draw("COLZ")
#c2D.SaveAs("SND_XY.pdf")

c2D_zy = ROOT.TCanvas("c2D_zy", "", 800, 800)
h_zy.Draw("COLZ")

cID = ROOT.TCanvas("cID","",800,800)
h_ID.Draw()
#c2D_zy.SaveAs("SND_ZY.pdf")
#SND.finish()  # leave without PyROOT's teardown, which can crash 
# (do it manually, so you can modify the plots in the interactive session)

cDetIds = ROOT.TCanvas("cDetIDs")
cDetIds.Divide(2,2)
cDetIds.cd(1)
h_HGC_ids.Draw()
cDetIds.cd(2)
h_MGC_ids.Draw()
cDetIds.cd(3)
h_MTC_ids.Draw()

cP = ROOT.TCanvas("cP")
cP.SetLogy()
h_hitP.Draw()
cP.Draw()

if genietree:
 cEv = ROOT.TCanvas("cEv")
 cEv.SetLogy()
 h_Ev.Draw()
 cEv.Draw()
