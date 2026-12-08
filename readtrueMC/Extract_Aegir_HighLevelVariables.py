#!/usr/bin/env python3
"""
Reading a aegir SND@SHiP simulation file and extract a NTuple with values for nu_eCC identification
Launch from pixi aegir shell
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
parser.add_argument("-c","--configfile",help="Path to SD yaml config file", required = True)
parser.add_argument("--storeNeutrals",action="store_true",help="Store hits from neutral particles(default=False)")
parser.add_argument("--maskMTCChannels",action="store_true",help="Mask MTC channels not staged for initial configuration")
parser.add_argument("--maskMGCChannels",action="store_true",help="Mask MGC channels not staged for initial configuration")

options = parser.parse_args()

print("Initialization step")
print("Reading input file: {}".format(options.aegirfile))
print("Reading SD config file: {}".format(options.configfile))
print("\n")
print("Neutrals are stored: {}".format(options.storeNeutrals))
print("Masking MTC channels not staged for initial configuration: {}".format(options.maskMTCChannels))
print("Masking MGC channels not staged for initial configuration: {}".format(options.maskMGCChannels))
print("\n")
SDconfigfile = open(options.configfile,"r")
SDconfig = yaml.load(SDconfigfile, Loader=yaml.BaseLoader)

activeIDs_MTC = [7,14,21,28,35,41]
activeIDs_MGC = [0,2,4,6,8,10,12,14,16,18]

def finish():
    SND.finish()  # leave without PyROOT's teardown, which can crash

path = options.aegirfile

# An aegir file holds one RNTuple, "events", with one entry per event. A view
# reads one field; calling it with an entry number gives that entry's value.
reader = ROOT.RNTupleReader.Open("events", path)
hits = reader.GetView["std::vector<SHiP::SimHit>"]("sim_hits")
#simparticles = reader.GetView["std::vector<SHiP::SimParticle>"]("sim_particles")
mcparticles = reader.GetView["std::vector<SHiP::MCParticle>"]("mc_particles")
eventheader = reader.GetView["SHiP::EventHeader>"]("event_header")

per_detector = collections.Counter()
totEdep_detector = {}

outfile = ROOT.TFile("aegir_highlevel_variables.root", "recreate")
outntuple = ROOT.TNtuple("nu_aegir_info", "aegir_highlevel_variables.root",\
                        "evID:orig_evID:vx:vy:vz:"\
                        "NHitsHGC:NHitsMGC:NHitsMTC:"\
                        "totEdep_HGC:totEdep_MGC:totEdep_MTC")

print(f"{path}: {reader.GetNEntries()} events")
for i in range(reader.GetNEntries()):
    
    aegir_evID = i #event id from aegir
    orig_evID = eventheader(i).original_event_id #to match with GENIE
    
    #vertex position
    vx = mcparticles(i)[0].vertex[0] #x mm
    vy = mcparticles(i)[0].vertex[1] #y mm
    vz = mcparticles(i)[0].vertex[2] #z mm
    
    per_detector.clear() #count for each event separately
    totEdep_detector["HGC"] = 0.
    totEdep_detector["MGC"] = 0.
    totEdep_detector["MTC"] = 0.
    #retrieve neutrino info only if GENIE file is open
    
    for h in hits(i):  # the hits of event i
        #store only charged hits
        if (simhits_helpers.charge(h) == 0 and not options.storeNeutrals):
            continue
        #now, get subdetector_id, according to detector_id
        subdetectorID, detname = SND.get_subdetID(h.detector_id,h.position[2],SDconfig)

        #masking planes not included in staged version for Run 4
        if (detname == "MGC" and options.maskMGCChannels):
            if subdetectorID not in activeIDs_MGC:
                continue
        if (detname == "MTC" and options.maskMTCChannels):
            if subdetectorID not in activeIDs_MTC:
                continue

        per_detector[detname] += 1
        totEdep_detector[detname] += h.energy_deposit
    #before end of iteration, fill output variables
    outntuple.Fill(aegir_evID, orig_evID, vx, vy, vz,\
                    per_detector["HGC"], per_detector["MGC"], per_detector["MTC"],
                    totEdep_detector["HGC"], totEdep_detector["MGC"], totEdep_detector["MTC"])
#end of loop, write output file
outfile.cd()
outntuple.Write()
outfile.Close()

finish()